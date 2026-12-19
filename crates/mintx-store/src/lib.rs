//! A deterministic, bounded-memory paired-read page store.
//!
//! The builder writes read pairs into independently readable pages and emits
//! exact canonical closed-syncmer postings into an external spool.  Finishing
//! the builder sorts that spool in bounded runs, merges it with a bounded
//! fan-in, and atomically publishes the completed directory.  A posting is at
//! pair granularity, so every query result has mate closure by construction.

mod build;
mod format;
mod read;
mod seed;

use std::path::PathBuf;

use anyhow::{bail, Result};

pub use build::StoreBuilder;
pub use mintx_io::Record;
pub use read::PairStore;
pub use seed::{closed_syncmer_seeds, for_each_closed_syncmer, SeedOccurrence};

/// Configuration of the strand-invariant closed-syncmer selector.
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct ClosedSyncmerConfig {
    /// Length of the exact canonical seed stored in the postings dictionary.
    pub k: usize,
    /// Length of the canonical submer used to select closed syncmers.
    pub s: usize,
}

impl Default for ClosedSyncmerConfig {
    fn default() -> Self {
        Self { k: 31, s: 15 }
    }
}

impl ClosedSyncmerConfig {
    pub fn validate(self) -> Result<()> {
        mintx_kmer::validate_k(self.k)?;
        if self.s == 0 || self.s >= self.k {
            bail!(
                "closed-syncmer s must be between 1 and k-1, got s={} and k={}",
                self.s,
                self.k
            );
        }
        if self.s > 32 {
            bail!(
                "closed-syncmer s must be at most 32 for collision-free submer scoring, got {}",
                self.s
            );
        }
        Ok(())
    }
}

/// Resource bounds and on-disk layout settings.
#[derive(Debug, Clone, Eq, PartialEq)]
pub struct StoreConfig {
    pub seeds: ClosedSyncmerConfig,
    /// Maximum encoded payload of one independently readable page.
    pub page_target_bytes: usize,
    /// Per-mate input bound.  This also protects page decoding from corrupt
    /// lengths and makes builder memory independent of the dataset size.
    pub max_read_len: usize,
    /// Per-mate identifier bound.
    pub max_record_id_len: usize,
    /// Maximum number of fixed-size spool records sorted in one in-memory run.
    /// The on-disk encoding is 24 bytes; the aligned in-memory record may be
    /// larger on some targets.
    pub max_sort_records: usize,
    /// Maximum number of sorted runs opened by one merge operation.
    pub merge_fan_in: usize,
    /// Per-file buffered-I/O capacity used during construction and merging.
    pub io_buffer_bytes: usize,
}

impl Default for StoreConfig {
    fn default() -> Self {
        Self {
            seeds: ClosedSyncmerConfig::default(),
            page_target_bytes: 4 * 1024 * 1024,
            max_read_len: 1_000_000,
            max_record_id_len: 4096,
            max_sort_records: 1_000_000,
            merge_fan_in: 32,
            io_buffer_bytes: 64 * 1024,
        }
    }
}

impl StoreConfig {
    pub fn validate(&self) -> Result<()> {
        self.seeds.validate()?;
        if self.page_target_bytes < 4096 {
            bail!("page_target_bytes must be at least 4096");
        }
        if self.page_target_bytes > u32::MAX as usize {
            bail!("page_target_bytes must fit in u32");
        }
        if self.max_read_len == 0 || self.max_read_len > u32::MAX as usize {
            bail!("max_read_len must be between 1 and 2^32-1");
        }
        if self.max_record_id_len == 0 || self.max_record_id_len > u32::MAX as usize {
            bail!("max_record_id_len must be between 1 and 2^32-1");
        }
        if self.max_sort_records == 0 {
            bail!("max_sort_records must be positive");
        }
        if self.merge_fan_in < 2 {
            bail!("merge_fan_in must be at least 2");
        }
        if self.io_buffer_bytes < 4096 {
            bail!("io_buffer_bytes must be at least 4096");
        }
        let largest_record =
            format::max_encoded_pair_len(self.max_record_id_len, self.max_read_len)?;
        let largest_payload = largest_record
            .checked_add(8)
            .ok_or_else(|| anyhow::anyhow!("configured maximum read length is too large"))?;
        if largest_payload > self.page_target_bytes {
            bail!(
                "page_target_bytes ({}) cannot hold two max_read_len reads ({} encoded bytes)",
                self.page_target_bytes,
                largest_payload
            );
        }
        Ok(())
    }
}

/// Dense, stable identifier assigned in input order.
#[derive(Debug, Clone, Copy, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub struct PairId(pub u64);

impl PairId {
    pub fn get(self) -> u64 {
        self.0
    }
}

/// Dense page identifier assigned in output order.
#[derive(Debug, Clone, Copy, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub struct PageId(pub u64);

impl PageId {
    pub fn get(self) -> u64 {
        self.0
    }
}

/// An exact canonical 2-bit k-mer key, never a hash-only identity.
#[derive(Debug, Clone, Copy, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub struct SeedKey(u128);

impl SeedKey {
    /// Canonicalize a forward-or-reverse exact 2-bit k-mer.
    pub fn from_bits(bits: u128, k: usize) -> Result<Self> {
        mintx_kmer::validate_k(k)?;
        if bits & !mintx_kmer::bit_mask(k) != 0 {
            bail!("seed key contains bits outside k={k}");
        }
        Ok(Self(mintx_kmer::canonical_bits(bits, k).bits))
    }

    pub fn bits(self) -> u128 {
        self.0
    }

    pub(crate) fn exact(bits: u128) -> Self {
        Self(bits)
    }
}

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub enum MatchMode {
    /// Return a pair when at least one requested seed occurs in either mate.
    Any,
    /// Return a pair only when every distinct requested seed occurs across the
    /// pair.  A seed may occur in either mate.
    All,
}

/// Result of a budgeted query.  `LimitExceeded` is deliberately conservative:
/// for an `All` query it may be returned when even the rarest individual
/// posting exceeds the pair budget, without materializing that posting to see
/// whether later intersections would shrink it.
#[derive(Debug, Clone, Eq, PartialEq)]
pub enum QueryOutcome {
    Complete(QueryResult),
    LimitExceeded,
}

#[derive(Debug, Clone, Eq, PartialEq)]
pub struct PageHit {
    pub page_id: PageId,
    pub pair_ids: Vec<PairId>,
}

/// Sorted query output.  `pair_ids` are pair-level identifiers, and `pages`
/// groups the same identifiers so each page can be decompressed/read once.
#[derive(Debug, Clone, Default, Eq, PartialEq)]
pub struct QueryResult {
    pub pair_ids: Vec<PairId>,
    pub pages: Vec<PageHit>,
}

#[derive(Debug, Clone, Eq, PartialEq)]
pub struct ReadPair {
    pub pair_id: PairId,
    pub left: Record,
    pub right: Record,
}

#[derive(Debug, Clone, Eq, PartialEq)]
pub struct ReadPage {
    pub page_id: PageId,
    pub first_pair_id: PairId,
    pub pairs: Vec<ReadPair>,
}

#[derive(Debug, Clone, Copy, Default, Eq, PartialEq)]
pub struct BuildStats {
    pub pairs: u64,
    pub pages: u64,
    pub distinct_seeds: u64,
    pub postings: u64,
    pub spool_bytes: u64,
    pub reads_bytes: u64,
    pub page_index_bytes: u64,
    pub seed_index_bytes: u64,
    pub postings_bytes: u64,
    pub store_bytes: u64,
}

#[derive(Debug, Clone, Eq, PartialEq)]
pub struct StorePaths {
    pub root: PathBuf,
    pub manifest: PathBuf,
    pub reads: PathBuf,
    pub pages: PathBuf,
    pub seeds: PathBuf,
    pub postings: PathBuf,
}

impl StorePaths {
    pub fn new(root: impl Into<PathBuf>) -> Self {
        let root = root.into();
        Self {
            manifest: root.join(format::MANIFEST_FILE),
            reads: root.join(format::READS_FILE),
            pages: root.join(format::PAGES_FILE),
            seeds: root.join(format::SEEDS_FILE),
            postings: root.join(format::POSTINGS_FILE),
            root,
        }
    }
}
