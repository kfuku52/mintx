//! Unstranded short-read quantification against a fixed transcript catalog.
//! Exact seeds propose ungapped placements. Each pair counts as one fragment.
//! EM splits ambiguous fragments across candidate transcripts.
mod bias;
mod bootstrap;
mod catalog;
mod compact;
#[cfg(test)]
mod differential;
mod groups;
mod quality;

use catalog::{Bucket, SharedBlocks, Sites};
use compact::Compact;
pub(crate) use groups::Membership;
use std::collections::{BTreeMap, HashSet};
use std::io::Write;
use std::path::Path;

use anyhow::{ensure, Result};
use mintx_io::{paths::validate_paths, Reader};
use mintx_kmer::{
    complement_base, for_each_closed_syncmer, visit_closed_syncmers_until, ClosedSyncmerConfig,
};

use crate::abundance::Classes;
use crate::scratch::{Array, Runs, Sorted, SortedStream};
use crate::{
    input::{Mapping, QuantReplay, Read},
    output::atomic,
};
use crate::{trim, Library, MemoryLimit, ReadLimit, Trim};

pub(crate) const QUANT_HEADER: &str =
    "Name\tLength\tEffectiveLength\tTPM\tNumReads\tUniqueFragments\tAmbiguousFragments";

const SEEDS: ClosedSyncmerConfig = ClosedSyncmerConfig { k: 25, s: 11 };
const MAX_OCCURRENCES: usize = 64;
const MAX_INSERT: usize = 2000;

// SplitMix64. Training and bootstrap streams use independent state.
struct Random(u64);

impl Random {
    fn below(&mut self, n: u64) -> u64 {
        // Multiply-high with rejection avoids modulo bias.
        loop {
            self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
            let mut x = self.0;
            x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
            let product = u128::from(x ^ (x >> 31)) * u128::from(n);
            let low = product as u64;
            if low >= n || low >= n.wrapping_neg() % n {
                return (product >> 64) as u64;
            }
        }
    }
}

#[derive(Clone, Copy)]
struct Site {
    target: u32,
    position: u32,
    forward: bool,
}

impl Site {
    fn decode(value: u128) -> Self {
        Self {
            target: (value >> 33) as u32,
            position: (value >> 1) as u32,
            forward: value & 1 != 0,
        }
    }
}

// Each table can grow independently. Only a fraction of the catalog is
// duplicated during resizing. Full keys are checked within each table.
const BUCKETS: usize = 256;

fn bucket(key: u64) -> usize {
    key as usize % BUCKETS
}

enum Catalog {
    Buckets(Box<[Bucket]>),
    Compact(Compact),
    Paged(Sorted<u128>),
}

struct Index<'a> {
    targets: &'a [Vec<u8>],
    catalog: Catalog,
    shared: Option<SharedBlocks>,
}

#[derive(Clone, Copy, Eq, PartialEq)]
struct Placement {
    target: usize,
    reverse: bool,
    start: usize,
    errors: usize,
    penalty: u32,
}

type Anchor<T> = (usize, bool, T);

impl<'a> Index<'a> {
    #[cfg(test)]
    fn new(targets: &'a [Vec<u8>], memory: MemoryLimit, dir: Option<&Path>) -> Result<Self> {
        Self::build(targets, memory, dir, 1, true)
    }

    fn build(
        targets: &'a [Vec<u8>],
        memory: MemoryLimit,
        dir: Option<&Path>,
        threads: usize,
        quality: bool,
    ) -> Result<Self> {
        ensure!(targets.len() <= u32::MAX as usize, "too many transcripts");
        if memory.bytes().is_some() {
            let bases = targets.iter().map(|t| t.len() as u64).sum::<u64>();
            if memory.pressure(bases.saturating_mul(8))? {
                return Self::external(targets, memory, dir);
            }
        }
        let mut buckets: Box<[_]> = (0..BUCKETS).map(|_| Bucket::default()).collect();
        ensure!(
            targets.iter().all(|seq| seq.len() <= u32::MAX as usize),
            "transcript exceeds 32-bit positions"
        );
        fn scan(seq: &[u8], target: usize, mut add: impl FnMut(u64, Site)) {
            for_each_closed_syncmer(seq, SEEDS, |seed, forward| {
                add(
                    seed.key.bits() as u64,
                    Site {
                        target: target as u32,
                        position: seed.position as u32,
                        forward,
                    },
                );
            });
        }
        // Scan contiguous ranges independently. Flush one bucket at a time
        // in FASTA order, preserving the occurrence cutoff and all ties.
        // Bound temporary storage by bases, even on low-complexity input.
        const BATCH: usize = 1 << 20;
        let mut start = 0;
        while start < targets.len() {
            let mut end = start;
            let mut bases = 0;
            if threads > 1 && memory.bytes().is_none() {
                while end < targets.len() && targets[end].len() <= BATCH - bases {
                    bases += targets[end].len();
                    end += 1;
                }
            }
            // At least 128 KiB of input per worker. Use the serial path
            // for the entire short tail, and for an oversized sequence.
            end = end.max(start + 1);
            let workers = threads.min(end - start).min(bases >> 17);
            if workers < 2 {
                for target in start..end {
                    if target % 32 == 0 && memory.pressure(2 << 20)? {
                        drop(buckets);
                        return Self::external(targets, memory, dir);
                    }
                    scan(&targets[target], target, |key, site| {
                        buckets[bucket(key)].add(key, site)
                    });
                }
                start = end;
                continue;
            }
            let parts = crate::parallel::ordered(workers, |i| {
                // Estimate two winning endpoints per window of submers.
                // This only sizes the initial allocation. Repeats, ties and
                // unequal transcript lengths can all change the actual count.
                let capacity = bases / workers / BUCKETS * 2 / (SEEDS.k - SEEDS.s + 1);
                let mut buckets = (0..BUCKETS)
                    .map(|_| Vec::with_capacity(capacity))
                    .collect::<Vec<_>>();
                let boundary = |j| start + (end - start) * j / workers;
                let first = boundary(i);
                for (j, seq) in targets[first..boundary(i + 1)].iter().enumerate() {
                    scan(seq, first + j, |key, site| {
                        buckets[bucket(key)].push(catalog::Slot::one(key, site))
                    });
                }
                buckets
            })?;
            let fill = |offset: usize, chunk: &mut [Bucket]| {
                for (j, table) in chunk.iter_mut().enumerate() {
                    for part in &parts {
                        table.append(&part[offset + j]);
                    }
                }
            };
            crate::parallel::for_chunks_mut(&mut buckets, workers, fill)?;
            start = end;
        }
        let shared =
            (quality && memory.bytes().is_none()).then(|| SharedBlocks::new(targets, &buckets));
        Ok(Self {
            targets,
            catalog: Catalog::Buckets(buckets),
            shared,
        })
    }

    #[cfg(test)]
    fn bucket_sites(&self, key: u64) -> Option<Sites<'_>> {
        let Catalog::Buckets(buckets) = &self.catalog else {
            panic!("expected an in-memory hash table")
        };
        buckets[bucket(key)].get(key)
    }

    fn external(targets: &'a [Vec<u8>], memory: MemoryLimit, dir: Option<&Path>) -> Result<Self> {
        let mut runs = Runs::new(dir)?;
        let cap = (memory.available()? / 64).clamp(4096, 1 << 21) as usize;
        // Return large run buffers to the OS before replay. The allocator
        // can otherwise retain the entire batch during read placement.
        let mut keys = Array::default();
        keys.reserve_batch(cap)?;
        for (target, seq) in targets.iter().enumerate() {
            ensure!(
                seq.len() <= u32::MAX as usize,
                "transcript exceeds 32-bit positions"
            );
            let mut status = Ok(());
            visit_closed_syncmers_until(seq, SEEDS, |seed, forward| {
                keys.push(
                    (seed.key.bits() << 65)
                        | ((target as u128) << 33)
                        | ((seed.position as u128) << 1)
                        | u128::from(forward),
                );
                if keys.len() == cap {
                    status = runs.write(&mut keys);
                    keys.clear();
                }
                status.is_err()
            });
            status?;
        }
        runs.write(&mut keys)?;
        let count = runs.written() / size_of::<u128>() as u64;
        let compact = Compact::fits(targets, count, memory)?;
        drop(keys);
        let catalog = if compact {
            Catalog::Compact(Compact::merge(runs, dir, count as usize)?)
        } else {
            Catalog::Paged(runs.index(dir, |_, _| false)?)
        };
        Ok(Self {
            targets,
            catalog,
            shared: None,
        })
    }

    fn disk_sites(disk: &Sorted<u128>, key: u64) -> Option<Vec<Site>> {
        let mut page = [0; Sorted::<u128>::WIDTH + MAX_OCCURRENCES + 1];
        let sites = disk.probe(u128::from(key) << 65, &mut page);
        let n = sites
            .iter()
            .take(MAX_OCCURRENCES + 1)
            .take_while(|&&v| v >> 65 == u128::from(key))
            .count();
        if n == 0 || n > MAX_OCCURRENCES {
            return None;
        }
        // Retain target/position order within each full 50-bit seed.
        Some(sites[..n].iter().copied().map(Site::decode).collect())
    }

    // In quality mode the scanner normally keeps looking for shared
    // anchors after a singleton. If the remaining calls match this site
    // exactly, every later syncmer also occurs at its aligned position.
    // With no shared sites in that interval, it either proposes this same
    // locus or is ignored. Earlier anchors and full-read scoring still apply.
    fn unique_suffix(&self, read: &[u8], pos: usize, forward: bool, sites: &Sites<'_>) -> bool {
        // Odd k excludes palindromic seeds, which would make the
        // orientation of a later hit ambiguous on the reverse strand.
        const _: () = assert!(SEEDS.k % 2 == 1);
        let Some(shared) = &self.shared else {
            return false;
        };
        let site = sites.singleton();
        let target = site.target as usize;
        let calls = &read[pos..];
        let p = site.position as usize;
        let reverse = site.forward != forward;
        let start = if reverse {
            let Some(start) = (p + SEEDS.k).checked_sub(calls.len()) else {
                return false;
            };
            start
        } else {
            p
        };
        let Some(seq) = self.targets[target][start..].get(..calls.len()) else {
            return false;
        };
        if shared.any(target, start, start + calls.len() - SEEDS.k) {
            return false;
        }
        if reverse {
            mismatches(seq, calls, true) == 0
        } else {
            seq == calls
        }
    }

    // If every occurrence continues through this half, each later seed
    // has at least as many sites. Equal counts keep the earlier anchor.
    // Same-strand starts move in lockstep. Opposite strands cannot meet
    // at one start because an odd-length seed is never self-complementary.
    fn shared_extension(
        &self,
        calls: &[u8],
        forward: bool,
        mut sites: impl Iterator<Item = Site>,
    ) -> bool {
        const _: () = assert!(SEEDS.k % 2 == 1);
        sites.all(|site| {
            let target = &self.targets[site.target as usize];
            let p = site.position as usize;
            if site.forward == forward {
                target[p + SEEDS.k..].starts_with(calls)
            } else {
                let Some(start) = p.checked_sub(calls.len()) else {
                    return false;
                };
                mismatches(&target[start..p], calls, true) == 0
            }
        })
    }

    // Select by occurrence count in every backend. For hash tables
    // this leaves shared lists untouched until their anchor wins.
    fn anchors<const QUALITY: bool, T>(
        read: &[u8],
        get: impl Fn(u64) -> Option<T>,
        count: impl Fn(&T) -> usize,
        unique_suffix: impl Fn(usize, bool, &T) -> bool,
        shared_extension: impl Fn(&[u8], bool, &T) -> bool,
    ) -> impl Iterator<Item = Anchor<T>> {
        // Use a rare anchor from each half. A variant near one end should
        // not prevent the other end from proposing the correct placement.
        // In quality mode, an exact hit can hide a plausible alternative
        // at a low-quality base. Keep a rare shared seed per half as well.
        let mut anchors: [Option<Anchor<T>>; 4] = [None, None, None, None];
        // A closed syncmer depends only on its k bases. Once the first
        // half has the smallest possible lists, resume at the first k-mer
        // centered in the other half, including ones crossing the midpoint.
        let middle = read.len().saturating_sub(SEEDS.k).div_ceil(2);
        let mut scan = |offset: usize| {
            let mut resume = false;
            let mut skip_until = 0;
            visit_closed_syncmers_until(&read[offset..], SEEDS, |seed, forward| {
                let pos = offset + seed.position;
                if pos < skip_until {
                    return false;
                }
                let side = usize::from(pos >= middle);
                let Some(sites) = get(seed.key.bits() as u64) else {
                    return false;
                };
                let n = count(&sites);
                let slot = if QUALITY && n > 1 { side + 2 } else { side };
                if anchors[slot].as_ref().is_some_and(|a| count(&a.2) <= n) {
                    return false;
                }
                let done = QUALITY && n == 1 && unique_suffix(pos, forward, &sites);
                // Limit speculative comparisons on high-copy sequences.
                // Include every base of the last k-mer centered in this half.
                let covered = (2..=8).contains(&n) && {
                    let end = if side == 0 {
                        middle + SEEDS.k - 1
                    } else {
                        read.len()
                    };
                    shared_extension(&read[pos + SEEDS.k..end], forward, &sites)
                };
                anchors[slot] = Some((pos, forward, sites));
                if done {
                    return true;
                }
                let size = |i: usize| anchors[i].as_ref().map_or(0, |a| count(&a.2));
                let complete = covered || (size(side) == 1 && (!QUALITY || size(side + 2) == 2));
                // Near the midpoint, advancing through half a score block
                // costs less than rebuilding its rolling words and minima.
                // Skip the remaining index lookups for this half only.
                if complete && side == 0 {
                    if middle - pos <= (SEEDS.k - SEEDS.s) / 2 {
                        skip_until = middle;
                        return false;
                    }
                    resume = true;
                }
                complete
            });
            resume
        };
        if scan(0) {
            scan(middle);
        }
        anchors.into_iter().flatten()
    }

    fn add_sites(
        hits: &mut Vec<Placement>,
        len: usize,
        pos: usize,
        forward: bool,
        sites: impl IntoIterator<Item = Site>,
    ) {
        for (i, site) in sites.into_iter().enumerate() {
            let reverse = site.forward != forward;
            let offset = if reverse { len - SEEDS.k - pos } else { pos };
            let Some(start) = (site.position as usize).checked_sub(offset) else {
                continue;
            };
            let target = site.target as usize;
            // Shared anchors often list the same loci in the same order.
            // The final sort catches duplicates at different offsets.
            if hits
                .get(i)
                .is_some_and(|p| p.target == target && p.start == start && p.reverse == reverse)
            {
                continue;
            }
            hits.push(Placement {
                target,
                reverse,
                start,
                errors: 0,
                penalty: 0,
            });
        }
    }

    fn collect_candidates<const QUALITY: bool>(&self, read: &[u8], hits: &mut Vec<Placement>) {
        match &self.catalog {
            Catalog::Compact(index) => {
                for (pos, forward, sites) in Self::anchors::<QUALITY, _>(
                    read,
                    |key| index.get(key),
                    |sites| sites.len(),
                    |_, _, _| false,
                    |calls, forward, sites| {
                        self.shared_extension(calls, forward, sites.iter().map(compact::site))
                    },
                ) {
                    Self::add_sites(
                        hits,
                        read.len(),
                        pos,
                        forward,
                        sites.iter().map(compact::site),
                    );
                }
            }
            Catalog::Paged(disk) => {
                let get = |key| Self::disk_sites(disk, key);
                for (pos, forward, sites) in Self::anchors::<QUALITY, _>(
                    read,
                    get,
                    Vec::len,
                    |_, _, _| false,
                    |calls, forward, sites| {
                        self.shared_extension(calls, forward, sites.iter().copied())
                    },
                ) {
                    Self::add_sites(hits, read.len(), pos, forward, sites);
                }
            }
            Catalog::Buckets(buckets) => {
                let get = |key| buckets[bucket(key)].get(key);
                for (pos, forward, sites) in Self::anchors::<QUALITY, _>(
                    read,
                    get,
                    Sites::len,
                    |pos, forward, sites| self.unique_suffix(read, pos, forward, sites),
                    |calls, forward, sites| self.shared_extension(calls, forward, sites.iter()),
                ) {
                    Self::add_sites(hits, read.len(), pos, forward, sites.iter());
                }
            }
        }
    }
    fn place(&self, read: &[u8], qual: Option<&[u8]>, hits: &mut Vec<Placement>) {
        hits.clear();
        // Choose the anchor policy once per read, outside the seed scan.
        if qual.is_some() {
            self.collect_candidates::<true>(read, hits);
        } else {
            self.collect_candidates::<false>(read, hits);
        }
        // Errors and penalties are still zero. Score each locus once.
        let locus = |p: &Placement| (p.target, p.reverse, p.start);
        hits.sort_unstable_by_key(locus);
        hits.dedup_by_key(|hit| locus(hit));
        // Shared exons often give consecutive loci identical sequence.
        // Reuse the score only, keeping every placement and its coordinates.
        let mut previous = None;
        hits.retain_mut(|hit| {
            let Some(seq) = self.targets[hit.target].get(hit.start..hit.start + read.len()) else {
                return false;
            };
            if let Some((reverse, bases, errors, penalty)) = previous {
                if reverse == hit.reverse && bases == seq {
                    hit.errors = errors;
                    hit.penalty = penalty;
                    return true;
                }
            }
            hit.errors = mismatches(seq, read, hit.reverse);
            if hit.errors > read.len() / 20 {
                return false;
            }
            if let Some(q) = qual.filter(|_| hit.errors != 0) {
                hit.penalty = quality::penalty(seq, read, q, hit.reverse);
            }
            previous = Some((hit.reverse, seq, hit.errors, hit.penalty));
            true
        });
    }
}

// A block sum fits in u8, so comparisons can stay in byte lanes.
fn mismatches(seq: &[u8], read: &[u8], reverse: bool) -> usize {
    debug_assert_eq!(seq.len(), read.len());
    let (targets, tail) = seq.as_chunks::<16>();
    let mut errors = 0;
    if reverse {
        let (rest, calls) = read.as_rchunks::<16>();
        for (target, call) in targets.iter().zip(calls.iter().rev()) {
            errors += reverse_errors(target, call, 0);
        }
        // Cover the tail with a final pair of full blocks. Exclude the
        // prefix already counted by the forward traversal of the target.
        if !tail.is_empty() {
            if let (Some(target), Some(call)) = (seq.last_chunk(), read.first_chunk()) {
                return errors + reverse_errors(target, call, 16 - tail.len());
            }
        }
        for (&base, &q) in tail.iter().zip(rest.iter().rev()) {
            let q = complement_base(q);
            errors += usize::from(base != q || q == b'N');
        }
    } else {
        let (calls, rest) = read.as_chunks::<16>();
        for (target, call) in targets.iter().zip(calls) {
            let mut count = 0u8;
            for i in 0..16 {
                count += u8::from(target[i] != call[i] || call[i] == b'N');
            }
            errors += usize::from(count);
        }
        for (&base, &q) in tail.iter().zip(rest) {
            errors += usize::from(base != q || q == b'N');
        }
    }
    errors
}

// Restrict the complement mapping to the five accepted letters. C and G
// differ by one bit. T and U have the same complement. A different call
// always contributes an error, even opposite the same ambiguous byte.
#[inline]
fn reverse_errors(target: &[u8; 16], calls: &[u8; 16], skip: usize) -> usize {
    const CG: u8 = b'C' ^ b'G';
    const TU: u8 = b'T' ^ b'U';
    let mut count = 0u8;
    for i in 0..16 {
        let q = calls[15 - i] & !0x20;
        let cg = q & !CG == b'C';
        let tu = q & !TU == b'T';
        let valid = cg | tu | (q == b'A');
        let other = if cg {
            q ^ CG
        } else if tu {
            b'A'
        } else {
            b'T'
        };
        let same = valid & (target[i] == other);
        count += u8::from((i >= skip) & !same);
    }
    usize::from(count)
}

#[derive(Clone, Copy)]
struct Hit {
    target: usize,
    span: usize,
    start: usize,
    reverse: bool,
    cost: u32,
}

/// Only relative likelihoods matter. Omit coordinates and common factors
/// from the key so that ambiguous reads can collapse before fitting.
#[derive(Clone, Copy, Default, Eq, Ord, PartialEq, PartialOrd)]
struct Evidence {
    target: u32,
    span: u16,
    delta: u8,
    context: bias::Context,
}

// Index construction bounds transcript IDs to u32. Only paired
// placements can have distinct spans, and the quality
// filter discards every cost outside the retained likelihood range.
const _: () = assert!(Evidence::TARGET_BITS + Evidence::SPAN_BITS == 32);
const _: () = assert!(MAX_INSERT < 1 << Evidence::SPAN_BITS);
const _: () = assert!(quality::MAX_DELTA <= u8::MAX as u32);

// Select one representation for the entire catalog. A deferred row is
// a BTreeMap key. Its order determines the order of likelihoods and
// bootstrap draws, so pack the fields most significant first in exactly
// the same order as Evidence::cmp.
#[derive(Eq, Ord, PartialEq, PartialOrd)]
enum EvidenceList {
    Packed(Box<[u64]>),
    Full(Box<[Evidence]>),
}

impl Evidence {
    const TARGET_BITS: usize = 21;
    const SPAN_BITS: usize = 11;

    fn pack(self) -> u64 {
        let [left, right, gc] = self.context.0;
        (u64::from(self.target) << (32 + Self::SPAN_BITS))
            | (u64::from(self.span) << 32)
            | u64::from(u32::from_be_bytes([self.delta, left, right, gc]))
    }

    fn unpack(word: u64) -> Self {
        let [delta, left, right, gc] = (word as u32).to_be_bytes();
        Self {
            target: (word >> (32 + Self::SPAN_BITS)) as u32,
            span: (word >> 32) as u16 & ((1 << Self::SPAN_BITS) - 1),
            delta,
            context: bias::Context([left, right, gc]),
        }
    }
}

impl EvidenceList {
    fn new(targets: usize, placements: impl Iterator<Item = Evidence>) -> Self {
        if targets <= 1 << Evidence::TARGET_BITS {
            Self::Packed(placements.map(Evidence::pack).collect())
        } else {
            Self::Full(placements.collect())
        }
    }

    fn len(&self) -> usize {
        match self {
            Self::Packed(rows) => rows.len(),
            Self::Full(rows) => rows.len(),
        }
    }

    fn iter(&self) -> impl Iterator<Item = Evidence> + '_ {
        let (packed, full): (&[u64], &[Evidence]) = match self {
            Self::Packed(rows) => (rows, &[]),
            Self::Full(rows) => (&[], rows),
        };
        packed
            .iter()
            .copied()
            .map(Evidence::unpack)
            .chain(full.iter().copied())
    }
}

enum Assignment {
    None,
    One(usize, Option<usize>, Option<Hit>),
    Shared(Vec<usize>, usize),
    Weighted(EvidenceList, Option<usize>),
}

#[derive(Default)]
struct Matches {
    left: Vec<Placement>,
    right: Vec<Placement>,
    hits: Vec<Hit>,
}

impl Matches {
    fn assign(
        &mut self,
        index: &Index<'_>,
        left: Read<'_>,
        right: Option<Read<'_>>,
        features: Features<'_>,
    ) -> Assignment {
        let quality =
            features.quality_aware && left.qual.is_some() && right.is_none_or(|r| r.qual.is_some());
        let scores = |q| if quality { q } else { None };
        index.place(left.seq, scores(left.qual), &mut self.left);
        if self.left.is_empty() {
            return Assignment::None;
        }
        if let Some(mate) = right {
            index.place(mate.seq, scores(mate.qual), &mut self.right);
        }
        let left = left.seq;
        let right = right.map(|r| r.seq);
        let cost = |p: &Placement| if quality { p.penalty } else { p.errors as u32 };
        let tolerance = if quality { quality::MAX_DELTA } else { 0 };
        self.hits.clear();
        let mut best = u32::MAX;
        let mut vote = |a: &Placement, cost: u32, start, span| {
            if cost.saturating_add(tolerance) < best {
                self.hits.clear();
            }
            best = best.min(cost);
            if cost - best <= tolerance {
                self.hits.push(Hit {
                    target: a.target,
                    start,
                    span,
                    reverse: a.reverse,
                    cost,
                });
            }
        };
        // Both lists are in target order. Drop only strictly earlier
        // targets, since several left loci can share the same mates.
        let mut mates = self.right.as_slice();
        for a in &self.left {
            if let Some(mate) = right {
                while mates.first().is_some_and(|b| b.target < a.target) {
                    mates = &mates[1..];
                }
                if mates.is_empty() {
                    break;
                }
                for b in mates.iter().take_while(|b| a.target == b.target) {
                    if a.reverse != b.reverse {
                        continue;
                    }
                    let (start, end) = if a.reverse {
                        (b.start, a.start + left.len())
                    } else {
                        (a.start, b.start + mate.len())
                    };
                    let span = end.saturating_sub(start);
                    if (left.len().max(mate.len())..=MAX_INSERT).contains(&span) {
                        vote(a, cost(a).saturating_add(cost(b)), start, span);
                    }
                }
            } else {
                vote(a, cost(a), a.start, left.len());
            }
        }
        if quality {
            self.hits.retain(|h| h.cost - best <= tolerance);
        }
        let Some(&first) = self.hits.first() else {
            return Assignment::None;
        };
        let span = self
            .hits
            .iter()
            .all(|h| h.span == first.span)
            .then_some(first.span);
        if self.hits.last().unwrap().target == first.target {
            let train = self.hits.len() == 1 && (features.seq_bias || features.gc_bias);
            return Assignment::One(first.target, span, train.then_some(first));
        }

        let evidence = |h: &Hit| Evidence {
            target: h.target as u32,
            span: if span.is_some() { 0 } else { h.span as u16 },
            delta: (h.cost - best) as u8,
            context: bias::Context::at(&index.targets[h.target], *h, features),
        };
        if let Some(n) = span.filter(|_| first.cost == best) {
            let common = evidence(&first).context;
            if self
                .hits
                .iter()
                .skip(1)
                .all(|h| h.cost == best && evidence(h).context == common)
            {
                let mut ids: Vec<_> = self.hits.iter().map(|h| h.target).collect();
                ids.dedup();
                return Assignment::Shared(ids, n);
            }
        }
        Assignment::Weighted(
            EvidenceList::new(index.targets.len(), self.hits.iter().map(evidence)),
            span,
        )
    }
}

/// Use the most likely placement for a repeated hit to the same transcript.
/// Spans common to every candidate were already factored out.
fn placement_weights(
    placements: impl Iterator<Item = Evidence>,
    hist: &[u64],
    model: &bias::Weights,
    weights: &mut Vec<(usize, f64)>,
) {
    weights.clear();
    placements.for_each(|e| {
        let target = e.target as usize;
        let span = usize::from(e.span);
        let insert = if span == 0 {
            1.0
        } else {
            let bin = &hist[span.saturating_sub(5)..(span + 6).min(hist.len())];
            1.0 + bin.iter().sum::<u64>() as f64
        };
        let w = insert * quality::likelihood(e.delta) * model.weight(e.context);
        if let Some((prev, weight)) = weights.last_mut() {
            if *prev == target {
                *weight = weight.max(w);
                return;
            }
        }
        weights.push((target, w));
    });
}

/// Mean number of legal start positions over the observed fragment lengths
/// that fit a transcript. Never give a zero denominator to an unsupported row.
fn effective_lengths(targets: &[Vec<u8>], histogram: &[u64]) -> Vec<f64> {
    let mut total = 0.0;
    let mut bases = 0.0;
    let prefix: Vec<_> = histogram
        .iter()
        .enumerate()
        .map(|(span, &n)| {
            total += n as f64;
            bases += span as f64 * n as f64;
            if total > 0.0 {
                bases / total
            } else {
                0.0
            }
        })
        .collect();
    targets
        .iter()
        .map(|seq| {
            let avg = prefix[seq.len().min(prefix.len() - 1)];
            if avg > 0.0 {
                (seq.len() as f64 + 1.0 - avg).max(1.0)
            } else {
                seq.len() as f64
            }
        })
        .collect()
}

/// Per-library accounting. Unassigned fragments are included in `fragments`.
pub struct QuantStats {
    pub fragments: u64,
    pub assigned: u64,
    pub iterations: usize,
    pub converged: bool,
}

/// Quantify one library against a fixed FASTA, accepting either transcript orientation.
pub fn quantify(
    fasta: &Path,
    left: &Path,
    right: Option<&Path>,
    out: &Path,
    threads: usize,
) -> Result<QuantStats> {
    quantify_with_map(fasta, left, right, out, threads, None)
}

/// Quantify a library and optionally also aggregate by a saved assembly map.
/// The pair contains the membership TSV input and group abundance TSV output.
pub fn quantify_with_map(
    fasta: &Path,
    left: &Path,
    right: Option<&Path>,
    out: &Path,
    threads: usize,
    groups: Option<(&Path, &Path)>,
) -> Result<QuantStats> {
    quantify_with_options(
        fasta,
        left,
        right,
        out,
        Options {
            threads,
            trim_quality: false,
        },
        groups,
    )
}

/// Read preparation for standalone quantification.
#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub threads: usize,
    pub trim_quality: bool,
}

/// Optional, transcript-level nonparametric replicates.
#[derive(Clone, Copy, Debug)]
pub struct Bootstrap<'a> {
    pub replicates: std::num::NonZeroUsize,
    pub out: &'a Path,
    pub seed: u64,
}

/// Additional fit settings shared by standalone and integrated quantification.
#[derive(Clone, Copy, Debug, Default)]
pub struct Features<'a> {
    pub seq_bias: bool,
    pub gc_bias: bool,
    pub quality_aware: bool,
    pub bootstrap: Option<Bootstrap<'a>>,
}

impl Features<'_> {
    pub fn enabled(self) -> bool {
        self.seq_bias || self.gc_bias || self.quality_aware || self.bootstrap.is_some()
    }

    pub(crate) fn validate(self) -> Result<()> {
        if let Some(b) = self.bootstrap {
            // Path::file_name alone accepts a trailing directory separator
            // on a missing path, which would fail only at publication.
            let raw = b.out.as_os_str().as_encoded_bytes();
            ensure!(
                b.out
                    .file_name()
                    .is_some_and(|name| raw.ends_with(name.as_encoded_bytes()))
                    && b.out != Path::new("-")
                    && (!b.out.try_exists()? || b.out.is_file()),
                "--bootstrap-out requires a file path"
            );
        }
        Ok(())
    }
}

/// Standalone quantification with an explicit read policy and optional models.
pub struct Settings<'a> {
    pub options: Options,
    pub features: Features<'a>,
    pub memory: MemoryLimit,
    pub limit: Option<ReadLimit>,
}

/// Quantify with the same optional quality policy used to build the catalog.
pub fn quantify_with_options(
    fasta: &Path,
    left: &Path,
    right: Option<&Path>,
    out: &Path,
    options: Options,
    groups: Option<(&Path, &Path)>,
) -> Result<QuantStats> {
    quantify_with_limit(
        fasta,
        left,
        right,
        out,
        options,
        groups,
        MemoryLimit::default(),
    )
}

/// Quantify with a process RSS budget.
pub fn quantify_with_limit(
    fasta: &Path,
    left: &Path,
    right: Option<&Path>,
    out: &Path,
    options: Options,
    groups: Option<(&Path, &Path)>,
    memory: MemoryLimit,
) -> Result<QuantStats> {
    quantify_library(
        fasta,
        Library::new(left, right),
        out,
        options,
        groups,
        memory,
    )
}

/// Quantify a library, including a single interleaved FASTX stream.
pub fn quantify_library(
    fasta: &Path,
    library: Library<'_>,
    out: &Path,
    options: Options,
    groups: Option<(&Path, &Path)>,
    memory: MemoryLimit,
) -> Result<QuantStats> {
    quantify_library_with_read_limit(fasta, library, out, options, groups, memory, None)
}

/// Quantify a prefix of whole fragments by biological read count or original bases.
pub fn quantify_library_with_read_limit(
    fasta: &Path,
    library: Library<'_>,
    out: &Path,
    options: Options,
    groups: Option<(&Path, &Path)>,
    memory: MemoryLimit,
    limit: Option<ReadLimit>,
) -> Result<QuantStats> {
    quantify_with_settings(
        fasta,
        library,
        out,
        Settings {
            options,
            features: Features::default(),
            memory,
            limit,
        },
        groups,
    )
}

/// Fit a library using the same settings as integrated quantification.
pub fn quantify_with_settings(
    fasta: &Path,
    library: Library<'_>,
    out: &Path,
    settings: Settings<'_>,
    groups: Option<(&Path, &Path)>,
) -> Result<QuantStats> {
    quantify_with_trim(fasta, library, out, settings, groups, Trim::Off)
}

/// Like [quantify_with_settings], applying the selected short-read filters
/// after the raw limit and before sampling or mapping.
pub fn quantify_with_trim(
    fasta: &Path,
    library: Library<'_>,
    out: &Path,
    settings: Settings<'_>,
    groups: Option<(&Path, &Path)>,
    trim: Trim,
) -> Result<QuantStats> {
    Ok(fit(
        fasta,
        library,
        Some(out),
        settings,
        groups.map(|(path, out)| (Membership::File(path), out)),
        Pass::Standalone(trim),
    )?
    .stats)
}

pub(crate) enum Pass<'a> {
    Standalone(Trim),
    Assembly(Option<QuantReplay>, Option<&'a trim::Stats>),
    Sample(Box<mintx_io::reads::Reads>, crate::Organism),
}

impl Pass<'_> {
    fn open(
        self,
        library: Library<'_>,
        trim_quality: bool,
        limit: Option<ReadLimit>,
    ) -> Result<Mapping> {
        let (mode, replay) = match self {
            Self::Sample(reads, _) => {
                return Mapping::open(library, false, limit, Some(QuantReplay::Raw(reads)));
            }
            Self::Standalone(mode) => (mode, None),
            Self::Assembly(replay, None) => {
                return Mapping::open(library, trim_quality, limit, replay)
            }
            Self::Assembly(replay, Some(stats)) => match replay {
                Some(QuantReplay::Merged(check, batches, fragments)) => {
                    // These batches already passed the filter with the same
                    // raw budget. On drift, probe the new file from scratch.
                    if check.unchanged(limit) {
                        stats.log("quant");
                        let paired = library.right.is_some() || library.interleaved;
                        return Ok(Mapping::Merged(batches, fragments, paired));
                    }
                    (stats.mode, None)
                }
                Some(QuantReplay::Raw(reads)) => (stats.mode, Some(*reads)),
                None => (stats.mode, None),
            },
        };
        Ok(Mapping::Read(Box::new(
            crate::input::Input::open_with_trim(
                library,
                trim_quality,
                crate::input::Pass { limit, replay },
                false,
                mode,
            )?,
        )))
    }
}

/// Strand counts are in FASTA order, from unique, single-locus placements
/// only. Bias strengths are the fitted first-end, second-end and GC factors.
pub struct StreamFit {
    pub stats: QuantStats,
    pub strands: Vec<[u64; 2]>,
    /// R1 orientation for intact pairs, including overlap consensus.
    pub paired_strands: Vec<[u64; 2]>,
    pub bias_strengths: [f64; 3],
    pub neutral_reason: Option<&'static str>,
}

/// Fit a fresh, preprocessed [`mintx_io::reads::Reads::from_fragments`]
/// stream, respecting its read or base budget. Omit synthetic qualities.
/// Includes automatic bias validation. Uses the default eukaryotic assembly
/// policies. Use [`quantify_sample`] to match a different assembly organism.
pub fn quantify_stream(
    fasta: &Path,
    library: Library<'_>,
    reads: mintx_io::reads::Reads,
    out: &Path,
    threads: usize,
    map: &Path,
    group_out: &Path,
) -> Result<StreamFit> {
    quantify_stream_with_limit(
        fasta,
        library,
        reads,
        out,
        threads,
        (map, group_out),
        MemoryLimit::default(),
    )
}

/// Like [`quantify_stream`], with a process RSS budget and library scratch for spills.
pub fn quantify_stream_with_limit(
    fasta: &Path,
    library: Library<'_>,
    reads: mintx_io::reads::Reads,
    out: &Path,
    threads: usize,
    groups: (&Path, &Path),
    memory: MemoryLimit,
) -> Result<StreamFit> {
    quantify_sample(
        fasta,
        (library, reads),
        out,
        threads,
        groups,
        memory,
        crate::Organism::default(),
    )
}

/// Like [`quantify_stream_with_limit`], replaying the standard sample
/// assembly policies for the selected organism.
pub fn quantify_sample(
    fasta: &Path,
    (library, reads): (Library<'_>, mintx_io::reads::Reads),
    out: &Path,
    threads: usize,
    (map, group_out): (&Path, &Path),
    memory: MemoryLimit,
    organism: crate::Organism,
) -> Result<StreamFit> {
    quantify_catalog(
        fasta,
        (library, reads),
        out,
        threads,
        Some((map, group_out)),
        memory,
        organism,
    )
}

/// Run the native sample fit with optional aggregation. A shared transcript
/// catalog does not require an artificial singleton membership file.
pub fn quantify_catalog(
    fasta: &Path,
    (library, reads): (Library<'_>, mintx_io::reads::Reads),
    out: &Path,
    threads: usize,
    groups: Option<(&Path, &Path)>,
    memory: MemoryLimit,
    organism: crate::Organism,
) -> Result<StreamFit> {
    crate::input::validate_sample_stream(&reads)?;
    let settings = Settings {
        options: Options {
            threads,
            trim_quality: false,
        },
        features: Features {
            seq_bias: true,
            gc_bias: true,
            ..Default::default()
        },
        memory,
        limit: None,
    };
    fit(
        fasta,
        library,
        Some(out),
        settings,
        groups.map(|(map, path)| (Membership::File(map), path)),
        Pass::Sample(Box::new(reads), organism),
    )
}

pub(crate) fn fit(
    fasta: &Path,
    library: Library<'_>,
    out: Option<&Path>,
    settings: Settings<'_>,
    groups: Option<(Membership<'_>, &Path)>,
    pass: Pass<'_>,
) -> Result<StreamFit> {
    let sample_organism = match &pass {
        Pass::Sample(_, organism) => Some(*organism),
        _ => None,
    };
    let diagnostics = sample_organism.is_some();
    let Settings {
        options: Options {
            threads,
            trim_quality,
        },
        mut features,
        memory,
        limit,
    } = settings;
    features.validate()?;
    // SRA Lite supplies a spot-level score repeated across bases.
    if mintx_io::reads::is_sra_lite(library.left) {
        features.quality_aware = false;
    }
    let map = match &groups {
        Some((Membership::File(path), _)) => Some(*path),
        _ => None,
    };
    ensure!(threads > 0, "thread count must be positive");
    let threads = threads.min(std::thread::available_parallelism().map_or(1, usize::from));
    validate_paths(
        &[
            ("transcripts", Some(fasta)),
            ("left", Some(library.left)),
            ("right", library.right),
            ("representative-map", map),
        ],
        &[
            ("quant-out", out),
            ("bootstrap-out", features.bootstrap.map(|b| b.out)),
            ("representative-quant", groups.as_ref().map(|g| g.1)),
        ],
        None,
    )?;
    if let Some(dir) = library.scratch {
        ensure!(dir.is_dir(), "invalid scratch directory {}", dir.display());
    }
    memory.check("quantification startup")?;
    let mut reader = Reader::from_path(fasta)?;
    let mut ids = Vec::new();
    let mut targets = Vec::new();
    while let Some(rec) = reader.next_record()? {
        ensure!(
            !rec.id.is_empty() && !rec.seq.is_empty() && rec.qual.is_none(),
            "expected nonempty transcript FASTA records"
        );
        if ids.len() % 256 == 0 {
            memory.check("reading transcripts")?;
        }
        ids.push(rec.id);
        targets.push(rec.seq);
    }
    ensure!(
        ids.iter().collect::<HashSet<_>>().len() == ids.len(),
        "duplicate transcript ID"
    );
    let aggregation = match groups {
        Some((members, path)) => Some((members.resolve(&ids, &targets)?, path)),
        None => None,
    };
    let index = Index::build(
        &targets,
        memory,
        library.scratch,
        threads,
        features.quality_aware,
    )?;
    memory.check("quantification index")?;
    let input = pass.open(library, trim_quality, limit)?;
    let mut classes = Classes::new(ids.len());
    let mut hist = vec![0; MAX_INSERT + 1];
    let mut deferred = BTreeMap::new();
    let mut assigned = 0;
    let mut training = bias::Training::new(features, ids.len());
    let mut paired_strands = vec![[0; 2]; if diagnostics { ids.len() } else { 0 }];
    let fragments = input.map_fragments(
        (threads, memory),
        features.quality_aware,
        sample_organism,
        || {
            if let Catalog::Paged(disk) = &index.catalog {
                disk.check()?;
            }
            Ok(())
        },
        |matches: &mut Matches, left, right, paired| {
            (matches.assign(&index, left, right, features), paired)
        },
        |(item, paired)| {
            let span = match item {
                Assignment::None => return,
                Assignment::One(id, span, hit) => {
                    if let Some(hit) = hit {
                        if diagnostics && paired {
                            paired_strands[id][usize::from(hit.reverse)] += 1;
                        }
                        training.observe(hit);
                    } else {
                        training.exclude([id]);
                    }
                    classes.add(&[id], 1);
                    span
                }
                Assignment::Shared(ids, span) => {
                    training.exclude(ids.iter().copied());
                    classes.add(&ids, 1);
                    Some(span)
                }
                Assignment::Weighted(placements, span) => {
                    training.exclude(placements.iter().map(|p| p.target as usize));
                    *deferred.entry(placements).or_insert(0u64) += 1;
                    span
                }
            };
            assigned += 1;
            if let Some(span) = span {
                if span >= hist.len() {
                    hist.resize(span + 1, 0);
                }
                hist[span] += 1;
            }
        },
    )?;
    drop(index);
    memory.check("read placement")?;
    let mut effective = effective_lengths(&targets, &hist);
    let model = training.fit(&targets, assigned, &hist, &mut effective, memory, threads)?;
    let strands = if diagnostics {
        std::mem::take(&mut training.strands)
    } else {
        Vec::new()
    };
    let bias_strengths = training.strengths;
    let neutral_reason = training.neutral_reason;
    drop(training);
    // Placements bound the number of terms. A repeated target or a
    // class that becomes uniform after fitting can only reduce it.
    classes.reserve_weighted(deferred.len(), deferred.keys().map(EvidenceList::len).sum());
    let mut weights = Vec::new();
    let mut common = Vec::new();
    for (i, (placements, count)) in deferred.into_iter().enumerate() {
        if i % 4096 == 0 {
            memory.check("placement weights")?;
        }
        placement_weights(placements.iter(), &hist, &model, &mut weights);
        if placements.iter().next().unwrap().span == 0
            && weights.iter().all(|w| w.1 == weights[0].1)
        {
            common.clear();
            common.extend(weights.iter().map(|w| w.0));
            classes.add(&common, count);
        } else {
            classes.add_weighted(&weights, count);
        }
    }
    let mut prepared = classes.prepare(&effective);
    if let Some(request) = features.bootstrap {
        bootstrap::write(request, &mut prepared, &ids, &effective, memory)?;
    }
    let est = prepared.fit();
    memory.check("abundance estimation")?;
    let tpm = tpm_rates(&est.counts, &effective);
    if let Some(out) = out {
        atomic(out, |w| {
            writeln!(w, "{QUANT_HEADER}")?;
            for (i, name) in ids.iter().enumerate() {
                writeln!(
                    w,
                    "{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}",
                    name,
                    targets[i].len(),
                    effective[i],
                    tpm(i),
                    est.counts[i],
                    est.unique[i],
                    est.ambiguous[i]
                )?;
            }
            Ok(())
        })?;
    }
    if let Some((members, path)) = aggregation {
        groups::write(path, &members, &ids, &targets, &est.counts, tpm)?;
    }
    Ok(StreamFit {
        strands,
        paired_strands,
        bias_strengths,
        neutral_reason,
        stats: QuantStats {
            fragments,
            assigned,
            iterations: est.iterations,
            converged: est.converged,
        },
    })
}

fn tpm_rates<'a>(counts: &'a [f64], effective: &'a [f64]) -> impl Fn(usize) -> f64 + 'a {
    let total: f64 = counts.iter().zip(effective).map(|(n, l)| n / l).sum();
    move |i| {
        let rate = counts[i] / effective[i];
        if total > 0.0 {
            1e6 * rate / total
        } else {
            0.0
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(not(feature = "short-study"))]
    #[test]
    fn trimmed_gzip_replay_preserves_raw_counts_and_reprobes_on_drift() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let reads = dir.path().join("reads.fq.gz");
        let mut config = crate::Config::new(&reads, dir.path().join("out.fa"));
        config.correction = crate::Correction::On;
        config.quant_out = Some(dir.path().join("out.tsv"));
        let library = Library::new(&reads, None);
        let memory = MemoryLimit::default();
        let limit = Some(ReadLimit::Reads(3));
        // Removing polyG exposes a partial adapter. A second trim would
        // incorrectly shorten the retained insert by ten more bases.
        let insert = "GACGTAGCATGTCCAGTCGGTAGTTGAGCACTATCGAGGTAGTCCTGTCTCTTA";
        let write = |base, quality: &str| {
            mintx_io::output::atomic(&reads, |out| {
                writeln!(out, "@drop\nAGATCGGAAGAGC\n+\n{}", quality.repeat(13))?;
                for i in 1..=3 {
                    writeln!(
                        out,
                        "@r{i}\n{base}{insert}GGGGGGGGGG\n+\n{}",
                        quality.repeat(insert.len() + 11)
                    )?;
                }
                Ok(())
            })
        };
        write('A', "I")?;
        for changed in [false, true] {
            let pass = crate::input::AssemblyPass {
                limit,
                trim: Trim::Auto,
                ..Default::default()
            };
            let (_, _, stats, replay) =
                crate::input::load(&config, library, 2, memory, pass, true)?;
            assert!(matches!(replay, Some(QuantReplay::Merged(..))));
            if changed {
                // The new prefix has only synthetic-looking Q3 scores.
                write('C', "$")?;
            }
            let input = Pass::Assembly(replay, stats.trim.as_ref()).open(library, false, limit)?;
            assert_eq!(matches!(input, Mapping::Read(_)), changed);
            let mut retained = Vec::new();
            let raw = input.map_fragments(
                (2, memory),
                false,
                None,
                || Ok(()),
                |_: &mut (), read, _, _| read.seq.to_vec(),
                |seq| retained.push(seq),
            )?;
            assert_eq!(raw, 3);
            let base = if changed { 'C' } else { 'A' };
            assert_eq!(retained, vec![format!("{base}{insert}").into_bytes(); 2]);
        }
        Ok(())
    }

    #[test]
    fn parallel_index_keeps_site_order_and_global_counts_across_batches() -> Result<()> {
        let read =
            b"GACTCCGTGATTTGCACGCTACAGGGCTAGTACAACTGACGCATGTCCAGTCGGTAGTTGAGCACTATCGAGGTAGTC";
        let mut targets = vec![vec![b'N'; 20_000]; MAX_OCCURRENCES + 1];
        for (i, target) in targets.iter_mut().enumerate() {
            target[i..i + read.len()].copy_from_slice(read);
        }
        for n in [MAX_OCCURRENCES, MAX_OCCURRENCES + 1] {
            let serial = Index::new(&targets[..n], MemoryLimit::default(), None)?;
            let parallel = Index::build(&targets[..n], MemoryLimit::default(), None, 4, true)?;
            let (mut a, mut b) = (Vec::new(), Vec::new());
            serial.place(read, None, &mut a);
            parallel.place(read, None, &mut b);
            assert!(a == b);
            assert_eq!(a.len(), if n == MAX_OCCURRENCES { n } else { 0 });
            for_each_closed_syncmer(read, SEEDS, |seed, _| {
                let key = seed.key.bits() as u64;
                let sites = |index: &Index<'_>| {
                    index.bucket_sites(key).map(|s| {
                        s.iter()
                            .map(|s| (s.target, s.position, s.forward))
                            .collect::<Vec<_>>()
                    })
                };
                assert_eq!(sites(&serial), sites(&parallel));
            });
        }
        Ok(())
    }

    #[test]
    fn external_catalog_obeys_global_occurrence_cutoff_and_ties() -> Result<()> {
        let read =
            b"GACTCCGTGATTTGCACGCTACAGGGCTAGTACAACTGACGCATGTCCAGTCGGTAGTTGAGCACTATCGAGGTAGTC";
        let dir = tempfile::tempdir()?;
        for n in [1, MAX_OCCURRENCES, MAX_OCCURRENCES + 1] {
            let targets = vec![read.to_vec(); n];
            let ram = Index::new(&targets, MemoryLimit::default(), None)?;
            let disk = differential::paged(&targets, dir.path())?;
            let compact = Index::external(&targets, MemoryLimit::default(), Some(dir.path()))?;
            assert!(matches!(disk.catalog, Catalog::Paged(_)));
            assert!(matches!(compact.catalog, Catalog::Compact(_)));
            for seq in [read.to_vec(), mintx_kmer::reverse_complement_sequence(read)] {
                let (mut a, mut b) = (Vec::new(), Vec::new());
                ram.place(&seq, None, &mut a);
                for other in [&disk, &compact] {
                    other.place(&seq, None, &mut b);
                    assert!(a == b);
                }
                assert_eq!(a.len(), if n > MAX_OCCURRENCES { 0 } else { n });
            }
        }
        Ok(())
    }

    #[test]
    fn catalog_keeps_all_sites_through_the_limit_then_ignores_the_key() {
        let mut table = Bucket::default();
        for i in 0..MAX_OCCURRENCES + 2 {
            table.add(
                0,
                Site {
                    target: i as u32,
                    position: 99,
                    forward: i % 2 == 0,
                },
            );
            if i < MAX_OCCURRENCES {
                let sites = table.get(0).unwrap();
                assert_eq!(sites.len(), i + 1);
                assert!(sites
                    .iter()
                    .enumerate()
                    .all(|(j, s)| s.target as usize == j && s.forward == (j % 2 == 0)));
            } else {
                assert!(table.get(0).is_none());
            }
        }
        assert!(table.get(1).is_none());
    }

    #[test]
    fn overlapping_anchor_hits_are_scored_once_per_orientation_and_locus() {
        let read =
            b"GACTCCGTGATTTGCACGCTACAGGGCTAGTACAACTGACGCATGTCCAGTCGGTAGTTGAGCACTATCGTCAGTTAGTC";
        let rc = mintx_kmer::reverse_complement_sequence(read);
        let mut targets = vec![[read.as_slice(), b"NNN", read.as_slice()].concat(), rc];
        // A target at the threshold is retained, one above it is rejected.
        targets[0][..4].fill(b'N');
        targets[0][read.len() + 3..read.len() + 8].fill(b'N');
        let index = Index::new(&targets, MemoryLimit::default(), None).unwrap();
        let mut hits = Vec::new();
        index.place(read, None, &mut hits);
        assert_eq!(
            hits.iter()
                .map(|h| (h.target, h.reverse, h.start, h.errors))
                .collect::<Vec<_>>(),
            [(0, false, 0, 4), (1, true, 0, 0)]
        );
        index.place(&read[..20], None, &mut hits);
        assert!(hits.is_empty());
    }

    #[test]
    fn nearby_midpoint_skips_only_the_completed_half() {
        // The four selected positions are 0, 4, 7 and 8. Exercise both
        // sides of the cutoff and both midpoint roundings.
        let seq = b"TGAGCAGTGTCCTGCCATTCCTACGACATAGGTGAAAGATG";
        for (len, right) in [(38, 7), (39, 7), (40, 8), (41, 8)] {
            let lookups = std::cell::Cell::new(0);
            let positions = Index::anchors::<false, _>(
                &seq[..len],
                |_| {
                    lookups.set(lookups.get() + 1);
                    Some(())
                },
                |_| 1,
                |_, _, _| false,
                |_, _, _| false,
            )
            .map(|(pos, _, _)| pos)
            .collect::<Vec<_>>();
            assert_eq!(positions, [0, right]);
            assert_eq!(lookups.get(), 2);
        }
    }

    #[test]
    fn first_seed_centered_in_second_half_can_rescue_another_target() -> Result<()> {
        let seq = b"GACTCCGTGATTTGCACGCTACAGGGCTAGTACAACTGACGCATGTCCAGTCGGTAGTTGAGCACTATCGTCAGTTAGTCACTGACCTAGGTCGGTTTT";
        // The seed at 5 is unique to the first target. Position 37 is
        // the only unique seed for the second target in the right half.
        // Skipping it would also admit the third target via a shared seed.
        for n in [98, 99] {
            let read = &seq[..n];
            let mut first = read.to_vec();
            let mut second = read.to_vec();
            first[37] = b'N';
            second[12] = b'N';
            let mut third = first.clone();
            third[12] = b'N';
            let targets = [
                first,
                mintx_kmer::reverse_complement_sequence(&second),
                third,
            ];
            let index = Index::new(&targets, MemoryLimit::default(), None)?;
            let mut hits = Vec::new();
            index.place(read, None, &mut hits);
            assert_eq!(
                hits.iter()
                    .map(|h| (h.target, h.reverse, h.start, h.errors))
                    .collect::<Vec<_>>(),
                [(0, false, 0, 1), (1, true, 0, 1)]
            );
        }
        Ok(())
    }

    #[test]
    fn identical_windows_keep_loci_and_strand_specific_penalties() -> Result<()> {
        // A palindromic read can match the same window on both strands,
        // but the mismatching base has a different quality on each.
        let half = b"GACTCCGTGATTTGCACGCTACAGGGCTAGTACAACTGACGCATGTCCAGT";
        let read = [
            half.as_slice(),
            &mintx_kmer::reverse_complement_sequence(half),
        ]
        .concat();
        let mut quals = vec![b'I'; read.len()];
        quals[0] = b'!';
        let mut window = read.clone();
        window[0] = b'A';
        let targets = [[window.as_slice(), b"N", &window].concat(), read.clone()];
        let index = Index::new(&targets, MemoryLimit::default(), None)?;
        let mut hits = Vec::new();
        index.place(&read, Some(&quals), &mut hits);
        let penalty = quality::penalty(&window, &read, &quals, true);
        assert!(penalty > 0);
        let other = read.len() + 1;
        assert_eq!(
            hits.iter()
                .map(|h| (h.target, h.reverse, h.start, h.errors, h.penalty))
                .collect::<Vec<_>>(),
            [
                (0, false, 0, 1, 0),
                (0, false, other, 1, 0),
                (0, true, 0, 1, penalty),
                (0, true, other, 1, penalty),
                (1, false, 0, 0, 0),
                (1, true, 0, 0, 0),
            ]
        );
        Ok(())
    }

    #[test]
    fn compact_evidence_keeps_the_maximum_per_target_at_both_bounds() {
        assert_eq!(std::mem::size_of::<Evidence>(), 12);
        let mut hist = vec![0; MAX_INSERT + 1];
        hist[MAX_INSERT] = 19;
        let evidence = |target, span, delta| Evidence {
            target,
            span,
            delta,
            ..Default::default()
        };
        let mut hits = vec![evidence(0, 0, 8); 128];
        hits[73].delta = 1;
        hits.push(evidence(1, MAX_INSERT as u16, quality::MAX_DELTA as u8));
        hits.push(evidence(u32::MAX, 0, 0));
        let mut weights = Vec::new();
        placement_weights(
            hits.into_iter(),
            &hist,
            &bias::Weights::default(),
            &mut weights,
        );
        assert_eq!(
            weights,
            [
                (0, quality::likelihood(1)),
                (1, 20.0 * quality::likelihood(quality::MAX_DELTA as u8)),
                (u32::MAX as usize, 1.0)
            ]
        );
    }

    #[test]
    fn pairing_reuses_all_mates_on_the_same_target() -> Result<()> {
        let a = &b"TGAGCAGTGTCCTGCCATTCCTACGACATAGGTGAAAGATG"[..];
        let b = &b"GACTCCGTGATTTGCACGCTACAGGGCTAGTACAACTGACG"[..];
        let targets = [
            b.to_vec(),
            a.to_vec(),
            [a, a, b, b].join(&b'N'),
            a.to_vec(),
            b.to_vec(),
            mintx_kmer::reverse_complement_sequence(&[a, b].join(&b'N')),
            a.to_vec(),
        ];
        let index = Index::new(&targets, MemoryLimit::default(), None)?;
        let mut matches = Matches::default();
        let assignment = matches.assign(
            &index,
            Read { seq: a, qual: None },
            Some(Read { seq: b, qual: None }),
            Features::default(),
        );
        assert!(matches!(assignment, Assignment::Weighted(_, None)));
        assert_eq!(
            matches
                .hits
                .iter()
                .map(|h| (h.target, h.start, h.span, h.reverse))
                .collect::<Vec<_>>(),
            [
                (2, 0, 125, false),
                (2, 0, 167, false),
                (2, 42, 83, false),
                (2, 42, 125, false),
                (5, 0, 83, true),
            ]
        );
        Ok(())
    }

    #[test]
    fn repeated_placements_are_not_extra_votes() {
        let mut hist = vec![0; MAX_INSERT + 1];
        hist[230] = 100;
        let placements = [(0, 400), (0, 230), (1, 450)].map(|(target, span)| Evidence {
            target,
            span,
            ..Default::default()
        });
        let mut weights = Vec::new();
        placement_weights(
            placements.into_iter(),
            &hist,
            &bias::Weights::default(),
            &mut weights,
        );
        assert_eq!(weights, [(0, 101.0), (1, 1.0)]);
        let mut c = Classes::new(2);
        c.add_weighted(&weights, 100);
        let est = c.fit(&[500.0; 2]);
        assert!(est.converged && est.counts[0] > 99.99);
        assert_eq!(est.unique, [0, 0]);
        assert_eq!(est.ambiguous, [100, 100]);
    }

    #[test]
    fn conditional_length_ignores_fragments_longer_than_the_target() {
        let targets = [vec![0; 250], vec![0; 300]];
        let mut hist = vec![0; 301];
        hist[200] = 10;
        hist[300] = 10;
        assert_eq!(effective_lengths(&targets, &hist), [51., 51.]);
    }
}
