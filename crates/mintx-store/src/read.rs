use std::cmp::Ordering;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};

use crate::format::{
    self, Manifest, PageMeta, SeedEntry, PAGE_FRAME_HEADER_LEN, PAGE_INDEX_HEADER_LEN,
    PAGE_INDEX_RECORD_LEN, POSTINGS_HEADER_LEN, SEED_INDEX_HEADER_LEN, SEED_INDEX_RECORD_LEN,
};
use crate::{
    closed_syncmer_seeds, ClosedSyncmerConfig, MatchMode, PageHit, PageId, PairId, QueryOutcome,
    QueryResult, ReadPage, ReadPair, SeedKey, StorePaths,
};

/// Read-only handle to a published store.
pub struct PairStore {
    root: PathBuf,
    manifest: Manifest,
    page_meta: Vec<PageMeta>,
    reads: File,
    seeds: File,
    postings: File,
    prefetched_seeds: HashMap<u128, Option<SeedEntry>>,
}

impl PairStore {
    pub fn open(root: impl AsRef<Path>) -> Result<Self> {
        let root = root.as_ref().to_path_buf();
        let paths = StorePaths::new(&root);
        let manifest = format::read_manifest(&paths.manifest)?;
        validate_manifest_sizes(&paths, manifest)?;
        let max_read_len = usize::try_from(manifest.max_read_len)
            .context("manifest max_read_len exceeds this platform")?;
        let max_record_id_len = usize::try_from(manifest.max_record_id_len)
            .context("manifest max_record_id_len exceeds this platform")?;
        let page_target_bytes = usize::try_from(manifest.page_target_bytes)
            .context("manifest page target exceeds this platform")?;
        if max_read_len == 0 || max_record_id_len == 0 || page_target_bytes < 8 {
            bail!("manifest contains invalid resource bounds");
        }

        let mut reads = File::open(&paths.reads)?;
        format::read_read_header(&mut reads)?;

        let mut page_reader = BufReader::new(File::open(&paths.pages)?);
        let (page_count, pair_count) = format::read_page_index_header(&mut page_reader)?;
        if page_count != manifest.pages || pair_count != manifest.pairs {
            bail!("page-index counts disagree with manifest");
        }
        let expected_page_bytes = PAGE_INDEX_HEADER_LEN
            .checked_add(
                page_count
                    .checked_mul(PAGE_INDEX_RECORD_LEN as u64)
                    .ok_or_else(|| anyhow::anyhow!("page-index size overflows"))?,
            )
            .ok_or_else(|| anyhow::anyhow!("page-index size overflows"))?;
        if expected_page_bytes != manifest.pages_bytes {
            bail!(
                "page-index length mismatch: {expected_page_bytes} != {}",
                manifest.pages_bytes
            );
        }
        let page_capacity =
            usize::try_from(page_count).context("too many pages for this platform")?;
        let mut page_meta = Vec::with_capacity(page_capacity);
        let mut next_pair = 0_u64;
        let mut next_offset = format::READ_HEADER_LEN;
        for expected_id in 0..page_count {
            let meta = format::read_page_meta(&mut page_reader)?;
            if meta.page_id != expected_id {
                bail!(
                    "non-contiguous page ID {} at position {expected_id}",
                    meta.page_id
                );
            }
            if meta.first_pair_id != next_pair || meta.pair_count == 0 {
                bail!("invalid pair range in page {}", meta.page_id);
            }
            if meta.payload_len as u64 > manifest.page_target_bytes {
                bail!("page {} exceeds manifest page target", meta.page_id);
            }
            if meta.file_offset != next_offset
                || meta.frame_len != PAGE_FRAME_HEADER_LEN + meta.payload_len as u64
            {
                bail!("invalid frame range in page {}", meta.page_id);
            }
            next_pair = next_pair
                .checked_add(meta.pair_count as u64)
                .ok_or_else(|| anyhow::anyhow!("page pair range overflows"))?;
            next_offset = next_offset
                .checked_add(meta.frame_len)
                .ok_or_else(|| anyhow::anyhow!("page file range overflows"))?;
            page_meta.push(meta);
        }
        if next_pair != manifest.pairs || next_offset != manifest.reads_bytes {
            bail!("page ranges do not cover the manifest read store");
        }

        let mut seeds = File::open(&paths.seeds)?;
        let (seed_config, seed_count, seed_pairs) = format::read_seed_index_header(&mut seeds)?;
        if seed_config != manifest.config
            || seed_count != manifest.seeds
            || seed_pairs != manifest.pairs
        {
            bail!("seed-index header disagrees with manifest");
        }
        let expected_seed_bytes = SEED_INDEX_HEADER_LEN
            .checked_add(
                seed_count
                    .checked_mul(SEED_INDEX_RECORD_LEN)
                    .ok_or_else(|| anyhow::anyhow!("seed-index size overflows"))?,
            )
            .ok_or_else(|| anyhow::anyhow!("seed-index size overflows"))?;
        if expected_seed_bytes != manifest.seeds_bytes {
            bail!(
                "seed-index length mismatch: {expected_seed_bytes} != {}",
                manifest.seeds_bytes
            );
        }

        let mut postings = File::open(&paths.postings)?;
        format::read_postings_header(&mut postings)?;
        if manifest.postings_bytes < POSTINGS_HEADER_LEN {
            bail!("postings file is shorter than its header");
        }

        Ok(Self {
            root,
            manifest,
            page_meta,
            reads,
            seeds,
            postings,
            prefetched_seeds: HashMap::new(),
        })
    }

    pub fn root(&self) -> &Path {
        &self.root
    }

    pub fn seed_config(&self) -> ClosedSyncmerConfig {
        self.manifest.config
    }

    pub fn pair_count(&self) -> u64 {
        self.manifest.pairs
    }

    pub fn page_count(&self) -> u64 {
        self.manifest.pages
    }

    pub fn distinct_seed_count(&self) -> u64 {
        self.manifest.seeds
    }

    pub fn posting_count(&self) -> u64 {
        self.manifest.postings
    }

    /// Return posting cardinality without decoding any pair IDs. Batched
    /// callers can prefetch seed metadata first and reject excessive scans.
    pub fn seed_posting_count(&mut self, seed: SeedKey) -> Result<Option<u64>> {
        Ok(self.find_seed(seed.bits())?.map(|entry| entry.count))
    }

    /// Report a page's checked encoded size before allocating its payload.
    /// This lets exploratory callers enforce a bound smaller than the store's
    /// configured page target, without changing the persisted format.
    pub fn page_payload_bytes(&self, page_id: PageId) -> Result<usize> {
        let index = usize::try_from(page_id.0).context("page ID exceeds this platform")?;
        let meta = self
            .page_meta
            .get(index)
            .ok_or_else(|| anyhow::anyhow!("page ID {} is out of range", page_id.0))?;
        usize::try_from(meta.payload_len).context("page payload exceeds this platform")
    }

    /// Resolve a bounded set of seed-index entries with one sequential scan.
    ///
    /// Later queries for these exact keys avoid per-key binary-search seeks.
    /// Memory is proportional to the number of requested distinct keys, not
    /// to the complete store dictionary. Missing keys are cached as well.
    pub fn prefetch_seed_entries(&mut self, seeds: &[SeedKey]) -> Result<usize> {
        let mut all_requested = seeds.iter().map(|seed| seed.bits()).collect::<Vec<_>>();
        all_requested.sort_unstable();
        all_requested.dedup();
        let cached_found = all_requested
            .iter()
            .filter(|key| self.prefetched_seeds.get(key).is_some_and(Option::is_some))
            .count();
        let requested = all_requested
            .into_iter()
            .filter(|key| !self.prefetched_seeds.contains_key(key))
            .collect::<Vec<_>>();
        if requested.is_empty() {
            return Ok(cached_found);
        }

        self.seeds.seek(SeekFrom::Start(SEED_INDEX_HEADER_LEN))?;
        let mut reader = BufReader::with_capacity(64 * 1024, &mut self.seeds);
        let mut requested_index = 0_usize;
        let mut resolved = Vec::<SeedEntry>::new();
        for _ in 0..self.manifest.seeds {
            if requested_index == requested.len() {
                break;
            }
            let entry = format::read_seed_entry(&mut reader)?;
            while requested_index < requested.len() && requested[requested_index] < entry.key {
                requested_index += 1;
            }
            if requested_index == requested.len() {
                break;
            }
            if requested[requested_index] == entry.key {
                resolved.push(entry);
                requested_index += 1;
            }
        }
        drop(reader);

        for &entry in &resolved {
            self.validate_seed_entry(entry)?;
        }
        let found = cached_found + resolved.len();
        for &key in &requested {
            self.prefetched_seeds.insert(key, None);
        }
        for entry in resolved {
            self.prefetched_seeds.insert(entry.key, Some(entry));
        }
        Ok(found)
    }

    /// Iterate all page IDs without allocating.
    pub fn page_ids(&self) -> impl ExactSizeIterator<Item = PageId> + DoubleEndedIterator + '_ {
        (0..self.page_meta.len()).map(|page_id| PageId(page_id as u64))
    }

    /// Read and checksum one page.  Every returned pair contains both mates,
    /// including identifiers and optional quality strings.
    pub fn read_page(&mut self, page_id: PageId) -> Result<ReadPage> {
        let index = usize::try_from(page_id.0).context("page ID exceeds this platform")?;
        let expected = *self
            .page_meta
            .get(index)
            .ok_or_else(|| anyhow::anyhow!("page ID {} is out of range", page_id.0))?;
        self.reads.seek(SeekFrom::Start(expected.file_offset))?;
        let (observed, checksum) = format::read_page_frame_header(&mut self.reads)?;
        if observed.page_id != expected.page_id
            || observed.first_pair_id != expected.first_pair_id
            || observed.pair_count != expected.pair_count
            || observed.payload_len != expected.payload_len
        {
            bail!("page {} header disagrees with page index", page_id.0);
        }
        let payload_len =
            usize::try_from(expected.payload_len).context("page payload exceeds this platform")?;
        let mut payload = vec![0_u8; payload_len];
        self.reads.read_exact(&mut payload)?;
        if crc32fast::hash(&payload) != checksum {
            bail!("page {} checksum mismatch", page_id.0);
        }

        let offset_count = expected.pair_count as usize + 1;
        let offsets_bytes = offset_count
            .checked_mul(4)
            .ok_or_else(|| anyhow::anyhow!("page offset table overflows"))?;
        if offsets_bytes > payload.len() {
            bail!("page {} has a truncated offset table", page_id.0);
        }
        let mut offsets = Vec::with_capacity(offset_count);
        for bytes in payload[..offsets_bytes].chunks_exact(4) {
            offsets.push(u32::from_le_bytes(bytes.try_into().unwrap()) as usize);
        }
        let records = &payload[offsets_bytes..];
        if offsets.first() != Some(&0)
            || offsets.last() != Some(&records.len())
            || offsets.windows(2).any(|pair| pair[0] > pair[1])
        {
            bail!("page {} has invalid record offsets", page_id.0);
        }
        let max_read_len = self.manifest.max_read_len as usize;
        let max_record_id_len = self.manifest.max_record_id_len as usize;
        let mut pairs = Vec::with_capacity(expected.pair_count as usize);
        for pair_index in 0..expected.pair_count as usize {
            let pair_id = expected.first_pair_id + pair_index as u64;
            pairs.push(format::decode_pair(
                pair_id,
                &records[offsets[pair_index]..offsets[pair_index + 1]],
                max_read_len,
                max_record_id_len,
            )?);
        }
        Ok(ReadPage {
            page_id,
            first_pair_id: PairId(expected.first_pair_id),
            pairs,
        })
    }

    /// Query exact canonical keys and return sorted pair/page identifiers.
    ///
    /// An empty key set returns an empty result for both modes.  Duplicate keys
    /// are ignored.  Pair-level postings make the result mate-closed.
    pub fn query_seeds(&mut self, seeds: &[SeedKey], mode: MatchMode) -> Result<QueryResult> {
        let mut keys = seeds.to_vec();
        keys.sort_unstable();
        keys.dedup();
        if keys.is_empty() {
            return Ok(QueryResult::default());
        }

        let mut entries = Vec::with_capacity(keys.len());
        for key in keys {
            match self.find_seed(key.bits())? {
                Some(entry) => entries.push(entry),
                None if mode == MatchMode::All => return Ok(QueryResult::default()),
                None => {}
            }
        }
        if entries.is_empty() {
            return Ok(QueryResult::default());
        }
        if mode == MatchMode::All {
            entries.sort_unstable_by_key(|entry| (entry.count, entry.key));
        }

        let mut pair_ids = Vec::<u64>::new();
        for (index, entry) in entries.into_iter().enumerate() {
            let postings = self.read_posting_list(entry)?;
            pair_ids = if index == 0 {
                postings
            } else if mode == MatchMode::Any {
                sorted_union(&pair_ids, &postings)
            } else {
                sorted_intersection(&pair_ids, &postings)
            };
            if pair_ids.is_empty() {
                break;
            }
        }
        let pages = self.group_pages(&pair_ids)?;
        Ok(QueryResult {
            pair_ids: pair_ids.into_iter().map(PairId).collect(),
            pages,
        })
    }

    /// Query with hard materialization budgets.
    ///
    /// The method checks posting cardinalities before decoding and never holds
    /// more than two `max_pairs`-sized pair-ID vectors.  Large posting lists in
    /// `All` mode are intersected as a byte stream.  This is the appropriate
    /// API for exploratory component queries where a repetitive seed must not
    /// expand to the whole dataset before a budget check.
    pub fn query_seeds_limited(
        &mut self,
        seeds: &[SeedKey],
        mode: MatchMode,
        max_pairs: usize,
        max_pages: usize,
    ) -> Result<QueryOutcome> {
        let mut keys = seeds.to_vec();
        keys.sort_unstable();
        keys.dedup();
        if keys.is_empty() {
            return Ok(QueryOutcome::Complete(QueryResult::default()));
        }

        let mut entries = Vec::with_capacity(keys.len());
        for key in keys {
            match self.find_seed(key.bits())? {
                Some(entry) => entries.push(entry),
                None if mode == MatchMode::All => {
                    return Ok(QueryOutcome::Complete(QueryResult::default()))
                }
                None => {}
            }
        }
        if entries.is_empty() {
            return Ok(QueryOutcome::Complete(QueryResult::default()));
        }

        let max_pairs_u64 = u64::try_from(max_pairs).unwrap_or(u64::MAX);
        let mut pair_ids = Vec::<u64>::new();
        if mode == MatchMode::Any {
            // Every individual posting is a subset of the union, so this is a
            // sound early rejection that avoids decoding a frequent seed.
            if entries.iter().any(|entry| entry.count > max_pairs_u64) {
                return Ok(QueryOutcome::LimitExceeded);
            }
            for entry in entries {
                let postings = self.read_posting_list(entry)?;
                pair_ids = if pair_ids.is_empty() {
                    postings
                } else {
                    sorted_union(&pair_ids, &postings)
                };
                if pair_ids.len() > max_pairs {
                    return Ok(QueryOutcome::LimitExceeded);
                }
            }
        } else {
            entries.sort_unstable_by_key(|entry| (entry.count, entry.key));
            // Conservative by design; see QueryOutcome's documentation.
            if entries[0].count > max_pairs_u64 {
                return Ok(QueryOutcome::LimitExceeded);
            }
            pair_ids = self.read_posting_list(entries[0])?;
            for &entry in &entries[1..] {
                pair_ids = self.intersect_posting_with_candidates(entry, &pair_ids)?;
                if pair_ids.is_empty() {
                    break;
                }
            }
        }

        let pages = self.group_pages(&pair_ids)?;
        if pages.len() > max_pages {
            return Ok(QueryOutcome::LimitExceeded);
        }
        Ok(QueryOutcome::Complete(QueryResult {
            pair_ids: pair_ids.into_iter().map(PairId).collect(),
            pages,
        }))
    }

    /// Select closed syncmers from all sequences, deduplicate their exact keys,
    /// and issue one batched postings query.
    pub fn query_sequences<I, S>(&mut self, sequences: I, mode: MatchMode) -> Result<QueryResult>
    where
        I: IntoIterator<Item = S>,
        S: AsRef<[u8]>,
    {
        let mut seeds = Vec::new();
        for sequence in sequences {
            seeds.extend(
                closed_syncmer_seeds(sequence.as_ref(), self.manifest.config)
                    .into_iter()
                    .map(|seed| seed.key),
            );
        }
        self.query_seeds(&seeds, mode)
    }

    /// Fetch all query hits while reading each referenced page once.
    pub fn fetch_query(&mut self, query: &QueryResult) -> Result<Vec<ReadPair>> {
        let expected_pages =
            self.group_pages(&query.pair_ids.iter().map(|pair| pair.0).collect::<Vec<_>>())?;
        if expected_pages != query.pages {
            bail!("query page grouping is inconsistent with pair IDs");
        }
        let mut output = Vec::with_capacity(query.pair_ids.len());
        for hit in &query.pages {
            let page = self.read_page(hit.page_id)?;
            let start = page.first_pair_id.0;
            for pair_id in &hit.pair_ids {
                let offset = usize::try_from(pair_id.0 - start)
                    .context("pair offset exceeds this platform")?;
                let pair = page
                    .pairs
                    .get(offset)
                    .ok_or_else(|| anyhow::anyhow!("pair {} is absent from page", pair_id.0))?;
                output.push(pair.clone());
            }
        }
        Ok(output)
    }

    /// Fetch an arbitrary batch of pair IDs, sorting and deduplicating them so
    /// every page is read at most once.
    pub fn fetch_pairs(&mut self, pair_ids: &[PairId]) -> Result<Vec<ReadPair>> {
        let mut ids = pair_ids.iter().map(|pair| pair.0).collect::<Vec<_>>();
        ids.sort_unstable();
        ids.dedup();
        let pages = self.group_pages(&ids)?;
        let query = QueryResult {
            pair_ids: ids.into_iter().map(PairId).collect(),
            pages,
        };
        self.fetch_query(&query)
    }

    fn find_seed(&mut self, key: u128) -> Result<Option<SeedEntry>> {
        if let Some(entry) = self.prefetched_seeds.get(&key) {
            return Ok(*entry);
        }
        let mut low = 0_u64;
        let mut high = self.manifest.seeds;
        while low < high {
            let middle = low + (high - low) / 2;
            let offset = SEED_INDEX_HEADER_LEN
                .checked_add(
                    middle
                        .checked_mul(SEED_INDEX_RECORD_LEN)
                        .ok_or_else(|| anyhow::anyhow!("seed-index offset overflows"))?,
                )
                .ok_or_else(|| anyhow::anyhow!("seed-index offset overflows"))?;
            self.seeds.seek(SeekFrom::Start(offset))?;
            let entry = format::read_seed_entry(&mut self.seeds)?;
            match entry.key.cmp(&key) {
                Ordering::Less => low = middle + 1,
                Ordering::Greater => high = middle,
                Ordering::Equal => {
                    self.validate_seed_entry(entry)?;
                    return Ok(Some(entry));
                }
            }
        }
        Ok(None)
    }

    fn validate_seed_entry(&self, entry: SeedEntry) -> Result<()> {
        let end = entry
            .offset
            .checked_add(entry.byte_len)
            .ok_or_else(|| anyhow::anyhow!("posting byte range overflows"))?;
        if entry.offset < POSTINGS_HEADER_LEN
            || end > self.manifest.postings_bytes
            || entry.count == 0
            || entry.count > self.manifest.pairs
        {
            bail!("invalid posting range for seed {:x}", entry.key);
        }
        Ok(())
    }

    fn read_posting_list(&mut self, entry: SeedEntry) -> Result<Vec<u64>> {
        self.validate_seed_entry(entry)?;
        let byte_len = usize::try_from(entry.byte_len)
            .context("posting list exceeds this platform's address space")?;
        self.postings.seek(SeekFrom::Start(entry.offset))?;
        let mut bytes = vec![0_u8; byte_len];
        self.postings.read_exact(&mut bytes)?;
        if crc32fast::hash(&bytes) != entry.posting_crc {
            bail!("posting-list checksum mismatch for seed {:x}", entry.key);
        }
        let postings = format::decode_varints(&bytes, entry.count)?;
        if postings
            .last()
            .is_some_and(|&pair| pair >= self.manifest.pairs)
        {
            bail!("posting list contains an out-of-range pair ID");
        }
        Ok(postings)
    }

    fn intersect_posting_with_candidates(
        &mut self,
        entry: SeedEntry,
        candidates: &[u64],
    ) -> Result<Vec<u64>> {
        self.validate_seed_entry(entry)?;
        self.postings.seek(SeekFrom::Start(entry.offset))?;
        let mut remaining = entry.byte_len;
        let mut buffer = [0_u8; 64 * 1024];
        let mut checksum = crc32fast::Hasher::new();
        let mut output = Vec::with_capacity(candidates.len());
        let mut candidate_index = 0_usize;
        let mut decoded = 0_u64;
        let mut previous = 0_u64;
        let mut value = 0_u64;
        let mut shift = 0_u32;

        while remaining > 0 {
            let requested = buffer.len().min(remaining as usize);
            let count = self.postings.read(&mut buffer[..requested])?;
            if count == 0 {
                bail!("truncated posting list for seed {:x}", entry.key);
            }
            remaining -= count as u64;
            checksum.update(&buffer[..count]);
            for &byte in &buffer[..count] {
                if shift >= 64 || (shift == 63 && byte & 0x7e != 0) {
                    bail!("posting varint overflows u64");
                }
                value |= ((byte & 0x7f) as u64) << shift;
                if byte & 0x80 != 0 {
                    shift += 7;
                    continue;
                }
                let pair_id = previous
                    .checked_add(value)
                    .ok_or_else(|| anyhow::anyhow!("posting delta overflows pair ID"))?;
                if decoded > 0 && pair_id <= previous {
                    bail!("posting list is not strictly increasing");
                }
                if pair_id >= self.manifest.pairs {
                    bail!("posting list contains an out-of-range pair ID");
                }
                while candidate_index < candidates.len() && candidates[candidate_index] < pair_id {
                    candidate_index += 1;
                }
                if candidates.get(candidate_index) == Some(&pair_id) {
                    output.push(pair_id);
                    candidate_index += 1;
                }
                decoded += 1;
                previous = pair_id;
                value = 0;
                shift = 0;
            }
        }
        if shift != 0 || decoded != entry.count {
            bail!(
                "posting count mismatch: decoded {decoded}, expected {}",
                entry.count
            );
        }
        if checksum.finalize() != entry.posting_crc {
            bail!("posting-list checksum mismatch for seed {:x}", entry.key);
        }
        Ok(output)
    }

    fn group_pages(&self, pair_ids: &[u64]) -> Result<Vec<PageHit>> {
        if pair_ids.windows(2).any(|pair| pair[0] >= pair[1]) {
            bail!("pair ID batch must be strictly increasing");
        }
        let mut pages = Vec::<PageHit>::new();
        let mut page_index = 0_usize;
        for &pair_id in pair_ids {
            if pair_id >= self.manifest.pairs {
                bail!("pair ID {pair_id} is out of range");
            }
            while page_index < self.page_meta.len() {
                let page = self.page_meta[page_index];
                let end = page.first_pair_id + page.pair_count as u64;
                if pair_id < end {
                    break;
                }
                page_index += 1;
            }
            let page = *self
                .page_meta
                .get(page_index)
                .ok_or_else(|| anyhow::anyhow!("pair ID {pair_id} has no page"))?;
            if pair_id < page.first_pair_id {
                bail!("pair ID {pair_id} falls in a page-index gap");
            }
            if pages.last().is_none_or(|hit| hit.page_id.0 != page.page_id) {
                pages.push(PageHit {
                    page_id: PageId(page.page_id),
                    pair_ids: Vec::new(),
                });
            }
            pages.last_mut().unwrap().pair_ids.push(PairId(pair_id));
        }
        Ok(pages)
    }
}

fn validate_manifest_sizes(paths: &StorePaths, manifest: Manifest) -> Result<()> {
    for (path, expected) in [
        (&paths.reads, manifest.reads_bytes),
        (&paths.pages, manifest.pages_bytes),
        (&paths.seeds, manifest.seeds_bytes),
        (&paths.postings, manifest.postings_bytes),
    ] {
        let observed = path
            .metadata()
            .with_context(|| format!("failed to stat {}", path.display()))?
            .len();
        if observed != expected {
            bail!(
                "store file length changed for {}: {observed} != {expected}",
                path.display()
            );
        }
    }
    Ok(())
}

fn sorted_union(left: &[u64], right: &[u64]) -> Vec<u64> {
    let mut output = Vec::with_capacity(left.len().saturating_add(right.len()));
    let (mut left_index, mut right_index) = (0, 0);
    while left_index < left.len() && right_index < right.len() {
        match left[left_index].cmp(&right[right_index]) {
            Ordering::Less => {
                output.push(left[left_index]);
                left_index += 1;
            }
            Ordering::Greater => {
                output.push(right[right_index]);
                right_index += 1;
            }
            Ordering::Equal => {
                output.push(left[left_index]);
                left_index += 1;
                right_index += 1;
            }
        }
    }
    output.extend_from_slice(&left[left_index..]);
    output.extend_from_slice(&right[right_index..]);
    output
}

fn sorted_intersection(left: &[u64], right: &[u64]) -> Vec<u64> {
    let mut output = Vec::with_capacity(left.len().min(right.len()));
    let (mut left_index, mut right_index) = (0, 0);
    while left_index < left.len() && right_index < right.len() {
        match left[left_index].cmp(&right[right_index]) {
            Ordering::Less => left_index += 1,
            Ordering::Greater => right_index += 1,
            Ordering::Equal => {
                output.push(left[left_index]);
                left_index += 1;
                right_index += 1;
            }
        }
    }
    output
}

#[cfg(test)]
mod tests {
    use std::fs;
    use std::time::{SystemTime, UNIX_EPOCH};

    use super::*;
    use crate::{Record, StoreBuilder, StoreConfig};

    #[test]
    fn store_is_deterministic_queryable_and_lossless() {
        let root = test_dir("roundtrip");
        fs::create_dir(&root).unwrap();
        let first = root.join("first");
        let second = root.join("second");
        let config = test_config();
        let records = make_records(48);

        let stats = build(&first, config.clone(), &records);
        let second_stats = build(&second, config, &records);
        assert_eq!(stats, second_stats);
        assert!(stats.pages > 1);
        assert!(stats.distinct_seeds > 0);
        assert!(stats.postings > 0);
        assert_eq!(
            stats.store_bytes,
            stats.reads_bytes
                + stats.page_index_bytes
                + stats.seed_index_bytes
                + stats.postings_bytes
                + fs::metadata(first.join(format::MANIFEST_FILE))
                    .unwrap()
                    .len()
        );
        for name in [
            format::MANIFEST_FILE,
            format::READS_FILE,
            format::PAGES_FILE,
            format::SEEDS_FILE,
            format::POSTINGS_FILE,
        ] {
            assert_eq!(
                fs::read(first.join(name)).unwrap(),
                fs::read(second.join(name)).unwrap()
            );
        }

        let mut store = PairStore::open(&first).unwrap();
        assert_eq!(
            store.page_ids().collect::<Vec<_>>(),
            (0..stats.pages).map(PageId).collect::<Vec<_>>()
        );
        let all = store
            .fetch_pairs(&(0..records.len() as u64).map(PairId).collect::<Vec<_>>())
            .unwrap();
        assert_eq!(
            all,
            records
                .iter()
                .enumerate()
                .map(|(index, (left, right))| ReadPair {
                    pair_id: PairId(index as u64),
                    left: left.clone(),
                    right: right.clone(),
                })
                .collect::<Vec<_>>()
        );

        let prefetched = [0_usize, 3, 17, 47]
            .into_iter()
            .map(|pair| closed_syncmer_seeds(&records[pair].0.seq, store.seed_config())[0].key)
            .collect::<Vec<_>>();
        let distinct_prefetched = prefetched
            .iter()
            .copied()
            .collect::<std::collections::HashSet<_>>()
            .len();
        let before_prefetch = store.query_seeds(&prefetched, MatchMode::Any).unwrap();
        assert_eq!(
            store.prefetch_seed_entries(&prefetched).unwrap(),
            distinct_prefetched
        );
        assert_eq!(
            store.prefetch_seed_entries(&prefetched).unwrap(),
            distinct_prefetched
        );
        let after_prefetch = store.query_seeds(&prefetched, MatchMode::Any).unwrap();
        assert_eq!(before_prefetch, after_prefetch);

        // Property: index queries agree with a brute-force exact seed scan.
        for query_pair in [0_usize, 3, 17, 47] {
            let candidate =
                closed_syncmer_seeds(&records[query_pair].0.seq, store.seed_config())[0].key;
            let expected = records
                .iter()
                .enumerate()
                .filter_map(|(index, (left, right))| {
                    let present = [&left.seq, &right.seq].into_iter().any(|sequence| {
                        closed_syncmer_seeds(sequence, store.seed_config())
                            .into_iter()
                            .any(|seed| seed.key == candidate)
                    });
                    present.then_some(PairId(index as u64))
                })
                .collect::<Vec<_>>();
            let query = store.query_seeds(&[candidate], MatchMode::Any).unwrap();
            assert_eq!(query.pair_ids, expected);
            let fetched = store.fetch_query(&query).unwrap();
            assert_eq!(fetched.len(), expected.len());
            assert!(fetched.iter().all(|pair| {
                expected.contains(&pair.pair_id)
                    && !pair.left.id.is_empty()
                    && !pair.right.id.is_empty()
            }));
        }
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn failed_prefetch_does_not_commit_a_partial_cache() {
        let root = test_dir("prefetch-corruption");
        fs::create_dir(&root).unwrap();
        let output = root.join("store");
        let config = test_config();
        build(&output, config, &make_records(8));
        let mut store = PairStore::open(&output).unwrap();

        let seed_path = output.join(format::SEEDS_FILE);
        let mut bytes = fs::read(&seed_path).unwrap();
        let first_offset = SEED_INDEX_HEADER_LEN as usize;
        let second_offset = first_offset + SEED_INDEX_RECORD_LEN as usize;
        let first_key =
            u128::from_le_bytes(bytes[first_offset..first_offset + 16].try_into().unwrap());
        let second_key =
            u128::from_le_bytes(bytes[second_offset..second_offset + 16].try_into().unwrap());
        bytes[second_offset + 44] ^= 1;
        fs::write(seed_path, bytes).unwrap();

        let requested = [SeedKey::exact(first_key), SeedKey::exact(second_key)];
        assert!(store.prefetch_seed_entries(&requested).is_err());
        assert!(!store.prefetched_seeds.contains_key(&first_key));
        assert!(!store.prefetched_seeds.contains_key(&second_key));
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn all_mode_intersects_pair_level_mate_postings() {
        let root = test_dir("intersection");
        fs::create_dir(&root).unwrap();
        let output = root.join("store");
        let config = test_config();
        let left = b"AACCGGTTAACCGGTT";
        let right = b"TTGCAATTGCAATTGC";
        let mut builder = StoreBuilder::create(&output, config).unwrap();
        builder.push_pair(left, right).unwrap();
        builder.push_pair(left, b"AAAAAAAAAAAAAAAA").unwrap();
        builder.push_pair(b"CCCCCCCCCCCCCCCC", right).unwrap();
        builder.finish().unwrap();

        let mut store = PairStore::open(&output).unwrap();
        let left_seed = closed_syncmer_seeds(left, store.seed_config())[0].key;
        let right_seed = closed_syncmer_seeds(right, store.seed_config())[0].key;
        let query = store
            .query_seeds(&[left_seed, right_seed], MatchMode::All)
            .unwrap();
        assert_eq!(query.pair_ids, vec![PairId(0)]);
        let pair = store.fetch_query(&query).unwrap().pop().unwrap();
        assert_eq!(pair.left.seq, left);
        assert_eq!(pair.right.seq, right);
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn refuses_to_overwrite_even_an_empty_destination() {
        let root = test_dir("existing");
        fs::create_dir(&root).unwrap();
        let output = root.join("store");
        fs::create_dir(&output).unwrap();
        assert!(StoreBuilder::create(output, test_config()).is_err());
        fs::remove_dir_all(root).unwrap();
    }

    #[cfg(unix)]
    #[test]
    fn refuses_to_overwrite_a_dangling_destination_symlink() {
        use std::os::unix::fs::symlink;

        let root = test_dir("dangling");
        fs::create_dir(&root).unwrap();
        let output = root.join("store");
        symlink(root.join("missing"), &output).unwrap();
        assert!(StoreBuilder::create(&output, test_config()).is_err());
        assert!(output.symlink_metadata().unwrap().file_type().is_symlink());
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn invalid_pair_does_not_publish_a_partial_store() {
        let root = test_dir("invalid-pair");
        fs::create_dir(&root).unwrap();
        let output = root.join("store");
        {
            let mut builder = StoreBuilder::create(&output, test_config()).unwrap();
            let left = Record {
                id: "left/1".into(),
                seq: b"ACGTACGTACGT".to_vec(),
                qual: Some(vec![b'I'; 12]),
            };
            let right = Record {
                id: "different/2".into(),
                seq: b"ACGTACGTACGT".to_vec(),
                qual: Some(vec![b'I'; 12]),
            };
            assert!(builder.push_records(&left, &right).is_err());
        }
        assert!(!output.exists());
        assert!(fs::read_dir(&root).unwrap().next().is_none());
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn page_checksum_detects_corruption() {
        let root = test_dir("checksum");
        fs::create_dir(&root).unwrap();
        let output = root.join("store");
        let records = make_records(2);
        build(&output, test_config(), &records);
        let reads = output.join(format::READS_FILE);
        let mut bytes = fs::read(&reads).unwrap();
        *bytes.last_mut().unwrap() ^= 1;
        fs::write(&reads, bytes).unwrap();
        // File size still agrees with the manifest, so page CRC is the layer
        // that detects this modification.
        let mut store = PairStore::open(&output).unwrap();
        assert!(store.read_page(PageId(0)).is_err());
        fs::remove_dir_all(root).unwrap();
    }

    fn build(
        output: &Path,
        config: StoreConfig,
        records: &[(Record, Record)],
    ) -> crate::BuildStats {
        let mut builder = StoreBuilder::create(output, config).unwrap();
        for (left, right) in records {
            builder.push_records(left, right).unwrap();
        }
        builder.finish().unwrap()
    }

    fn test_config() -> StoreConfig {
        StoreConfig {
            seeds: ClosedSyncmerConfig { k: 9, s: 4 },
            page_target_bytes: 4096,
            max_read_len: 256,
            max_record_id_len: 64,
            max_sort_records: 2,
            merge_fan_in: 2,
            io_buffer_bytes: 4096,
        }
    }

    fn make_records(count: usize) -> Vec<(Record, Record)> {
        let mut state = 19_u64;
        (0..count)
            .map(|index| {
                let mut sequence = |len: usize| {
                    (0..len)
                        .map(|position| {
                            state = state
                                .wrapping_mul(6_364_136_223_846_793_005)
                                .wrapping_add(1);
                            if index == 4 && position == 7 {
                                b'N'
                            } else {
                                b"ACGT"[((state >> 62) & 3) as usize]
                            }
                        })
                        .collect::<Vec<_>>()
                };
                let left_seq = sequence(72);
                let right_seq = sequence(68);
                (
                    Record {
                        id: format!("r{index}/1"),
                        qual: Some(vec![b'I'; left_seq.len()]),
                        seq: left_seq,
                    },
                    Record {
                        id: format!("r{index}/2"),
                        qual: (index % 3 != 0).then(|| vec![b'H'; right_seq.len()]),
                        seq: right_seq,
                    },
                )
            })
            .collect()
    }

    fn test_dir(label: &str) -> PathBuf {
        std::env::temp_dir().join(format!(
            "mintx-store-{label}-{}-{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ))
    }
}
