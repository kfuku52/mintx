use std::cmp::Reverse;
use std::collections::{BinaryHeap, VecDeque};
use std::fs::{create_dir_all, remove_file, File};
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::mem::size_of;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::mpsc;
use std::thread;

use anyhow::{bail, Context, Result};

pub const MAX_K: usize = 63;
const NARROW_OBSERVATION_BYTES: usize = 9;
const COMPACT_OBSERVATION_BYTES: usize = 8;
const SHORT_OBSERVATION_BYTES: usize = 7;
const WIDE_OBSERVATION_BYTES: usize = 17;
const AGGREGATE_BYTES: usize = 32;
const MAX_MERGE_INPUTS: usize = 32;

/// Descriptor budget for one of two simultaneous counters, leaving room for
/// input streams, standard descriptors and the other pipeline files.
pub fn count_file_budget() -> usize {
    #[cfg(unix)]
    {
        let mut limit = std::mem::MaybeUninit::<libc::rlimit>::uninit();
        // getrlimit initializes the struct on success.
        if unsafe { libc::getrlimit(libc::RLIMIT_NOFILE, limit.as_mut_ptr()) } == 0 {
            let soft = unsafe { limit.assume_init() }.rlim_cur;
            let limit = usize::try_from(soft).unwrap_or(usize::MAX);
            return (limit.saturating_sub(16) / 2).max(1);
        }
    }
    64
}
const ANCHOR_EVIDENCE_TAG: u8 = 1 << 7;

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct Canonical {
    pub bits: u128,
    pub forward: bool,
}

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct KmerCount {
    pub bits: u128,
    pub count: u32,
    pub quality_sum: u64,
    pub anchor_count: u32,
}

impl KmerCount {
    pub fn mean_quality(self) -> f64 {
        self.quality_sum as f64 / self.count.max(1) as f64
    }
}

#[derive(Debug, Default)]
pub struct Spectrum {
    pub entries: Vec<KmerCount>,
    pub observations: u64,
    pub invalid_windows: u64,
    pub temporary_bytes: u64,
}

impl Spectrum {
    pub fn find(&self, bits: u128) -> Option<KmerCount> {
        self.entries
            .binary_search_by_key(&bits, |entry| entry.bits)
            .ok()
            .map(|index| self.entries[index])
    }
}

#[derive(Debug)]
enum ExactKeyTable {
    Narrow {
        keys: Vec<u64>,
        occupied: Vec<u64>,
        mask: usize,
    },
    Wide {
        keys: Vec<u128>,
        occupied: Vec<u64>,
        mask: usize,
    },
}

/// Compact exact membership table used during spectral read correction.
#[derive(Debug)]
pub struct ExactKmerSet {
    k: usize,
    table: ExactKeyTable,
    substitutions: Option<SubstitutionFilter>,
}

impl ExactKmerSet {
    pub fn from_spectrum(spectrum: &Spectrum, k: usize) -> Result<Self> {
        Self::from_keys(spectrum.entries.iter().map(|entry| entry.bits), k)
    }

    /// Build the exact membership table from encoded keys without count data.
    pub fn from_keys(input_keys: impl ExactSizeIterator<Item = u128>, k: usize) -> Result<Self> {
        validate_k(k)?;
        let mut capacity = 8_usize;
        while capacity.saturating_mul(7) / 10 < input_keys.len() {
            capacity = capacity
                .checked_mul(2)
                .ok_or_else(|| anyhow::anyhow!("exact k-mer membership table is too large"))?;
        }
        let occupied = vec![0_u64; capacity.div_ceil(64)];
        let table = if k <= 32 {
            let mut keys = vec![0_u64; capacity];
            let mut occupied = occupied;
            for bits in input_keys {
                insert_narrow(&mut keys, &mut occupied, bits as u64);
            }
            ExactKeyTable::Narrow {
                keys,
                occupied,
                mask: capacity - 1,
            }
        } else {
            let mut keys = vec![0_u128; capacity];
            let mut occupied = occupied;
            for bits in input_keys {
                insert_wide(&mut keys, &mut occupied, bits);
            }
            ExactKeyTable::Wide {
                keys,
                occupied,
                mask: capacity - 1,
            }
        };
        Ok(Self {
            k,
            table,
            substitutions: None,
        })
    }

    pub fn contains(&self, bits: u128) -> bool {
        match &self.table {
            ExactKeyTable::Narrow {
                keys,
                occupied,
                mask,
            } => contains_narrow(keys, occupied, *mask, bits as u64),
            ExactKeyTable::Wide {
                keys,
                occupied,
                mask,
            } => contains_wide(keys, occupied, *mask, bits),
        }
    }

    /// Speed up negative substitution probes for large short-read models.
    /// Exact membership is still required for every vote.
    pub fn with_substitution_filter(mut self) -> Self {
        if let ExactKeyTable::Narrow { keys, occupied, .. } = &self.table {
            if self.k >= 21 && keys.len() >= (1 << 16) {
                let mut filter = SubstitutionFilter::new(self.k, keys.len());
                for (slot, &key) in keys.iter().enumerate() {
                    if occupied_at(occupied, slot) {
                        filter.insert(key, self.k);
                    }
                }
                self.substitutions = Some(filter);
            }
        }
        self
    }

    pub fn memory_bytes(&self) -> usize {
        let filter_bytes = self
            .substitutions
            .as_ref()
            .map_or(0, |f| f.words.capacity() * size_of::<u64>());
        filter_bytes
            + match &self.table {
                ExactKeyTable::Narrow { keys, occupied, .. } => {
                    keys.capacity() * size_of::<u64>() + occupied.capacity() * size_of::<u64>()
                }
                ExactKeyTable::Wide { keys, occupied, .. } => {
                    keys.capacity() * size_of::<u128>() + occupied.capacity() * size_of::<u64>()
                }
            }
    }

    pub fn k(&self) -> usize {
        self.k
    }
}

/// Removing the third of a window containing a proposed edit must leave
/// the same flanking bases as some solid key. One negative probe rules out
/// all three replacements at every position in that third. Reverse strands
/// exchange the two outer blocks and preserve the middle one.
#[derive(Debug)]
struct SubstitutionFilter {
    words: Vec<u64>,
    blocks: [u64; 3],
}

impl SubstitutionFilter {
    fn new(k: usize, capacity: usize) -> Self {
        let outer = bit_mask(k / 3) as u64;
        let high = outer << (2 * (k - k / 3));
        Self {
            // At most 16 MiB per model. A saturated filter remains exact.
            words: vec![0; (capacity / 4).min(1 << 21)],
            blocks: [outer, (bit_mask(k) as u64) ^ (outer | high), high],
        }
    }

    #[inline]
    fn probe(&self, forward: u64, reverse: u64, block: usize) -> (usize, u64) {
        let projection = (forward & !self.blocks[block]).min(reverse & !self.blocks[2 - block]);
        let hash = hash_bits(u128::from(projection));
        let mask = (1_u64 << (hash & 63)) | (1_u64 << ((hash >> 6) & 63));
        ((hash >> 12) & (self.words.len() - 1), mask)
    }

    fn insert(&mut self, key: u64, k: usize) {
        let reverse = reverse_complement_bits(u128::from(key), k) as u64;
        for block in 0..3 {
            let (slot, mask) = self.probe(key, reverse, block);
            self.words[slot] |= mask;
        }
    }

    // Bit b admits edits in block b. Block 0 holds the low bits of the
    // forward encoding, corresponding to the right end of the window.
    #[inline]
    fn possible_blocks(&self, forward: u64, reverse: u64) -> u8 {
        let mut edits = 0;
        for block in 0..3 {
            let (slot, mask) = self.probe(forward, reverse, block);
            if self.words[slot] & mask == mask {
                edits |= 1 << block;
            }
        }
        edits
    }
}

fn insert_narrow(keys: &mut [u64], occupied: &mut [u64], key: u64) {
    let mask = keys.len() - 1;
    let mut slot = hash_bits(key as u128) & mask;
    loop {
        if !occupied_at(occupied, slot) {
            keys[slot] = key;
            set_occupied(occupied, slot);
            return;
        }
        if keys[slot] == key {
            return;
        }
        slot = (slot + 1) & mask;
    }
}

fn insert_wide(keys: &mut [u128], occupied: &mut [u64], key: u128) {
    let mask = keys.len() - 1;
    let mut slot = hash_bits(key) & mask;
    loop {
        if !occupied_at(occupied, slot) {
            keys[slot] = key;
            set_occupied(occupied, slot);
            return;
        }
        if keys[slot] == key {
            return;
        }
        slot = (slot + 1) & mask;
    }
}

fn contains_narrow(keys: &[u64], occupied: &[u64], mask: usize, key: u64) -> bool {
    let mut slot = hash_bits(key as u128) & mask;
    loop {
        if !occupied_at(occupied, slot) {
            return false;
        }
        if keys[slot] == key {
            return true;
        }
        slot = (slot + 1) & mask;
    }
}

fn contains_wide(keys: &[u128], occupied: &[u64], mask: usize, key: u128) -> bool {
    let mut slot = hash_bits(key) & mask;
    loop {
        if !occupied_at(occupied, slot) {
            return false;
        }
        if keys[slot] == key {
            return true;
        }
        slot = (slot + 1) & mask;
    }
}

fn hash_bits(bits: u128) -> usize {
    let mut value = bits as u64 ^ (bits >> 64) as u64;
    value ^= value >> 30;
    value = value.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value ^= value >> 27;
    value = value.wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^= value >> 31;
    value as usize
}

fn occupied_at(occupied: &[u64], slot: usize) -> bool {
    occupied[slot / 64] & (1_u64 << (slot % 64)) != 0
}

fn set_occupied(occupied: &mut [u64], slot: usize) {
    occupied[slot / 64] |= 1_u64 << (slot % 64);
}

/// Correct isolated substitutions only when one alternative uniquely restores
/// several exact solid k-mers. The original slice is returned unchanged when
/// the evidence is insufficient or ambiguous.
pub fn correct_isolated_substitutions(
    seq: &[u8],
    solid: &ExactKmerSet,
    min_gain: usize,
    min_solid_windows: usize,
) -> (Vec<u8>, usize) {
    let mut corrected = seq.to_vec();
    let edits = correct_and_visit(&mut corrected, solid, min_gain, min_solid_windows, |_| {});
    (corrected, edits)
}

fn correct_and_visit(
    seq: &mut [u8],
    solid: &ExactKmerSet,
    min_gain: usize,
    min_solid_windows: usize,
    mut on_solid: impl FnMut(usize),
) -> usize {
    let k = solid.k();
    if seq.len() < k || min_gain == 0 || min_solid_windows == 0 {
        return 0;
    }
    let window_count = seq.len() - k + 1;
    // Invalid windows keep zero flags. A solid window contributes to
    // the original score and may also support any replacement.
    const ALL_BLOCKS: u8 = 0b111;
    const HIT: u8 = 0b1000;
    let mut windows = vec![(0_u128, 0_u128); window_count];
    let mut flags = vec![0_u8; window_count];
    for_each_strand_pair(seq, k, |start, forward, reverse| {
        windows[start] = (forward, reverse);
        flags[start] = if solid.contains(forward.min(reverse)) {
            on_solid(start);
            HIT | ALL_BLOCKS
        } else if let Some(filter) = &solid.substitutions {
            filter.possible_blocks(forward as u64, reverse as u64)
        } else {
            ALL_BLOCKS
        };
    });

    // Bit i represents the window starting i bases before this position.
    // MAX_K is 63, so all covering windows fit in one word. The first
    // offset belongs to the high block of the forward encoding.
    let active = (1_u64 << k) - 1;
    let outer = k / 3;
    let head = (1_u64 << outer) - 1;
    let tail = head << (k - outer);
    let middle = active & !(head | tail);
    let mut corrections = Vec::new();
    let mut recent = [0_u64; 3];
    let mut hits = 0_u64;
    for (position, &base) in seq.iter().enumerate() {
        let edits = u64::from(flags.get(position).copied().unwrap_or(0));
        recent[0] = (recent[0] << 1) | (edits & 1);
        recent[1] = (recent[1] << 1) | ((edits >> 1) & 1);
        recent[2] = (recent[2] << 1) | ((edits >> 2) & 1);
        hits = ((hits << 1) | (edits >> 3)) & active;
        let original_score = hits.count_ones() as usize;
        if original_score >= min_solid_windows {
            continue;
        }
        let mut candidates = (recent[0] & tail) | (recent[1] & middle) | (recent[2] & head);
        let required = min_solid_windows.max(original_score.saturating_add(min_gain));
        let mut remaining = candidates.count_ones() as usize;
        if remaining < required {
            continue;
        }
        let Some(original) = encode_base(base) else {
            continue;
        };
        let mut scores = [0_usize; 3];
        while candidates != 0 {
            let offset = candidates.trailing_zeros() as usize;
            candidates &= candidates - 1;
            let (window, reverse_window) = windows[position - offset];
            let shift = 2 * (k - 1 - offset);
            let reverse_shift = 2 * offset;
            // Complement is xor 3, so the same delta edits both strands.
            for (index, score) in scores.iter_mut().enumerate() {
                // A tie at the threshold still vetoes an edit.
                if *score + remaining < required {
                    continue;
                }
                let delta = (index + 1) as u128;
                let substituted = window ^ (delta << shift);
                let reverse_substituted = reverse_window ^ (delta << reverse_shift);
                *score += usize::from(solid.contains(substituted.min(reverse_substituted)));
            }
            remaining -= 1;
        }
        let best = scores[0].max(scores[1]).max(scores[2]);
        if best >= required {
            let mut winners = (1..=3_u8).filter(|&delta| scores[usize::from(delta - 1)] == best);
            if let (Some(delta), None) = (winners.next(), winners.next()) {
                corrections.push((position, decode_base(original ^ delta)));
            }
        }
    }
    for &(position, base) in &corrections {
        seq[position] = base;
    }
    corrections.len()
}

/// Per-window evidence for a read after substitution correction.
pub struct CorrectedWindowEvidence {
    pub qualities: Vec<u8>,
    pub anchored: Vec<bool>,
    pub rescued_windows: usize,
    pub edits: usize,
}

/// Correct a read in place and overlay the final two-anchor evidence on
/// its original minimum window qualities. Unchanged reads can reuse the
/// membership queries made during correction.
pub fn correct_with_window_evidence(
    seq: &mut [u8],
    qual: Option<&[u8]>,
    solid: &ExactKmerSet,
    min_gain: usize,
    min_solid_windows: usize,
    rescue_quality: u8,
    max_weak_run: usize,
) -> Result<CorrectedWindowEvidence> {
    let mut qualities = minimum_window_qualities(seq, qual, solid.k())?;
    let mut flags = vec![false; qualities.len()];
    let edits = correct_and_visit(seq, solid, min_gain, min_solid_windows, |i| flags[i] = true);
    // Edits invalidate the original hits. Disabled correction supplies
    // no hits at all, but the evidence pass still has to run.
    if edits != 0 || min_gain == 0 || min_solid_windows == 0 {
        flags.fill(false);
        for_each_canonical_kmer(seq, solid.k(), |i, key| flags[i] = solid.contains(key.bits));
    }
    let rescued_windows =
        overlay_anchor_evidence(&mut qualities, &mut flags, rescue_quality, max_weak_run);
    Ok(CorrectedWindowEvidence {
        qualities,
        anchored: flags,
        rescued_windows,
        edits,
    })
}

pub fn two_anchor_window_qualities(
    seq: &[u8],
    solid: &ExactKmerSet,
    rescue_quality: u8,
    max_weak_run: usize,
) -> (Vec<u8>, usize) {
    let (qualities, _, rescued) =
        two_anchor_window_evidence(seq, solid, rescue_quality, max_weak_run);
    (qualities, rescued)
}

/// Return per-window quality plus an independent two-anchor evidence mask.
/// Keeping the mask separate prevents ordinary high base qualities from being
/// mistaken for graph-context support during low-count rescue.
pub fn two_anchor_window_evidence(
    seq: &[u8],
    solid: &ExactKmerSet,
    rescue_quality: u8,
    max_weak_run: usize,
) -> (Vec<u8>, Vec<bool>, usize) {
    let k = solid.k();
    if seq.len() < k {
        return (Vec::new(), Vec::new(), 0);
    }
    let mut is_solid = vec![false; seq.len() - k + 1];
    for_each_canonical_kmer(seq, k, |start, kmer| {
        is_solid[start] = solid.contains(kmer.bits);
    });
    let mut qualities = vec![0; is_solid.len()];
    let rescued =
        overlay_anchor_evidence(&mut qualities, &mut is_solid, rescue_quality, max_weak_run);
    (qualities, is_solid, rescued)
}

// Convert solid hits into the weak-window mask in place. Only positions
// strictly behind the current solid hit can become anchored.
fn overlay_anchor_evidence(
    qualities: &mut [u8],
    flags: &mut [bool],
    rescue_quality: u8,
    max_weak_run: usize,
) -> usize {
    let mut rescued = 0;
    let rescue_quality = rescue_quality.min(60);
    let mut previous_solid = None;
    for index in 0..flags.len() {
        if !flags[index] {
            continue;
        }
        flags[index] = false;
        qualities[index] = qualities[index].max(rescue_quality);
        if let Some(left) = previous_solid {
            let weak_start = left + 1;
            let weak_run = index.saturating_sub(weak_start);
            if weak_run <= max_weak_run {
                for weak_index in weak_start..index {
                    qualities[weak_index] = qualities[weak_index].max(rescue_quality);
                    flags[weak_index] = true;
                }
                rescued += weak_run;
            }
        }
        previous_solid = Some(index);
    }
    rescued
}

/// Fixed monotone queue for quality windows with k <= 63.
/// Expire entries before insertion so the 64-slot ring always has a spare slot.
struct WindowQualityMinima {
    positions: [usize; 64],
    qualities: [u8; 64],
    head: usize,
    tail: usize,
}

impl WindowQualityMinima {
    fn new() -> Self {
        Self {
            positions: [0; 64],
            qualities: [0; 64],
            head: 0,
            tail: 0,
        }
    }

    fn clear(&mut self) {
        self.head = 0;
        self.tail = 0;
    }

    fn push(&mut self, position: usize, quality: u8, start: usize) -> u8 {
        while self.head != self.tail && self.positions[self.head] < start {
            self.head = (self.head + 1) & 63;
        }
        while self.head != self.tail {
            let back = self.tail.wrapping_sub(1) & 63;
            if self.qualities[back] < quality {
                break;
            }
            self.tail = back;
        }
        self.positions[self.tail] = position;
        self.qualities[self.tail] = quality;
        self.tail = (self.tail + 1) & 63;
        self.qualities[self.head]
    }
}

/// Return the minimum Phred score in every k-mer window.
///
/// FASTQ qualities are ASCII+33, matching `ExactBucketCounter::ingest`. FASTA
/// input receives the same neutral quality 40 used by the regular ingestion
/// path. Corrected reads can therefore retain their original quality evidence
/// while stronger correction/anchor evidence is overlaid per window.
pub fn minimum_window_qualities(seq: &[u8], qual: Option<&[u8]>, k: usize) -> Result<Vec<u8>> {
    if let Some(qual) = qual {
        if qual.len() != seq.len() {
            bail!(
                "sequence/quality length mismatch: {} != {}",
                seq.len(),
                qual.len()
            );
        }
    }
    if seq.len() < k {
        return Ok(Vec::new());
    }
    let mut output = vec![0_u8; seq.len() - k + 1];
    if (1..=63).contains(&k) {
        let mut minima = WindowQualityMinima::new();
        for (index, &base) in seq.iter().enumerate() {
            if encode_base(base).is_none() {
                minima.clear();
                continue;
            }
            let quality = qual
                .map(|values| values[index].saturating_sub(33).min(60))
                .unwrap_or(40);
            let start = index.saturating_add(1).saturating_sub(k);
            let minimum = minima.push(index, quality, start);
            if index + 1 >= k {
                output[start] = minimum;
            }
        }
        return Ok(output);
    }
    let mut minima = VecDeque::<(usize, u8)>::with_capacity(k);
    for (index, &base) in seq.iter().enumerate() {
        if encode_base(base).is_none() {
            minima.clear();
            continue;
        }
        let quality = qual
            .map(|values| values[index].saturating_sub(33).min(60))
            .unwrap_or(40);
        while minima.back().is_some_and(|&(_, value)| value >= quality) {
            minima.pop_back();
        }
        minima.push_back((index, quality));
        let start = index.saturating_add(1).saturating_sub(k);
        while minima
            .front()
            .is_some_and(|&(position, _)| position < start)
        {
            minima.pop_front();
        }
        if index + 1 >= k {
            output[start] = minima.front().map(|value| value.1).unwrap_or(0);
        }
    }
    Ok(output)
}

#[derive(Debug, Clone)]
pub struct CountOptions {
    pub k: usize,
    pub buckets: usize,
    pub max_records_in_memory: usize,
    pub min_count: u32,
    pub rescue_min_count: u32,
    pub rescue_min_mean_quality: u8,
    pub rescue_min_anchor_count: u32,
    pub work_dir: PathBuf,
    pub keep_temps: bool,
    pub threads: usize,
}

impl Default for CountOptions {
    fn default() -> Self {
        Self {
            k: 31,
            buckets: 64,
            max_records_in_memory: 1_000_000,
            min_count: 2,
            rescue_min_count: 2,
            rescue_min_mean_quality: 30,
            rescue_min_anchor_count: 0,
            work_dir: PathBuf::from("work/mintx-v2"),
            keep_temps: false,
            threads: 1,
        }
    }
}

/// Input and storage totals independent of the retained key representation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CountTotals {
    pub observations: u64,
    pub invalid_windows: u64,
    pub temporary_bytes: u64,
}

pub struct ExactBucketCounter {
    options: CountOptions,
    run_dir: tempfile::TempDir,
    writers: Vec<BufWriter<File>>,
    observations: u64,
    invalid_windows: u64,
}

// Divide consecutive valid windows into groups of k. Each window is
// a suffix of the first window plus a growing prefix of the next block.
struct BlockQualityMinimum {
    suffix: [u8; MAX_K],
    next: usize,
    prefix: u8,
}

impl BlockQualityMinimum {
    fn new() -> Self {
        Self {
            suffix: [0; MAX_K],
            next: MAX_K,
            prefix: u8::MAX,
        }
    }
    fn reset(&mut self) {
        self.next = MAX_K;
    }
    fn advance(&mut self, window: &[u8]) -> u8 {
        let k = window.len();
        if self.next >= k {
            let mut low = u8::MAX;
            for (dst, &score) in self.suffix[..k].iter_mut().zip(window).rev() {
                low = low.min(score);
                *dst = low;
            }
            self.next = 0;
            self.prefix = u8::MAX;
        } else {
            self.prefix = self.prefix.min(window[k - 1]);
        }
        let score = self.suffix[self.next].min(self.prefix);
        self.next += 1;
        score.saturating_sub(33).min(60)
    }
}

impl ExactBucketCounter {
    pub fn new(options: CountOptions) -> Result<Self> {
        validate_k(options.k)?;
        if options.buckets == 0 {
            bail!("bucket count must be positive");
        }
        if options.max_records_in_memory == 0 {
            bail!("max_records_in_memory must be positive");
        }
        if options.threads == 0 {
            bail!("counting thread count must be positive");
        }
        create_dir_all(&options.work_dir).with_context(|| {
            format!(
                "failed to create v2 work directory {}",
                options.work_dir.display()
            )
        })?;
        let run_dir = tempfile::Builder::new()
            .prefix(&format!("count-k{}-", options.k))
            .disable_cleanup(options.keep_temps)
            .tempdir_in(&options.work_dir)?;
        let mut writers = Vec::with_capacity(options.buckets);
        // Amortize small observation writes. For large bucket counts scale
        // back toward the original 8 KiB per writer to bound the extra RAM.
        let buffer_bytes = (8 * 1024 * 1024 / options.buckets).clamp(8 * 1024, 32 * 1024);
        for index in 0..options.buckets {
            writers.push(BufWriter::with_capacity(
                buffer_bytes,
                File::create(run_dir.path().join(format!("bucket-{index:05}.obs")))?,
            ));
        }
        Ok(Self {
            options,
            run_dir,
            writers,
            observations: 0,
            invalid_windows: 0,
        })
    }

    pub fn ingest(&mut self, seq: &[u8], qual: Option<&[u8]>) -> Result<()> {
        if let Some(qual) = qual {
            if qual.len() != seq.len() {
                bail!(
                    "sequence/quality length mismatch: {} != {}",
                    seq.len(),
                    qual.len()
                );
            }
        }
        let k = self.options.k;
        if seq.len() < k {
            return Ok(());
        }
        let mask = bit_mask(k);
        let mut forward = 0_u128;
        let mut reverse = 0_u128;
        let mut valid = 0_usize;
        let mut minima = BlockQualityMinimum::new();
        for (index, &raw_base) in seq.iter().enumerate() {
            let Some(base) = encode_base(raw_base) else {
                forward = 0;
                reverse = 0;
                valid = 0;
                minima.reset();
                self.invalid_windows += 1;
                continue;
            };
            forward = ((forward << 2) | base as u128) & mask;
            reverse = (reverse >> 2) | (((base ^ 3) as u128) << (2 * (k - 1)));
            valid += 1;
            if valid < k {
                continue;
            }
            let quality = qual.map_or(40, |q| minima.advance(&q[index + 1 - k..=index]));
            let canonical = forward.min(reverse);
            let bucket = bucket_index(canonical, self.options.buckets);
            self.write_observation(bucket, canonical, quality)?;
            self.observations += 1;
        }
        Ok(())
    }

    /// Ingest one explicit Phred-like evidence value per k-mer window.
    pub fn ingest_window_qualities(&mut self, seq: &[u8], qualities: &[u8]) -> Result<()> {
        self.ingest_window_evidence(seq, qualities, None)
    }

    /// Ingest one quality value per k-mer window and optionally tag windows
    /// whose weak sequence is bracketed by solid anchors. The tag is counted
    /// independently from base quality during low-count spectrum rescue.
    pub fn ingest_window_evidence(
        &mut self,
        seq: &[u8],
        qualities: &[u8],
        anchored: Option<&[bool]>,
    ) -> Result<()> {
        self.ingest_window_evidence_excluding(seq, qualities, anchored, None)
    }

    /// As [`Self::ingest_window_evidence`], but omit k-mers already present in
    /// an exact set. This supports sparse second-pass counting where the first
    /// spectrum is retained and only newly rescued sequence is sorted again.
    pub fn ingest_window_evidence_excluding(
        &mut self,
        seq: &[u8],
        qualities: &[u8],
        anchored: Option<&[bool]>,
        exclude: Option<&ExactKmerSet>,
    ) -> Result<()> {
        let k = self.options.k;
        let expected = if seq.len() >= k { seq.len() - k + 1 } else { 0 };
        if qualities.len() != expected {
            bail!(
                "window-quality length mismatch: {} != {}",
                qualities.len(),
                expected
            );
        }
        if anchored.is_some_and(|values| values.len() != expected) {
            bail!("window anchor length mismatch");
        }
        if seq.len() < k {
            return Ok(());
        }
        let mask = bit_mask(k);
        let mut forward = 0_u128;
        let mut reverse = 0_u128;
        let mut valid = 0_usize;
        for (index, &raw_base) in seq.iter().enumerate() {
            let Some(base) = encode_base(raw_base) else {
                forward = 0;
                reverse = 0;
                valid = 0;
                self.invalid_windows += 1;
                continue;
            };
            forward = ((forward << 2) | base as u128) & mask;
            reverse = (reverse >> 2) | (((base ^ 3) as u128) << (2 * (k - 1)));
            valid += 1;
            if valid < k {
                continue;
            }
            let start = index + 1 - k;
            let canonical = forward.min(reverse);
            if exclude.is_some_and(|set| set.contains(canonical)) {
                continue;
            }
            let bucket = bucket_index(canonical, self.options.buckets);
            let evidence = if anchored.is_some_and(|values| values[start]) {
                qualities[start].min(60) | ANCHOR_EVIDENCE_TAG
            } else {
                qualities[start].min(60)
            };
            self.write_observation(bucket, canonical, evidence)?;
            self.observations += 1;
        }
        Ok(())
    }

    pub fn ingest_excluding(
        &mut self,
        seq: &[u8],
        qual: Option<&[u8]>,
        exclude: &ExactKmerSet,
    ) -> Result<()> {
        let qualities = minimum_window_qualities(seq, qual, self.options.k)?;
        self.ingest_window_evidence_excluding(seq, &qualities, None, Some(exclude))
    }

    #[inline(always)]
    fn write_observation(&mut self, bucket: usize, bits: u128, quality: u8) -> Result<()> {
        if self.options.k <= 28 {
            let packed = (((bits as u64) << 8) | quality as u64).to_le_bytes();
            if uses_short_observations(&self.options) {
                self.writers[bucket].write_all(&packed[..SHORT_OBSERVATION_BYTES])?;
            } else {
                self.writers[bucket].write_all(&packed)?;
            }
            return Ok(());
        } else if self.options.k <= 32 {
            self.writers[bucket].write_all(&(bits as u64).to_le_bytes())?;
        } else {
            self.writers[bucket].write_all(&bits.to_le_bytes())?;
        }
        self.writers[bucket].write_all(&[quality])?;
        Ok(())
    }

    pub fn finish(self) -> Result<Spectrum> {
        self.finish_reusing(Vec::new())
    }

    /// Finish with the same sorted counts, discarding any previous contents
    /// of the supplied buffer and using its capacity for the result.
    pub fn finish_reusing(self, mut entries: Vec<KmerCount>) -> Result<Spectrum> {
        let threads = self.options.threads;
        entries.clear();
        let original_capacity = entries.capacity();
        let stats = self.finish_buckets(|bucket| {
            // Grow in steps instead of reallocating the entire spectrum for
            // every bucket. Keep slack below a full doubling for large runs.
            if bucket.len() > entries.capacity() - entries.len() {
                entries.reserve_exact(bucket.len().max(entries.len() / 8));
            }
            entries.extend_from_slice(bucket);
        })?;
        // Keep modest spare space from the supplied buffer for new keys.
        // Discard slack that depends on the parallel bucket arrival order.
        if entries.capacity() != original_capacity
            || original_capacity > entries.len() + entries.len() / 8
        {
            entries.shrink_to_fit();
        }
        sort_spectrum(&mut entries, threads);
        Ok(Spectrum {
            entries,
            observations: stats.observations,
            invalid_windows: stats.invalid_windows,
            temporary_bytes: stats.temporary_bytes,
        })
    }

    /// Visit retained counts one bucket at a time, without constructing or
    /// sorting a complete spectrum. The caller receives each retained key
    /// exactly once. Bucket order may vary across threads. A later I/O error
    /// can still fail the count after some buckets have been visited.
    pub fn finish_buckets(mut self, mut visit: impl FnMut(&[KmerCount])) -> Result<CountTotals> {
        for writer in &mut self.writers {
            writer.flush()?;
        }
        drop(std::mem::take(&mut self.writers));

        let mut totals = CountTotals {
            observations: self.observations,
            invalid_windows: self.invalid_windows,
            temporary_bytes: 0,
        };
        for bucket in 0..self.options.buckets {
            let path = self.run_dir.path().join(format!("bucket-{bucket:05}.obs"));
            totals.temporary_bytes += path.metadata().map(|m| m.len()).unwrap_or(0);
        }
        let worker_limit = (count_file_budget() / (MAX_MERGE_INPUTS + 1)).max(1);
        let workers = self
            .options
            .threads
            .min(self.options.buckets)
            .min(worker_limit);
        if workers == 1 {
            for bucket in 0..self.options.buckets {
                let path = self.run_dir.path().join(format!("bucket-{bucket:05}.obs"));
                let entries = finish_bucket(&self.options, self.run_dir.path(), &path, bucket)?;
                visit(&entries);
            }
        } else {
            let next_bucket = AtomicUsize::new(0);
            thread::scope(|scope| -> Result<()> {
                // Bound completed buckets waiting on a slower visitor.
                let (sender, receiver) = mpsc::sync_channel(workers);
                for _ in 0..workers {
                    let sender = sender.clone();
                    let options = &self.options;
                    let run_dir = self.run_dir.path();
                    let next_bucket = &next_bucket;
                    scope.spawn(move || loop {
                        let bucket = next_bucket.fetch_add(1, Ordering::Relaxed);
                        if bucket >= options.buckets {
                            break;
                        }
                        let path = run_dir.join(format!("bucket-{bucket:05}.obs"));
                        let result = finish_bucket(options, run_dir, &path, bucket);
                        if sender.send(result).is_err() {
                            break;
                        }
                    });
                }
                drop(sender);
                for _ in 0..self.options.buckets {
                    let entries = receiver
                        .recv()
                        .map_err(|_| anyhow::anyhow!("v2 bucket worker stopped unexpectedly"))??;
                    visit(&entries);
                }
                Ok(())
            })?;
        }
        if !self.options.keep_temps {
            self.run_dir
                .close()
                .context("failed to remove v2 count directory")?;
        }
        Ok(totals)
    }
}

// Each retained key belongs to one bucket, so its order is unambiguous.
// Partition in place before sorting disjoint ranges without a merge buffer.
fn sort_spectrum(entries: &mut [KmerCount], threads: usize) {
    let workers = threads.min(entries.len() / (128 * 1024));
    if workers < 2 {
        entries.sort_unstable_by_key(|entry| entry.bits);
        return;
    }
    let left_threads = workers / 2;
    let mid = entries.len() / workers * left_threads;
    let (left, _, right) = entries.select_nth_unstable_by_key(mid, |entry| entry.bits);
    thread::scope(|scope| {
        scope.spawn(move || sort_spectrum(left, left_threads));
        sort_spectrum(right, workers - left_threads);
    });
}

/// Merge two sorted spectra, summing the small number of keys that may occur
/// in both inputs. Observation counters and temporary-byte accounting are
/// retained for auditable sparse-recount reports.
pub fn merge_spectra(mut left: Spectrum, right: Spectrum) -> Spectrum {
    let mut merged = Vec::with_capacity(left.entries.len() + right.entries.len());
    let mut left_iter = std::mem::take(&mut left.entries).into_iter().peekable();
    let mut right_iter = right.entries.into_iter().peekable();
    while left_iter.peek().is_some() || right_iter.peek().is_some() {
        match (left_iter.peek(), right_iter.peek()) {
            (Some(left_entry), Some(right_entry)) if left_entry.bits == right_entry.bits => {
                let left_entry = left_iter.next().unwrap();
                let right_entry = right_iter.next().unwrap();
                merged.push(KmerCount {
                    bits: left_entry.bits,
                    count: left_entry.count.saturating_add(right_entry.count),
                    quality_sum: left_entry
                        .quality_sum
                        .saturating_add(right_entry.quality_sum),
                    anchor_count: left_entry
                        .anchor_count
                        .saturating_add(right_entry.anchor_count),
                });
            }
            (Some(left_entry), Some(right_entry)) if left_entry.bits < right_entry.bits => {
                merged.push(left_iter.next().unwrap());
            }
            (Some(_), Some(_)) => merged.push(right_iter.next().unwrap()),
            (Some(_), None) => merged.push(left_iter.next().unwrap()),
            (None, Some(_)) => merged.push(right_iter.next().unwrap()),
            (None, None) => break,
        }
    }
    Spectrum {
        entries: merged,
        observations: left.observations,
        invalid_windows: left.invalid_windows,
        temporary_bytes: left.temporary_bytes.saturating_add(right.temporary_bytes),
    }
}

fn finish_bucket(
    options: &CountOptions,
    run_dir: &Path,
    path: &Path,
    bucket: usize,
) -> Result<Vec<KmerCount>> {
    if options.k <= 28 {
        return finish_compact_narrow_bucket(options, run_dir, path, bucket);
    }
    if options.k <= 32 {
        return finish_narrow_bucket(options, run_dir, path, bucket);
    }
    let mut reader = BufReader::new(File::open(path)?);
    let mut chunks = Vec::new();
    loop {
        let mut observations = Vec::with_capacity(options.max_records_in_memory);
        for _ in 0..options.max_records_in_memory {
            match read_observation(&mut reader, false)? {
                Some(value) => observations.push(value),
                None => break,
            }
        }
        if observations.is_empty() {
            break;
        }
        observations.sort_unstable_by_key(|value| value.0);
        let chunk = run_dir.join(format!("bucket-{bucket:05}-chunk-{:05}.agg", chunks.len()));
        write_aggregated_chunk(&chunk, &observations)?;
        chunks.push(chunk);
    }
    drop(reader);
    finish_chunks(chunks, options)
}

fn uses_short_observations(options: &CountOptions) -> bool {
    // 24 two-bit bases and the full evidence byte fit in seven bytes.
    // Kept files retain their existing eight-byte format.
    options.k <= 24 && !options.keep_temps
}

fn finish_compact_narrow_bucket(
    options: &CountOptions,
    run_dir: &Path,
    path: &Path,
    bucket: usize,
) -> Result<Vec<KmerCount>> {
    if uses_short_observations(options) {
        finish_compact_bucket_width::<SHORT_OBSERVATION_BYTES>(options, run_dir, path, bucket)
    } else {
        finish_compact_bucket_width::<COMPACT_OBSERVATION_BYTES>(options, run_dir, path, bucket)
    }
}

fn finish_compact_bucket_width<const WIDTH: usize>(
    options: &CountOptions,
    run_dir: &Path,
    path: &Path,
    bucket: usize,
) -> Result<Vec<KmerCount>> {
    let mut reader = BufReader::new(File::open(path)?);
    let chunk_capacity = if options.keep_temps {
        options.max_records_in_memory
    } else {
        // The counter closed this regular observation file before finishing.
        // Size only bounds allocation; framed reads still reject truncation.
        let records = reader.get_ref().metadata()?.len() / WIDTH as u64;
        usize::try_from(records)
            .unwrap_or(options.max_records_in_memory)
            .min(options.max_records_in_memory)
    };
    let mut chunks = Vec::new();
    loop {
        let mut observations = Vec::<u64>::with_capacity(chunk_capacity);
        read_compact_observation_batch::<WIDTH>(
            &mut reader,
            &mut observations,
            options.max_records_in_memory,
        )?;
        if observations.is_empty() {
            break;
        }
        observations.sort_unstable();
        if chunks.is_empty()
            && !options.keep_temps
            && observations.capacity() < options.max_records_in_memory
            && reader.fill_buf()?.is_empty()
        {
            if let Some(output) = collect_compact_bucket_within_budget(
                &observations,
                observations.capacity(),
                options,
            ) {
                return Ok(output);
            }
        }
        let chunk = run_dir.join(format!("bucket-{bucket:05}-chunk-{:05}.agg", chunks.len()));
        write_aggregated_compact_chunk(&chunk, &observations)?;
        chunks.push(chunk);
    }
    drop(reader);
    finish_chunks(chunks, options)
}

/// Keep the input allocation and exact output request inside the original
/// observation-chunk byte budget. Full chunks skip the counting pass entirely;
/// sparse slack also stops counting as soon as the output cannot fit.
fn collect_compact_bucket_within_budget(
    observations: &[u64],
    input_capacity: usize,
    options: &CountOptions,
) -> Option<Vec<KmerCount>> {
    let budget = options
        .max_records_in_memory
        .checked_mul(size_of::<u64>())?;
    let input_bytes = input_capacity.checked_mul(size_of::<u64>())?;
    let max_output_entries = budget.checked_sub(input_bytes)? / size_of::<KmerCount>();
    if max_output_entries == 0 {
        return None;
    }
    let retained = count_retained_compact_entries(observations, options, max_output_entries)?;
    let mut output = Vec::with_capacity(retained);
    // Vec may report extra allocator capacity; do not use it to grow the
    // fastpath beyond the checked logical budget.
    if output.capacity() > max_output_entries {
        return None;
    }
    visit_retained_compact_entries(observations, options, |entry| {
        output.push(entry);
        true
    });
    Some(output)
}

/// Count only enough retained groups to establish that the output fits. Most
/// groups need only their length: evidence matters only for the rescue branch.
fn count_retained_compact_entries(
    observations: &[u64],
    options: &CountOptions,
    limit: usize,
) -> Option<usize> {
    let mut retained = 0_usize;
    let mut index = 0;
    while index < observations.len() {
        let start = index;
        let bits = observations[index] >> 8;
        index += 1;
        while index < observations.len() && observations[index] >> 8 == bits {
            index += 1;
        }
        let count = (index - start).min(u32::MAX as usize) as u32;
        let keep = if count >= options.min_count {
            true
        } else if count < options.rescue_min_count {
            false
        } else {
            let mut quality_sum = 0_u64;
            let mut anchor_count = 0_u32;
            for observation in &observations[start..index] {
                let (quality, anchored) = decode_observation_evidence((observation & 0xff) as u8);
                quality_sum = quality_sum.saturating_add(quality as u64);
                anchor_count = anchor_count.saturating_add(anchored as u32);
            }
            quality_sum as f64 / count.max(1) as f64 >= options.rescue_min_mean_quality as f64
                && anchor_count >= options.rescue_min_anchor_count
        };
        if keep {
            retained += 1;
            if retained > limit {
                return None;
            }
        }
    }
    Some(retained)
}

fn visit_retained_compact_entries(
    observations: &[u64],
    options: &CountOptions,
    mut visit: impl FnMut(KmerCount) -> bool,
) -> bool {
    let mut index = 0;
    while index < observations.len() {
        let bits = observations[index] >> 8;
        let mut count = 0_u32;
        let mut quality_sum = 0_u64;
        let mut anchor_count = 0_u32;
        while index < observations.len() && observations[index] >> 8 == bits {
            count = count.saturating_add(1);
            let (quality, anchored) =
                decode_observation_evidence((observations[index] & 0xff) as u8);
            quality_sum = quality_sum.saturating_add(quality as u64);
            anchor_count = anchor_count.saturating_add(anchored as u32);
            index += 1;
        }
        let mean_quality = quality_sum as f64 / count.max(1) as f64;
        if count >= options.min_count
            || (count >= options.rescue_min_count
                && mean_quality >= options.rescue_min_mean_quality as f64
                && anchor_count >= options.rescue_min_anchor_count)
        {
            if !visit(KmerCount {
                bits: bits as u128,
                count,
                quality_sum,
                anchor_count,
            }) {
                return false;
            }
        }
    }
    true
}

fn read_compact_observation_batch<const WIDTH: usize>(
    reader: &mut impl BufRead,
    output: &mut Vec<u64>,
    limit: usize,
) -> Result<()> {
    while output.len() < limit {
        let available = reader.fill_buf()?;
        if available.is_empty() {
            break;
        }
        let complete = (available.len() / WIDTH).min(limit - output.len());
        if complete == 0 {
            // The next record can cross a buffer boundary. Framed reading
            // also distinguishes a truncated final record from normal EOF.
            match read_compact_observation::<WIDTH>(reader)? {
                Some(value) => output.push(value),
                None => break,
            }
            continue;
        }
        let bytes = complete * WIDTH;
        for record in available[..bytes].chunks_exact(WIDTH) {
            let mut decoded = [0_u8; COMPACT_OBSERVATION_BYTES];
            decoded[..WIDTH].copy_from_slice(record);
            output.push(u64::from_le_bytes(decoded));
        }
        reader.consume(bytes);
    }
    Ok(())
}

fn read_compact_observation<const WIDTH: usize>(reader: &mut impl Read) -> Result<Option<u64>> {
    let mut bytes = [0_u8; COMPACT_OBSERVATION_BYTES];
    let mut filled = 0;
    while filled < WIDTH {
        let count = reader.read(&mut bytes[filled..WIDTH])?;
        if count == 0 {
            if filled == 0 {
                return Ok(None);
            }
            bail!("truncated compact k-mer observation record");
        }
        filled += count;
    }
    Ok(Some(u64::from_le_bytes(bytes)))
}

fn write_aggregated_compact_chunk(path: &Path, observations: &[u64]) -> Result<()> {
    let mut writer = BufWriter::new(File::create(path)?);
    let mut index = 0;
    while index < observations.len() {
        let bits = observations[index] >> 8;
        let mut count = 0_u32;
        let mut quality_sum = 0_u64;
        let mut anchor_count = 0_u32;
        while index < observations.len() && observations[index] >> 8 == bits {
            count = count.saturating_add(1);
            let (quality, anchored) =
                decode_observation_evidence((observations[index] & 0xff) as u8);
            quality_sum = quality_sum.saturating_add(quality as u64);
            anchor_count = anchor_count.saturating_add(anchored as u32);
            index += 1;
        }
        write_aggregate(
            &mut writer,
            KmerCount {
                bits: bits as u128,
                count,
                quality_sum,
                anchor_count,
            },
        )?;
    }
    writer.flush()?;
    Ok(())
}

fn finish_narrow_bucket(
    options: &CountOptions,
    run_dir: &Path,
    path: &Path,
    bucket: usize,
) -> Result<Vec<KmerCount>> {
    let mut reader = BufReader::new(File::open(path)?);
    let mut chunks = Vec::new();
    loop {
        let mut observations = Vec::<u128>::with_capacity(options.max_records_in_memory);
        for _ in 0..options.max_records_in_memory {
            match read_narrow_observation(&mut reader)? {
                Some((bits, quality)) => observations.push(((bits as u128) << 8) | quality as u128),
                None => break,
            }
        }
        if observations.is_empty() {
            break;
        }
        observations.sort_unstable();
        let chunk = run_dir.join(format!("bucket-{bucket:05}-chunk-{:05}.agg", chunks.len()));
        write_aggregated_narrow_chunk(&chunk, &observations)?;
        chunks.push(chunk);
    }
    drop(reader);
    finish_chunks(chunks, options)
}

fn read_narrow_observation(reader: &mut impl Read) -> Result<Option<(u64, u8)>> {
    let mut bytes = [0_u8; NARROW_OBSERVATION_BYTES];
    let mut filled = 0;
    while filled < bytes.len() {
        let count = reader.read(&mut bytes[filled..])?;
        if count == 0 {
            if filled == 0 {
                return Ok(None);
            }
            bail!("truncated narrow k-mer observation record");
        }
        filled += count;
    }
    Ok(Some((
        u64::from_le_bytes(bytes[..8].try_into().unwrap()),
        bytes[8],
    )))
}

fn write_aggregated_narrow_chunk(path: &Path, observations: &[u128]) -> Result<()> {
    let mut writer = BufWriter::new(File::create(path)?);
    let mut index = 0;
    while index < observations.len() {
        let bits = observations[index] >> 8;
        let mut count = 0_u32;
        let mut quality_sum = 0_u64;
        let mut anchor_count = 0_u32;
        while index < observations.len() && observations[index] >> 8 == bits {
            count = count.saturating_add(1);
            let (quality, anchored) =
                decode_observation_evidence((observations[index] & 0xff) as u8);
            quality_sum = quality_sum.saturating_add(quality as u64);
            anchor_count = anchor_count.saturating_add(anchored as u32);
            index += 1;
        }
        write_aggregate(
            &mut writer,
            KmerCount {
                bits,
                count,
                quality_sum,
                anchor_count,
            },
        )?;
    }
    writer.flush()?;
    Ok(())
}

fn read_observation(reader: &mut impl Read, narrow: bool) -> Result<Option<(u128, u8)>> {
    let mut bytes = [0_u8; WIDE_OBSERVATION_BYTES];
    let record_bytes = if narrow {
        NARROW_OBSERVATION_BYTES
    } else {
        WIDE_OBSERVATION_BYTES
    };
    let mut filled = 0;
    while filled < record_bytes {
        let count = reader.read(&mut bytes[filled..record_bytes])?;
        if count == 0 {
            if filled == 0 {
                return Ok(None);
            }
            bail!("truncated k-mer observation record");
        }
        filled += count;
    }
    if narrow {
        let bits = u64::from_le_bytes(bytes[..8].try_into().unwrap()) as u128;
        Ok(Some((bits, bytes[8])))
    } else {
        let bits = u128::from_le_bytes(bytes[..16].try_into().unwrap());
        Ok(Some((bits, bytes[16])))
    }
}

fn write_aggregated_chunk(path: &Path, observations: &[(u128, u8)]) -> Result<()> {
    let mut writer = BufWriter::new(File::create(path)?);
    let mut index = 0;
    while index < observations.len() {
        let bits = observations[index].0;
        let mut count = 0_u32;
        let mut quality_sum = 0_u64;
        let mut anchor_count = 0_u32;
        while index < observations.len() && observations[index].0 == bits {
            count = count.saturating_add(1);
            let (quality, anchored) = decode_observation_evidence(observations[index].1);
            quality_sum = quality_sum.saturating_add(quality as u64);
            anchor_count = anchor_count.saturating_add(anchored as u32);
            index += 1;
        }
        write_aggregate(
            &mut writer,
            KmerCount {
                bits,
                count,
                quality_sum,
                anchor_count,
            },
        )?;
    }
    writer.flush()?;
    Ok(())
}

fn finish_chunks(mut paths: Vec<PathBuf>, options: &CountOptions) -> Result<Vec<KmerCount>> {
    // Limit concurrently open inputs per bucket even for very small memory budgets.
    let fan_in = count_file_budget()
        .saturating_sub(1)
        .clamp(2, MAX_MERGE_INPUTS);
    let mut pass = 0;
    while paths.len() > fan_in {
        let mut merged = Vec::with_capacity(paths.len().div_ceil(fan_in));
        for group in paths.chunks(fan_in) {
            if group.len() == 1 {
                merged.push(group[0].clone());
                continue;
            }
            let path = group[0].with_extension(format!("pass-{pass}.agg"));
            let mut writer = BufWriter::new(File::create(&path)?);
            merge_chunks(group, |entry| write_aggregate(&mut writer, entry))?;
            writer.flush()?;
            if !options.keep_temps {
                for input in group {
                    remove_file(input)?;
                }
            }
            merged.push(path);
        }
        paths = merged;
        pass += 1;
    }

    let mut output = Vec::new();
    merge_chunks(&paths, |entry| {
        if entry.count >= options.min_count
            || (entry.count >= options.rescue_min_count
                && entry.mean_quality() >= options.rescue_min_mean_quality as f64
                && entry.anchor_count >= options.rescue_min_anchor_count)
        {
            output.push(entry);
        }
        Ok(())
    })?;
    if !options.keep_temps {
        for path in paths {
            remove_file(path)?;
        }
    }
    Ok(output)
}

fn merge_chunks(paths: &[PathBuf], mut emit: impl FnMut(KmerCount) -> Result<()>) -> Result<()> {
    let mut readers = paths
        .iter()
        .map(|path| File::open(path).map(BufReader::new))
        .collect::<std::io::Result<Vec<_>>>()?;
    let mut heap: BinaryHeap<Reverse<(u128, usize, u32, u64, u32)>> = BinaryHeap::new();
    for (index, reader) in readers.iter_mut().enumerate() {
        if let Some(entry) = read_aggregate(reader)? {
            heap.push(Reverse((
                entry.bits,
                index,
                entry.count,
                entry.quality_sum,
                entry.anchor_count,
            )));
        }
    }
    while let Some(Reverse((bits, reader_index, count, quality_sum, anchor_count))) = heap.pop() {
        let mut total_count = count;
        let mut total_quality = quality_sum;
        let mut total_anchor_count = anchor_count;
        if let Some(next) = read_aggregate(&mut readers[reader_index])? {
            heap.push(Reverse((
                next.bits,
                reader_index,
                next.count,
                next.quality_sum,
                next.anchor_count,
            )));
        }
        while heap.peek().is_some_and(|Reverse((next, ..))| *next == bits) {
            let Reverse((_, next_reader, next_count, next_quality, next_anchor_count)) =
                heap.pop().unwrap();
            total_count = total_count.saturating_add(next_count);
            total_quality = total_quality.saturating_add(next_quality);
            total_anchor_count = total_anchor_count.saturating_add(next_anchor_count);
            if let Some(next) = read_aggregate(&mut readers[next_reader])? {
                heap.push(Reverse((
                    next.bits,
                    next_reader,
                    next.count,
                    next.quality_sum,
                    next.anchor_count,
                )));
            }
        }
        emit(KmerCount {
            bits,
            count: total_count,
            quality_sum: total_quality,
            anchor_count: total_anchor_count,
        })?;
    }
    Ok(())
}

fn write_aggregate(writer: &mut impl Write, entry: KmerCount) -> Result<()> {
    writer.write_all(&entry.bits.to_le_bytes())?;
    writer.write_all(&entry.count.to_le_bytes())?;
    writer.write_all(&entry.quality_sum.to_le_bytes())?;
    writer.write_all(&entry.anchor_count.to_le_bytes())?;
    Ok(())
}

fn read_aggregate(reader: &mut impl Read) -> Result<Option<KmerCount>> {
    let mut bytes = [0_u8; AGGREGATE_BYTES];
    let mut filled = 0;
    while filled < bytes.len() {
        let count = reader.read(&mut bytes[filled..])?;
        if count == 0 {
            if filled == 0 {
                return Ok(None);
            }
            bail!("truncated aggregate k-mer record");
        }
        filled += count;
    }
    let bits = u128::from_le_bytes(bytes[..16].try_into().unwrap());
    let count = u32::from_le_bytes(bytes[16..20].try_into().unwrap());
    let quality_sum = u64::from_le_bytes(bytes[20..28].try_into().unwrap());
    let anchor_count = u32::from_le_bytes(bytes[28..32].try_into().unwrap());
    Ok(Some(KmerCount {
        bits,
        count,
        quality_sum,
        anchor_count,
    }))
}

fn decode_observation_evidence(raw: u8) -> (u8, bool) {
    (
        (raw & !ANCHOR_EVIDENCE_TAG).min(60),
        raw & ANCHOR_EVIDENCE_TAG != 0,
    )
}

pub fn validate_k(k: usize) -> Result<()> {
    if !(3..=MAX_K).contains(&k) {
        bail!("k must be between 3 and {MAX_K}, got {k}");
    }
    Ok(())
}

// A table avoids a branch on the identity of each base in the read scans.
#[inline]
pub fn encode_base(base: u8) -> Option<u8> {
    const ENCODING: [u8; 256] = {
        let mut codes = [u8::MAX; 256];
        let mut i = 0;
        while i < 256 {
            codes[i] = match i as u8 {
                b'A' | b'a' => 0,
                b'C' | b'c' => 1,
                b'G' | b'g' => 2,
                b'T' | b't' | b'U' | b'u' => 3,
                _ => u8::MAX,
            };
            i += 1;
        }
        codes
    };
    let code = ENCODING[base as usize];
    (code != u8::MAX).then_some(code)
}

pub fn decode_base(base: u8) -> u8 {
    b"ACGT"[(base & 3) as usize]
}

pub fn bit_mask(k: usize) -> u128 {
    (1_u128 << (2 * k)) - 1
}

#[inline]
pub fn reverse_complement_bits(mut bits: u128, k: usize) -> u128 {
    if k == 0 {
        return 0;
    }
    if k <= 64 {
        // Reverse all bits, restore each two-bit base's bit order, complement
        // A<->T / C<->G, then retain exactly the requested low-k input bases.
        // Graph traversal calls this for every candidate successor; a loop
        // over k used to repeat the same bit permutation at each lookup.
        const EVEN_BITS: u128 = 0x5555_5555_5555_5555_5555_5555_5555_5555;
        let reversed = bits.reverse_bits();
        let bases = ((reversed & EVEN_BITS) << 1) | ((reversed >> 1) & EVEN_BITS);
        return (!bases) >> (128 - 2 * k);
    }
    // Preserve the existing public function's behavior for lengths beyond
    // one encoded word, even though validated assembler k is at most 63.
    let mut reverse = 0_u128;
    for _ in 0..k {
        reverse = (reverse << 2) | ((bits as u8 & 3) ^ 3) as u128;
        bits >>= 2;
    }
    reverse
}

pub fn canonical_bits(bits: u128, k: usize) -> Canonical {
    let reverse = reverse_complement_bits(bits, k);
    if bits <= reverse {
        Canonical {
            bits,
            forward: true,
        }
    } else {
        Canonical {
            bits: reverse,
            forward: false,
        }
    }
}

pub fn encode_kmer(seq: &[u8]) -> Option<u128> {
    let mut bits = 0_u128;
    for &base in seq {
        bits = (bits << 2) | encode_base(base)? as u128;
    }
    Some(bits)
}

pub fn decode_kmer(mut bits: u128, k: usize) -> Vec<u8> {
    let mut seq = vec![b'A'; k];
    for index in (0..k).rev() {
        seq[index] = decode_base(bits as u8);
        bits >>= 2;
    }
    seq
}

pub fn reverse_complement_sequence(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&base| match base {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' | b'U' | b'u' => b'A',
            _ => b'N',
        })
        .collect()
}

// One pass supplies both the correction windows and the canonical scanner.
// Use a single machine word per strand whenever the entire k-mer fits.
fn for_each_strand_pair(seq: &[u8], k: usize, mut visit: impl FnMut(usize, u128, u128)) {
    if k == 0 || seq.len() < k || k > MAX_K {
        return;
    }
    let shift = 2 * (k - 1);
    macro_rules! scan {
        ($word:ty) => {{
            let mask = bit_mask(k) as $word;
            let mut forward: $word = 0;
            let mut reverse: $word = 0;
            let mut valid = 0;
            for (index, &raw) in seq.iter().enumerate() {
                let Some(base) = encode_base(raw) else {
                    forward = 0;
                    reverse = 0;
                    valid = 0;
                    continue;
                };
                forward = ((forward << 2) | base as $word) & mask;
                reverse = (reverse >> 2) | (((base ^ 3) as $word) << shift);
                valid += 1;
                if valid >= k {
                    visit(index + 1 - k, forward as u128, reverse as u128);
                }
            }
        }};
    }
    if k <= 32 {
        scan!(u64);
    } else {
        scan!(u128);
    }
}

pub fn for_each_canonical_kmer<F>(seq: &[u8], k: usize, mut visit: F)
where
    F: FnMut(usize, Canonical),
{
    for_each_strand_pair(seq, k, |start, forward, reverse| {
        visit(
            start,
            Canonical {
                bits: forward.min(reverse),
                forward: forward <= reverse,
            },
        );
    });
}

#[inline]
fn bucket_index(bits: u128, buckets: usize) -> usize {
    let hash = hash_bits(bits);
    if buckets.is_power_of_two() {
        hash & (buckets - 1)
    } else {
        hash % buckets
    }
}

#[cfg(test)]
mod tests {
    use std::{collections::BTreeSet, fs};

    use super::*;

    #[test]
    fn word_reverse_complement_matches_scalar_for_every_width_and_high_bits() {
        fn reference(mut bits: u128, k: usize) -> u128 {
            let mut result = 0;
            for _ in 0..k {
                result = (result << 2) | ((bits & 3) ^ 3);
                bits >>= 2;
            }
            result
        }
        let mut state = 0x5a69_3f27_c813_4b1f_708d_e24b_52b9_168du128;
        for k in (0..=64).chain([65, 93, 129]) {
            for _ in 0..512 {
                state ^= state << 13;
                state ^= state >> 17;
                state ^= state << 43;
                for bits in [state, 0, u128::MAX] {
                    assert_eq!(
                        reverse_complement_bits(bits, k),
                        reference(bits, k),
                        "k={k}"
                    );
                    if (1..64).contains(&k) {
                        assert_eq!(
                            reverse_complement_bits(reverse_complement_bits(bits, k), k),
                            bits & bit_mask(k)
                        );
                    }
                }
            }
        }
    }

    fn exact_set_from_sequences(k: usize, sequences: &[&[u8]]) -> ExactKmerSet {
        let entries = sequences
            .iter()
            .flat_map(|sequence| sequence.windows(k))
            .filter_map(encode_kmer)
            .map(|bits| canonical_bits(bits, k).bits)
            .collect::<BTreeSet<_>>()
            .into_iter()
            .map(|bits| KmerCount {
                bits,
                count: 5,
                quality_sum: 200,
                anchor_count: 0,
            })
            .collect();
        ExactKmerSet::from_spectrum(
            &Spectrum {
                entries,
                ..Spectrum::default()
            },
            k,
        )
        .unwrap()
    }

    fn exact_set_from_window_starts(sequence: &[u8], k: usize, starts: &[usize]) -> ExactKmerSet {
        let windows = starts
            .iter()
            .map(|&start| &sequence[start..start + k])
            .collect::<Vec<_>>();
        exact_set_from_sequences(k, &windows)
    }

    fn correct_isolated_substitutions_reference(
        seq: &[u8],
        solid: &ExactKmerSet,
        min_gain: usize,
        min_solid_windows: usize,
    ) -> (Vec<u8>, usize) {
        let k = solid.k();
        if seq.len() < k || min_gain == 0 || min_solid_windows == 0 {
            return (seq.to_vec(), 0);
        }
        let window_count = seq.len() - k + 1;
        let mask = bit_mask(k);
        let mut windows = vec![None; window_count];
        let mut forward = 0_u128;
        let mut reverse = 0_u128;
        let mut valid = 0_usize;
        for (index, &raw) in seq.iter().enumerate() {
            let Some(base) = encode_base(raw) else {
                forward = 0;
                reverse = 0;
                valid = 0;
                continue;
            };
            forward = ((forward << 2) | base as u128) & mask;
            reverse = (reverse >> 2) | (((base ^ 3) as u128) << (2 * (k - 1)));
            valid += 1;
            if valid >= k {
                windows[index + 1 - k] = Some((forward, reverse));
            }
        }
        let mut coverage_delta = vec![0_i32; seq.len() + 1];
        for (start, value) in windows.iter().enumerate() {
            if value.is_some_and(|(forward, reverse)| solid.contains(forward.min(reverse))) {
                coverage_delta[start] += 1;
                coverage_delta[start + k] -= 1;
            }
        }
        let mut coverage = vec![0_usize; seq.len()];
        let mut active = 0_i32;
        for (index, value) in coverage.iter_mut().enumerate() {
            active += coverage_delta[index];
            *value = active.max(0) as usize;
        }
        let mut corrections = Vec::<(usize, u8)>::new();
        for position in 0..seq.len() {
            if coverage[position] >= min_solid_windows {
                continue;
            }
            let Some(original) = encode_base(seq[position]) else {
                continue;
            };
            let first_start = position.saturating_add(1).saturating_sub(k);
            let last_start = position.min(window_count - 1);
            let original_score = coverage[position];
            let mut ranked = Vec::with_capacity(3);
            for alternative in 0_u8..4 {
                if alternative == original {
                    continue;
                }
                let mut score = 0_usize;
                for (relative_start, value) in windows[first_start..=last_start].iter().enumerate()
                {
                    let start = first_start + relative_start;
                    let Some((window, reverse_window)) = *value else {
                        continue;
                    };
                    let offset = position - start;
                    let shift = 2 * (k - 1 - offset);
                    let substituted =
                        (window & !(3_u128 << shift)) | ((alternative as u128) << shift);
                    let reverse_shift = 2 * offset;
                    let reverse_substituted = (reverse_window & !(3_u128 << reverse_shift))
                        | (((alternative ^ 3) as u128) << reverse_shift);
                    score += usize::from(solid.contains(substituted.min(reverse_substituted)));
                }
                ranked.push((score, alternative));
            }
            ranked.sort_unstable_by(|left, right| right.0.cmp(&left.0).then(left.1.cmp(&right.1)));
            let Some(&(best_score, best_base)) = ranked.first() else {
                continue;
            };
            let runner_up = ranked.get(1).map(|value| value.0).unwrap_or(0);
            if best_score >= min_solid_windows
                && best_score >= original_score.saturating_add(min_gain)
                && best_score > runner_up
            {
                corrections.push((position, decode_base(best_base)));
            }
        }
        let mut corrected = seq.to_vec();
        for &(position, base) in &corrections {
            corrected[position] = base;
        }
        (corrected, corrections.len())
    }

    fn two_anchor_window_evidence_reference(
        seq: &[u8],
        solid: &ExactKmerSet,
        rescue_quality: u8,
        max_weak_run: usize,
    ) -> (Vec<u8>, Vec<bool>, usize) {
        let k = solid.k();
        if seq.len() < k {
            return (Vec::new(), Vec::new(), 0);
        }
        let mut is_solid = vec![false; seq.len() - k + 1];
        for_each_canonical_kmer(seq, k, |start, kmer| {
            is_solid[start] = solid.contains(kmer.bits);
        });
        let mut left = vec![None; is_solid.len()];
        let mut last = None;
        for (index, &value) in is_solid.iter().enumerate() {
            left[index] = last;
            if value {
                last = Some(index);
            }
        }
        let mut right = vec![None; is_solid.len()];
        last = None;
        for index in (0..is_solid.len()).rev() {
            right[index] = last;
            if is_solid[index] {
                last = Some(index);
            }
        }
        let mut qualities = vec![0_u8; is_solid.len()];
        let mut anchored = vec![false; is_solid.len()];
        let mut rescued = 0;
        for index in 0..is_solid.len() {
            if is_solid[index] {
                qualities[index] = rescue_quality.min(60);
                continue;
            }
            if let (Some(left), Some(right)) = (left[index], right[index]) {
                if right.saturating_sub(left + 1) <= max_weak_run {
                    qualities[index] = rescue_quality.min(60);
                    anchored[index] = true;
                    rescued += 1;
                }
            }
        }
        (qualities, anchored, rescued)
    }

    #[test]
    fn wide_kmer_roundtrip_and_canonicalization() {
        let seq = b"ACGTTGCAACGTTGCAACGTTGCAACGTTGCAACGTTGCAA";
        let bits = encode_kmer(seq).unwrap();
        assert_eq!(decode_kmer(bits, seq.len()), seq);
        let canonical = canonical_bits(bits, seq.len());
        let reverse = encode_kmer(&reverse_complement_sequence(seq)).unwrap();
        assert_eq!(canonical.bits, bits.min(reverse));
    }

    #[test]
    fn external_merge_applies_the_support_floor_only_after_all_passes() {
        let dir = tempfile::tempdir().unwrap();
        let mut paths = Vec::new();
        for i in 0..70 {
            let path = dir.path().join(format!("chunk-{i}.agg"));
            write_aggregate(
                &mut File::create(&path).unwrap(),
                KmerCount {
                    bits: 13,
                    count: 1,
                    quality_sum: 35,
                    anchor_count: 1,
                },
            )
            .unwrap();
            paths.push(path);
        }
        let options = CountOptions {
            min_count: 100,
            rescue_min_count: 70,
            rescue_min_mean_quality: 35,
            rescue_min_anchor_count: 70,
            ..Default::default()
        };
        assert_eq!(
            finish_chunks(paths, &options).unwrap(),
            [KmerCount {
                bits: 13,
                count: 70,
                quality_sum: 2450,
                anchor_count: 70,
            }]
        );
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 0);
    }

    #[test]
    fn exact_bucket_counter_merges_chunks_and_quality() {
        let root = std::env::temp_dir().join(format!("mintx-kmer-test-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        let mut expected = None;
        for threads in [1, 2] {
            let mut counter = ExactBucketCounter::new(CountOptions {
                k: 3,
                buckets: 2,
                max_records_in_memory: 2,
                min_count: 2,
                rescue_min_count: 2,
                rescue_min_mean_quality: 30,
                rescue_min_anchor_count: 0,
                work_dir: root.join(format!("threads-{threads}")),
                keep_temps: false,
                threads,
            })
            .unwrap();
            counter.ingest(b"AAACAAAC", Some(b"IIIIIIII")).unwrap();
            let spectrum = counter.finish().unwrap();
            assert_eq!(spectrum.entries.capacity(), spectrum.entries.len());
            assert_eq!(spectrum.observations, 6);
            assert_eq!(spectrum.invalid_windows, 0);
            if let Some(previous) = &expected {
                assert_eq!(&spectrum.entries, previous);
            } else {
                expected = Some(spectrum.entries.clone());
            }

            assert_eq!(spectrum.temporary_bytes, 6 * SHORT_OBSERVATION_BYTES as u64);
            let aaa = canonical_bits(encode_kmer(b"AAA").unwrap(), 3).bits;
            let entry = spectrum.find(aaa).unwrap();
            assert_eq!(entry.count, 2);
            assert_eq!(entry.mean_quality(), 40.0);
        }
        let _ = fs::remove_dir_all(root);
    }

    #[test]
    fn low_count_rescue_can_require_independent_anchor_evidence() {
        let root =
            std::env::temp_dir().join(format!("mintx-kmer-anchor-test-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        let mut counter = ExactBucketCounter::new(CountOptions {
            k: 3,
            buckets: 2,
            max_records_in_memory: 2,
            min_count: 3,
            rescue_min_count: 2,
            rescue_min_mean_quality: 30,
            rescue_min_anchor_count: 1,
            work_dir: root.clone(),
            keep_temps: false,
            threads: 1,
        })
        .unwrap();
        counter
            .ingest_window_evidence(b"AAA", &[40], Some(&[true]))
            .unwrap();
        counter
            .ingest_window_evidence(b"AAA", &[40], Some(&[false]))
            .unwrap();
        counter
            .ingest_window_evidence(b"CCC", &[40], Some(&[false]))
            .unwrap();
        counter
            .ingest_window_evidence(b"CCC", &[40], Some(&[false]))
            .unwrap();
        let spectrum = counter.finish().unwrap();
        let aaa = canonical_bits(encode_kmer(b"AAA").unwrap(), 3).bits;
        let ccc = canonical_bits(encode_kmer(b"CCC").unwrap(), 3).bits;
        let entry = spectrum.find(aaa).unwrap();
        assert_eq!(entry.count, 2);
        assert_eq!(entry.anchor_count, 1);
        assert!(spectrum.find(ccc).is_none());
        let _ = fs::remove_dir_all(root);
    }

    #[test]
    fn spectrum_merge_preserves_order_and_sums_shared_evidence() {
        let left = Spectrum {
            entries: vec![
                KmerCount {
                    bits: 1,
                    count: 3,
                    quality_sum: 90,
                    anchor_count: 0,
                },
                KmerCount {
                    bits: 3,
                    count: 4,
                    quality_sum: 120,
                    anchor_count: 1,
                },
            ],
            observations: 10,
            temporary_bytes: 100,
            ..Spectrum::default()
        };
        let right = Spectrum {
            entries: vec![
                KmerCount {
                    bits: 2,
                    count: 2,
                    quality_sum: 60,
                    anchor_count: 1,
                },
                KmerCount {
                    bits: 3,
                    count: 2,
                    quality_sum: 60,
                    anchor_count: 2,
                },
            ],
            temporary_bytes: 50,
            ..Spectrum::default()
        };
        let merged = merge_spectra(left, right);
        assert_eq!(
            merged
                .entries
                .iter()
                .map(|entry| entry.bits)
                .collect::<Vec<_>>(),
            vec![1, 2, 3]
        );
        assert_eq!(merged.entries[2].count, 6);
        assert_eq!(merged.entries[2].quality_sum, 180);
        assert_eq!(merged.entries[2].anchor_count, 3);
        assert_eq!(merged.observations, 10);
        assert_eq!(merged.temporary_bytes, 150);
    }

    #[test]
    fn wide_counter_uses_wide_observation_records() {
        let root =
            std::env::temp_dir().join(format!("mintx-kmer-wide-test-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        let mut counter = ExactBucketCounter::new(CountOptions {
            k: 40,
            buckets: 2,
            max_records_in_memory: 2,
            min_count: 1,
            rescue_min_count: 1,
            rescue_min_mean_quality: 0,
            rescue_min_anchor_count: 0,
            work_dir: root.clone(),
            keep_temps: false,
            threads: 2,
        })
        .unwrap();
        let sequence = b"ACGTTGCAACGTTGCAACGTTGCAACGTTGCAACGTTGCAA";
        counter.ingest(sequence, None).unwrap();
        let spectrum = counter.finish().unwrap();
        let observations = (sequence.len() - 40 + 1) as u64;
        assert_eq!(spectrum.observations, observations);
        assert_eq!(
            spectrum.temporary_bytes,
            observations * WIDE_OBSERVATION_BYTES as u64
        );
        let _ = fs::remove_dir_all(root);
    }

    #[test]
    fn k29_counter_keeps_the_nine_byte_narrow_record() {
        let root =
            std::env::temp_dir().join(format!("mintx-kmer-narrow-test-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        let mut counter = ExactBucketCounter::new(CountOptions {
            k: 29,
            buckets: 2,
            max_records_in_memory: 2,
            min_count: 1,
            rescue_min_count: 1,
            rescue_min_mean_quality: 0,
            rescue_min_anchor_count: 0,
            work_dir: root.clone(),
            keep_temps: false,
            threads: 2,
        })
        .unwrap();
        let sequence = b"ACGTTGCAACGTTGCAACGTTGCAACGTTGCAA";
        counter.ingest(sequence, None).unwrap();
        let spectrum = counter.finish().unwrap();
        let observations = (sequence.len() - 29 + 1) as u64;
        assert_eq!(spectrum.observations, observations);
        assert_eq!(
            spectrum.temporary_bytes,
            observations * NARROW_OBSERVATION_BYTES as u64
        );
        let _ = fs::remove_dir_all(root);
    }

    #[test]
    fn encoding_accepts_only_dna_and_rna_bases_in_either_case() {
        for raw in 0..=u8::MAX {
            let expected = match raw.to_ascii_uppercase() {
                b'U' => Some(3),
                base => b"ACGT".iter().position(|&b| b == base).map(|i| i as u8),
            };
            assert_eq!(encode_base(raw), expected, "byte {raw}");
        }
    }

    #[test]
    fn rolling_scan_resets_on_invalid_bases() {
        let mut found = Vec::new();
        for_each_canonical_kmer(b"AAANCCC", 3, |pos, kmer| found.push((pos, kmer.bits)));
        assert_eq!(found.len(), 2);
        assert_eq!(found[0].0, 0);
        assert_eq!(found[1].0, 4);
    }

    #[test]
    fn rolling_canonical_matches_direct_encoding() {
        let mut seq = b"acgUuTN".to_vec();
        // A 32-base palindrome exercises the full-width mask and tie rule.
        seq.extend_from_slice(b"TTTTTTTTTTTTTTTTAAAAAAAAAAAAAAAA");
        seq.extend_from_slice(b"ACGTTGCAACCTGATCGTAGGCTAACGTTGCAACCTGATCGTAGGCTA");
        seq.extend_from_slice(b"\xffn");
        seq.extend_from_slice(&reverse_complement_sequence(&seq));
        for k in 1..=MAX_K {
            let mut expected = Vec::new();
            for (start, window) in seq.windows(k).enumerate() {
                if let Some(bits) = encode_kmer(window) {
                    let reverse = encode_kmer(&reverse_complement_sequence(window)).unwrap();
                    expected.push((start, bits, reverse));
                }
            }
            let mut strands = Vec::new();
            for_each_strand_pair(&seq, k, |p, f, r| strands.push((p, f, r)));
            assert_eq!(strands, expected, "strand pair at k={k}");
            let mut found = Vec::new();
            for_each_canonical_kmer(&seq, k, |position, canonical| {
                found.push((position, canonical));
            });
            assert_eq!(found.len(), expected.len());
            for ((position, canonical), (start, bits, _)) in found.into_iter().zip(expected) {
                assert_eq!(position, start);
                assert_eq!(canonical, canonical_bits(bits, k));
            }
        }
        for k in [0, MAX_K + 1, usize::MAX] {
            for_each_canonical_kmer(&seq, k, |_, _| panic!("invalid k={k}"));
        }
    }

    #[test]
    fn compact_exact_set_handles_zero_and_wide_keys() {
        for k in [3, 40] {
            let spectrum = Spectrum {
                entries: vec![
                    KmerCount {
                        bits: 0,
                        count: 3,
                        quality_sum: 120,
                        anchor_count: 0,
                    },
                    KmerCount {
                        bits: 17,
                        count: 3,
                        quality_sum: 120,
                        anchor_count: 0,
                    },
                ],
                ..Spectrum::default()
            };
            let set = ExactKmerSet::from_spectrum(&spectrum, k).unwrap();
            assert!(set.contains(0));
            assert!(set.contains(17));
            assert!(!set.contains(19));
        }
    }

    #[test]
    fn spectral_correction_repairs_an_isolated_substitution() {
        let truth = b"AACCGTTAGGCA";
        let entries = truth
            .windows(5)
            .map(|window| canonical_bits(encode_kmer(window).unwrap(), 5).bits)
            .collect::<std::collections::BTreeSet<_>>()
            .into_iter()
            .map(|bits| KmerCount {
                bits,
                count: 5,
                quality_sum: 200,
                anchor_count: 0,
            })
            .collect();
        let spectrum = Spectrum {
            entries,
            ..Spectrum::default()
        };
        let set = ExactKmerSet::from_spectrum(&spectrum, 5).unwrap();
        let mut erroneous = truth.to_vec();
        erroneous[6] = b'A';
        let (corrected, edits) = correct_isolated_substitutions(&erroneous, &set, 2, 2);
        assert_eq!(corrected, truth);
        assert_eq!(edits, 1);
    }

    #[test]
    fn correction_hot_path_matches_reference_across_k_and_edge_cases() {
        let truths: [&[u8]; 3] = [
            b"AACCGTTAGGCATCGATGCA",
            b"TTGCAACCTGATCGTAGGCT",
            b"ACGTACGTGCAATTCGACCA",
        ];
        for k in [3, 5] {
            let set = exact_set_from_sequences(k, &truths);
            let mut cases = truths
                .iter()
                .map(|truth| truth.to_vec())
                .collect::<Vec<_>>();
            cases.extend([
                b"NNNNNNNN".to_vec(),
                b"NAACCGTTAGGCATCGATGN".to_vec(),
                b"AA".to_vec(),
            ]);
            for truth in truths {
                for position in 0..truth.len() {
                    for &alternative in b"ACGTN" {
                        let mut sequence = truth.to_vec();
                        sequence[position] = alternative;
                        cases.push(sequence);
                    }
                }
                let mut multiple_changes = truth.to_vec();
                multiple_changes[0] = b'N';
                multiple_changes[truth.len() / 2] = b'A';
                multiple_changes[truth.len() - 1] = b'C';
                cases.push(multiple_changes);
            }
            for (case_index, sequence) in cases.iter().enumerate() {
                for min_gain in [0, 1, 2, 4] {
                    for min_solid_windows in [0, 1, 2, k] {
                        let expected = correct_isolated_substitutions_reference(
                            sequence,
                            &set,
                            min_gain,
                            min_solid_windows,
                        );
                        let actual = correct_isolated_substitutions(
                            sequence,
                            &set,
                            min_gain,
                            min_solid_windows,
                        );
                        assert_eq!(
                            actual,
                            expected,
                            "k={k}, case={case_index}, min_gain={min_gain}, \
                             min_solid_windows={min_solid_windows}, sequence={}",
                            String::from_utf8_lossy(sequence)
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn correction_matches_reference_for_wide_keys_and_randomized_boundaries() {
        fn next(state: &mut u64) -> u64 {
            *state ^= *state << 13;
            *state ^= *state >> 7;
            *state ^= *state << 17;
            *state
        }
        let mut state = 0x98de_2301_abc9_1234;
        for k in [3, 5, 21, 31, 32, 33, MAX_K] {
            let truths = (0..16)
                .map(|_| {
                    (0..160)
                        .map(|_| b"ACGT"[(next(&mut state) % 4) as usize])
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            let borrowed = truths.iter().map(Vec::as_slice).collect::<Vec<_>>();
            let sets = [
                exact_set_from_sequences(k, &borrowed),
                exact_set_from_sequences(k, &[]),
            ];
            for (set_index, set) in sets.iter().enumerate() {
                for case in 0..40 {
                    let len = match case % 10 {
                        0 => 0,
                        1 => k - 1,
                        2 => k,
                        3 => k + 1,
                        _ => 150,
                    };
                    let mut sequence = truths[case % truths.len()][..len].to_vec();
                    for _ in 0..case % 9 {
                        if len > 0 {
                            let position = (next(&mut state) % len as u64) as usize;
                            sequence[position] =
                                b"ACGTNacgtUuZ\xff"[(next(&mut state) % 13) as usize];
                        }
                    }
                    for (gain, threshold) in [
                        (0, 1),
                        (1, 0),
                        (1, 1),
                        (1, 2),
                        (2, 2),
                        (2, k),
                        (k, k + 1),
                        (usize::MAX, 1),
                        (1, usize::MAX),
                    ] {
                        assert_eq!(
                            correct_isolated_substitutions(&sequence, set, gain, threshold),
                            correct_isolated_substitutions_reference(
                                &sequence, set, gain, threshold
                            ),
                            "k={k}, set={set_index}, case={case}, gain={gain}, threshold={threshold}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn corrected_evidence_matches_independent_correction_and_anchor_passes() {
        let truth = b"ACACAGCTTTGTTCGTGGCAAATTGAAGCTAAGGCATACAGACTTAGGGACATGGTATGAGCATTTGGCGATCGTA";
        let mut mutated = truth.to_vec();
        mutated[5] = b'A';
        mutated[69] = b'C';
        let mut ambiguous = truth.to_vec();
        ambiguous[29] = b'N';
        let mut saw_multiple_edits = false;
        for k in [3, 5, 23, 27, 32, 33, MAX_K] {
            let keys = truth
                .windows(k)
                .map(|s| canonical_bits(encode_kmer(s).unwrap(), k).bits)
                .collect::<Vec<_>>();
            let model = ExactKmerSet::from_keys((0..24000).map(|i| keys[i % keys.len()]), k)
                .unwrap()
                .with_substitution_filter();
            for input in [truth.as_slice(), &truth[..k - 1], &mutated, &ambiguous] {
                let scores: Vec<_> = (0..input.len())
                    .map(|i| if i % 37 == 0 { b'!' } else { b'~' })
                    .collect();
                for (gain, threshold, rescue, run) in
                    [(1, 1, 50, 64), (2, 2, 75, 4), (0, 2, 20, 0), (2, 0, 60, 64)]
                {
                    let (expected, edits) =
                        correct_isolated_substitutions_reference(input, &model, gain, threshold);
                    saw_multiple_edits |= edits > 1;
                    let (context, anchored, count) =
                        two_anchor_window_evidence_reference(&expected, &model, rescue, run);
                    for qual in [None, Some(scores.as_slice())] {
                        let original = minimum_window_qualities(input, qual, k).unwrap();
                        let qualities: Vec<_> = original
                            .into_iter()
                            .zip(&context)
                            .map(|(a, &b)| a.max(b))
                            .collect();
                        let mut read = input.to_vec();
                        let actual = correct_with_window_evidence(
                            &mut read, qual, &model, gain, threshold, rescue, run,
                        )
                        .unwrap();
                        assert_eq!(read, expected);
                        assert_eq!(actual.edits, edits);
                        assert_eq!(actual.qualities, qualities);
                        assert_eq!(actual.anchored, anchored);
                        assert_eq!(actual.rescued_windows, count);
                    }
                }
            }
        }
        assert!(saw_multiple_edits);
        let model = exact_set_from_sequences(5, &[truth]);
        let mut read = mutated.clone();
        assert!(correct_with_window_evidence(&mut read, Some(b"!"), &model, 1, 1, 50, 8).is_err());
        assert_eq!(read, mutated);
    }

    #[test]
    fn substitution_filter_preserves_both_strands_and_edit_boundaries() {
        let truth = b"ACACAGCTTTGTTCGTGGCAAATTGAAGCTAAGGCATACAGACTTAGGGACATGGTATGAGCATTTGGCGATCGTA";
        for k in [20, 21, 22, 23, 27, 31, 32, 33, MAX_K] {
            let keys = truth
                .windows(k)
                .map(|s| canonical_bits(encode_kmer(s).unwrap(), k).bits)
                .collect::<Vec<_>>();
            // Reserve a production-sized table with a small, known set of keys.
            let make =
                || ExactKmerSet::from_keys((0..24000).map(|i| keys[i % keys.len()]), k).unwrap();
            let bytes = make().memory_bytes();
            let model = make().with_substitution_filter();
            let filtered = (21..=32).contains(&k);
            assert_eq!(model.substitutions.is_some(), filtered);
            assert_eq!(model.memory_bytes() > bytes, filtered);
            for strand in [truth.to_vec(), reverse_complement_sequence(truth)] {
                for i in 0..strand.len() {
                    let mut read = strand.clone();
                    read[i] = decode_base(encode_base(read[i]).unwrap() ^ 1);
                    // A single supporting window is enough to exercise both
                    // extreme offsets, including the high bit of a 32-mer.
                    assert_eq!(
                        correct_isolated_substitutions(&read, &model, 1, 1),
                        (strand.clone(), 1),
                        "k={k}, position={i}"
                    );
                }
                let mut read = strand;
                read[7] = b'N';
                read[k] = b'a';
                read[k + 3] = b'T';
                assert_eq!(
                    correct_isolated_substitutions(&read, &model, 2, 2),
                    correct_isolated_substitutions_reference(&read, &model, 2, 2)
                );
            }
        }
    }

    #[test]
    fn correction_counts_solid_votes_and_expires_windows_across_invalid_bases() {
        for k in [21, 23, 27, 32, 33, MAX_K] {
            for offset in [2, k / 2, k - 1] {
                // Three windows overlap the error. The first is also a
                // solid key, so a gain of two requires all three votes.
                let mut fragment = vec![b'A'; k + 2];
                fragment[offset] = b'C';
                let key = canonical_bits(encode_kmer(&fragment[..k]).unwrap(), k).bits;
                let model = ExactKmerSet::from_keys(
                    (0..24000).map(|i| if i % 2 == 0 { 0 } else { key }),
                    k,
                )
                .unwrap()
                .with_substitution_filter();
                let mut read = vec![b'A'; 70];
                read.push(b'N');
                read.extend_from_slice(&fragment);
                let mut expected = read.clone();
                expected[71 + offset] = b'A';
                assert_eq!(
                    correct_isolated_substitutions(&read, &model, 2, 2),
                    (expected, 1),
                    "k={k}, offset={offset}"
                );
                assert_eq!(
                    correct_isolated_substitutions(&read, &model, 3, 2),
                    (read, 0),
                    "k={k}, offset={offset}"
                );
            }
        }
    }

    #[test]
    fn last_possible_vote_can_tie_at_the_correction_threshold() {
        // At position 2 the windows starting at 2, 1, 0 support C, C/G,
        // and G respectively. G needs both remaining votes after its miss.
        let model = exact_set_from_sequences(5, &[b"CAAAA", b"ACAAA", b"AGAAA", b"AAGAA"]);
        let read = b"AAAAAAA";
        let result = correct_isolated_substitutions(read, &model, 2, 2);
        assert_eq!(result.0[2], b'A');
        assert_eq!(
            result,
            correct_isolated_substitutions_reference(read, &model, 2, 2)
        );
    }

    #[test]
    fn substitution_filter_never_resolves_a_tie_by_dropping_a_vote() {
        let k = 27;
        let keys = [1_u128, 2];
        let model = ExactKmerSet::from_keys((0..24000).map(|i| keys[i % 2]), k)
            .unwrap()
            .with_substitution_filter();
        assert!(model.substitutions.is_some());
        let seq = vec![b'A'; k];
        assert_eq!(correct_isolated_substitutions(&seq, &model, 1, 1), (seq, 0));
    }

    #[test]
    fn correction_keeps_ambiguous_tied_alternatives_unchanged() {
        let set = exact_set_from_sequences(3, &[b"CAA", b"GAA"]);
        let expected = (b"AAA".to_vec(), 0);
        assert_eq!(
            correct_isolated_substitutions_reference(b"AAA", &set, 1, 1),
            expected
        );
        assert_eq!(correct_isolated_substitutions(b"AAA", &set, 1, 1), expected);
    }

    #[test]
    fn two_anchor_mercy_marks_only_the_internal_weak_run() {
        let seq = b"AAACCGTA";
        let k = 3;
        let entries = [
            canonical_bits(encode_kmer(&seq[..k]).unwrap(), k).bits,
            canonical_bits(encode_kmer(&seq[seq.len() - k..]).unwrap(), k).bits,
        ]
        .into_iter()
        .map(|bits| KmerCount {
            bits,
            count: 5,
            quality_sum: 200,
            anchor_count: 0,
        })
        .collect();
        let set = ExactKmerSet::from_spectrum(
            &Spectrum {
                entries,
                ..Spectrum::default()
            },
            k,
        )
        .unwrap();
        let (qualities, rescued) = two_anchor_window_qualities(seq, &set, 50, 8);
        assert_eq!(qualities, vec![50; seq.len() - k + 1]);
        assert_eq!(rescued, seq.len() - k - 1);
        let (qualities, rescued) = two_anchor_window_qualities(seq, &set, 50, 2);
        assert_eq!(qualities, vec![50, 0, 0, 0, 0, 50]);
        assert_eq!(rescued, 0);
    }

    #[test]
    fn two_anchor_hot_path_matches_reference_across_runs_and_invalid_bases() {
        let scenarios: Vec<(&[u8], usize, Vec<usize>)> = vec![
            (b"AAACCGTA", 3, vec![0, 5]),
            (b"CCGAAACTTAGG", 3, vec![3, 7]),
            (b"AACCGTNACCGTTAGGCA", 3, vec![0, 3, 7, 11, 15]),
            (b"AACCGTTAGGCACTGGAACCTT", 5, vec![0, 5, 11, 17]),
            (b"AACCGTTANNNGGCACTGGAACCTT", 5, vec![0, 3, 11, 16, 20]),
        ];
        for (scenario, (sequence, k, starts)) in scenarios.iter().enumerate() {
            let set = exact_set_from_window_starts(sequence, *k, starts);
            for rescue_quality in [0, 1, 50, 75] {
                for max_weak_run in [0, 1, 2, 3, 4, 8, usize::MAX] {
                    let expected = two_anchor_window_evidence_reference(
                        sequence,
                        &set,
                        rescue_quality,
                        max_weak_run,
                    );
                    let actual =
                        two_anchor_window_evidence(sequence, &set, rescue_quality, max_weak_run);
                    assert_eq!(
                        actual, expected,
                        "scenario={scenario}, k={k}, rescue_quality={rescue_quality}, \
                         max_weak_run={max_weak_run}"
                    );
                }
            }
        }
    }

    #[test]
    fn two_anchor_leaves_edge_and_too_long_weak_runs_unrescued() {
        let sequence = b"CCGAAACTTAGG";
        let set = exact_set_from_window_starts(sequence, 3, &[3, 7]);
        let (qualities, anchored, rescued) = two_anchor_window_evidence(sequence, &set, 75, 3);
        assert_eq!(qualities, vec![0, 0, 0, 60, 60, 60, 60, 60, 0, 0]);
        assert_eq!(
            anchored,
            vec![false, false, false, false, true, true, true, false, false, false]
        );
        assert_eq!(rescued, 3);

        let (qualities, anchored, rescued) = two_anchor_window_evidence(sequence, &set, 75, 2);
        assert_eq!(qualities, vec![0, 0, 0, 60, 0, 0, 0, 60, 0, 0]);
        assert_eq!(anchored, vec![false; 10]);
        assert_eq!(rescued, 0);
    }

    #[test]
    fn minimum_window_qualities_match_fastq_phred_minima() {
        let qualities = minimum_window_qualities(b"AACCG", Some(b"I?5+I"), 3).unwrap();
        assert_eq!(qualities, vec![20, 10, 10]);
        assert_eq!(
            minimum_window_qualities(b"AACCG", None, 3).unwrap(),
            vec![40; 3]
        );
    }
}

#[cfg(test)]
mod single_chunk_tests;

#[cfg(test)]
mod quality_queue_tests;
