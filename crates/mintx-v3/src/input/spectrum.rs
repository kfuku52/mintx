//! Exact canonical 19-mer counts, saturated at two observations.
//!
//! The high eight bits select one of 256 tables. A slot stores the other
//! 30 key bits and a two-bit count. Tables grow independently, avoiding a
//! second full-sized allocation while rehashing a large read set.

use crate::scratch::{Array, PrefixRuns, Runs, Sorted, SortedStream};
use anyhow::Result;
use std::path::Path;

pub(super) const K: usize = 19;
const KEY_BITS: usize = 30;
const KEY_MASK: u32 = (1 << KEY_BITS) - 1;
const TABLES: usize = 1 << (2 * K - KEY_BITS);
const BATCH: usize = 4096;

#[derive(Default)]
pub(super) struct Table {
    slots: Array<u32>,
    len: usize,
}

impl Table {
    #[inline]
    fn home(mask: usize, key: u32) -> usize {
        // Use the high half of a single product. Low product bits
        // would preserve shared suffixes even after a table grows.
        let hash = u64::from(key).wrapping_mul(0x517c_c1b7_2722_0a95);
        (hash >> 32) as usize & mask
    }

    // Most lookups finish at the prefetched home slot. Give the
    // caller both the index for insertion and the value for replay.
    #[inline]
    fn probe(slots: &[u32], key: u32, mut i: usize) -> (usize, u32) {
        let mask = slots.len() - 1;
        loop {
            let slot = slots[i];
            if (slot == 0) | (slot >> 2 == key) {
                return (i, slot);
            }
            i = (i + 1) & mask;
        }
    }

    #[cold]
    fn grow(&mut self) {
        let n = (2 * self.slots.len()).max(16);
        // After a spill, the memory available for merging is based on
        // current RSS. Return large tables even on caching allocators.
        let next = Array::resident_slots(n, 0);
        let old = std::mem::replace(&mut self.slots, next);
        let slots = &mut self.slots[..];
        for &x in old.iter() {
            if x != 0 {
                let home = Self::home(n - 1, x >> 2);
                let i = crate::counting::vacant_slot(slots, home, 0);
                slots[i] = x;
            }
        }
    }

    #[inline]
    fn record(slots: &mut [u32], key: u32, home: usize) -> usize {
        let (i, slot) = Self::probe(slots, key, home);
        let new = slot == 0;
        slots[i] = (key << 2) | (2 - u32::from(new));
        usize::from(new)
    }

    fn add(&mut self, keys: impl AsRef<[u32]>, budgeted: bool) {
        const BLOCK: usize = u64::BITS as usize;
        let mut keys = keys.as_ref();
        // Preserve the 3/4 threshold for direct insertion and spill checkpoints.
        let load = if budgeted { 12 } else { 13 };
        let mut homes = [0usize; BLOCK];
        // A count of two cannot increase. Sample the first block in each
        // batch to decide whether filtering saturated keys is worthwhile.
        let mut filter_saturated = keys.len() >= BLOCK * 2;
        let mut first_block = true;
        while !keys.is_empty() {
            if self.len >= self.slots.len() / 16 * load {
                self.grow();
            }
            let slots = &mut self.slots[..];
            let mask = slots.len() - 1;
            let limit = slots.len() / 16 * load;
            let prefetch = crate::graph::HAS_PREFETCH
                && (!budgeted || keys.len() >= BLOCK)
                && size_of_val(slots) > 64 << 10;
            // Calculate each home once for both prefetch and insertion.
            // If growth interrupts a block, redo only the unconsumed keys
            // with the new mask. Even duplicates must see the same resize.
            let block = &keys[..BLOCK.min(keys.len())];
            for (&key, home) in block.iter().zip(&mut homes) {
                *home = Self::home(mask, key);
                if prefetch {
                    crate::graph::prefetch(slots, *home);
                }
            }
            if let (true, Some(block)) = (filter_saturated, block.first_chunk::<BLOCK>()) {
                // Match the full key and count in either of the first two
                // probe slots. Saturated entries cannot move until growth.
                // Other keys still take the ordinary probe, in input order.
                let mut pending = 0_u64;
                for i in 0..BLOCK {
                    let full = (block[i] << 2) | 2;
                    let a = homes[i];
                    let b = (a + 1) & mask;
                    let (x, y) = (slots[a], slots[b]);
                    let found = (x == full) | (y == full);
                    // Occupied slots keep their keys until growth. Reuse
                    // the two probes, stopping before a hole or a matching
                    // singleton. Earlier inserts may still fill that hole.
                    let key = block[i];
                    let collision = |v: u32| (v != 0) & (v >> 2 != key);
                    homes[i] = if collision(x) {
                        (b + usize::from(collision(y))) & mask
                    } else {
                        a
                    };
                    pending |= u64::from(!found) << i;
                }
                if first_block {
                    // Resuming past collisions also saves work on pending
                    // keys. Keep filtering if three in eight are redundant.
                    filter_saturated = pending.count_ones() <= 40;
                    first_block = false;
                }
                // A resize can change every home. Resume immediately
                // after the key reaching the limit, even for duplicates.
                let mut used = BLOCK;
                while pending != 0 {
                    let j = pending.trailing_zeros() as usize;
                    self.len += Self::record(slots, block[j], homes[j]);
                    if self.len == limit {
                        used = j + 1;
                        break;
                    }
                    pending &= pending - 1;
                }
                keys = &keys[used..];
                continue;
            }
            // Even if every key is new, no resize can interrupt this block.
            if block.len() <= limit - self.len {
                let mut added = 0;
                for (&key, &home) in block.iter().zip(&homes) {
                    added += Self::record(slots, key, home);
                }
                self.len += added;
                keys = &keys[block.len()..];
                continue;
            }
            for (&key, &home) in block.iter().zip(&homes) {
                self.len += Self::record(slots, key, home);
                keys = &keys[1..];
                if self.len == limit {
                    break;
                }
            }
        }
    }
}

impl crate::counting::Table for Table {
    type Key = u32;
    const BATCH: usize = BATCH;
    fn insert(&mut self, key: u32) {
        self.add([key], false);
    }
    fn insert_batch(&mut self, keys: std::vec::Drain<'_, u32>) {
        self.add(keys.as_slice(), false);
    }
    fn insert_bounded(&mut self, key: u32) {
        self.add([key], true);
    }
    fn insert_bounded_batch(&mut self, keys: std::vec::Drain<'_, u32>) {
        self.add(keys.as_slice(), true);
    }
}

pub(super) type Counter = crate::counting::Counter<Table>;

impl Counter {
    pub(super) fn new() -> Self {
        Self::empty(TABLES)
    }

    pub(super) fn for_replay(memory: crate::MemoryLimit, table_budget: u64) -> Self {
        // At most 1 MiB across 256 tables. Keep the direct path on
        // small budgets and the ordinary worker batches without a limit.
        const LOCAL: usize = 1024;
        let buffers = (TABLES * LOCAL * size_of::<u32>()) as u64;
        let size = if buffers <= table_budget / 32 {
            LOCAL
        } else {
            1
        };
        Self::new().bounded_batch(memory, size)
    }

    // Every key in this input batch must be visible before deciding
    // whether to spill. A bounded counter never has counting workers.
    pub(super) fn needs_spill(&mut self, memory: crate::MemoryLimit, budget: u64) -> Result<bool> {
        if memory.bytes().is_none() {
            return Ok(false);
        }
        self.flush_local();
        let bytes = self.resident_bytes();
        Ok(bytes > budget || memory.pressure(1 << 20)? && bytes > 128 << 10)
    }

    #[inline]
    pub(super) fn add(&mut self, word: u64) {
        self.push((word >> KEY_BITS) as usize, word as u32 & KEY_MASK);
    }

    pub(super) fn resident_bytes(&self) -> u64 {
        self.tables().iter().map(|t| 4 * t.slots.len() as u64).sum()
    }

    // Keep the graph reservation independent of the denser count tables.
    // At 3/4 full the previous policy doubled on the next observation,
    // even a duplicate. Round up on equality to avoid under-reserving.
    pub(super) fn replay_slots(&self) -> u64 {
        self.tables()
            .iter()
            .map(|t| {
                let n = t.slots.len();
                if t.len >= n / 4 * 3 {
                    2 * n as u64
                } else {
                    n as u64
                }
            })
            .sum()
    }

    pub(super) fn start_spill(&self, dir: Option<&Path>) -> Result<Spill> {
        Spill::new(self.tables().iter().map(|t| t.len).sum(), dir)
    }

    pub(super) fn spill(&mut self, spill: &mut Spill) -> Result<()> {
        let runs = match spill {
            Spill::Combined(runs) => runs,
            Spill::ByTable(runs) => {
                // Keep one drained table for radix sorting. Prefer unused
                // slots in the current table if it is at most half full.
                let mut spare = Array::default();
                for (i, mut table) in self.drain().enumerate() {
                    // The table is no longer queried. Compact its occupied
                    // slots into the same allocation before sorting them.
                    let slots = &mut table.slots[..];
                    let mut n = 0;
                    for j in 0..slots.len() {
                        let v = slots[j];
                        slots[n] = v;
                        n += usize::from(v != 0);
                    }
                    debug_assert_eq!(n, table.len);
                    let (values, free) = slots.split_at_mut(n);
                    let work = if free.len() >= n {
                        free
                    } else {
                        &mut spare[..]
                    };
                    runs.write(i, values, work)?;
                    if table.slots.len() > spare.len() {
                        spare = table.slots;
                    }
                }
                return Ok(());
            }
        };
        let mut values = Vec::with_capacity(32768);
        for (i, table) in self.drain().enumerate() {
            for slot in table.slots.iter().copied().filter(|&slot| slot != 0) {
                values.push(((i as u64) << (KEY_BITS + 2)) | u64::from(slot));
                if values.len() == values.capacity() {
                    runs.write(&mut values)?;
                    values.clear();
                }
            }
        }
        runs.write(&mut values)
    }

    pub(super) fn finish(self) -> Spectrum {
        Spectrum::Tables(self.into_tables())
    }
}

// Small spills combine prefixes to avoid hundreds of tiny writes. For
// larger spills, sorting whole tables preserves the global prefix order,
// avoids extra merge passes and stores just four bytes per occupied slot.
pub(super) enum Spill {
    Combined(Runs<u64>),
    ByTable(PrefixRuns),
}

impl Spill {
    fn new(entries: usize, dir: Option<&Path>) -> Result<Self> {
        Ok(if entries >= 4096 * TABLES {
            Self::ByTable(PrefixRuns::new(TABLES, dir)?)
        } else {
            Self::Combined(Runs::new(dir)?)
        })
    }

    pub(super) fn written(&self) -> u64 {
        match self {
            Self::Combined(r) => r.written(),
            Self::ByTable(r) => r.written(),
        }
    }

    fn count(&self) -> u64 {
        let width = match self {
            Self::Combined(_) => size_of::<u64>(),
            Self::ByTable(_) => size_of::<u32>(),
        };
        self.written() / width as u64
    }
}

impl SortedStream<u64> for Spill {
    fn visit(self, dir: Option<&Path>, visit: impl FnMut(u64) -> Result<()>) -> Result<()> {
        match self {
            Self::Combined(r) => r.visit(dir, visit),
            Self::ByTable(r) => r.visit(dir, visit),
        }
    }
}

// The wide table always has at least 14 prefix bits. Wider directories
// only narrow the search, so keeping the low 24 bits still compares
// every bit that can differ within the selected range.
const WIDE_SUFFIX: usize = 24;
const MIN_PREFIXES: usize = 1 << (2 * K - WIDE_SUFFIX);
const MASK: u32 = (1 << (WIDE_SUFFIX + 2)) - 1;

// Every stored key occurs once or at least twice. One flag suffices
// after the merge, leaving 15 bits of suffix in a two-byte record.
const NARROW_SUFFIX: usize = 15;
const NARROW_PREFIXES: usize = 1 << (2 * K - NARROW_SUFFIX);

// Store the ends of eight consecutive lists relative to their shared
// start. A group spanning more than 255 records gets nine full offsets.
// There cannot be more than floor(count / 256) such groups.
const GROUP: usize = 8;
const GROUPS: usize = NARROW_PREFIXES / GROUP;
const LONG: u32 = 1 << 31;

#[repr(C)]
#[derive(Clone, Copy, Default)]
struct Block {
    start: u32,
    ends: [u8; GROUP],
}

// SAFETY: fixed-width integers, C layout and no padding.
const _: () = assert!(size_of::<Block>() == 4 + GROUP);
unsafe impl crate::scratch::Plain for Block {}

pub(super) struct Groups {
    blocks: Array<Block>,
    long: Vec<[u32; GROUP + 1]>,
}

impl Groups {
    fn push(&mut self, bounds: [u32; GROUP + 1]) {
        let first = bounds[0];
        let block = if bounds[GROUP] - first <= u32::from(u8::MAX) {
            Block {
                start: first,
                ends: std::array::from_fn(|i| (bounds[i + 1] - first) as u8),
            }
        } else {
            let start = LONG | self.long.len() as u32;
            self.long.push(bounds);
            Block {
                start,
                ends: [0; GROUP],
            }
        };
        self.blocks.push(block);
    }

    #[inline]
    fn range(&self, i: usize) -> (usize, usize) {
        let block = &self.blocks[i / GROUP];
        let j = i % GROUP;
        if block.start & LONG == 0 {
            let base = block.start as usize;
            let lo = if j == 0 { 0 } else { block.ends[j - 1] };
            (base + lo as usize, base + block.ends[j] as usize)
        } else {
            let bounds = &self.long[(block.start & !LONG) as usize];
            (bounds[j] as usize, bounds[j + 1] as usize)
        }
    }
}

pub(super) enum Directory {
    Full(Array<u32>),
    Grouped(Groups),
}

impl Directory {
    #[inline]
    fn range(&self, i: usize) -> (usize, usize) {
        match self {
            Self::Full(offsets) => (offsets[i] as usize, offsets[i + 1] as usize),
            Self::Grouped(groups) => groups.range(i),
        }
    }
}

/// Correction can only query a fully flushed spectrum.
pub(super) enum Spectrum {
    Tables(Vec<Table>),
    Packed {
        shift: usize,
        offsets: Vec<usize>,
        entries: Array<u32>,
    },
    Narrow {
        offsets: Directory,
        entries: Array<u16>,
    },
    Paged(Sorted<u64>),
}

fn combine_counts(prev: &mut u64, next: u64) -> bool {
    if *prev >> 2 != next >> 2 {
        return false;
    }
    *prev = (next & !3) | 2;
    true
}

fn narrow_fits(count: u64, budget: u64) -> bool {
    count <= u64::from(u32::MAX)
        && count * 2 + ((NARROW_PREFIXES + 1) * size_of::<u32>()) as u64 <= budget
}

fn wide_prefixes(count: u64, budget: u64) -> Option<usize> {
    let fits = |n: usize| count * 4 + ((n + 1) * size_of::<usize>()) as u64 <= budget;
    if !fits(MIN_PREFIXES) {
        return None;
    }
    // Double the directory only for long lists. Cap its extra space
    // at eight MiB on 64-bit hosts.
    let mut prefixes = MIN_PREFIXES;
    while prefixes < 1 << 20 && count >= 32 * prefixes as u64 && fits(prefixes * 2) {
        prefixes *= 2;
    }
    Some(prefixes)
}

fn grouped_fits(count: u64, budget: u64) -> bool {
    count < u64::from(LONG)
        && count * 2
            + (GROUPS * size_of::<Block>()) as u64
            + (count / 256).min(GROUPS as u64) * size_of::<[u32; GROUP + 1]>() as u64
            <= budget
}

enum Layout {
    Grouped,
    Narrow,
    Packed(usize),
}

fn layout(count: u64, budget: u64) -> Option<Layout> {
    let wide = count * 4 + ((MIN_PREFIXES + 1) * size_of::<usize>()) as u64;
    // Only use the larger prefix directory when smaller records cover
    // its cost, even against the minimum wide directory.
    if narrow_fits(count, budget.min(wide)) {
        Some(Layout::Narrow)
    } else if let Some(prefixes) = wide_prefixes(count, budget) {
        Some(Layout::Packed(prefixes))
    } else if grouped_fits(count, budget) {
        Some(Layout::Grouped)
    } else {
        None
    }
}

impl Spectrum {
    pub(super) fn merge(
        runs: Spill,
        dir: Option<&Path>,
        memory: crate::MemoryLimit,
    ) -> Result<Self> {
        // The unmerged record count bounds both the number of suffixes
        // and the largest offset. Leave half the free space for replay.
        let count = runs.count();
        let budget = memory.available()? / 2;
        if let Some(layout) = layout(count, budget) {
            return Self::resident(runs, dir, count as usize, layout);
        }
        // Copies of the same key in separate spills can inflate the
        // upper bound. The disk index gives the exact count for free.
        // Recheck current RSS before allocating any resident records.
        let disk = runs.index(dir, combine_counts)?;
        Self::from_index(disk, budget.min(memory.available()? / 2))
    }

    fn from_index(disk: Sorted<u64>, budget: u64) -> Result<Self> {
        let count = disk.len();
        match layout(count as u64, budget) {
            Some(layout) => Self::resident(disk, None, count, layout),
            None => Ok(Self::Paged(disk)),
        }
    }

    fn resident(
        runs: impl SortedStream<u64>,
        dir: Option<&Path>,
        count: usize,
        layout: Layout,
    ) -> Result<Self> {
        let prefixes = match layout {
            Layout::Narrow => return Self::narrow(runs, dir, count),
            Layout::Grouped => return Self::grouped(runs, dir, count),
            Layout::Packed(prefixes) => prefixes,
        };
        let shift = 2 * K - prefixes.ilog2() as usize;
        let mut offsets = Vec::with_capacity(prefixes + 1);
        let mut entries = Array::default();
        entries.reserve_batch(count)?;
        runs.visit_reduced(dir, combine_counts, |v| {
            offsets.resize((v >> (shift + 2)) as usize + 1, entries.len());
            entries.push(v as u32 & MASK);
            Ok(())
        })?;
        offsets.resize(prefixes + 1, entries.len());
        Ok(Self::Packed {
            shift,
            offsets,
            entries,
        })
    }

    fn narrow(runs: impl SortedStream<u64>, dir: Option<&Path>, count: usize) -> Result<Self> {
        let mut offsets = Array::default();
        offsets.reserve_batch(NARROW_PREFIXES + 1)?;
        offsets.push(0);
        let entries = Self::suffixes(runs, dir, count, |end| offsets.push(end))?;
        Ok(Self::Narrow {
            offsets: Directory::Full(offsets),
            entries,
        })
    }

    fn grouped(runs: impl SortedStream<u64>, dir: Option<&Path>, count: usize) -> Result<Self> {
        let mut groups = Groups {
            blocks: Array::default(),
            long: Vec::with_capacity((count / 256).min(GROUPS)),
        };
        groups.blocks.reserve_batch(GROUPS)?;
        let mut bounds = [0; GROUP + 1];
        let mut at = 0;
        let entries = Self::suffixes(runs, dir, count, |end| {
            at += 1;
            bounds[at] = end;
            if at == GROUP {
                groups.push(bounds);
                bounds[0] = end;
                at = 0;
            }
        })?;
        debug_assert_eq!(groups.blocks.len(), GROUPS);
        Ok(Self::Narrow {
            offsets: Directory::Grouped(groups),
            entries,
        })
    }

    fn suffixes(
        runs: impl SortedStream<u64>,
        dir: Option<&Path>,
        count: usize,
        mut end: impl FnMut(u32),
    ) -> Result<Array<u16>> {
        let mut entries = Array::default();
        entries.reserve_batch(count)?;
        let mut next = 0;
        runs.visit_reduced(dir, combine_counts, |v| {
            let prefix = (v >> (NARROW_SUFFIX + 2)) as usize;
            while next < prefix {
                end(entries.len() as u32);
                next += 1;
            }
            // The top count bit distinguishes a repeated word from a singleton.
            entries.push((v >> 1) as u16);
            Ok(())
        })?;
        for _ in next..NARROW_PREFIXES {
            end(entries.len() as u32);
        }
        Ok(entries)
    }

    pub(super) fn check(&self) -> Result<()> {
        if let Self::Paged(disk) = self {
            disk.check()?;
        }
        Ok(())
    }

    /// Sort by full canonical word, with a 16-bit ordinal for scattering
    /// back into read order. Reuse the same read for all keys in its range.
    /// A sparse set of requests skips intervening pages via the directory.
    pub(super) fn lookup_batch(&self, queries: &mut [u64], counts: &mut Vec<u8>) {
        let Self::Paged(disk) = self else {
            unreachable!()
        };
        queries.sort_unstable();
        let start = counts.len();
        counts.resize(start + queries.len(), 0);
        let mut buffer = [0; 1024];
        let mut values: &[u64] = &[];
        for &query in queries.iter() {
            let word = query >> 16;
            let key = word << 2;
            if values.last().is_none_or(|&last| last < key) {
                values = disk.probe(key, &mut buffer);
                if values.is_empty() {
                    break;
                }
            }
            values = &values[values.partition_point(|&v| v < key)..];
            if values[0] >> 2 == word {
                counts[start + query as u16 as usize] = (values[0] & 3) as u8;
            }
        }
    }

    pub(super) fn lookup(&self) -> Lookup<'_> {
        let tables: Vec<_> = match self {
            Self::Tables(tables) => tables.iter().map(|t| &t.slots[..]).collect(),
            _ => Vec::new(),
        };
        // Small, cache-resident spectra are faster with a single scan.
        let prefetch_tables = crate::graph::HAS_PREFETCH
            && match self {
                Self::Tables(_) => tables.iter().map(|s| size_of_val(*s)).sum::<usize>() > 4 << 20,
                Self::Packed { entries, .. } => size_of_val(&entries[..]) > 4 << 20,
                Self::Narrow { .. } => true,
                Self::Paged(_) => false,
            };
        Lookup {
            tables,
            prefetch_tables,
            spectrum: self,
        }
    }

    // The midpoint is the first read of the binary search. Empty
    // ranges, including the final one, need no hint.
    #[cold]
    #[inline(never)]
    fn prefetch_merged(&self, word: u64) {
        match self {
            Self::Packed {
                shift,
                offsets,
                entries,
            } => {
                let i = (word >> shift) as usize;
                let (lo, hi) = (offsets[i], offsets[i + 1]);
                if lo < hi {
                    crate::graph::prefetch(entries, lo.midpoint(hi));
                }
            }
            Self::Narrow { offsets, entries } => {
                let i = (word >> NARROW_SUFFIX) as usize;
                let (lo, hi) = offsets.range(i);
                if lo < hi {
                    crate::graph::prefetch(entries, lo.midpoint(hi));
                }
            }
            _ => unreachable!(),
        }
    }

    // Keep the binary search and paged probe buffer out of the resident
    // lookup loop, which runs once per correction window.
    #[cold]
    #[inline(never)]
    fn count_merged(&self, word: u64) -> u8 {
        match self {
            Self::Narrow { offsets, entries } => {
                let i = (word >> NARROW_SUFFIX) as usize;
                let (lo, hi) = offsets.range(i);
                let values = &entries[lo..hi];
                let key = (word as u16) << 1;
                let pos = values.partition_point(|&v| v < key);
                values
                    .get(pos)
                    .filter(|&&v| v & !1 == key)
                    .map_or(0, |v| (v & 1) as u8 + 1)
            }
            Self::Packed {
                shift,
                offsets,
                entries,
            } => {
                let prefix = (word >> shift) as usize;
                let values = &entries[offsets[prefix]..offsets[prefix + 1]];
                let key = (word as u32) << 2 & MASK;
                let pos = values.partition_point(|&v| v < key);
                values
                    .get(pos)
                    .filter(|&&v| v & !3 == key)
                    .map_or(0, |v| (v & 3) as u8)
            }
            Self::Paged(disk) => disk
                .probe(word << 2, &mut [0; Sorted::<u64>::WIDTH + 1])
                .first()
                .filter(|&&v| v >> 2 == word)
                .map_or(0, |v| (v & 3) as u8),
            Self::Tables(_) => unreachable!(),
        }
    }
}

/// Resolve vector versus mapped storage once per replay. Workers share
/// a small directory of slices and borrow the immutable slots in place.
pub(super) struct Lookup<'a> {
    tables: Vec<&'a [u32]>,
    pub(super) prefetch_tables: bool,
    pub(super) spectrum: &'a Spectrum,
}

impl Lookup<'_> {
    #[inline]
    pub(super) fn prefetch(&self, word: u64) {
        // The directory spans all prefixes for tables and is empty for
        // merged spectra. Its bounds check also selects the layout.
        let Some(&slots) = self.tables.get((word >> KEY_BITS) as usize) else {
            return self.spectrum.prefetch_merged(word);
        };
        if !slots.is_empty() {
            let home = Table::home(slots.len() - 1, word as u32 & KEY_MASK);
            crate::graph::prefetch(slots, home);
        }
    }

    #[inline]
    pub fn count(&self, word: u64) -> u8 {
        if self.tables.is_empty() {
            return self.spectrum.count_merged(word);
        }
        let slots = self.tables[(word >> KEY_BITS) as usize];
        if slots.is_empty() {
            return 0;
        }
        let key = word as u32 & KEY_MASK;
        let home = Table::home(slots.len() - 1, key);
        let (_, slot) = Table::probe(slots, key, home);
        (slot & 3) as u8
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grouped_budget_includes_the_largest_possible_overflow_table() {
        let count = 32u64 << 20;
        let bytes = 2 * count + (12 << 20) + count / 256 * 36;
        assert!(layout(count, bytes - 1).is_none());
        assert!(matches!(layout(count, bytes), Some(Layout::Grouped)));
        assert!(matches!(layout(count, u64::MAX), Some(Layout::Narrow)));
        assert!(grouped_fits(u64::from(LONG) - 1, u64::MAX));
        assert!(!grouped_fits(u64::from(LONG), u64::MAX));
    }

    #[test]
    fn grouped_suffixes_cover_empty_short_and_overflow_lists() -> Result<()> {
        let width = 1u64 << NARROW_SUFFIX;
        let end = 1u64 << (2 * K);
        let mut words: Vec<_> = (0..255)
            .map(|i| i % 8 * width + i)
            .chain((0..256).map(|i| (8 + i % 8) * width + i))
            .chain([32 * width + 17, 39 * width + 7])
            .chain(end - width..end)
            .collect();
        words.sort_unstable();
        let mut runs = Runs::new(None)?;
        let mut values: Vec<_> = words.iter().map(|&v| (v << 2) | 1).collect();
        runs.write(&mut values)?;
        let mut repeated: Vec<_> = values.iter().step_by(3).copied().collect();
        runs.write(&mut repeated)?;
        let spectrum = Spectrum::grouped(runs, None, values.len() + repeated.len())?;
        let Spectrum::Narrow {
            offsets: Directory::Grouped(groups),
            ..
        } = &spectrum
        else {
            panic!("expected grouped offsets");
        };
        assert_eq!(groups.long.len(), 2);
        assert_eq!(groups.blocks[0].ends[7], 255);
        assert_eq!(groups.blocks[1].start, LONG);
        assert_eq!(groups.blocks[GROUPS - 1].start, LONG + 1);
        let lookup = spectrum.lookup();
        for (i, &word) in words.iter().enumerate() {
            lookup.prefetch(word);
            assert_eq!(lookup.count(word), 1 + u8::from(i % 3 == 0));
        }
        for word in [
            1,
            7 * width,
            16 * width,
            32 * width,
            38 * width,
            end - width - 1,
        ] {
            lookup.prefetch(word);
            assert_eq!(lookup.count(word), 0);
        }
        spectrum.check()
    }

    #[test]
    fn reduced_index_fits_exactly_after_merging_overlapping_runs() -> Result<()> {
        let count = 2 * 8192 + 29;
        let budget = count * 4 + ((MIN_PREFIXES + 1) * size_of::<usize>()) as u64;
        let word = |i: u64| (i << 22) | i;
        for available in [budget - 1, budget] {
            let mut runs = Runs::<u64>::new(None)?;
            let mut all: Vec<_> = (0..count).map(|i| (word(i) << 2) | 1).collect();
            let mut repeats: Vec<_> = all.iter().step_by(3).copied().collect();
            runs.write(&mut all)?;
            runs.write(&mut repeats)?;
            assert!(layout(runs.written() / 8, available).is_none());
            let disk = runs.index(None, combine_counts)?;
            assert_eq!(disk.len() as u64, count);
            let spectrum = Spectrum::from_index(disk, available)?;
            assert_eq!(matches!(spectrum, Spectrum::Paged(_)), available < budget);
            let lookup = spectrum.lookup();
            for i in (0..count)
                .step_by(113)
                .chain([8191, 8192, 8193, 16384, count - 1])
            {
                assert_eq!(lookup.count(word(i)), 1 + u8::from(i % 3 == 0));
                assert_eq!(lookup.count(word(i) + 1), 0);
            }
            spectrum.check()?;
        }
        Ok(())
    }

    #[test]
    fn merged_directories_respect_the_budget_and_offset_width() {
        let count = 1 << 24;
        let bytes = |prefixes| count * 4 + ((prefixes + 1) * size_of::<usize>()) as u64;
        assert_eq!(wide_prefixes(count, bytes(MIN_PREFIXES) - 1), None);
        for bits in 14..=19 {
            let n = 1 << bits;
            assert_eq!(wide_prefixes(count, bytes(n)), Some(n));
            assert_eq!(wide_prefixes(count, bytes(2 * n) - 1), Some(n));
        }
        assert_eq!(wide_prefixes(count, u64::MAX), Some(1 << 20));
        assert_eq!(wide_prefixes(count / 4, u64::MAX), Some(1 << 18));

        let narrow = count * 2 + ((NARROW_PREFIXES + 1) * size_of::<u32>()) as u64;
        assert!(!narrow_fits(count, narrow - 1));
        assert!(narrow_fits(count, narrow));
        assert!(narrow_fits(u64::from(u32::MAX), u64::MAX));
        assert!(!narrow_fits(u64::from(u32::MAX) + 1, u64::MAX));
    }

    #[test]
    fn merged_suffixes_keep_zero_singletons_and_saturate_across_runs() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = Some(dir.path());
        let last = (1u64 << (2 * K)) - 1;
        let boundary = 1u64 << NARROW_SUFFIX;
        let mut runs = Runs::new(path)?;
        let mut reference = std::collections::BTreeMap::new();
        for part in 0..70 {
            let high = (part + 1) << (WIDE_SUFFIX - 1);
            let mut records = vec![
                (boundary << 2) | 1,
                (last << 2) | 2,
                ((boundary - 1) << 2) | 1,
                (high << 2) | 1,
            ];
            if part == 0 {
                records.extend([1, ((last - 1) << 2) | 1]);
            }
            for &v in &records {
                let n = reference.entry(v >> 2).or_insert(0u8);
                *n = (*n + (v & 3) as u8).min(2);
            }
            runs.write(&mut records)?;
        }
        let count = runs.written() as usize / size_of::<u64>();
        let spectrum = Spectrum::narrow(runs, path, count)?;
        let lookup = spectrum.lookup();
        for word in reference
            .keys()
            .flat_map(|&k| k.saturating_sub(1)..=(k + 1).min(last))
            .chain([boundary * 3, 12_345, last / 2])
        {
            lookup.prefetch(word);
            assert_eq!(
                lookup.count(word),
                reference.get(&word).copied().unwrap_or(0)
            );
        }
        spectrum.check()
    }

    #[test]
    fn larger_wide_directory_uses_the_same_low_bits_at_every_prefix() -> Result<()> {
        let mut runs = Runs::new(None)?;
        let mut entries: Vec<_> = (0..1u64 << 19)
            .map(|n| ((n << 19) | (n & 255)) << 2 | (1 + (n & 1)))
            .collect();
        runs.write(&mut entries)?;
        let merged = Spectrum::merge(Spill::Combined(runs), None, crate::MemoryLimit::default())?;
        assert!(matches!(merged, Spectrum::Packed { shift, .. } if shift == WIDE_SUFFIX - 1));
        let lookup = merged.lookup();
        for n in (0..1u64 << 19).step_by(17) {
            let word = (n << 19) | (n & 255);
            lookup.prefetch(word);
            assert_eq!(lookup.count(word), 1 + (n & 1) as u8);
            assert_eq!(lookup.count(word ^ 256), 0);
        }
        merged.check()
    }

    #[test]
    fn probes_return_the_first_key_or_hole_across_wraparound() {
        for home in 0..16 {
            let key = (0..).find(|&key| Table::home(15, key) == home).unwrap();
            let mut slots = [((key + 1) << 2) | 1; 16];
            for distance in 0..16 {
                let index = (home + distance) % 16;
                for value in [0, key << 2 | 1, key << 2 | 2] {
                    slots[index] = value;
                    assert_eq!(Table::probe(&slots, key, home), (index, value));
                }
                slots[index] = ((key + 1) << 2) | 1;
            }
        }
    }

    #[test]
    fn resident_batches_match_scalar_slots_across_growth_and_wrapped_probes() {
        use crate::counting::Table as _;

        let mut scalar = Table::default();
        let mut batched = Table::default();
        let mut check = |mut keys: Vec<u32>| {
            for &key in &keys {
                if scalar.len == scalar.slots.len() / 16 * 13 {
                    // Rehash with a plain linear walk independent of grow().
                    let n = (scalar.slots.len() * 2).max(16);
                    let mut slots = vec![0; n];
                    for &x in scalar.slots.iter().filter(|&&x| x != 0) {
                        let home = Table::home(n - 1, x >> 2);
                        let i = (home..n).chain(0..home).find(|&i| slots[i] == 0).unwrap();
                        slots[i] = x;
                    }
                    scalar.slots = slots.into();
                }
                let mask = scalar.slots.len() - 1;
                let home = Table::home(mask, key);
                let i = (home..scalar.slots.len())
                    .chain(0..home)
                    .find(|&i| scalar.slots[i] == 0 || scalar.slots[i] >> 2 == key)
                    .unwrap();
                let slot = &mut scalar.slots[i];
                scalar.len += usize::from(*slot == 0);
                *slot = (key << 2) | ((*slot & 3) + 1).min(2);
            }
            let storage = keys.as_ptr();
            batched.insert_batch(keys.drain(..));
            assert!(keys.is_empty());
            assert_eq!(keys.as_ptr(), storage);
            assert_eq!(batched.len, scalar.len);
            assert_eq!(batched.slots[..], scalar.slots[..]);
            (batched.len, batched.slots.len())
        };

        assert_eq!(check(Vec::new()), (0, 0));
        let unique: Vec<_> = (0..13 * BATCH as u32).collect();
        for chunk in unique[..4 * BATCH].chunks(BATCH) {
            check(chunk.to_vec());
        }
        // All these keys start at the last slot of the current table.
        let mask = 8 * BATCH - 1;
        let cluster: Vec<_> = (1_000_000..=KEY_MASK)
            .filter(|&k| Table::home(mask, k) == mask)
            .take(96)
            .collect();
        assert_eq!(cluster.len(), 96);
        for n in [BATCH, 31, 32, 33, 63, 64, 65, 127, 128, 129] {
            check(cluster.iter().copied().cycle().take(n).collect());
        }
        let end = unique.len() - cluster.len();
        for chunk in unique[4 * BATCH..end - 1].chunks(BATCH) {
            check(chunk.to_vec());
        }
        // With only one slot left before growth, duplicates still fit.
        assert_eq!(check(vec![1; BATCH]), (13 * BATCH - 1, 16 * BATCH));
        check(vec![unique[end - 1]]);
        // An empty batch at the threshold must wait for the next observation,
        // which triggers growth even if every key in the batch is a duplicate.
        assert_eq!(check(Vec::new()), (13 * BATCH, 16 * BATCH));
        assert_eq!(check(vec![0; BATCH]), (13 * BATCH, 32 * BATCH));
        check(vec![KEY_MASK, 0, KEY_MASK, KEY_MASK]);
    }

    #[test]
    fn filtered_probes_stop_at_wrapped_holes_and_singletons() {
        let cluster: Vec<_> = (1..=KEY_MASK)
            .filter(|&key| Table::home(255, key) == 255)
            .take(8)
            .collect();
        for occupied in 0..=3 {
            let start = || {
                let mut table = Table::default();
                while table.slots.len() < 256 {
                    table.grow();
                }
                table.add(&cluster[..occupied], false);
                table.add([1, 1], false);
                table
            };
            // Straddle the sampling threshold. Several pending keys can
            // see the same hole before the first new key claims it.
            for pending in [8, 39, 40, 41] {
                let mut keys = [1; 128];
                for (i, key) in keys[..pending].iter_mut().enumerate() {
                    *key = cluster[i % cluster.len()];
                }
                keys[64..72].copy_from_slice(&cluster);
                let mut scalar = start();
                for key in keys {
                    scalar.add([key], false);
                }
                let mut batched = start();
                batched.add(keys, false);
                assert_eq!(batched.len, 9);
                assert_eq!(
                    batched.slots[..],
                    scalar.slots[..],
                    "occupied={occupied} pending={pending}"
                );
            }
        }
    }

    #[test]
    fn saturated_wrapped_keys_do_not_hide_a_resize_between_observations() {
        let hot: Vec<_> = (10_000..=KEY_MASK)
            .filter(|&k| Table::home(255, k) == 255)
            .take(2)
            .collect();
        let filled = || {
            let mut t = Table::default();
            while t.slots.len() < 256 {
                t.grow();
            }
            t.add([hot[0], hot[1], hot[0], hot[1]], false);
            t.add((0..205).collect::<Vec<_>>(), false);
            assert_eq!(t.len, 207);
            assert_eq!(t.slots[255], (hot[0] << 2) | 2);
            assert_eq!(t.slots[0], (hot[1] << 2) | 2);
            t
        };
        // One previously unseen key takes the table to its load limit.
        // The very next observation must trigger growth, even if saturated.
        for pos in [0, 1, 63, 64, 65, 126, 127] {
            let mut keys = std::array::from_fn::<_, 128, _>(|i| hot[i % 2]);
            keys[pos] = 9000;
            let mut scalar = filled();
            for &key in &keys {
                scalar.add([key], false);
            }
            let mut batched = filled();
            batched.add(keys, false);
            assert_eq!(batched.len, 208);
            assert_eq!(batched.slots.len(), if pos == 127 { 256 } else { 512 });
            assert_eq!(batched.slots[..], scalar.slots[..], "pos={pos}");
        }
    }

    #[test]
    fn wrapped_collisions_preserve_the_unique_repair_and_the_tie() {
        use super::super::correct::Corrector;

        // A^19 has key zero. Force collisions at the final slot
        // and at the home of each possible non-A terminal base.
        let mut wrapped = false;
        for (base, key, alternative) in [(b'C', 1, 2), (b'G', 2, 1), (b'T', 3, 1)] {
            let home = Table::home(15, key);
            for rival in [false, true] {
                let mut counter = Counter::new();
                for (start, count) in [(home, 6), (15, 3)] {
                    for blocker in (4..).filter(|&k| Table::home(15, k) == start).take(count) {
                        counter.add(u64::from(blocker));
                    }
                }
                for x in [0, 0, key] {
                    counter.add(u64::from(x));
                }
                if rival {
                    counter.add(alternative);
                    counter.add(alternative);
                }
                let spectrum = counter.finish();
                let mut lookup = spectrum.lookup();
                let slots = lookup.tables[0];
                assert_eq!(slots.len(), 16);
                assert!([home, 15, 0].iter().all(|&i| slots[i] >> 2 >= 4));
                let (i, x) = Table::probe(slots, key, home);
                assert_eq!(x, (key << 2) | 1);
                wrapped |= i < home;
                for prefetch in [false, true] {
                    lookup.prefetch_tables = prefetch;
                    let mut seq = [b'A'; K + 1];
                    seq[K] = base;
                    let edits = Corrector::default().apply(&mut seq, &lookup);
                    assert_eq!(edits, usize::from(!rival));
                    assert_eq!(seq[K], if rival { base } else { b'A' });
                }
            }
        }
        assert!(wrapped);
    }

    #[test]
    fn bounded_batches_match_direct_slots_at_every_checkpoint_and_drain() -> Result<()> {
        let memory = "64GiB".parse().unwrap();
        let mut direct = Counter::new().bounded(memory);
        let mut small = Counter::for_replay(memory, (32 << 20) - 1);
        let mut local = Counter::for_replay(memory, 32 << 20);
        let same = |a: &Table, b: &Table| {
            assert_eq!(a.len, b.len);
            assert_eq!(&a.slots[..], &b.slots[..]);
        };
        for n in [1, 127, 128, 1023, 1024, 1025, 33_000, 67_321] {
            for j in 0..n {
                // A hot first table and a long tail of partial batches.
                let i = if j % 5 == 0 { j % TABLES } else { 0 };
                let key = ((i as u64) << KEY_BITS) | (j % 50_000) as u64;
                for counter in [&mut direct, &mut small, &mut local] {
                    counter.add(key);
                    if j % 3 == 0 {
                        counter.add(key);
                    }
                }
            }
            assert_eq!(small.resident_bytes(), direct.resident_bytes());
            if n == 1 {
                assert_eq!(local.resident_bytes(), 0);
            }
            let bytes = direct.resident_bytes();
            assert!(local.needs_spill(memory, bytes - 1)?);
            let at_limit = local.needs_spill(memory, bytes);
            if let Some(spill) = crate::memory::check_budget_result(memory, at_limit)? {
                assert!(!spill);
            }
            assert_eq!(local.resident_bytes(), bytes);
            for (a, b) in direct.tables().iter().zip(local.tables()) {
                same(a, b);
            }
        }
        for drain in [true, false] {
            // A partial batch alone crosses the bounded 3/4 threshold.
            for i in 0..193 {
                let key = (1u64 << KEY_BITS) | (80_000 + i);
                local.add(key);
                direct.add(key);
            }
            if drain {
                for (a, b) in direct.drain().zip(local.drain()) {
                    same(&a, &b);
                }
            }
        }
        for (a, b) in direct.into_tables().into_iter().zip(local.into_tables()) {
            same(&a, &b);
        }
        Ok(())
    }

    #[test]
    fn dense_table_defers_growth_without_shrinking_the_graph_hint() -> Result<()> {
        let n = 16 * BATCH;
        for limit in [crate::MemoryLimit::default(), "1GiB".parse().unwrap()] {
            let counter = Counter::new().bounded(limit).populate(1, |counter| {
                for key in 0..13 * BATCH {
                    counter.add(key as u64);
                }
                Ok(())
            })?;
            let slots = if limit.bytes().is_some() { 2 * n } else { n };
            assert_eq!(counter.resident_bytes(), (4 * slots) as u64);
            assert_eq!(counter.replay_slots(), (2 * n) as u64);
            let mut table = counter.into_tables().remove(0);
            table.add([0], limit.bytes().is_some());
            assert_eq!(table.slots.len(), 2 * n);
            assert_eq!(table.len, 13 * BATCH);
            let home = Table::home(table.slots.len() - 1, 0);
            assert_eq!(Table::probe(&table.slots, 0, home).1, 2);
        }
        Ok(())
    }

    #[test]
    fn packed_and_verbatim_counts_match_decoded_batches_after_replay() -> Result<()> {
        use super::super::{Replay, Stored};

        for spill in [false, true] {
            let mut source = Replay::new(spill, None)?;
            let mut expected = Counter::new();
            for n in [0, K - 1, K, K + 1, 151, 16_383, 16_384] {
                let mut batch = Stored::default();
                let mut seq: Vec<_> = b"TGCAAGTGACTTTGAAACCGTCAG"
                    .iter()
                    .copied()
                    .cycle()
                    .take(n)
                    .collect();
                batch.push(&seq, false);
                expected.observe(&seq);
                if n > 0 {
                    seq[n / 2] = b'N';
                }
                batch.push(&seq, true);
                expected.observe(&seq);
                source.push(batch)?;
            }
            source.rewind()?;
            let mut actual = Counter::new();
            while let Some(batch) = source.next()? {
                batch.count(&mut actual);
            }
            for (a, b) in actual.into_tables().iter().zip(expected.into_tables()) {
                assert_eq!(a.len, b.len);
                assert_eq!(&a.slots[..], &b.slots[..]);
            }
        }
        Ok(())
    }

    #[test]
    fn lookup_matches_full_word_frequencies_across_modes() -> Result<()> {
        use std::collections::HashMap;

        let prefix = 37u64 << KEY_BITS;
        let last = (1u64 << (2 * K)) - 1;
        let mut words = vec![0, 0, 0, last, last - 1, last - 1, u64::from(KEY_MASK)];
        // One dense shard with both full batches and a partial tail. Put
        // identical suffixes in another shard with different frequencies.
        for i in 0..52_001u64 {
            let key = (i * 1_000_003) & u64::from(KEY_MASK);
            words.push(prefix | key);
            if i % 5 == 0 {
                words.extend([prefix | key, prefix | key, key]);
            }
        }
        let mut reference = HashMap::new();
        for &word in &words {
            *reference.entry(word).or_insert(0usize) += 1;
        }
        let check = |spectrum: Spectrum| -> Result<()> {
            let lookup = spectrum.lookup();
            for word in words
                .iter()
                .copied()
                .chain((0..60_000).map(|k| prefix | k))
                .chain([1 << KEY_BITS, last - 2, last ^ (1 << KEY_BITS)])
            {
                let expected = reference.get(&word).copied().unwrap_or(0).min(2);
                assert_eq!(usize::from(lookup.count(word)), expected, "{word}");
            }
            spectrum.check()
        };
        assert_eq!(Counter::new().finish().lookup().count(0), 0);
        for (workers, limit) in [(0, None), (1, None), (4, None), (4, Some("1GiB"))] {
            let mut counter = Counter::new();
            if let Some(limit) = limit {
                counter = counter.bounded(limit.parse().unwrap());
            }
            let counter = counter.populate(workers, |c| {
                for &word in &words {
                    c.add(word);
                }
                Ok(())
            })?;
            check(counter.finish())?;
        }
        #[cfg(any(target_os = "linux", target_os = "macos"))]
        for (entries, limit) in [0, 4096 * TABLES].into_iter().flat_map(|n| {
            [crate::MemoryLimit::default(), "1B".parse().unwrap()].map(|limit| (n, limit))
        }) {
            let dir = tempfile::tempdir()?;
            let path = Some(dir.path());
            let mut runs = Spill::new(entries, path)?;
            let mut counter = Counter::new().bounded("1GiB".parse().unwrap());
            for batch in words.chunks(10_001) {
                for &word in batch {
                    counter.add(word);
                }
                counter.spill(&mut runs)?;
            }
            let spectrum = Spectrum::merge(runs, path, limit)?;
            assert_eq!(
                matches!(spectrum, Spectrum::Paged(_)),
                limit.bytes().is_some()
            );
            check(spectrum)?;
        }
        Ok(())
    }

    #[test]
    fn resident_pages_start_at_the_same_size_despite_different_load_limits() {
        for (budgeted, load) in [(true, 12), (false, 13)] {
            let mut table = Table::default();
            let n = 32_768 / 16 * load;
            for i in 0..n {
                table.add([i], budgeted);
            }
            assert_eq!(table.slots.len(), 32_768);
            assert!(!table.slots.is_anonymous());
            table.add([0], budgeted);
            assert_eq!(table.slots.len(), 65_536);
            assert_eq!(table.len, n as usize);
            assert_eq!(table.slots.is_anonymous(), cfg!(unix));
            assert_eq!(table.slots.disk_bytes(), 0);
        }
    }

    #[test]
    fn large_table_growth_returns_pages_in_both_modes_and_preserves_counts() {
        let prefix = 17u64 << KEY_BITS;
        for limit in [crate::MemoryLimit::default(), "1GiB".parse().unwrap()] {
            let spectrum = Counter::new()
                .bounded(limit)
                .populate(1, |counter| {
                    for i in 0..100_000 {
                        counter.add(prefix | i);
                        if i % 3 == 0 {
                            counter.add(prefix | i);
                        }
                    }
                    Ok(())
                })
                .unwrap()
                .finish();
            let Spectrum::Tables(tables) = &spectrum else {
                panic!("unexpected spill");
            };
            let slots = &tables[17].slots;
            assert_eq!(slots.disk_bytes(), 0);
            assert_eq!(slots.is_anonymous(), cfg!(unix));
            let spectrum = spectrum.lookup();
            for i in 0..100_000 {
                assert_eq!(spectrum.count(prefix | i), 1 + u8::from(i % 3 == 0));
            }
            assert_eq!(spectrum.count(prefix | 100_000), 0);
        }
    }

    #[test]
    fn spill_width_depends_on_the_first_batch_and_preserves_saturated_counts() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = Some(dir.path());
        for (n, width) in [(4096 * TABLES - 1, 8), (4096 * TABLES, 4)] {
            let mut counter = Counter::new().bounded("1GiB".parse().unwrap());
            let key = |i: usize| (((i % TABLES) as u64) << KEY_BITS) | (i / TABLES) as u64;
            for i in 0..n {
                counter.add(key(i));
            }
            let mut runs = counter.start_spill(path)?;
            counter.spill(&mut runs)?;
            assert_eq!(runs.written(), n as u64 * width);
            assert_eq!(counter.resident_bytes(), 0);
            for i in 0..70 {
                for k in [0, key(n - 1), (1u64 << (2 * K)) - 1] {
                    counter.add(k);
                    if i % 3 == 0 {
                        counter.add(k);
                    }
                }
                counter.spill(&mut runs)?;
            }
            assert_eq!(runs.written(), (n as u64 + 210) * width);
            assert_eq!(runs.count(), n as u64 + 210);
            let spectrum = Spectrum::merge(runs, path, crate::MemoryLimit::default())?;
            let lookup = spectrum.lookup();
            for i in (0..n).step_by(1009).chain([n - 1]) {
                assert_eq!(
                    lookup.count(key(i)),
                    if i == 0 || i == n - 1 { 2 } else { 1 }
                );
            }
            assert_eq!(lookup.count(key(n)), 0);
            assert_eq!(lookup.count((1u64 << (2 * K)) - 1), 2);
            spectrum.check()?;
        }
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn spilled_spectrum_saturates_across_tables_pages_and_runs() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let mut runs = Spill::new(0, Some(dir.path()))?;
        let mut counter = Counter::new();
        for pass in 0..4 {
            for i in 0..5000u64 {
                if pass <= i % 3 {
                    counter.add(((i % 256) << KEY_BITS) | i);
                }
            }
            counter.spill(&mut runs)?;
        }
        let counts = Spectrum::merge(runs, Some(dir.path()), crate::MemoryLimit::default())?;
        assert!(matches!(counts, Spectrum::Packed { .. }));
        let lookup = counts.lookup();
        for i in 0..5000u64 {
            let key = ((i % 256) << KEY_BITS) | i;
            assert_eq!(lookup.count(key), (1 + i % 3).min(2) as u8);
            assert_eq!(lookup.count(key + 5000), 0);
        }
        counts.check()
    }

    #[test]
    fn exact_counts_survive_collisions_and_per_table_growth() {
        let mut counter = Counter::new();
        let prefix = 137_u64 << KEY_BITS;
        let common_suffix = |i: u64| (138_u64 << KEY_BITS) | (i << 16) | 0x5555;
        for i in 0..5000_u64 {
            for _ in 0..i % 4 {
                counter.add(prefix | i);
                counter.add(common_suffix(i));
            }
        }
        let spectrum = counter.finish();
        let spectrum = spectrum.lookup();
        for i in 0..5000_u64 {
            assert_eq!(spectrum.count(prefix | i), (i % 4).min(2) as u8);
            assert_eq!(spectrum.count(common_suffix(i)), (i % 4).min(2) as u8);
            assert_eq!(spectrum.count(i), 0);
        }
    }

    #[test]
    fn full_batches_and_partial_tails_count_the_same_keys_in_distinct_tables() {
        let mut counter = Counter::new();
        let prefix = (TABLES as u64 - 1) << KEY_BITS;
        let keys = [0, (1 << (K * 2)) - 1, KEY_MASK as u64];
        for key in keys {
            counter.add(key);
        }
        for i in 0..2 * BATCH + 1 {
            counter.add(prefix | (i % (BATCH + 1)) as u64);
        }
        let spectrum = counter.finish();
        let spectrum = spectrum.lookup();
        for key in keys {
            assert_eq!(spectrum.count(key), 1);
        }
        for i in 0..BATCH {
            assert_eq!(spectrum.count(prefix | i as u64), 2);
        }
        assert_eq!(spectrum.count(prefix | BATCH as u64), 1);
        assert_eq!(spectrum.count(prefix | (BATCH + 1) as u64), 0);
    }
}
