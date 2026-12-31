//! Exact counts for canonical pairs of oriented segments. Each block grows
//! independently, so a resize never copies the entire set of fragment links.
use super::{key, Handle};
use crate::scratch::{Runs, Sorted};
use anyhow::{Context, Result};
use std::collections::HashMap;
use std::path::Path;

// The block number supplies the high bits of the first segment ID. A slot
// holds its 10 low bits and strand, the full second handle and a 21-bit
// count. Zero means empty, even when both handles are zero.
const BLOCK_BITS: usize = 10;
const SEGMENTS_PER_BLOCK: usize = 1 << BLOCK_BITS;
const COUNT_BITS: usize = 64 - 32 - (BLOCK_BITS + 1);
const INLINE_MAX: u64 = (1 << COUNT_BITS) - 1;
const BATCH: usize = 512;

fn pack(a: Handle, b: Handle) -> u64 {
    let low = (a.index() % SEGMENTS_PER_BLOCK) * 2 + a.strand();
    ((low as u64) << 32) | (b.index() * 2 + b.strand()) as u64
}

fn oriented(value: usize) -> Handle {
    let id = Handle::new(value >> 1);
    if value & 1 == 0 {
        id
    } else {
        id.rev()
    }
}

#[derive(Default)]
pub(super) struct Block {
    slots: Vec<u64>,
    size: usize,
    // Only counts above INLINE_MAX need separate storage. Keep the same
    // saturating u32 semantics as segment votes, even at extreme depth.
    overflow: HashMap<u64, u32>,
}

impl Block {
    #[inline]
    fn home(mask: usize, key: u64) -> usize {
        // The first handle occupies the high half. Start with the
        // high product bits so nearby pairs varying together do not
        // cancel each other in a fold across the two handles.
        let h = key.wrapping_mul(0x85eb_ca77_c2b2_ae63);
        h.rotate_right(32) as usize & mask
    }

    #[inline]
    fn probe(&self, key: u64, mut i: usize) -> (usize, u64) {
        let mask = self.slots.len() - 1;
        loop {
            let slot = self.slots[i];
            if slot == 0 || slot >> COUNT_BITS == key {
                return (i, slot);
            }
            i = (i + 1) & mask;
        }
    }

    #[inline]
    fn find(&self, key: u64) -> usize {
        self.probe(key, Self::home(self.slots.len() - 1, key)).0
    }

    #[cold]
    fn grow(&mut self) {
        let cap = (self.slots.len() * 2).max(16);
        for value in std::mem::replace(&mut self.slots, vec![0; cap]) {
            if value != 0 {
                let home = Self::home(cap - 1, value >> COUNT_BITS);
                let i = crate::counting::vacant_slot(&self.slots, home, 0);
                self.slots[i] = value;
            }
        }
    }

    #[cold]
    fn add_overflow(&mut self, key: u64) {
        let n = self.overflow.entry(key).or_insert(INLINE_MAX as u32);
        *n = n.saturating_add(1);
    }

    #[inline]
    fn limit(&self) -> usize {
        self.slots.len() / 4 * 3
    }

    #[inline(always)]
    fn add(&mut self, key: u64) {
        if self.size >= self.limit() {
            self.grow();
        }
        self.add_from(key, Self::home(self.slots.len() - 1, key));
    }

    #[inline(always)]
    fn add_from(&mut self, key: u64, home: usize) {
        let (i, slot) = self.probe(key, home);
        if slot & INLINE_MAX < INLINE_MAX {
            self.size += usize::from(slot == 0);
            self.slots[i] = if slot == 0 {
                (key << COUNT_BITS) | 1
            } else {
                slot + 1
            };
        } else {
            self.add_overflow(key);
        }
    }

    fn count(&self, slot: u64) -> u32 {
        let n = (slot & INLINE_MAX) as u32;
        if n == INLINE_MAX as u32 {
            self.overflow
                .get(&(slot >> COUNT_BITS))
                .copied()
                .unwrap_or(n)
        } else {
            n
        }
    }
}

// Batch updates to the same block for locality. Queries and bridge scans
// are only available after draining the last partial batch in every block.
impl crate::counting::Table for Block {
    type Key = u64;
    const BATCH: usize = BATCH;
    fn insert(&mut self, key: u64) {
        self.add(key);
    }

    fn insert_batch(&mut self, keys: std::vec::Drain<'_, u64>) {
        const PREFETCH_AHEAD: usize = 32;
        let keys = keys.as_slice();
        if keys.is_empty() {
            return;
        }
        let prefetch = crate::graph::HAS_PREFETCH && size_of_val(&self.slots[..]) > 64 << 10;
        if keys.len() > self.limit() - self.size {
            // A resize can invalidate the lookahead. Keep each growth check
            // and recompute the starting slot against the current mask.
            for (i, &key) in keys.iter().enumerate() {
                if prefetch {
                    if let Some(&next) = keys.get(i + PREFETCH_AHEAD) {
                        crate::graph::prefetch(&self.slots, Self::home(self.slots.len() - 1, next));
                    }
                }
                self.add(key);
            }
            return;
        }
        let mask = self.slots.len() - 1;
        if !prefetch {
            for &key in keys {
                self.add_from(key, Self::home(mask, key));
            }
            return;
        }
        // Even if all keys are new the last insert can only reach the
        // growth threshold. Reuse each prefetched home, but probe live
        // slots in arrival order for duplicates and collisions.
        let mut homes = [0; PREFETCH_AHEAD];
        for (&key, home) in keys.iter().zip(&mut homes) {
            *home = Self::home(mask, key);
            crate::graph::prefetch(&self.slots, *home);
        }
        for (i, &key) in keys.iter().enumerate() {
            let home = &mut homes[i % PREFETCH_AHEAD];
            let start = *home;
            if let Some(&next) = keys.get(i + PREFETCH_AHEAD) {
                *home = Self::home(mask, next);
                crate::graph::prefetch(&self.slots, *home);
            }
            self.add_from(key, start);
        }
    }
}

pub(super) type Counter = crate::counting::Counter<Block>;

impl Counter {
    pub(super) fn new(segments: usize) -> Self {
        Self::empty(segments.div_ceil(SEGMENTS_PER_BLOCK))
    }

    pub(super) fn for_budget(self, memory: crate::MemoryLimit, budget: Option<u64>) -> Self {
        // One pending batch per block. Allow for vector growth and keep
        // at least seven eighths of the table budget for the slots.
        let buffers = self.tables().len() as u64 * (2 * BATCH * size_of::<u64>()) as u64;
        if budget.is_some_and(|n| buffers <= n / 8) {
            self
        } else {
            self.bounded(memory)
        }
    }

    pub(super) fn add(&mut self, (a, b): (Handle, Handle)) {
        self.push(a.index() / SEGMENTS_PER_BLOCK, pack(a, b));
    }

    // The canonical pair starts in the lower of the two blocks,
    // regardless of which strand wins. For a segment in the lowest
    // block of this path, the entire row has the same destination.
    #[inline]
    pub(super) fn add_path(&mut self, path: &[Handle]) {
        if path.len() < 2 {
            return;
        }
        // Short paths rarely repay a separate scan for the minimum.
        let lowest = (path.len() >= 8).then(|| {
            path.iter()
                .map(|x| x.index() / SEGMENTS_PER_BLOCK)
                .min()
                .unwrap()
        });
        for (i, &a) in path.iter().enumerate() {
            let tail = &path[i + 1..];
            let block = a.index() / SEGMENTS_PER_BLOCK;
            if Some(block) == lowest {
                self.extend(
                    block,
                    tail.iter().map(|&b| {
                        let (x, y) = key(a, b);
                        pack(x, y)
                    }),
                );
            } else {
                for &b in tail {
                    self.add(key(a, b));
                }
            }
        }
    }

    pub(super) fn resident_bytes(&self) -> u64 {
        self.tables()
            .iter()
            .map(|block| size_of_val(&block.slots[..]) as u64)
            .sum()
    }

    pub(super) fn spill(&mut self, runs: &mut Runs<u128>) -> Result<()> {
        spill_blocks(self.drain(), runs)
    }

    pub(super) fn finish(self) -> Links {
        Links {
            blocks: self.into_tables(),
            disk: None,
        }
    }
}

fn spill_blocks(blocks: impl Iterator<Item = Block>, runs: &mut Runs<u128>) -> Result<()> {
    let mut values = Vec::with_capacity(16384);
    for (i, block) in blocks.enumerate() {
        for &slot in block.slots.iter().filter(|&&v| v != 0) {
            let key = ((i as u128) << (BLOCK_BITS + 1 + 32)) | u128::from(slot >> COUNT_BITS);
            values.push((key << 32) | u128::from(block.count(slot)));
            if values.len() == values.capacity() {
                runs.write(&mut values)?;
                values.clear();
            }
        }
    }
    runs.write(&mut values)
}

#[derive(Default)]
pub(crate) struct Links {
    blocks: Vec<Block>,
    disk: Option<Sorted<u128>>,
}

impl Links {
    // Inference normally drops the index before representative selection.
    // Under pressure, drain finished blocks into the same exact disk index
    // used when counting spills, freeing them as we go.
    pub fn for_selection(self, memory: crate::MemoryLimit, dir: Option<&Path>) -> Result<Self> {
        if self.disk.is_some() || !memory.pressure(0)? {
            return Ok(self);
        }
        let mut runs = Runs::new(dir)?;
        spill_blocks(self.blocks.into_iter(), &mut runs)?;
        Self::merge(runs, dir)
    }

    pub(super) fn merge(runs: Runs<u128>, dir: Option<&Path>) -> Result<Self> {
        let disk = runs.index(dir, |prev, next| {
            if *prev >> 32 != next >> 32 {
                return false;
            }
            let n = (*prev as u32).saturating_add(next as u32);
            *prev = (next & !u128::from(u32::MAX)) | u128::from(n);
            true
        })?;
        Ok(Self {
            blocks: Vec::new(),
            disk: Some(disk),
        })
    }

    pub fn disk_bytes(&self) -> u64 {
        self.disk
            .as_ref()
            .map_or(0, |d| d.len() as u64 * size_of::<u128>() as u64)
    }
    pub fn check(&self) -> Result<()> {
        if let Some(d) = &self.disk {
            d.check()?;
        }
        Ok(())
    }

    pub fn get(&self, (a, b): (Handle, Handle)) -> u32 {
        if let Some(disk) = &self.disk {
            let key = ((a.index() / SEGMENTS_PER_BLOCK) as u128) << (BLOCK_BITS + 1 + 32)
                | u128::from(pack(a, b));
            return disk
                .probe(key << 32, &mut [0; Sorted::<u128>::WIDTH + 1])
                .first()
                .filter(|&&v| v >> 32 == key)
                .map_or(0, |&v| v as u32);
        }
        let block = &self.blocks[a.index() / SEGMENTS_PER_BLOCK];
        if block.size == 0 {
            return 0;
        }
        block.count(block.slots[block.find(pack(a, b))])
    }

    pub fn len(&self) -> usize {
        if let Some(disk) = &self.disk {
            return disk.len();
        }
        self.blocks.iter().map(|b| b.size).sum()
    }

    pub fn ranges(&self, threads: usize) -> Vec<std::ops::Range<usize>> {
        // Partition consecutive blocks by load, since a few blocks often
        // hold most of the links. Keep small scans on the caller.
        let n = self.len();
        if self.disk.is_some() {
            let width = n.div_ceil(threads).max(180_000);
            return (0..n.max(1))
                .step_by(width)
                .map(|i| i..(i + width).min(n))
                .collect();
        }
        let width = n.div_ceil(threads).max(180_000);
        let mut parts = Vec::new();
        let (mut start, mut count) = (0, 0);
        for (i, block) in self.blocks.iter().enumerate() {
            count += block.size;
            if count >= width && i + 1 < self.blocks.len() && parts.len() + 1 < threads {
                parts.push(start..i + 1);
                start = i + 1;
                count = 0;
            }
        }
        parts.push(start..self.blocks.len());
        parts
    }

    pub(super) fn cursor(&self, range: std::ops::Range<usize>) -> Cursor<'_> {
        Cursor {
            links: self,
            range,
            offset: 0,
            buffer: Vec::new(),
        }
    }

    #[cfg(test)]
    fn scan(
        &self,
        range: std::ops::Range<usize>,
    ) -> impl Iterator<Item = (Handle, Handle, u32)> + '_ {
        let mut cursor = self.cursor(range);
        std::iter::from_fn(move || cursor.next_from(|_| true).unwrap())
    }
}

pub(super) struct Cursor<'a> {
    links: &'a Links,
    range: std::ops::Range<usize>,
    // Slot within the current block or the current disk buffer.
    offset: usize,
    buffer: Vec<u128>,
}

impl Cursor<'_> {
    // Keep buffered reads out of the resident scan. Both paths resume
    // immediately after the last accepted link.
    #[inline(never)]
    fn next_disk(
        &mut self,
        disk: &Sorted<u128>,
        keep: impl Fn(Handle) -> bool,
    ) -> Result<Option<(Handle, Handle, u32)>> {
        loop {
            if self.offset == self.buffer.len() {
                // Each worker scans its partition sequentially. Refilling
                // 64 KiB here also bounds the space for rejected links.
                let n = self.range.len().min(65536 / size_of::<u128>());
                if n == 0 {
                    return Ok(None);
                }
                self.buffer.resize(n, 0);
                disk.read_at(self.range.start, &mut self.buffer)
                    .context("reading fragment links")?;
                self.range.start += n;
                self.offset = 0;
            }
            let value = self.buffer[self.offset];
            self.offset += 1;
            let a = oriented((value >> 64) as usize);
            if keep(a) {
                return Ok(Some((
                    a,
                    oriented((value >> 32) as u32 as usize),
                    value as u32,
                )));
            }
        }
    }

    /// The caller can rule out more starting handles after each returned pair.
    #[inline]
    pub(super) fn next_from(
        &mut self,
        keep: impl Fn(Handle) -> bool,
    ) -> Result<Option<(Handle, Handle, u32)>> {
        if let Some(disk) = &self.links.disk {
            return self.next_disk(disk, keep);
        }
        while self.range.start < self.range.end {
            let i = self.range.start;
            let block = &self.links.blocks[i];
            for j in self.offset..block.slots.len() {
                let v = block.slots[j];
                if v == 0 {
                    continue;
                }
                let key = v >> COUNT_BITS;
                let a = oriented(i * SEGMENTS_PER_BLOCK * 2 + (key >> 32) as usize);
                if keep(a) {
                    self.offset = j + 1;
                    return Ok(Some((a, oriented(key as u32 as usize), block.count(v))));
                }
            }
            self.range.start += 1;
            self.offset = 0;
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Blocking a segment after its first partner must preserve scan order,
    // including when the last block contains only one segment.
    fn check_filtered_scan(links: &Links, segments: usize) {
        for range in links.ranges(3) {
            let mut seen = vec![false; segments];
            let mut cursor = links.cursor(range.clone());
            for item @ (a, _, _) in links.scan(range) {
                if !seen[a.index()] {
                    let next = cursor.next_from(|h| !seen[h.index()]).unwrap();
                    assert_eq!(next, Some(item));
                    seen[a.index()] = true;
                }
            }
            assert!(cursor.next_from(|h| !seen[h.index()]).unwrap().is_none());
            assert!(cursor.next_from(|_| true).unwrap().is_none());
        }
    }

    #[test]
    fn path_batches_match_scalar_insertion_across_blocks_and_strands() -> Result<()> {
        let segments = 5 * SEGMENTS_PER_BLOCK;
        let mut expected = Counter::new(segments);
        let mut paths = Vec::new();
        for n in 0..=64 {
            let path: Vec<_> = (0..n)
                .map(|i| {
                    let block = (i * 3 + n) % 5;
                    let x = Handle::new(block * SEGMENTS_PER_BLOCK + (63 - i));
                    if i % 2 == 0 {
                        x
                    } else {
                        x.rev()
                    }
                })
                .collect();
            for (i, &a) in path.iter().enumerate() {
                for &b in &path[i + 1..] {
                    expected.add(key(a, b));
                }
            }
            paths.push(path);
        }
        let expected = expected.finish();
        for workers in [0, 1, 3] {
            let found = Counter::new(segments)
                .populate(workers, |c| {
                    for path in &paths {
                        c.add_path(path);
                    }
                    Ok(())
                })?
                .finish();
            assert_eq!(found.len(), expected.len());
            assert!(found.scan(0..5).eq(expected.scan(0..5)));
        }
        Ok(())
    }

    #[cfg(any(target_os = "linux", target_os = "macos"))]
    #[test]
    fn selection_can_spill_finished_blocks_without_losing_votes() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = Some(dir.path());
        let mut counter = Counter::new(3000);
        let a = (Handle::new(7), Handle::new(19).rev());
        let b = (Handle::new(2100).rev(), Handle::new(2910));
        for pair in [a, b, a] {
            counter.add(pair);
        }
        let links = counter.finish().for_selection(Default::default(), path)?;
        assert_eq!(links.disk_bytes(), 0);
        // Pressure compares free bytes against one eighth of the budget.
        let budget = "1KiB".parse::<crate::MemoryLimit>().unwrap();
        assert!(budget.pressure(0)?);
        let links = links.for_selection(budget, path)?;
        assert!(links.disk_bytes() > 0);
        assert_eq!((links.len(), links.get(a), links.get(b)), (2, 2, 1));
        links.check()?;
        assert_eq!(links.get(a), 2);
        links.check()
    }

    #[cfg(unix)]
    #[test]
    fn disk_scans_refill_independent_ranges_and_keep_probe_positions() -> Result<()> {
        let n = 6 * 4096 + 5;
        let mut runs = Runs::new(None)?;
        let mut records: Vec<_> = (0..n)
            .map(|i| ((i / 7) as u128) << 64 | (i as u128) << 32 | (i + 1) as u128)
            .collect();
        runs.write(&mut records)?;
        let links = Links::merge(runs, None)?;
        let ranges = [0..8193, 8193..16385, 16385..n];
        crate::parallel::ordered(ranges.len(), |part| {
            let range = ranges[part].clone();
            let mut scan = links.cursor(range.clone());
            for i in range {
                let (a, b) = (oriented(i / 7), oriented(i));
                if i % 511 == 0 {
                    assert_eq!(links.get((a, b)), i as u32 + 1);
                }
                if a.strand() == 0 {
                    assert_eq!(
                        scan.next_from(|h| h.strand() == 0).unwrap(),
                        Some((a, b, i as u32 + 1))
                    );
                }
            }
            assert!(scan.next_from(|_| false).unwrap().is_none());
            assert!(scan.next_from(|_| true).unwrap().is_none());
        })?;
        links.check()
    }

    #[cfg(unix)]
    #[test]
    fn external_counts_keep_strands_saturate_and_allow_empty_scans() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = Some(dir.path());
        let empty = Links::merge(Runs::new(path)?, path)?;
        assert_eq!(empty.ranges(4).len(), 1);
        assert_eq!(empty.scan(empty.ranges(4)[0].clone()).count(), 0);
        let mut runs = Runs::new(path)?;
        let mut counter = Counter::new(4000);
        let mut direct = Counter::new(4000).bounded("1G".parse().unwrap());
        let mut direct_runs = Runs::new(path)?;
        let mut expected = HashMap::new();
        for pass in 1..=3 {
            for i in 1..7000 {
                let pair = (oriented(i), oriented(7700 - i));
                counter.add(pair);
                direct.add(pair);
                expected.insert(pair, 3);
            }
            let resident: usize = direct.tables().iter().map(|b| b.size).sum();
            assert_eq!(resident, expected.len());
            assert!(direct.resident_bytes() >= (resident * size_of::<u64>()) as u64);
            counter.spill(&mut runs)?;
            direct.spill(&mut direct_runs)?;
            assert_eq!(direct.resident_bytes(), 0);
            assert_eq!(runs.written(), pass * 6999 * 16);
            assert_eq!(direct_runs.written(), runs.written());
        }
        runs.write(&mut [u32::MAX as u128, 1])?;
        direct_runs.write(&mut [u32::MAX as u128, 1])?;
        expected.insert((Handle::new(0), Handle::new(0)), u32::MAX);
        let links = Links::merge(runs, path)?;
        let direct = Links::merge(direct_runs, path)?;
        assert_eq!(links.disk_bytes(), expected.len() as u64 * 16);
        assert_eq!(direct.disk_bytes(), links.disk_bytes());
        check_filtered_scan(&links, 4000);
        assert!(links.scan(0..links.len()).eq(direct.scan(0..direct.len())));
        let actual = links
            .ranges(3)
            .into_iter()
            .flat_map(|r| links.scan(r))
            .map(|(a, b, n)| ((a, b), n))
            .collect::<HashMap<_, _>>();
        assert_eq!(actual, expected);
        for (key, count) in expected {
            assert_eq!(links.get(key), count);
            assert_eq!(direct.get(key), count);
        }
        Ok(())
    }

    #[test]
    fn packed_votes_match_full_keys_across_growth_and_partial_batches() {
        let mut expected = HashMap::new();
        let mut counter = Counter::new(4 * SEGMENTS_PER_BLOCK + 1);
        let last = Handle::new((u32::MAX / 2 - 1) as usize).rev();
        let mut add = |pair| {
            counter.add(pair);
            *expected.entry(pair).or_insert(0u32) += 1;
        };
        let zero = Handle::new(0);
        add((zero, zero));
        for i in [
            0,
            SEGMENTS_PER_BLOCK - 1,
            SEGMENTS_PER_BLOCK,
            4 * SEGMENTS_PER_BLOCK,
        ] {
            let start = Handle::new(i);
            for a in [start, start.rev()] {
                for j in 1..(BATCH * 4 + 3) {
                    let b = oriented(j);
                    for _ in 0..=j % 3 {
                        add((a, b));
                    }
                }
                add((a, last));
            }
        }
        let links = counter.finish();
        assert_eq!(links.len(), expected.len());
        check_filtered_scan(&links, 4 * SEGMENTS_PER_BLOCK + 1);
        assert_eq!(links.get((Handle::new(2 * SEGMENTS_PER_BLOCK), last)), 0);
        assert_eq!(links.get((zero.rev(), zero)), 0);
        for (&pair, &n) in &expected {
            assert_eq!(links.get(pair), n);
        }
        let observed: HashMap<_, _> = links
            .ranges(4)
            .into_iter()
            .flat_map(|r| links.scan(r))
            .map(|(a, b, n)| ((a, b), n))
            .collect();
        assert_eq!(observed, expected);
    }

    #[test]
    fn counts_survive_inline_overflow_and_saturate_without_changing_keys() {
        let mut block = Block::default();
        let key = u64::MAX >> COUNT_BITS;
        block.add(key);
        let p = block.find(key);
        block.slots[p] = (key << COUNT_BITS) | (INLINE_MAX - 1);
        block.add(key);
        assert_eq!(block.count(block.slots[p]), INLINE_MAX as u32);
        block.add(key);
        block.grow();
        let p = block.find(key);
        assert_eq!(block.count(block.slots[p]), INLINE_MAX as u32 + 1);
        block.overflow.insert(key, u32::MAX - 1);
        block.add(key);
        block.add(key);
        assert_eq!(block.count(block.slots[p]), u32::MAX);
        assert_eq!(block.slots[p] >> COUNT_BITS, key);
        assert_eq!(block.size, 1);
    }

    fn same_block(actual: &Block, scalar: &Block) {
        assert_eq!(actual.size, scalar.size);
        assert!(actual.slots.is_empty() || actual.slots.len().is_power_of_two());
        assert_eq!(actual.slots.capacity(), scalar.slots.capacity());
        assert_eq!(actual.slots.len(), scalar.slots.len());
        assert!(actual.slots == scalar.slots);
        assert_eq!(actual.overflow, scalar.overflow);
    }

    #[test]
    fn local_link_batches_match_direct_slots_at_every_checkpoint() {
        let n = 5 * SEGMENTS_PER_BLOCK;
        let memory = "64MiB".parse().unwrap();
        let mut batched = Counter::new(n).for_budget(memory, Some(32 << 20));
        let mut small = Counter::new(n).for_budget(memory, Some(16 << 10));
        let mut direct = Counter::new(n).for_budget(memory, None);
        for i in 0..1027 {
            let path: Vec<_> = (0..(i % 21 + 2))
                .map(|j| oriented((i * 19 + j * 2017) % (2 * n)))
                .collect();
            for counter in [&mut batched, &mut small, &mut direct] {
                counter.add_path(&path);
            }
            if i == 0 {
                assert_eq!(batched.resident_bytes(), 0);
                assert!(direct.resident_bytes() > 0);
                assert_eq!(small.resident_bytes(), direct.resident_bytes());
            }
            if i % 256 == 255 || i == 1026 {
                for counter in [&mut batched, &mut small] {
                    counter.flush_local();
                    for (a, b) in counter.tables().iter().zip(direct.tables()) {
                        same_block(a, b);
                    }
                }
            }
        }
    }

    #[test]
    fn batches_match_scalar_slots_through_growth_wrap_and_overflow() {
        fn check(actual: &mut Block, scalar: &mut Block, mut keys: Vec<u64>) {
            use crate::counting::Table as _;
            for &key in &keys {
                scalar.add(key);
            }
            let storage = keys.as_ptr();
            actual.insert_batch(keys.drain(..));
            assert!(keys.is_empty());
            assert_eq!(keys.as_ptr(), storage);
            same_block(actual, scalar);
        }

        let mut batched = Block::default();
        let mut scalar = Block::default();
        let capacity = 32_768;
        let limit = capacity / 4 * 3;
        let high = u64::MAX >> COUNT_BITS;
        check(&mut batched, &mut scalar, Vec::new());
        check(&mut batched, &mut scalar, vec![0, high, 0, 1, high, 1]);
        // Offset the batches so growth also happens inside the lookahead window.
        let keys: Vec<_> = (2..limit as u64 - 1).collect();
        for batch in keys.chunks(BATCH) {
            check(&mut batched, &mut scalar, batch.to_vec());
        }
        check(&mut batched, &mut scalar, Vec::new());
        assert_eq!((batched.size, batched.slots.len()), (limit, capacity));
        for block in [&mut batched, &mut scalar] {
            let zero = block.find(0);
            block.slots[zero] = INLINE_MAX - 1;
            let last = block.find(high);
            block.slots[last] = u64::MAX;
            block.overflow.insert(high, u32::MAX - 1);
        }
        // A duplicate at exactly 3/4 load must grow before updating its count.
        check(&mut batched, &mut scalar, vec![0; BATCH]);
        assert_eq!((batched.size, batched.slots.len()), (limit, 2 * capacity));
        assert_eq!(batched.overflow[&0], (INLINE_MAX + BATCH as u64 - 1) as u32);

        let mask = batched.slots.len() - 1;
        let mut cluster: Vec<_> = (100_000..2_000_000)
            .filter(|&k| Block::home(mask, k) == mask)
            .take(8)
            .collect();
        assert_eq!(cluster.len(), 8);
        cluster.extend([high, high, 0]);
        for n in [1, 2, 31, 32, 33, 63, 64, 65, BATCH - 1, BATCH, BATCH + 1] {
            let keys = cluster.iter().copied().cycle().take(n).collect();
            check(&mut batched, &mut scalar, keys);
        }
        assert_eq!(batched.overflow[&high], u32::MAX);
    }

    #[test]
    fn local_and_worker_batches_match_direct_counts_and_scan_order() -> Result<()> {
        let count = |workers, memory| -> Result<Links> {
            let counter = Counter::new(40 * SEGMENTS_PER_BLOCK)
                .bounded(memory)
                .populate(workers, |c| {
                    // Interleave 32 blocks of increasing load, with eight empty
                    // blocks and partial batches left over by the repeated pairs.
                    for i in 0..32 * BATCH {
                        let b = oriented(64 * SEGMENTS_PER_BLOCK + i);
                        for j in i / BATCH..32 {
                            let a = oriented(2 * j * SEGMENTS_PER_BLOCK + i / 8);
                            c.add((a, b));
                            if i % 7 == 0 {
                                c.add((a, b));
                            }
                        }
                    }
                    Ok(())
                })?;
            Ok(counter.finish())
        };
        let direct = count(2, "1G".parse().unwrap())?;
        let ranges = direct.ranges(2);
        assert_eq!(ranges.len(), 2);
        for workers in [0, 1, 2] {
            let got = count(workers, crate::MemoryLimit::default())?;
            assert_eq!(got.disk_bytes(), 0);
            assert_eq!(got.blocks.len(), direct.blocks.len());
            for (a, b) in got.blocks.iter().zip(&direct.blocks) {
                same_block(a, b);
            }
            assert_eq!(got.ranges(2), ranges);
            for r in &ranges {
                assert!(got.scan(r.clone()).eq(direct.scan(r.clone())));
            }
        }
        Ok(())
    }
}
