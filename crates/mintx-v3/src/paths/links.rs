//! Exact counts for canonical pairs of oriented segments. Each block grows
//! independently, so a resize never copies the entire set of fragment links.
use super::Handle;
use std::collections::HashMap;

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
struct Block {
    slots: Vec<u64>,
    size: usize,
    // Only counts above INLINE_MAX need separate storage. Keep the same
    // saturating u32 semantics as segment votes, even at extreme depth.
    overflow: HashMap<u64, u32>,
}

impl Block {
    #[inline]
    fn find(&self, key: u64) -> usize {
        let h = key.wrapping_mul(0x9e37_79b9_7f4a_7c15);
        let mask = self.slots.len() - 1;
        let mut i = (h ^ (h >> 32)) as usize & mask;
        while self.slots[i] != 0 && self.slots[i] >> COUNT_BITS != key {
            i = (i + 1) & mask;
        }
        i
    }

    #[cold]
    fn grow(&mut self) {
        let cap = (self.slots.len() * 2).max(16);
        for value in std::mem::replace(&mut self.slots, vec![0; cap]) {
            if value != 0 {
                let i = self.find(value >> COUNT_BITS);
                self.slots[i] = value;
            }
        }
    }

    fn add(&mut self, key: u64) {
        if self.size >= self.slots.len() / 4 * 3 {
            self.grow();
        }
        let pos = self.find(key);
        let slot = &mut self.slots[pos];
        if *slot == 0 {
            *slot = (key << COUNT_BITS) | 1;
            self.size += 1;
        } else if *slot & INLINE_MAX < INLINE_MAX {
            *slot += 1;
        } else {
            let n = self.overflow.entry(key).or_insert(INLINE_MAX as u32);
            *n = n.saturating_add(1);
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
pub(super) struct Counter {
    blocks: Vec<Block>,
    pending: Vec<Vec<u64>>,
}

impl Counter {
    pub fn new(segments: usize) -> Self {
        let n = segments.div_ceil(SEGMENTS_PER_BLOCK);
        Self {
            blocks: (0..n).map(|_| Block::default()).collect(),
            pending: vec![Vec::new(); n],
        }
    }

    pub fn add(&mut self, (a, b): (Handle, Handle)) {
        let i = a.index() / SEGMENTS_PER_BLOCK;
        self.pending[i].push(pack(a, b));
        if self.pending[i].len() == BATCH {
            self.flush(i);
        }
    }

    fn flush(&mut self, i: usize) {
        let block = &mut self.blocks[i];
        for key in self.pending[i].drain(..) {
            block.add(key);
        }
    }

    pub fn finish(mut self) -> Links {
        for i in 0..self.blocks.len() {
            self.flush(i);
        }
        Links(self.blocks)
    }
}

#[derive(Default)]
pub(super) struct Links(Vec<Block>);

impl Links {
    pub fn get(&self, (a, b): (Handle, Handle)) -> u32 {
        let block = &self.0[a.index() / SEGMENTS_PER_BLOCK];
        if block.size == 0 {
            return 0;
        }
        block.count(block.slots[block.find(pack(a, b))])
    }

    pub fn len(&self) -> usize {
        self.0.iter().map(|b| b.size).sum()
    }

    pub fn iter(&self) -> impl Iterator<Item = (Handle, Handle, u32)> + '_ {
        self.0.iter().enumerate().flat_map(|(i, block)| {
            block
                .slots
                .iter()
                .copied()
                .filter(|&v| v != 0)
                .map(move |v| {
                    let key = v >> COUNT_BITS;
                    let a = oriented(i * SEGMENTS_PER_BLOCK * 2 + (key >> 32) as usize);
                    let b = oriented(key as u32 as usize);
                    (a, b, block.count(v))
                })
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
        assert_eq!(links.get((Handle::new(2 * SEGMENTS_PER_BLOCK), last)), 0);
        assert_eq!(links.get((zero.rev(), zero)), 0);
        for (&pair, &n) in &expected {
            assert_eq!(links.get(pair), n);
        }
        let observed: HashMap<_, _> = links.iter().map(|(a, b, n)| ((a, b), n)).collect();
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
}
