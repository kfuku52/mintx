//! Exact canonical 19-mer counts, saturated at two observations.
//!
//! The high eight bits select one of 256 tables. A slot stores the other
//! 30 key bits and a two-bit count. Tables grow independently, avoiding a
//! second full-sized allocation while rehashing a large read set.

pub(super) const K: usize = 19;
const KEY_BITS: usize = 30;
const KEY_MASK: u32 = (1 << KEY_BITS) - 1;
const TABLES: usize = 1 << (2 * K - KEY_BITS);
const BATCH: usize = 4096;

#[derive(Default)]
struct Table {
    slots: Vec<u32>,
    len: usize,
}

impl Table {
    #[inline]
    fn find(&self, key: u32) -> usize {
        let hash = (key ^ (key >> 16)).wrapping_mul(0x9e37_79b9);
        let mask = self.slots.len() - 1;
        let mut i = (hash ^ (hash >> 16)) as usize & mask;
        while self.slots[i] != 0 && self.slots[i] >> 2 != key {
            i = (i + 1) & mask;
        }
        i
    }

    #[cold]
    fn grow(&mut self) {
        let n = (2 * self.slots.len()).max(16);
        for x in std::mem::replace(&mut self.slots, vec![0; n]) {
            if x != 0 {
                let i = self.find(x >> 2);
                self.slots[i] = x;
            }
        }
    }

    fn insert(&mut self, key: u32) {
        if 4 * self.len >= 3 * self.slots.len() {
            self.grow();
        }
        let i = self.find(key);
        if self.slots[i] == 0 {
            self.slots[i] = (key << 2) | 1;
            self.len += 1;
        } else {
            self.slots[i] = (key << 2) | 2;
        }
    }

    fn flush(&mut self, pending: &mut Vec<u32>) {
        for key in pending.drain(..) {
            self.insert(key);
        }
    }
}

/// Keep insertions local to one table while retaining encounter order
/// within each table. At most 4 MiB of keys wait across all 256 buffers.
pub(super) struct Counter {
    tables: [Table; TABLES],
    pending: [Vec<u32>; TABLES],
}

impl Counter {
    pub fn new() -> Self {
        Self {
            tables: std::array::from_fn(|_| Table::default()),
            pending: std::array::from_fn(|_| Vec::new()),
        }
    }

    #[inline]
    pub fn add(&mut self, word: u64) {
        let i = (word >> KEY_BITS) as usize;
        let pending = &mut self.pending[i];
        pending.push(word as u32 & KEY_MASK);
        if pending.len() == BATCH {
            self.tables[i].flush(pending);
        }
    }

    pub fn finish(mut self) -> Spectrum {
        for (table, pending) in self.tables.iter_mut().zip(&mut self.pending) {
            table.flush(pending);
        }
        Spectrum {
            tables: self.tables,
        }
    }
}

/// Correction can only query a fully flushed spectrum.
pub(super) struct Spectrum {
    tables: [Table; TABLES],
}

impl Spectrum {
    #[inline]
    pub fn count(&self, word: u64) -> u8 {
        let table = &self.tables[(word >> KEY_BITS) as usize];
        if table.slots.is_empty() {
            return 0;
        }
        let key = word as u32 & KEY_MASK;
        (table.slots[table.find(key)] & 3) as u8
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_counts_survive_collisions_and_per_table_growth() {
        let mut counter = Counter::new();
        let prefix = 137_u64 << KEY_BITS;
        for i in 0..5000_u64 {
            for _ in 0..i % 4 {
                counter.add(prefix | i);
            }
        }
        let spectrum = counter.finish();
        for i in 0..5000_u64 {
            assert_eq!(spectrum.count(prefix | i), (i % 4).min(2) as u8);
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
