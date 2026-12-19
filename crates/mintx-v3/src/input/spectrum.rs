//! Exact canonical 19-mer counts, saturated at two observations.
//!
//! The high eight bits select one of 256 tables. A slot stores the other
//! 30 key bits and a two-bit count. Tables grow independently, avoiding a
//! second full-sized allocation while rehashing a large read set.

pub(super) const K: usize = 19;
const KEY_BITS: usize = 30;
const KEY_MASK: u32 = (1 << KEY_BITS) - 1;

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
}

pub(super) struct Spectrum {
    tables: [Table; 1 << (2 * K - KEY_BITS)],
}

impl Spectrum {
    pub fn new() -> Self {
        Self {
            tables: std::array::from_fn(|_| Table::default()),
        }
    }

    #[inline]
    pub fn add(&mut self, word: u64) {
        self.tables[(word >> KEY_BITS) as usize].insert(word as u32 & KEY_MASK);
    }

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
        let mut spectrum = Spectrum::new();
        let prefix = 137_u64 << KEY_BITS;
        for i in 0..5000_u64 {
            for _ in 0..i % 4 {
                spectrum.add(prefix | i);
            }
        }
        for i in 0..5000_u64 {
            assert_eq!(spectrum.count(prefix | i), (i % 4).min(2) as u8);
            assert_eq!(spectrum.count(i), 0);
        }
        for key in [0, (1 << (K * 2)) - 1, KEY_MASK as u64] {
            spectrum.add(key);
            assert_eq!(spectrum.count(key), 1);
        }
    }
}
