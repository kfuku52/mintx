//! Exact canonical 19-mer counts, saturated at two observations.
//!
//! The high eight bits select one of 256 tables. A slot stores the other
//! 30 key bits and a two-bit count. Tables grow independently, avoiding a
//! second full-sized allocation while rehashing a large read set.

use crate::scratch::{Array, Runs, Sorted};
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
    fn find(slots: &[u32], key: u32) -> usize {
        let hash = (key ^ (key >> 16)).wrapping_mul(0x9e37_79b9);
        let mask = slots.len() - 1;
        let mut i = (hash ^ (hash >> 16)) as usize & mask;
        while slots[i] != 0 && slots[i] >> 2 != key {
            i = (i + 1) & mask;
        }
        i
    }

    #[cold]
    fn grow(&mut self, budgeted: bool) {
        let n = (2 * self.slots.len()).max(16);
        let next = if budgeted {
            vec![0; n].into()
        } else {
            Array::resident_slots(n, 0)
        };
        let old = std::mem::replace(&mut self.slots, next);
        let slots = &mut self.slots[..];
        for &x in old.iter() {
            if x != 0 {
                let i = Self::find(slots, x >> 2);
                slots[i] = x;
            }
        }
    }

    fn add(&mut self, keys: impl Iterator<Item = u32>, budgeted: bool) {
        // Resolve the backing storage once per batch, refreshing the
        // slice only when the original per-key growth check fires.
        let mut slots = &mut self.slots[..];
        for key in keys {
            if 4 * self.len >= 3 * slots.len() {
                self.grow(budgeted);
                slots = &mut self.slots[..];
            }
            let i = Self::find(slots, key);
            let new = slots[i] == 0;
            self.len += usize::from(new);
            slots[i] = (key << 2) | if new { 1 } else { 2 };
        }
    }
}

impl crate::counting::Table for Table {
    type Key = u32;
    const BATCH: usize = BATCH;
    fn insert(&mut self, key: u32) {
        self.add(std::iter::once(key), false);
    }
    fn insert_batch(&mut self, keys: impl Iterator<Item = u32>) {
        self.add(keys, false);
    }
    fn insert_bounded(&mut self, key: u32) {
        self.add(std::iter::once(key), true);
    }
}

pub(super) type Counter = crate::counting::Counter<Table>;

impl Counter {
    pub(super) fn new() -> Self {
        Self::empty(TABLES)
    }

    #[inline]
    pub(super) fn add(&mut self, word: u64) {
        self.push((word >> KEY_BITS) as usize, word as u32 & KEY_MASK);
    }

    pub(super) fn resident_bytes(&self) -> u64 {
        self.tables().iter().map(|t| 4 * t.slots.len() as u64).sum()
    }

    pub(super) fn spill(&mut self, runs: &mut Runs<u64>) -> Result<()> {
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

// Use 14 bits as a directory index in a merged table. Each entry needs
// only a 24-bit suffix and the two count bits, with no empty hash slots.
const SUFFIX: usize = 24;
const PREFIXES: usize = 1 << (2 * K - SUFFIX);
const MASK: u32 = (1 << (SUFFIX + 2)) - 1;

/// Correction can only query a fully flushed spectrum.
pub(super) enum Spectrum {
    Tables(Vec<Table>),
    Packed {
        offsets: Vec<usize>,
        entries: Array<u32>,
    },
    Paged(Sorted<u64>),
}

impl Spectrum {
    pub(super) fn merge(
        runs: Runs<u64>,
        dir: Option<&Path>,
        memory: crate::MemoryLimit,
    ) -> Result<Self> {
        // The sum of all run lengths bounds the merged size even when
        // no key repeats. Leave at least half the free space for replay.
        let bytes = runs.written() / 2 + ((PREFIXES + 1) * size_of::<usize>()) as u64;
        if bytes <= memory.available()? / 2 {
            let mut offsets = Vec::with_capacity(PREFIXES + 1);
            let mut entries: Array<u32> = Vec::new().into();
            entries.reserve_batch((runs.written() / 8) as usize)?;
            let mut previous = None;
            runs.visit(dir, |v| {
                let key = v >> 2;
                if previous == Some(key) {
                    *entries.last_mut().unwrap() = (v as u32 & MASK & !3) | 2;
                } else {
                    offsets.resize((key >> SUFFIX) as usize + 1, entries.len());
                    entries.push(v as u32 & MASK);
                    previous = Some(key);
                }
                Ok(())
            })?;
            offsets.resize(PREFIXES + 1, entries.len());
            return Ok(Self::Packed { offsets, entries });
        }
        let disk = runs.index(dir, |prev, next| {
            if *prev >> 2 != next >> 2 {
                return false;
            }
            *prev = (next & !3) | 2;
            true
        })?;
        Ok(Self::Paged(disk))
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

    #[inline]
    pub fn count(&self, word: u64) -> u8 {
        let Self::Tables(tables) = self else {
            return self.count_merged(word);
        };
        let slots = &tables[(word >> KEY_BITS) as usize].slots[..];
        if slots.is_empty() {
            return 0;
        }
        let key = word as u32 & KEY_MASK;
        (slots[Table::find(slots, key)] & 3) as u8
    }

    // Keep the binary search and paged probe buffer out of the resident
    // lookup loop, which runs once per correction window.
    #[inline(never)]
    fn count_merged(&self, word: u64) -> u8 {
        match self {
            Self::Packed { offsets, entries } => {
                let prefix = (word >> SUFFIX) as usize;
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn large_table_growth_preserves_counts_and_budgeted_storage() {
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
            assert_eq!(slots.is_anonymous(), cfg!(unix) && limit.bytes().is_none());
            for i in 0..100_000 {
                assert_eq!(spectrum.count(prefix | i), 1 + u8::from(i % 3 == 0));
            }
            assert_eq!(spectrum.count(prefix | 100_000), 0);
        }
    }

    #[cfg(unix)]
    #[test]
    fn spilled_spectrum_saturates_across_tables_pages_and_runs() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let mut runs = Runs::new(Some(dir.path()))?;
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
        for i in 0..5000u64 {
            let key = ((i % 256) << KEY_BITS) | i;
            assert_eq!(counts.count(key), (1 + i % 3).min(2) as u8);
            assert_eq!(counts.count(key + 5000), 0);
        }
        counts.check()
    }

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
