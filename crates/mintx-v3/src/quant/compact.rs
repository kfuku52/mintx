//! An exact resident index for merged seed runs that fit after sorting.
use super::{Site, MAX_OCCURRENCES, SEEDS};
use crate::{
    scratch::{Array, Runs, SortedStream},
    MemoryLimit,
};
use anyhow::Result;
use std::path::Path;

// The directory supplies the high 20 seed bits. Within each prefix the
// records sort by the remaining 30 bits, target, position and orientation.
const PREFIX_BITS: usize = 20;
const PREFIXES: usize = 1 << PREFIX_BITS;
const SUFFIX_BITS: usize = SEEDS.k * 2 - PREFIX_BITS;
const SUFFIX_MASK: u64 = (1 << SUFFIX_BITS) - 1;
const TARGET_BITS: usize = 17;
const POSITION_BITS: usize = 16;
const SITE_BITS: usize = TARGET_BITS + POSITION_BITS + 1;
const _: () = assert!(SITE_BITS + SUFFIX_BITS == 64);

fn pack(key: u64, site: Site) -> u64 {
    (key << SITE_BITS)
        | (u64::from(site.target) << (POSITION_BITS + 1))
        | (u64::from(site.position) << 1)
        | u64::from(site.forward)
}

pub(super) fn site(&record: &u64) -> Site {
    Site {
        target: (record >> (POSITION_BITS + 1)) as u32 & ((1 << TARGET_BITS) - 1),
        position: (record >> 1) as u32 & ((1 << POSITION_BITS) - 1),
        forward: record & 1 != 0,
    }
}

pub(super) struct Compact {
    offsets: Array<u32>,
    records: Array<u64>,
}

impl Compact {
    // Runs contain one full-width record per site. Size both allocations
    // before the final merge and leave at least half the free RSS for replay.
    pub(super) fn fits(targets: &[Vec<u8>], count: u64, memory: MemoryLimit) -> Result<bool> {
        if count > u64::from(u32::MAX)
            || targets.len() > 1 << TARGET_BITS
            || targets
                .iter()
                .any(|seq| seq.len() >= (1 << POSITION_BITS) + SEEDS.k)
        {
            return Ok(false);
        }
        let bytes = count * size_of::<u64>() as u64 + ((PREFIXES + 1) * size_of::<u32>()) as u64;
        Ok(bytes <= memory.available()? / 2 && !memory.pressure(bytes + (2 << 20))?)
    }

    pub(super) fn merge(runs: Runs<u128>, dir: Option<&Path>, count: usize) -> Result<Self> {
        // Both arrays drop before likelihood weights are materialized.
        // Return their pages then, even if the allocator retains large Vecs.
        let mut offsets = Array::default();
        offsets.reserve_batch(PREFIXES + 1)?;
        let mut records = Array::default();
        records.reserve_batch(count)?;
        runs.visit(dir, |value| {
            let key = (value >> 65) as u64;
            while offsets.len() <= (key >> SUFFIX_BITS) as usize {
                offsets.push(records.len() as u32);
            }
            records.push(pack(key, Site::decode(value)));
            Ok(())
        })?;
        while offsets.len() <= PREFIXES {
            offsets.push(records.len() as u32);
        }
        Ok(Self { offsets, records })
    }

    pub(super) fn get(&self, key: u64) -> Option<&[u64]> {
        let i = (key >> SUFFIX_BITS) as usize;
        let records = &self.records[self.offsets[i] as usize..self.offsets[i + 1] as usize];
        let suffix = key & SUFFIX_MASK;
        let start = records.partition_point(|&v| v >> SITE_BITS < suffix);
        let rest = &records[start..];
        let n = rest
            .iter()
            .take(MAX_OCCURRENCES + 1)
            .take_while(|&&v| v >> SITE_BITS == suffix)
            .count();
        (1..=MAX_OCCURRENCES).contains(&n).then(|| &rest[..n])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compact_bounds_cover_the_last_possible_seed_start() -> Result<()> {
        let unlimited = MemoryLimit::default();
        let mut targets = vec![Vec::new(); 1 << TARGET_BITS];
        targets[0].resize((1 << POSITION_BITS) - 1 + SEEDS.k, b'N');
        let last = u64::from(u32::MAX);
        assert!(Compact::fits(&targets, last, unlimited)?);
        assert!(!Compact::fits(&targets, last + 1, unlimited)?);
        targets[0].push(b'N');
        assert!(!Compact::fits(&targets, 1, unlimited)?);
        targets[0].pop();
        targets.push(Vec::new());
        assert!(!Compact::fits(&targets, 1, unlimited)?);
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn prefix_edges_and_occurrence_limits_span_runs() -> Result<()> {
        let mut runs = Runs::new(None)?;
        let high = (1_u128 << (SEEDS.k * 2)) - 1;
        let next = 1_u128 << SUFFIX_BITS;
        let last_site =
            ((1_u128 << TARGET_BITS) - 1) << 33 | ((1_u128 << POSITION_BITS) - 1) << 1 | 1;
        runs.write(&mut [(high << 65) | last_site, next << 65, 0])?;
        for i in (0..=MAX_OCCURRENCES).rev() {
            let mut sites = [
                (7_u128 << 65) | ((i as u128) << 33),
                (8_u128 << 65) | ((i as u128) << 1),
            ];
            runs.write(&mut sites[..if i == MAX_OCCURRENCES { 1 } else { 2 }])?;
        }
        let count = runs.written() as usize / size_of::<u128>();
        let compact = Compact::merge(runs, None, count)?;
        for key in [0, next as u64, high as u64] {
            assert_eq!(compact.get(key).unwrap().len(), 1);
        }
        for key in [1, 7, (next * 2) as u64, high as u64 - 1] {
            assert!(compact.get(key).is_none());
        }
        let end = site(&compact.get(high as u64).unwrap()[0]);
        assert_eq!(
            (end.target, end.position, end.forward),
            (131071, 65535, true)
        );
        let list = compact.get(8).unwrap();
        assert_eq!(list.len(), MAX_OCCURRENCES);
        for (i, record) in list.iter().enumerate() {
            let site = site(record);
            assert_eq!(
                (site.target, site.position, site.forward),
                (0, i as u32, false)
            );
        }
        Ok(())
    }
}
