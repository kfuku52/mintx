//! Per-round postings for oriented polishing seeds. Repeated keys
//! stop contributing once they exceed the posting limit.
use super::{Seed, MAX_POSTINGS};
use anyhow::Result;
use rustc_hash::{FxHashMapSeed, FxSeededState};
use std::hash::{BuildHasher, RandomState};

// The oriented 11-mers used by polishing have at most 2^23 keys and
// MAX_POSTINGS links per key. Keep positions full width. Draft ids
// already fit in u32 because each draft comes from one input cluster.
struct Link {
    offset: usize,
    draft: u32,
    previous: u32,
}

#[derive(Default)]
struct List {
    head: u32,
    count: u32,
}

pub(super) struct Index {
    lists: FxHashMapSeed<u64, List>,
    links: Vec<Link>,
}

impl Index {
    pub(super) fn new(bases: usize) -> Self {
        // A separate seed for each table. Only packed numeric keys
        // enter the map and the iteration order is never observed.
        let seed = RandomState::new().hash_one(0u8);
        let state = FxSeededState::with_seed(seed as usize);
        // Roughly one retained seed per eight bases and fewer unique
        // keys. Cap both initial reservations for repetitive drafts.
        let hint = bases.min(512 << 10);
        Self {
            lists: FxHashMapSeed::with_capacity_and_hasher(hint / 16, state),
            links: Vec::with_capacity(hint / 8),
        }
    }

    pub(super) fn add(&mut self, id: usize, seeds: &[Seed]) -> Result<()> {
        let draft = u32::try_from(id)?;
        // Keep spare capacity modest on deep catalogs. Reserve once for
        // this draft so the hot loop rarely grows the backing allocation.
        if self.links.capacity() - self.links.len() < seeds.len() {
            self.links
                .reserve_exact((self.links.len() / 4).max(seeds.len()));
        }
        for seed in seeds {
            let list = self.lists.entry(seed.oriented_key()).or_default();
            if (list.count as usize) < MAX_POSTINGS {
                let previous = list.head;
                list.head = u32::try_from(self.links.len())?;
                self.links.push(Link {
                    offset: seed.offset,
                    draft,
                    previous,
                });
                list.count += 1;
            } else {
                // Keep the key masked even if more drafts arrive.
                list.count = MAX_POSTINGS as u32 + 1;
            }
        }
        Ok(())
    }

    pub(super) fn get(&self, key: u64) -> impl Iterator<Item = (usize, usize)> + '_ {
        let (mut next, count) = match self.lists.get(&key) {
            Some(list) if list.count as usize <= MAX_POSTINGS => (list.head, list.count),
            _ => (0, 0),
        };
        // The count bounds the walk. The first link's predecessor
        // is never used as an index.
        (0..count).map(move |_| {
            let hit = &self.links[next as usize];
            next = hit.previous;
            (hit.draft as usize, hit.offset)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::long::denovo::sketch;
    use mintx_kmer::reverse_complement_sequence;

    const TEMPLATE: &[u8] = b"ACTAGGTCAATGCGTACTTCAGTTGACTCTCAATAGACGGTAGATACC";

    #[test]
    fn links_preserve_each_strands_order_and_mask_only_overfull_keys() {
        let mut index = Index::new(0);
        let mut forward = sketch(TEMPLATE, 11)[0];
        let mut reverse = sketch(&reverse_complement_sequence(TEMPLATE), 11)
            .into_iter()
            .find(|s| s.key() == forward.key())
            .unwrap();
        assert_ne!(forward.oriented_key(), reverse.oriented_key());
        assert!(index.get(forward.oriented_key()).next().is_none());
        for id in (0..MAX_POSTINGS).rev() {
            forward.offset = id * 7;
            reverse.offset = usize::MAX - id;
            index.add(id, &[forward, reverse]).unwrap();
        }
        let positions =
            |seed: Seed, index: &Index| index.get(seed.oriented_key()).collect::<Vec<_>>();
        assert_eq!(
            positions(forward, &index),
            (0..MAX_POSTINGS).map(|i| (i, i * 7)).collect::<Vec<_>>()
        );
        let expected: Vec<_> = (0..MAX_POSTINGS).map(|i| (i, usize::MAX - i)).collect();
        assert_eq!(positions(reverse, &index), expected);
        for id in MAX_POSTINGS..2 * MAX_POSTINGS {
            index.add(id, &[forward]).unwrap();
            assert!(positions(forward, &index).is_empty());
        }
        assert_eq!(positions(reverse, &index), expected);
        assert_eq!(index.links.len(), 2 * MAX_POSTINGS);
    }

    #[test]
    fn growing_lists_retain_the_full_range_of_cluster_ids_and_offsets() {
        let mut index = Index::new(1);
        let mut seeds = sketch(TEMPLATE, 11);
        assert!(!seeds.is_empty());
        for seed in &mut seeds {
            seed.offset = usize::MAX - seed.offset;
        }
        index.add(u32::MAX as usize, &seeds).unwrap();
        for seed in seeds {
            assert!(index
                .get(seed.oriented_key())
                .eq([(u32::MAX as usize, seed.offset)]));
        }
    }
}
