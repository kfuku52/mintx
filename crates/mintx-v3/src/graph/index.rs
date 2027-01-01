//! Insert-only dictionary for the raw graph. Store the 64-bit syncmer once,
//! in vertex ID order. For 2^p slots an unoriented vertex index fits in p bits.
//! Keep a fingerprint in the remaining high bits and verify every match
//! against the full key. The 75% load limit leaves the all-ones index free.
use super::{prefetch, Graph, Handle, Vertex, HAS_PREFETCH};
use crate::scratch::Array;

const EMPTY: u32 = u32::MAX;
const GROUP: usize = 128;

pub(super) struct Index {
    slots: Array<u32>,
}

impl Index {
    pub fn new() -> Self {
        Self {
            slots: vec![EMPTY; 1024].into(),
        }
    }

    // Correction can collapse many distinct words. Unlike the graph
    // arrays, slots must be filled eagerly. Start one doubling below
    // the key reservation, capped at 64 MiB, then grow on demand.
    pub fn for_writer(capacity: usize) -> Self {
        let n = (capacity / 2).clamp(1024, 1 << 24).next_power_of_two();
        Self {
            slots: Array::resident_slots(n, EMPTY),
        }
    }

    pub fn resolve(
        &mut self,
        keys: &mut Array<u64>,
        mut batch: super::Prepared,
    ) -> anyhow::Result<super::Resolved> {
        super::check_handles(keys.len(), batch.seeds.len())?;
        keys.extend_hint(batch.seeds.len());
        // Probe independent home slots together before following any of
        // their IDs. These are hints only: collisions, insertions and even
        // a resize can intervene. An ID always names the same key, so an
        // exact match in the live array is sufficient.
        let mut previous = 0;
        for seeds in batch.seeds.chunks_mut(GROUP) {
            let mask = (self.slots.len() - 1) as u32;
            // Keep full fingerprints separate from the ephemeral hints. A
            // miss can use the same hash even if insertion needs a new mask.
            let mut hashes = [0u32; GROUP];
            let mut hints = [0u32; GROUP];
            for (seed, hash) in seeds.iter().zip(&mut hashes) {
                *hash = Self::fingerprint(seed.key());
                prefetch(&self.slots, (*hash & mask) as usize);
            }
            for (hint, &hash) in hints.iter_mut().zip(&hashes[..seeds.len()]) {
                // XOR away the expected tag. A match leaves just the ID.
                // Mismatches usually fail the bounds check without an
                // unrelated key load. Always verify the full key below.
                *hint = self.slots[(hash & mask) as usize] ^ (hash & !mask);
                prefetch(keys, *hint as usize);
            }
            for ((seed, &hint), &hash) in seeds.iter_mut().zip(&hints).zip(&hashes) {
                let hint = hint as usize;
                let key = seed.key();
                // Consecutive IDs are common in both directions. Neither
                // a hint nor a neighbor match implies an edge.
                let index = if keys.get(hint) == Some(&key) {
                    hint
                } else if previous + 1 < keys.len() && keys[previous + 1] == key {
                    previous + 1
                } else if previous > 0 && keys[previous - 1] == key {
                    previous - 1
                } else {
                    self.intern_hashed(keys, key, hash).index()
                };
                seed.resolve(Handle::new(index));
                previous = index;
            }
        }
        Ok(super::Resolved {
            batch,
            vertices: keys.len(),
        })
    }

    fn fingerprint(key: u64) -> u32 {
        // Distribute shared transcript prefixes and suffixes across the table.
        let mixed = (key ^ (key >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        (mixed ^ (mixed >> 32)) as u32
    }

    pub fn growth(&self, count: usize) -> u64 {
        if count <= self.slots.len() / 4 * 3 || self.disk_bytes() != 0 {
            return 0;
        }
        // A large batch can cross several 75% thresholds.
        let slots = (count as u64 * 4).div_ceil(3).next_power_of_two();
        slots * size_of::<u32>() as u64
    }

    pub fn disk_bytes(&self) -> u64 {
        self.slots.disk_bytes()
    }
    pub fn spill(&mut self, dir: Option<&std::path::Path>) -> anyhow::Result<()> {
        self.slots.spill(dir)
    }
    pub fn release(&mut self) -> anyhow::Result<()> {
        self.slots.remap()
    }

    pub fn prepare(&mut self, graph: &mut Graph, upper: usize) -> anyhow::Result<()> {
        if self.disk_bytes() != 0 && upper > self.slots.len() / 4 * 3 {
            let mut n = self.slots.len();
            while upper > n / 4 * 3 {
                n *= 2;
            }
            self.slots = Array::filled(n, EMPTY, true, graph.dir.as_deref())?;
            for i in 0..graph.keys.len() {
                if i % 256 == 0 && graph.memory.pressure(2 << 20)? {
                    if i % 16384 == 0 {
                        graph.keys.remap()?;
                        graph.vertices.remap()?;
                    }
                    self.release()?;
                }
                Self::insert(&mut self.slots, i, Self::fingerprint(graph.keys[i]));
            }
        }
        Ok(())
    }

    fn insert(slots: &mut [u32], index: usize, fingerprint: u32) {
        let mask = (slots.len() - 1) as u32;
        let home = (fingerprint & mask) as usize;
        let i = crate::counting::vacant_slot(slots, home, EMPTY);
        slots[i] = (fingerprint & !mask) | index as u32;
    }

    #[cold]
    fn grow(&mut self, keys: &[u64]) {
        // The tag loses one bit at each growth. Rebuild in vertex order
        // so full keys are read sequentially and IDs remain unchanged.
        let n = self.slots.len() * 2;
        // Only resident slots grow here. The keys carry every ID, so
        // release the old slots before touching their replacement.
        self.slots = Array::default();
        self.slots = Array::resident_slots(n, EMPTY);
        let slots = &mut self.slots[..];
        if !HAS_PREFETCH {
            for (index, &key) in keys.iter().enumerate() {
                Self::insert(slots, index, Self::fingerprint(key));
            }
            return;
        }
        // Stage the scattered loads without hashing each key twice.
        let mut hashes = [0u32; 64];
        let mut index = 0;
        for group in keys.chunks(hashes.len()) {
            for (&key, hash) in group.iter().zip(&mut hashes) {
                *hash = Self::fingerprint(key);
                prefetch(slots, *hash as usize & (n - 1));
            }
            for &hash in &hashes[..group.len()] {
                Self::insert(slots, index, hash);
                index += 1;
            }
        }
    }

    #[inline]
    pub fn intern(&mut self, graph: &mut Graph, key: u64) -> Handle {
        let id = self.intern_key(&mut graph.keys, key);
        if id.index() == graph.vertices.len() {
            graph.vertices.push(Vertex::EMPTY);
        }
        id
    }

    #[inline]
    fn intern_key(&mut self, keys: &mut Array<u64>, key: u64) -> Handle {
        self.intern_hashed(keys, key, Self::fingerprint(key))
    }

    #[inline]
    fn intern_hashed(&mut self, keys: &mut Array<u64>, key: u64, fingerprint: u32) -> Handle {
        // Graph handles allow fewer than 2^31 vertices. Even at that
        // limit the table needs at most 2^32 slots, with a zero-bit tag.
        if keys.len() >= self.slots.len() / 4 * 3 {
            self.grow(keys);
        }
        let mask = (self.slots.len() - 1) as u32;
        let tag = fingerprint & !mask;
        let mut i = fingerprint & mask;
        let slots = &mut self.slots[..];
        loop {
            let slot = &mut slots[i as usize];
            if *slot == EMPTY {
                let index = keys.len();
                keys.push(key);
                *slot = tag | index as u32;
                return Handle::new(index);
            }
            if *slot & !mask == tag {
                let index = (*slot & mask) as usize;
                if keys[index] == key {
                    return Handle::new(index);
                }
            }
            i = i.wrapping_add(1) & mask;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grouped_probes_verify_keys_and_keep_ids_across_a_resize() -> anyhow::Result<()> {
        use crate::graph::Prepared;

        let mut index = Index::new();
        let mut keys = Array::default();
        // Occupy zero's home slot, then leave room for just one new ID
        // before the next lookup needs to double the table.
        let collision = (1..).find(|&k| Index::fingerprint(k) & 1023 == 0).unwrap();
        index.intern_key(&mut keys, collision);
        for k in 1..767 {
            index.intern_key(&mut keys, (1 << 40) + k);
        }
        // Simulate agreement even in the remaining fingerprint bits.
        // The candidate ID is in bounds but its full key differs.
        index.slots[0] = 0;
        let mut batch = Prepared::default();
        for base in b"ATCG".iter().cycle().take(131) {
            batch.push(&[*base; 21], 21, true);
        }
        assert_eq!(batch.seeds.len(), 131);
        let resolved = index.resolve(&mut keys, batch)?;
        assert_eq!(resolved.vertices, 769);
        assert_eq!(index.slots.len(), 2048);
        assert_eq!(keys[0], collision);
        assert_eq!(keys[767], 0);
        assert_eq!(keys[768], ((1 << 42) - 1) / 3);
        let a = Handle::new(767);
        let c = Handle::new(768);
        let expected = [a, a.rev(), c, c.rev()].into_iter().cycle().take(131);
        assert!(resolved.batch.seeds.iter().map(|s| s.handle()).eq(expected));
        Ok(())
    }

    #[test]
    fn next_group_uses_the_live_table_after_retiring_a_large_index() -> anyhow::Result<()> {
        let mut index = Index::for_writer(1 << 17);
        let mut keys = Array::default();
        let slots = index.slots.len();
        let full = slots / 4 * 3;
        for key in 1..=full {
            index.intern_key(&mut keys, key as u64);
        }
        // Looking ahead sees the old table. The very first missing key
        // retires it, then the next group needs the new ID in reverse.
        let mut batch = crate::graph::Prepared::default();
        batch.push(&[b'A'; GROUP + 20], 21, false);
        batch.push(&[b'T'; GROUP + 21], 21, true);
        let resolved = index.resolve(&mut keys, batch)?;
        assert_eq!(index.slots.len(), slots * 2);
        assert_eq!(resolved.vertices, full + 1);
        let a = Handle::new(full);
        let expected = [a; GROUP].into_iter().chain([a.rev(); GROUP + 1]);
        assert!(resolved.batch.seeds.iter().map(|s| s.handle()).eq(expected));
        Ok(())
    }

    #[test]
    fn staged_hashes_preserve_every_key_and_strand_across_doublings() -> anyhow::Result<()> {
        let mut batch = crate::graph::Prepared::default();
        let mut state = 0xa9e2_4ff1_u32;
        for _ in 0..120 {
            let seq = std::array::from_fn::<_, 128, _>(|_| {
                state ^= state << 13;
                state ^= state >> 17;
                state ^= state << 5;
                b"ACGT"[state as usize & 3]
            });
            batch.push(&seq, 25, false);
            batch.push(&mintx_kmer::reverse_complement_sequence(&seq), 25, true);
        }
        let mut direct = Index::new();
        let mut expected = Array::default();
        let handles = batch
            .seeds
            .iter()
            .map(|seed| {
                let base = direct.intern_key(&mut expected, seed.key());
                Handle(base.0 | seed.strand() as u32)
            })
            .collect::<Vec<_>>();
        assert!(expected.len() > 3 * 1024 / 2);

        let mut grouped = Index::new();
        let mut keys = Array::default();
        let result = grouped.resolve(&mut keys, batch)?;
        assert_eq!(&keys[..], &expected[..]);
        assert_eq!(&grouped.slots[..], &direct.slots[..]);
        // Compare the rehashed table with scalar insertion at final capacity.
        let mut scalar = vec![EMPTY; grouped.slots.len()];
        for (i, &key) in expected.iter().enumerate() {
            Index::insert(&mut scalar, i, Index::fingerprint(key));
        }
        assert_eq!(&grouped.slots[..], &scalar[..]);
        assert!(result.batch.seeds.iter().map(|s| s.handle()).eq(handles));
        Ok(())
    }

    #[test]
    fn direct_replay_uses_the_hint_only_without_a_budget() -> anyhow::Result<()> {
        use crate::graph::{Builder, PreparedPool};

        for limit in [crate::MemoryLimit::default(), "1GiB".parse().unwrap()] {
            let mut builder = Builder::new(21);
            builder.budget(limit, None);
            builder.reserve_replay(1 << 20);
            let pool = PreparedPool::new(limit);
            for _ in 0..2 {
                let result = builder.write(4, &pool, |_, consume| {
                    let mut batch = pool.take();
                    batch.push(&[b'A'; 32], 21, true);
                    consume(batch)
                });
                if crate::memory::check_budget_result(limit, result)?.is_none() {
                    break;
                }
                assert_eq!(builder.graph.vertices(), 1);
                // 2^20 spectrum slots reserve 2^18 keys when mapped.
                let expected = if limit.bytes().is_none() && builder.graph.keys.is_anonymous() {
                    1 << 17
                } else {
                    1024
                };
                assert_eq!(builder.index.slots.len(), expected);
            }
        }
        Ok(())
    }

    #[test]
    fn retiring_large_indices_preserves_every_id_with_or_without_a_budget() {
        for limit in [crate::MemoryLimit::default(), "1GiB".parse().unwrap()] {
            let mut builder = crate::graph::Builder::new(25);
            builder.budget(limit, None);
            let index = &mut builder.index;
            let graph = &mut builder.graph;
            // Cross two large resizes, then probe in reverse insertion order.
            for i in 0..100_000 {
                assert_eq!(index.intern(graph, i), Handle::new(i as usize));
            }
            assert_eq!(index.disk_bytes(), 0);
            assert_eq!(index.slots.is_anonymous(), cfg!(unix));
            for i in (0..100_000).rev() {
                assert_eq!(index.intern(graph, i), Handle::new(i as usize));
            }
            assert_eq!(graph.vertices(), 100_000);
            assert_eq!(graph.keys.len(), graph.vertices());
        }
    }

    #[test]
    fn fingerprint_matches_are_verified_and_ids_survive_growth() {
        let mut keys = Array::default();
        let mut index = Index::new();
        // Simulate a matching fingerprint in the first slot for key 0.
        keys.push(123);
        index.slots[0] = 0; // zero tag, vertex zero
        let zero = index.intern_key(&mut keys, 0);
        assert_eq!(zero, Handle::new(1));
        assert_eq!(index.intern_key(&mut keys, 0), zero);
        for i in 1..5000 {
            assert_eq!(
                index.intern_key(&mut keys, i << 32),
                Handle::new(i as usize + 1)
            );
        }
        for i in (0..5000).rev() {
            assert_eq!(
                index.intern_key(&mut keys, i << 32),
                Handle::new(i as usize + 1)
            );
        }
        assert_eq!(keys.len(), 5001);
    }

    #[test]
    fn colliding_home_slots_wrap_and_rehash_without_renumbering() {
        let mut index = Index::new();
        let mut keys = Array::default();
        let mask = index.slots.len() as u32 - 1;
        let collisions: Vec<_> = (0..)
            .filter(|&key| Index::fingerprint(key) & mask == mask)
            .take(8)
            .collect();
        for (i, &key) in collisions.iter().enumerate() {
            assert_eq!(index.intern_key(&mut keys, key), Handle::new(i));
        }
        assert_eq!(index.slots[0] & mask, 1);
        // Insert unrelated keys through several changes in the tag width.
        for key in 0..20_000 {
            index.intern_key(&mut keys, (1 << 62) | key);
        }
        for (i, &key) in collisions.iter().enumerate() {
            assert_eq!(index.intern_key(&mut keys, key), Handle::new(i));
        }
        assert_eq!(keys.len(), collisions.len() + 20_000);
    }
}
