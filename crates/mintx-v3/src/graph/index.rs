//! Insert-only dictionary for the raw graph. Store the 64-bit syncmer once,
//! in its vertex. For 2^p slots an unoriented vertex index fits in p bits.
//! Keep a fingerprint in the remaining high bits and verify every match
//! against the full key. The 75% load limit leaves the all-ones index free.
use super::{Handle, Vertex};
use crate::scratch::Array;

const EMPTY: u32 = u32::MAX;

pub(super) struct Index {
    slots: Array<u32>,
    pub(super) budgeted: bool,
}

// The direct writer keeps keys beside the adjacency heads. The two
// writers own these fields separately until the last batch has drained.
pub(super) trait Entry: crate::scratch::Plain {
    fn new(key: u64) -> Self;
    fn key(&self) -> u64;
}

impl Entry for Vertex {
    fn new(key: u64) -> Self {
        Self {
            key,
            first: [Handle::NONE; 2],
        }
    }

    fn key(&self) -> u64 {
        self.key
    }
}

impl Entry for u64 {
    fn new(key: u64) -> Self {
        key
    }

    fn key(&self) -> u64 {
        *self
    }
}

impl Index {
    pub fn new() -> Self {
        Self {
            slots: vec![EMPTY; 1024].into(),
            budgeted: false,
        }
    }

    // Use the same replay estimate as the graph arrays. Cap the initial
    // allocation at 128 MiB since the slot array must be filled eagerly.
    pub fn for_writer(capacity: usize) -> Self {
        let n = capacity.clamp(1024, 1 << 25).next_power_of_two();
        Self {
            slots: Array::resident_slots(n, EMPTY),
            budgeted: false,
        }
    }

    pub fn resolve(
        &mut self,
        keys: &mut Array<u64>,
        mut batch: super::Prepared,
    ) -> anyhow::Result<super::Resolved> {
        super::check_handles(keys.len(), batch.seeds.len())?;
        keys.extend_hint(batch.seeds.len());
        // Consecutive IDs are common in both directions. An exact match
        // is sufficient even across read boundaries. Adjacency and strand
        // have no bearing on the identity of a canonical word.
        let mut previous = 0;
        for seed in &mut batch.seeds {
            let key = seed.key();
            let index = if previous + 1 < keys.len() && keys[previous + 1] == key {
                previous + 1
            } else if previous > 0 && keys[previous - 1] == key {
                previous - 1
            } else {
                self.intern(keys, key).index()
            };
            seed.resolve(Handle::new(index));
            previous = index;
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

    pub fn prepare(
        &mut self,
        vertices: &mut Array<Vertex>,
        upper: usize,
        dir: Option<&std::path::Path>,
        memory: crate::MemoryLimit,
    ) -> anyhow::Result<()> {
        if self.disk_bytes() != 0 && upper > self.slots.len() / 4 * 3 {
            let mut n = self.slots.len();
            while upper > n / 4 * 3 {
                n *= 2;
            }
            self.slots = Array::filled(n, EMPTY, true, dir)?;
            for i in 0..vertices.len() {
                if i % 256 == 0 && memory.pressure(2 << 20)? {
                    if i % 16384 == 0 {
                        vertices.remap()?;
                    }
                    self.release()?;
                }
                self.insert(i, vertices[i].key);
            }
        }
        Ok(())
    }

    fn insert(&mut self, index: usize, key: u64) {
        let mask = (self.slots.len() - 1) as u32;
        let fingerprint = Self::fingerprint(key);
        let mut i = fingerprint & mask;
        while self.slots[i as usize] != EMPTY {
            i = i.wrapping_add(1) & mask;
        }
        self.slots[i as usize] = (fingerprint & !mask) | index as u32;
    }

    #[cold]
    fn grow(&mut self, vertices: &[impl Entry]) {
        // The tag loses one bit at each growth. Rebuild in vertex order
        // so full keys are read sequentially and IDs remain unchanged.
        let n = self.slots.len() * 2;
        if self.budgeted {
            self.slots = vec![EMPTY; n].into();
        } else {
            // The vertices are the source of truth. Release the old slots
            // before touching any pages of their replacement.
            self.slots = Array::default();
            self.slots = Array::resident_slots(n, EMPTY);
        }
        for (index, vertex) in vertices.iter().enumerate() {
            self.insert(index, vertex.key());
        }
    }

    #[inline]
    pub fn intern<T: Entry>(&mut self, vertices: &mut Array<T>, key: u64) -> Handle {
        // Graph handles allow fewer than 2^31 vertices. Even at that
        // limit the table needs at most 2^32 slots, with a zero-bit tag.
        if vertices.len() >= self.slots.len() / 4 * 3 {
            self.grow(vertices);
        }
        let mask = (self.slots.len() - 1) as u32;
        let fingerprint = Self::fingerprint(key);
        let tag = fingerprint & !mask;
        let mut i = fingerprint & mask;
        loop {
            let slot = &mut self.slots[i as usize];
            if *slot == EMPTY {
                let index = vertices.len();
                vertices.push(T::new(key));
                *slot = tag | index as u32;
                return Handle::new(index);
            }
            if *slot & !mask == tag {
                let index = (*slot & mask) as usize;
                if vertices[index].key() == key {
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
    fn retiring_large_indices_preserves_every_id_and_respects_the_budget_mode() {
        for limit in [crate::MemoryLimit::default(), "1GiB".parse().unwrap()] {
            let mut builder = crate::graph::Builder::new(25);
            builder.budget(limit, None);
            let index = &mut builder.index;
            let vertices = &mut builder.graph.vertices;
            // Cross two large resizes, then probe in reverse insertion order.
            for i in 0..100_000 {
                assert_eq!(index.intern(vertices, i), Handle::new(i as usize));
            }
            assert_eq!(index.disk_bytes(), 0);
            assert_eq!(
                index.slots.is_anonymous(),
                cfg!(unix) && limit.bytes().is_none()
            );
            for i in (0..100_000).rev() {
                assert_eq!(index.intern(vertices, i), Handle::new(i as usize));
            }
            assert_eq!(vertices.len(), 100_000);
        }
    }

    #[test]
    fn fingerprint_matches_are_verified_and_ids_survive_growth() {
        let mut vertices: Array<Vertex> = Vec::new().into();
        let mut index = Index::new();
        // Simulate a matching fingerprint in the first slot for key 0.
        vertices.push(Vertex {
            key: 123,
            first: [Handle::NONE; 2],
        });
        index.slots[0] = 0; // zero tag, vertex zero
        let zero = index.intern(&mut vertices, 0);
        assert_eq!(zero, Handle::new(1));
        assert_eq!(index.intern(&mut vertices, 0), zero);
        for i in 1..5000 {
            assert_eq!(
                index.intern(&mut vertices, i << 32),
                Handle::new(i as usize + 1)
            );
        }
        for i in (0..5000).rev() {
            assert_eq!(
                index.intern(&mut vertices, i << 32),
                Handle::new(i as usize + 1)
            );
        }
        assert_eq!(vertices.len(), 5001);
    }

    #[test]
    fn colliding_home_slots_wrap_and_rehash_without_renumbering() {
        let mut index = Index::new();
        let mut vertices: Array<Vertex> = Vec::new().into();
        let mask = index.slots.len() as u32 - 1;
        let keys: Vec<_> = (0..)
            .filter(|&key| Index::fingerprint(key) & mask == mask)
            .take(8)
            .collect();
        for (i, &key) in keys.iter().enumerate() {
            assert_eq!(index.intern(&mut vertices, key), Handle::new(i));
        }
        assert_eq!(index.slots[0] & mask, 1);
        // Insert unrelated keys through several changes in the tag width.
        for key in 0..20_000 {
            index.intern(&mut vertices, (1 << 62) | key);
        }
        for (i, &key) in keys.iter().enumerate() {
            assert_eq!(index.intern(&mut vertices, key), Handle::new(i));
        }
        assert_eq!(vertices.len(), keys.len() + 20_000);
    }
}
