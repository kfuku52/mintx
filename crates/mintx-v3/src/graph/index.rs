//! Insert-only dictionary for the raw graph. Store the 64-bit syncmer once,
//! in its vertex. Each slot needs only a fingerprint and the vertex handle.
//! Equal fingerprints always trigger a full-key comparison.
use super::{Handle, Vertex};

#[derive(Clone, Copy)]
struct Slot {
    fingerprint: u32,
    id: Handle,
}

const EMPTY: Slot = Slot {
    fingerprint: 0,
    id: Handle::NONE,
};

pub(super) struct Index {
    slots: Vec<Slot>,
}

impl Index {
    pub fn new() -> Self {
        Self {
            slots: vec![EMPTY; 1024],
        }
    }

    fn fingerprint(key: u64) -> u32 {
        // Distribute shared transcript prefixes and suffixes across the table.
        let mixed = (key ^ (key >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        (mixed ^ (mixed >> 32)) as u32
    }

    #[cold]
    fn grow(&mut self) {
        let mut slots = vec![EMPTY; self.slots.len() * 2];
        let mask = slots.len() - 1;
        for &slot in &self.slots {
            if slot.id != Handle::NONE {
                let mut i = slot.fingerprint as usize & mask;
                while slots[i].id != Handle::NONE {
                    i = (i + 1) & mask;
                }
                slots[i] = slot;
            }
        }
        self.slots = slots;
    }

    #[inline]
    pub fn intern(&mut self, vertices: &mut Vec<Vertex>, key: u64) -> Handle {
        // The table is append-only and at most 75% full, so linear probing
        // always reaches the key or an empty slot.
        if vertices.len() >= self.slots.len() / 4 * 3 {
            self.grow();
        }
        let fingerprint = Self::fingerprint(key);
        let mask = self.slots.len() - 1;
        let mut i = fingerprint as usize & mask;
        loop {
            let slot = &mut self.slots[i];
            if slot.id == Handle::NONE {
                let id = Handle::new(vertices.len());
                vertices.push(Vertex {
                    key,
                    first: [Handle::NONE; 2],
                });
                *slot = Slot { fingerprint, id };
                return id;
            }
            if slot.fingerprint == fingerprint && vertices[slot.id.index()].key == key {
                return slot.id;
            }
            i = (i + 1) & mask;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fingerprint_matches_are_verified_and_ids_survive_growth() {
        let mut vertices = Vec::new();
        let mut index = Index::new();
        // Simulate a matching fingerprint in the first slot for key 0.
        vertices.push(Vertex {
            key: 123,
            first: [Handle::NONE; 2],
        });
        index.slots[0] = Slot {
            fingerprint: Index::fingerprint(0),
            id: Handle::new(0),
        };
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
}
