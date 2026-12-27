//! Exact in-memory seed lookup for read placement.
use super::{Site, MAX_OCCURRENCES, SEEDS};

// A packed seed occupies 50 bits. Use a spare byte for the occurrence
// count and (for a singleton) orientation, so an entire slot is 16 bytes.
// Zero count marks a vacancy, including when the key itself is zero.
// The count must also represent the first occurrence above the cutoff.
const _: () = assert!(2 * SEEDS.k + 8 <= 64 && MAX_OCCURRENCES + 1 < 128);

#[derive(Default, Clone, Copy)]
struct Slot {
    key_count: u64,
    // Target and position (32 bits each), or an index into repeats.
    location: u64,
}

impl Slot {
    const FORWARD: u64 = 1 << 7;
    const IGNORED: usize = MAX_OCCURRENCES + 1;

    fn one(key: u64, site: Site) -> Self {
        Self {
            key_count: (key << 8) | (u64::from(site.forward) << 7) | 1,
            location: (u64::from(site.target) << 32) | u64::from(site.position),
        }
    }

    fn key(self) -> u64 {
        self.key_count >> 8
    }

    fn count(self) -> usize {
        (self.key_count & (Self::FORWARD - 1)) as usize
    }

    fn site(self) -> Site {
        Site {
            target: (self.location >> 32) as u32,
            position: self.location as u32,
            forward: self.key_count & Self::FORWARD != 0,
        }
    }
}

// Carry the packed slot through anchor selection. Resolving the site
// list requires a second, unrelated memory access for repeated words.
pub(super) struct Sites<'a> {
    bucket: &'a Bucket,
    slot: Slot,
}

impl Sites<'_> {
    pub(super) fn len(&self) -> usize {
        self.slot.count()
    }

    pub(super) fn iter(&self) -> impl Iterator<Item = Site> + '_ {
        let (one, rest) = if self.len() == 1 {
            (Some(self.slot.site()), &[][..])
        } else {
            (
                None,
                self.bucket.repeats[self.slot.location as usize].as_slice(),
            )
        };
        one.into_iter().chain(rest.iter().copied())
    }
}

#[derive(Default)]
pub(super) struct Bucket {
    slots: Vec<Slot>,
    used: usize,
    repeats: Vec<Vec<Site>>,
}

impl Bucket {
    // As in the graph index, mix both ends of the packed word. This
    // chooses a starting slot only. Always compare the complete key.
    fn find(slots: &[Slot], key: u64) -> usize {
        let mixed = (key ^ (key >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        let mask = slots.len() - 1;
        let mut i = (mixed ^ (mixed >> 32)) as usize & mask;
        while slots[i].key_count != 0 && slots[i].key() != key {
            i = (i + 1) & mask;
        }
        i
    }

    fn grow(&mut self) {
        let mut slots = vec![Slot::default(); (2 * self.slots.len()).max(4)];
        for &old in &self.slots {
            if old.key_count != 0 {
                let i = Self::find(&slots, old.key());
                slots[i] = old;
            }
        }
        self.slots = slots;
    }

    pub(super) fn add(&mut self, key: u64, site: Site) {
        // Power-of-two capacities with at least one vacant slot make
        // every linear probe terminate, including a miss.
        if self.used >= self.slots.len() / 4 * 3 {
            self.grow();
        }
        let i = Self::find(&self.slots, key);
        let slot = &mut self.slots[i];
        match slot.count() {
            0 => {
                *slot = Slot::one(key, site);
                self.used += 1;
            }
            1 => {
                let first = slot.site();
                slot.key_count = (key << 8) | 2;
                slot.location = self.repeats.len() as u64;
                self.repeats.push(vec![first, site]);
            }
            Slot::IGNORED => {}
            n => {
                let sites = &mut self.repeats[slot.location as usize];
                if n == MAX_OCCURRENCES {
                    // Retain the key with count IGNORED so later copies
                    // cannot revive it, including after a resize.
                    *sites = Vec::new();
                } else {
                    sites.push(site);
                }
                slot.key_count += 1;
            }
        }
    }

    pub(super) fn get(&self, key: u64) -> Option<Sites<'_>> {
        if self.slots.is_empty() {
            return None;
        }
        let slot = self.slots[Self::find(&self.slots, key)];
        match slot.count() {
            0 | Slot::IGNORED => None,
            _ => Some(Sites { bucket: self, slot }),
        }
    }
}
