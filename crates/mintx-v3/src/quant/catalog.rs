//! Exact in-memory seed lookup for read placement.
use super::{Site, MAX_OCCURRENCES, SEEDS};

// A slot holds a full seed, a count/orientation byte and four bits
// indicating displaced keys. Zero count marks a vacancy, including when
// the key itself is zero. Reserve a count above the occurrence cutoff.
const _: () = assert!(2 * SEEDS.k + Slot::KEY_SHIFT <= 64 && MAX_OCCURRENCES + 1 < 128);

#[derive(Default, Clone, Copy)]
pub(super) struct Slot {
    key_count: u64,
    // Target and position (32 bits each), or an index into repeats.
    location: u64,
}

impl Slot {
    const KEY_SHIFT: usize = 12;
    const TAGS: u64 = 0xf00;
    const FORWARD: u64 = 1 << 7;
    const IGNORED: usize = MAX_OCCURRENCES + 1;

    pub(super) fn one(key: u64, site: Site) -> Self {
        Self {
            key_count: (key << Self::KEY_SHIFT) | (u64::from(site.forward) << 7) | 1,
            location: (u64::from(site.target) << 32) | u64::from(site.position),
        }
    }

    fn key(self) -> u64 {
        self.key_count >> Self::KEY_SHIFT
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

    fn repeat_index(self) -> usize {
        usize::try_from(self.location).unwrap()
    }
}

// Three sites fit in a 32-byte directory entry without Site's padding.
// Read fields by value since the coordinates may be unaligned.
#[repr(Rust, packed)]
#[derive(Clone, Copy)]
struct PackedSite(u32, u32, bool);

impl From<Site> for PackedSite {
    fn from(site: Site) -> Self {
        Self(site.target, site.position, site.forward)
    }
}

impl PackedSite {
    fn site(self) -> Site {
        Site {
            target: self.0,
            position: self.1,
            forward: self.2,
        }
    }
}

enum Repeat {
    Short([PackedSite; 3]),
    Many(Vec<PackedSite>),
    Free(usize),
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

    pub(super) fn singleton(&self) -> Site {
        debug_assert_eq!(self.len(), 1);
        self.slot.site()
    }

    pub(super) fn iter(&self) -> impl Iterator<Item = Site> + '_ {
        let (one, rest) = if self.len() == 1 {
            (Some(self.slot.site()), &[][..])
        } else {
            let sites = match &self.bucket.repeats[self.slot.repeat_index()] {
                Repeat::Short(sites) => &sites[..self.len()],
                Repeat::Many(sites) => sites.as_slice(),
                Repeat::Free(_) => unreachable!(),
            };
            (None, sites)
        };
        one.into_iter()
            .chain(rest.iter().copied().map(PackedSite::site))
    }
}

#[derive(Default)]
pub(super) struct Bucket {
    slots: Vec<Slot>,
    used: usize,
    repeats: Vec<Repeat>,
    // Ignored keys give their directory entries back. The free list
    // ends at repeats.len(), the index of the next new entry.
    free: usize,
}

impl Bucket {
    // The starting slot also records which two-bit tags have been displaced
    // from this home. A missing bit proves absence. A set bit only permits
    // probing, and can remain set when a key exceeds the occurrence cutoff.
    #[inline]
    fn home(mask: usize, key: u64) -> (usize, u64) {
        let mixed = (key ^ (key >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        let tag = 0x100_u64 << (mixed >> 62);
        ((mixed ^ (mixed >> 32)) as usize & mask, tag)
    }

    #[inline]
    fn after_collision(&self, mut i: usize, key: u64) -> usize {
        let mask = self.slots.len() - 1;
        loop {
            i = (i + 1) & mask;
            let slot = self.slots[i];
            if slot.key_count == 0 || slot.key() == key {
                return i;
            }
        }
    }

    fn grow(&mut self) {
        let mut slots = vec![Slot::default(); (2 * self.slots.len()).max(4)];
        let mask = slots.len() - 1;
        for mut old in self.slots.iter().copied() {
            if old.key_count != 0 {
                // Old keys are distinct. Find the first hole and rebuild
                // tags at the new homes, independently of the old layout.
                let (home, tag) = Self::home(mask, old.key());
                let mut i = home;
                while slots[i].key_count != 0 {
                    i = (i + 1) & mask;
                }
                if i != home {
                    slots[home].key_count |= tag;
                }
                old.key_count &= !Slot::TAGS;
                slots[i] = old;
            }
        }
        self.slots = slots;
    }

    // Each worker stages one occurrence per slot, including repeated
    // keys. Only the ordered consumer promotes or masks an entry.
    pub(super) fn append(&mut self, batch: &[Slot]) {
        for &entry in batch {
            self.add(entry.key(), entry.site());
        }
    }

    pub(super) fn add(&mut self, key: u64, site: Site) {
        // Power-of-two capacities with at least one vacant slot make
        // every linear probe terminate, including a miss.
        if self.used >= self.slots.len() / 4 * 3 {
            self.grow();
        }
        let (home, tag) = Self::home(self.slots.len() - 1, key);
        let first = self.slots[home];
        let i = if first.key_count != 0 && first.key() != key {
            self.slots[home].key_count |= tag;
            self.after_collision(home, key)
        } else {
            home
        };
        let slot = &mut self.slots[i];
        match slot.count() {
            0 => {
                *slot = Slot::one(key, site);
                self.used += 1;
            }
            1 => {
                let second = PackedSite::from(site);
                let pair = Repeat::Short([slot.site().into(), second, second]);
                // Clear the singleton orientation, retaining the home's tags.
                slot.key_count = (slot.key_count & !0xff) | 2;
                slot.location = self.free as u64;
                if let Some(entry) = self.repeats.get_mut(self.free) {
                    let Repeat::Free(next) = *entry else {
                        unreachable!()
                    };
                    self.free = next;
                    *entry = pair;
                } else {
                    self.repeats.push(pair);
                    self.free += 1;
                }
            }
            Slot::IGNORED => {}
            MAX_OCCURRENCES => {
                // Keep the ignored key across resizes, but release its sites.
                let i = slot.repeat_index();
                self.repeats[i] = Repeat::Free(self.free);
                self.free = i;
                slot.key_count += 1;
            }
            n => {
                let repeat = &mut self.repeats[slot.repeat_index()];
                match repeat {
                    Repeat::Short(sites) if n == 2 => sites[2] = site.into(),
                    Repeat::Short([a, b, c]) => {
                        *repeat = Repeat::Many(vec![*a, *b, *c, site.into()]);
                    }
                    Repeat::Many(sites) => sites.push(site.into()),
                    Repeat::Free(_) => unreachable!(),
                }
                slot.key_count += 1;
            }
        }
    }

    pub(super) fn get(&self, key: u64) -> Option<Sites<'_>> {
        if self.slots.is_empty() {
            return None;
        }
        let (home, tag) = Self::home(self.slots.len() - 1, key);
        let mut slot = self.slots[home];
        if slot.key() != key {
            if slot.key_count & tag == 0 {
                return None;
            }
            slot = self.slots[self.after_collision(home, key)];
        }
        match slot.count() {
            0 | Slot::IGNORED => None,
            _ => Some(Sites { bucket: self, slot }),
        }
    }
}

// Mark blocks containing a seed with multiple usable sites. A coarse
// block can only cause an extra scan. Ignored seeds propose no placements.
pub(super) struct SharedBlocks {
    offsets: Vec<usize>,
    flags: Vec<u8>,
}

impl SharedBlocks {
    const WIDTH: usize = 64;

    pub(super) fn new(targets: &[Vec<u8>], catalog: &[Bucket]) -> Self {
        let mut blocks = 0;
        let offsets: Vec<_> = targets
            .iter()
            .map(|seq| {
                let start = blocks;
                blocks += seq.len().div_ceil(Self::WIDTH);
                start
            })
            .collect();
        let mut flags = vec![0; blocks];
        for bucket in catalog {
            for entry in &bucket.repeats {
                let sites = match entry {
                    // For a pair the third element repeats the second.
                    Repeat::Short(sites) => &sites[..],
                    Repeat::Many(sites) => sites.as_slice(),
                    Repeat::Free(_) => continue,
                };
                for packed in sites {
                    let site = packed.site();
                    flags[offsets[site.target as usize] + site.position as usize / Self::WIDTH] = 1;
                }
            }
        }
        Self { offsets, flags }
    }

    // First and last possible seed starts, both inclusive.
    pub(super) fn any(&self, target: usize, first: usize, last: usize) -> bool {
        let base = self.offsets[target];
        self.flags[base + first / Self::WIDTH..=base + last / Self::WIDTH].contains(&1)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check(bucket: &Bucket, key: u64, expected: &[Site]) {
        if expected.is_empty() || expected.len() > MAX_OCCURRENCES {
            assert!(bucket.get(key).is_none(), "key {key}");
            return;
        }
        let sites = bucket.get(key).unwrap();
        assert_eq!(sites.len(), expected.len(), "key {key}");
        let fields = |s: Site| (s.target, s.position, s.forward);
        assert_eq!(
            sites.iter().map(fields).collect::<Vec<_>>(),
            expected.iter().copied().map(fields).collect::<Vec<_>>(),
            "key {key}"
        );
    }

    #[test]
    fn colliding_lists_match_insertion_order_at_every_length() {
        assert_eq!(size_of::<Slot>(), 16);
        let mut bucket = Bucket::default();
        let mut keys = vec![0, 1 << 49, (1 << 50) - 1];
        // Force a cluster wrapping from the last slot to the first.
        keys.extend(
            (1u64..)
                .map(|i| i << 8)
                .filter(|&key| Bucket::home(127, key).0 == 127)
                .take(MAX_OCCURRENCES + 1),
        );
        let mut lists = vec![Vec::new(); keys.len()];
        let mut batch = Vec::new();
        // Interleave promotions. Key i ends with i + 1 occurrences.
        for round in 0..keys.len() {
            for (i, &key) in keys.iter().enumerate().skip(round) {
                let j = u32::try_from(round).unwrap();
                let id = u32::try_from(i).unwrap();
                let site = Site {
                    target: if j == 0 { u32::MAX } else { id },
                    position: if j == 1 {
                        u32::MAX
                    } else {
                        j.rotate_left(27) ^ id
                    },
                    forward: i & (1 << (round % 2)) != 0,
                };
                lists[i].push(site);
                batch.push(Slot::one(key, site));
                bucket.add(key, site);
            }
        }
        let mut staged = Bucket::default();
        for part in batch.chunks(59) {
            staged.append(part);
        }
        for (&key, expected) in keys.iter().zip(&lists) {
            check(&staged, key, expected);
            check(&bucket, key, expected);
        }
        check(&bucket, 1 << 48, &[]);
    }

    #[test]
    fn displaced_tags_survive_promotion_and_follow_new_homes() {
        let mut bucket = Bucket {
            slots: vec![Slot::default(); 16],
            ..Bucket::default()
        };
        let site = Site {
            target: 7,
            position: 11,
            forward: true,
        };
        let mut keys = (0..100_000u64)
            .map(|i| i << 8)
            .filter(|&key| Bucket::home(15, key).0 == 15);
        let first = keys.next().unwrap();
        let displaced = keys.next().unwrap();
        let tag = Bucket::home(15, displaced).1;
        let missing = keys.find(|&key| Bucket::home(15, key).1 == tag).unwrap();
        bucket.add(first, site);
        bucket.add(displaced, site);
        assert_eq!(bucket.slots[0].key(), displaced);
        assert_eq!(bucket.slots[15].key_count & Slot::TAGS, tag);
        // Every additional occurrence changes the home entry, eventually
        // dropping its list. The displaced key remains searchable throughout.
        for _ in 1..=MAX_OCCURRENCES {
            bucket.add(first, site);
            check(&bucket, displaced, &[site]);
            check(&bucket, missing, &[]);
        }
        check(&bucket, first, &[]);
        for _ in 0..5 {
            bucket.grow();
            check(&bucket, first, &[]);
            check(&bucket, displaced, &[site]);
            check(&bucket, missing, &[]);
            let mut expected = vec![0; bucket.slots.len()];
            for (i, slot) in bucket.slots.iter().enumerate() {
                if slot.count() != 0 {
                    let (home, tag) = Bucket::home(bucket.slots.len() - 1, slot.key());
                    if home != i {
                        expected[home] |= tag;
                    }
                }
            }
            for (slot, tags) in bucket.slots.iter().zip(expected) {
                assert_eq!(slot.key_count & Slot::TAGS, tags);
            }
        }
    }

    #[test]
    fn ignored_entries_can_be_reused_without_reviving_keys_after_growth() {
        let mut bucket = Bucket::default();
        let site = |target, position| Site {
            target,
            position,
            forward: position % 2 == 0,
        };
        for position in 0..64 {
            for key in 0..4 {
                bucket.add(u64::from(key), site(key, position));
            }
        }
        for key in [1, 3, 0] {
            bucket.add(u64::from(key), site(key, 64));
        }
        // Reuse nonadjacent entries for a pair, a triple and a longer list.
        for key in 4..1024 {
            let count = if key <= 6 { key - 2 } else { 1 };
            for position in 0..count {
                bucket.add(u64::from(key), site(key, position));
            }
        }
        assert_eq!(bucket.repeats.len(), 4);
        for key in [0, 1, 3] {
            bucket.add(u64::from(key), site(key, 65));
            assert!(bucket.get(u64::from(key)).is_none());
        }
        for (key, count) in [(2, 64), (4, 2), (5, 3), (6, 4)] {
            let expected: Vec<_> = (0..count).map(|p| site(key, p)).collect();
            check(&bucket, u64::from(key), &expected);
        }
    }
}
