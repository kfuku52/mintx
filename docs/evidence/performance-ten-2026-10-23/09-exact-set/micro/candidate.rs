#![allow(dead_code)]
use std::mem::size_of;
type Result<T> = std::result::Result<T,String>;
fn validate_k(k: usize) -> Result<()> {assert!((3..=63).contains(&k));Ok(())}
pub const MAX_K: usize = 63;
const NARROW_OBSERVATION_BYTES: usize = 9;
const COMPACT_OBSERVATION_BYTES: usize = 8;
const WIDE_OBSERVATION_BYTES: usize = 17;
const AGGREGATE_BYTES: usize = 32;
const ANCHOR_EVIDENCE_TAG: u8 = 1 << 7;

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct Canonical {
    pub bits: u128,
    pub forward: bool,
}

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct KmerCount {
    pub bits: u128,
    pub count: u32,
    pub quality_sum: u64,
    pub anchor_count: u32,
}

impl KmerCount {
    pub fn mean_quality(self) -> f64 {
        self.quality_sum as f64 / self.count.max(1) as f64
    }
}

#[derive(Debug, Default)]
pub struct Spectrum {
    pub entries: Vec<KmerCount>,
    pub observations: u64,
    pub invalid_windows: u64,
    pub temporary_bytes: u64,
}

impl Spectrum {
    pub fn find(&self, bits: u128) -> Option<KmerCount> {
        self.entries
            .binary_search_by_key(&bits, |entry| entry.bits)
            .ok()
            .map(|index| self.entries[index])
    }
}

#[derive(Debug)]
enum ExactKeyTable {
    NarrowSentinel {
        keys: Vec<u64>,
        mask: usize,
    },
    Narrow {
        keys: Vec<u64>,
        occupied: Vec<u64>,
        mask: usize,
    },
    Wide {
        keys: Vec<u128>,
        occupied: Vec<u64>,
        mask: usize,
    },
}

/// Compact exact membership table used during spectral read correction.
#[derive(Debug)]
pub struct ExactKmerSet {
    k: usize,
    table: ExactKeyTable,
}

impl ExactKmerSet {
    pub fn from_spectrum(spectrum: &Spectrum, k: usize) -> Result<Self> {
        validate_k(k)?;
        let mut capacity = 8_usize;
        while capacity.saturating_mul(7) / 10 < spectrum.entries.len() {
            capacity = capacity
                .checked_mul(2)
                .ok_or_else(|| String::from("exact k-mer membership table is too large"))?;
        }
        let table = if k <= 32
            && !spectrum
                .entries
                .iter()
                .any(|entry| entry.bits as u64 == u64::MAX)
        {
            let mut keys = vec![u64::MAX; capacity];
            for entry in &spectrum.entries {
                insert_narrow_sentinel(&mut keys, entry.bits as u64);
            }
            ExactKeyTable::NarrowSentinel {
                keys,
                mask: capacity - 1,
            }
        } else if k <= 32 {
            // Spectrum is public and may contain arbitrary bits. Preserve the
            // original truncating membership semantics when the sentinel occurs.
            let occupied = vec![0_u64; capacity.div_ceil(64)];
            let mut keys = vec![0_u64; capacity];
            let mut occupied = occupied;
            for entry in &spectrum.entries {
                insert_narrow(&mut keys, &mut occupied, entry.bits as u64);
            }
            ExactKeyTable::Narrow {
                keys,
                occupied,
                mask: capacity - 1,
            }
        } else {
            let mut keys = vec![0_u128; capacity];
            let mut occupied = vec![0_u64; capacity.div_ceil(64)];
            for entry in &spectrum.entries {
                insert_wide(&mut keys, &mut occupied, entry.bits);
            }
            ExactKeyTable::Wide {
                keys,
                occupied,
                mask: capacity - 1,
            }
        };
        Ok(Self { k, table })
    }

    pub fn contains(&self, bits: u128) -> bool {
        match &self.table {
            ExactKeyTable::NarrowSentinel { keys, mask } => {
                contains_narrow_sentinel(keys, *mask, bits as u64)
            }
            ExactKeyTable::Narrow {
                keys,
                occupied,
                mask,
            } => contains_narrow(keys, occupied, *mask, bits as u64),
            ExactKeyTable::Wide {
                keys,
                occupied,
                mask,
            } => contains_wide(keys, occupied, *mask, bits),
        }
    }

    pub fn memory_bytes(&self) -> usize {
        match &self.table {
            ExactKeyTable::NarrowSentinel { keys, .. } => keys.capacity() * size_of::<u64>(),
            ExactKeyTable::Narrow { keys, occupied, .. } => {
                keys.capacity() * size_of::<u64>() + occupied.capacity() * size_of::<u64>()
            }
            ExactKeyTable::Wide { keys, occupied, .. } => {
                keys.capacity() * size_of::<u128>() + occupied.capacity() * size_of::<u64>()
            }
        }
    }

    pub fn k(&self) -> usize {
        self.k
    }
}

fn insert_narrow_sentinel(keys: &mut [u64], key: u64) {
    let mask = keys.len() - 1;
    let mut slot = hash_bits(key as u128) & mask;
    loop {
        if keys[slot] == u64::MAX {
            keys[slot] = key;
            return;
        }
        if keys[slot] == key {
            return;
        }
        slot = (slot + 1) & mask;
    }
}

fn contains_narrow_sentinel(keys: &[u64], mask: usize, key: u64) -> bool {
    let mut slot = hash_bits(key as u128) & mask;
    loop {
        let stored = keys[slot];
        if stored == u64::MAX {
            return false;
        }
        if stored == key {
            return true;
        }
        slot = (slot + 1) & mask;
    }
}

fn insert_narrow(keys: &mut [u64], occupied: &mut [u64], key: u64) {
    let mask = keys.len() - 1;
    let mut slot = hash_bits(key as u128) & mask;
    loop {
        if !occupied_at(occupied, slot) {
            keys[slot] = key;
            set_occupied(occupied, slot);
            return;
        }
        if keys[slot] == key {
            return;
        }
        slot = (slot + 1) & mask;
    }
}

fn insert_wide(keys: &mut [u128], occupied: &mut [u64], key: u128) {
    let mask = keys.len() - 1;
    let mut slot = hash_bits(key) & mask;
    loop {
        if !occupied_at(occupied, slot) {
            keys[slot] = key;
            set_occupied(occupied, slot);
            return;
        }
        if keys[slot] == key {
            return;
        }
        slot = (slot + 1) & mask;
    }
}

fn contains_narrow(keys: &[u64], occupied: &[u64], mask: usize, key: u64) -> bool {
    let mut slot = hash_bits(key as u128) & mask;
    loop {
        if !occupied_at(occupied, slot) {
            return false;
        }
        if keys[slot] == key {
            return true;
        }
        slot = (slot + 1) & mask;
    }
}

fn contains_wide(keys: &[u128], occupied: &[u64], mask: usize, key: u128) -> bool {
    let mut slot = hash_bits(key) & mask;
    loop {
        if !occupied_at(occupied, slot) {
            return false;
        }
        if keys[slot] == key {
            return true;
        }
        slot = (slot + 1) & mask;
    }
}

fn hash_bits(bits: u128) -> usize {
    let mut value = bits as u64 ^ (bits >> 64) as u64;
    value ^= value >> 30;
    value = value.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value ^= value >> 27;
    value = value.wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^= value >> 31;
    value as usize
}

fn occupied_at(occupied: &[u64], slot: usize) -> bool {
    occupied[slot / 64] & (1_u64 << (slot % 64)) != 0
}

fn set_occupied(occupied: &mut [u64], slot: usize) {
    occupied[slot / 64] |= 1_u64 << (slot % 64);
}


fn main() {
    use std::hint::black_box;
    let args: Vec<String> = std::env::args().collect();
    let workload = args.get(1).map(String::as_str).unwrap_or("mixed");
    let n = if workload == "small" {4096} else {180000};
    let k = if workload == "wide" {63} else {27};
    let mut state=0x123456789abcdef0_u64;
    let mut entries=Vec::with_capacity(n);
    for i in 0..n {
        state=state.wrapping_mul(6364136223846793005).wrapping_add(1);
        let bits = if workload == "wide" { (u128::from(state) << 64) | i as u128 } else { u128::from(state & ((1_u64 << 54)-1)) };
        entries.push(KmerCount{bits,count:1,quality_sum:0,anchor_count:0});
    }
    if workload == "fallback" {entries[0].bits = u128::from(u64::MAX);}
    let spectrum=Spectrum{entries,..Spectrum::default()};
    let set=ExactKmerSet::from_spectrum(&spectrum,k).unwrap();
    let mut checksum=0_usize;
    if workload == "build" {
        for _ in 0..150 {
            let table=ExactKmerSet::from_spectrum(black_box(&spectrum),k).unwrap();
            checksum=checksum.wrapping_add(black_box(table).memory_bytes());
        }
    } else {
        let queries=(0..65536).map(|i| {
            let key = spectrum.entries[(i*65521)%n].bits;
            match workload {
                "hit" | "small" => key,
                "miss" => key ^ (1_u128 << 63),
                _ => if i%2==0 {key} else {key ^ (1_u128 << 63)},
            }
        }).collect::<Vec<_>>();
        for _ in 0..512 {
            for &key in &queries {checksum += set.contains(black_box(key)) as usize;}
        }
    }
    println!("workload={workload} checksum={checksum} memory_bytes={}",set.memory_bytes());
}
