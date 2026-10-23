use std::alloc::{GlobalAlloc,Layout,System};
use std::sync::atomic::{AtomicUsize,Ordering};
use std::time::Instant;
struct CountingAllocator;
static LIVE:AtomicUsize=AtomicUsize::new(0);
static PEAK:AtomicUsize=AtomicUsize::new(0);
fn add(n:usize) { let live=LIVE.fetch_add(n,Ordering::Relaxed)+n;PEAK.fetch_max(live,Ordering::Relaxed); }
unsafe impl GlobalAlloc for CountingAllocator {
 unsafe fn alloc(&self,layout:Layout)->*mut u8 {let p=System.alloc(layout);if !p.is_null(){add(layout.size());}p}
 unsafe fn dealloc(&self,p:*mut u8,layout:Layout){System.dealloc(p,layout);LIVE.fetch_sub(layout.size(),Ordering::Relaxed);}
 unsafe fn realloc(&self,p:*mut u8,layout:Layout,n:usize)->*mut u8 {let q=System.realloc(p,layout,n);if !q.is_null(){if n>=layout.size(){add(n-layout.size());}else{LIVE.fetch_sub(layout.size()-n,Ordering::Relaxed);}}q}
}
#[global_allocator] static ALLOC:CountingAllocator=CountingAllocator;
unsafe extern "C" {fn clock()->i64;}
fn cpu()->f64 {unsafe {clock() as f64 / 1_000_000.0}}
struct Transcript {sequence:Vec<u8>}
struct InferenceResult {transcripts:Vec<Transcript>}
mod mintx_kmer {
 pub fn encode_kmer(seq:&[u8])->Option<u128> {let mut bits=0_u128;for &base in seq {bits=(bits<<2)|match base {b'A'|b'a'=>0,b'C'|b'c'=>1,b'G'|b'g'=>2,b'T'|b't'=>3,_=>return None};}Some(bits)}
}
mod baseline { use super::*;
#[derive(Debug, Clone, Copy, Eq, PartialEq, Hash)]
enum EndSide {
    Prefix,
    Suffix,
}

#[derive(Debug, Clone, Copy)]
struct IndexedEnd {
    transcript: usize,
    side: EndSide,
}

#[derive(Debug, Default)]
struct TerminalEndIndex {
    keys: Vec<u128>,
    ranges: Vec<(usize, usize)>,
    ends: Vec<IndexedEnd>,
    slots: Vec<u32>,
    mask: usize,
}

impl TerminalEndIndex {
    fn build(inference: &InferenceResult, k: usize) -> Self {
        Self::build_selected(inference, k, None)
    }

    fn build_selected(inference: &InferenceResult, k: usize, selected: Option<&[bool]>) -> Self {
        let targets = match selected {
            Some(mask) => {
                assert_eq!(mask.len(), inference.transcripts.len());
                mask.iter().filter(|&&keep| keep).count()
            }
            None => inference.transcripts.len(),
        };
        let mut raw = Vec::<(u128, IndexedEnd)>::with_capacity(targets * 2);
        for (transcript, value) in inference.transcripts.iter().enumerate() {
            if selected.is_some_and(|mask| !mask[transcript]) || value.sequence.len() < k {
                continue;
            }
            raw.push((
                mintx_kmer::encode_kmer(&value.sequence[..k]).unwrap(),
                IndexedEnd {
                    transcript,
                    side: EndSide::Prefix,
                },
            ));
            raw.push((
                mintx_kmer::encode_kmer(&value.sequence[value.sequence.len() - k..]).unwrap(),
                IndexedEnd {
                    transcript,
                    side: EndSide::Suffix,
                },
            ));
        }
        raw.sort_unstable_by_key(|value| value.0);
        let mut index = Self::default();
        let mut offset = 0;
        while offset < raw.len() {
            let key = raw[offset].0;
            let start = index.ends.len();
            while offset < raw.len() && raw[offset].0 == key {
                index.ends.push(raw[offset].1);
                offset += 1;
            }
            index.keys.push(key);
            index.ranges.push((start, index.ends.len()));
        }
        assert!(index.keys.len() < u32::MAX as usize);
        let mut capacity = 8_usize;
        while capacity.saturating_mul(7) / 10 < index.keys.len() {
            capacity = capacity
                .checked_mul(2)
                .expect("terminal index is too large");
        }
        index.slots.resize(capacity, 0);
        index.mask = capacity - 1;
        for (key_index, &key) in index.keys.iter().enumerate() {
            let mut slot = hash_terminal_bits(key) & index.mask;
            while index.slots[slot] != 0 {
                slot = (slot + 1) & index.mask;
            }
            index.slots[slot] = u32::try_from(key_index + 1).unwrap();
        }
        index
    }

    fn get(&self, key: u128) -> &[IndexedEnd] {
        let mut slot = hash_terminal_bits(key) & self.mask;
        loop {
            let encoded = self.slots[slot];
            if encoded == 0 {
                return &[];
            }
            let index = encoded as usize - 1;
            if self.keys[index] == key {
                let (start, end) = self.ranges[index];
                return &self.ends[start..end];
            }
            slot = (slot + 1) & self.mask;
        }
    }
}

fn hash_terminal_bits(bits: u128) -> usize {
    let mut value = bits as u64 ^ (bits >> 64) as u64;
    value ^= value >> 30;
    value = value.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value ^= value >> 27;
    value = value.wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^= value >> 31;
    value as usize
}

#[inline(never)]
pub fn bench(inference:&InferenceResult,k:usize,selected:Option<&[bool]>,queries:&[u128],repeats:usize) {
    let before=LIVE.load(Ordering::Relaxed);
    PEAK.store(before, Ordering::Relaxed);
    let cpu_start=cpu(); let wall_start=Instant::now();
    let index=TerminalEndIndex::build_selected(inference,k,selected);
    let build_wall_s=wall_start.elapsed().as_secs_f64(); let build_cpu_s=cpu()-cpu_start;
    let construction_peak_bytes=PEAK.load(Ordering::Relaxed)-before;
    let live_bytes=LIVE.load(Ordering::Relaxed)-before;
    let key_bytes = index.keys.capacity()*std::mem::size_of::<u128>();
    let capacity_bytes=key_bytes + index.ranges.capacity()*std::mem::size_of::<(usize,usize)>() + index.ends.capacity()*std::mem::size_of::<IndexedEnd>() + index.slots.capacity()*4;
    assert_eq!(live_bytes,capacity_bytes);
    let cpu_start=cpu(); let wall_start=Instant::now();
    let mut checksum=0_u64;
    for _ in 0..repeats {
        for &key in queries {
            let hits=std::hint::black_box(index.get(std::hint::black_box(key)));
            checksum=checksum.wrapping_add(hits.len() as u64);
            for end in hits {checksum=checksum.wrapping_add((end.transcript as u64).wrapping_mul(3)+matches!(end.side,EndSide::Suffix) as u64);}
        }
    }
    let lookup_wall_s=wall_start.elapsed().as_secs_f64(); let lookup_cpu_s=cpu()-cpu_start;
    println!("{{\"build_cpu_s\":{build_cpu_s},\"build_wall_s\":{build_wall_s},\"lookup_cpu_s\":{lookup_cpu_s},\"lookup_wall_s\":{lookup_wall_s},\"key_bytes\":{key_bytes},\"capacity_bytes\":{capacity_bytes},\"construction_peak_bytes\":{construction_peak_bytes},\"keys\":{},\"ends\":{},\"checksum\":{checksum}}}",index.keys.len(),index.ends.len());
}
}

mod candidate { use super::*;
#[derive(Debug, Clone, Copy, Eq, PartialEq, Hash)]
enum EndSide {
    Prefix,
    Suffix,
}

#[derive(Debug, Clone, Copy)]
struct IndexedEnd {
    transcript: usize,
    side: EndSide,
}

#[derive(Debug, Default)]
struct TerminalEndIndex {
    keys: TerminalEndKeys,
    ranges: Vec<(usize, usize)>,
    ends: Vec<IndexedEnd>,
    slots: Vec<u32>,
    mask: usize,
}

#[derive(Debug)]
enum TerminalEndKeys {
    Narrow(Vec<u64>),
    Wide(Vec<u128>),
}

impl Default for TerminalEndKeys {
    fn default() -> Self {
        Self::Wide(Vec::new())
    }
}

impl TerminalEndKeys {
    fn len(&self) -> usize {
        match self {
            Self::Narrow(keys) => keys.len(),
            Self::Wide(keys) => keys.len(),
        }
    }

    fn push(&mut self, key: u128) {
        match self {
            Self::Narrow(keys) => keys.push(u64::try_from(key).unwrap()),
            Self::Wide(keys) => keys.push(key),
        }
    }

    fn bits(&self, index: usize) -> u128 {
        match self {
            Self::Narrow(keys) => keys[index] as u128,
            Self::Wide(keys) => keys[index],
        }
    }
}

impl TerminalEndIndex {
    fn build(inference: &InferenceResult, k: usize) -> Self {
        Self::build_selected(inference, k, None)
    }

    fn build_selected(inference: &InferenceResult, k: usize, selected: Option<&[bool]>) -> Self {
        let targets = match selected {
            Some(mask) => {
                assert_eq!(mask.len(), inference.transcripts.len());
                mask.iter().filter(|&&keep| keep).count()
            }
            None => inference.transcripts.len(),
        };
        let mut raw = Vec::<(u128, IndexedEnd)>::with_capacity(targets * 2);
        for (transcript, value) in inference.transcripts.iter().enumerate() {
            if selected.is_some_and(|mask| !mask[transcript]) || value.sequence.len() < k {
                continue;
            }
            raw.push((
                mintx_kmer::encode_kmer(&value.sequence[..k]).unwrap(),
                IndexedEnd {
                    transcript,
                    side: EndSide::Prefix,
                },
            ));
            raw.push((
                mintx_kmer::encode_kmer(&value.sequence[value.sequence.len() - k..]).unwrap(),
                IndexedEnd {
                    transcript,
                    side: EndSide::Suffix,
                },
            ));
        }
        raw.sort_unstable_by_key(|value| value.0);
        let mut index = Self {
            keys: if k <= 32 {
                TerminalEndKeys::Narrow(Vec::new())
            } else {
                TerminalEndKeys::Wide(Vec::new())
            },
            ..Self::default()
        };
        let mut offset = 0;
        while offset < raw.len() {
            let key = raw[offset].0;
            let start = index.ends.len();
            while offset < raw.len() && raw[offset].0 == key {
                index.ends.push(raw[offset].1);
                offset += 1;
            }
            index.keys.push(key);
            index.ranges.push((start, index.ends.len()));
        }
        assert!(index.keys.len() < u32::MAX as usize);
        let mut capacity = 8_usize;
        while capacity.saturating_mul(7) / 10 < index.keys.len() {
            capacity = capacity
                .checked_mul(2)
                .expect("terminal index is too large");
        }
        index.slots.resize(capacity, 0);
        index.mask = capacity - 1;
        for key_index in 0..index.keys.len() {
            let mut slot = hash_terminal_bits(index.keys.bits(key_index)) & index.mask;
            while index.slots[slot] != 0 {
                slot = (slot + 1) & index.mask;
            }
            index.slots[slot] = u32::try_from(key_index + 1).unwrap();
        }
        index
    }

    fn get(&self, key: u128) -> &[IndexedEnd] {
        match &self.keys {
            TerminalEndKeys::Narrow(keys) => {
                let Ok(key) = u64::try_from(key) else {
                    return &[];
                };
                self.get_with_keys(keys, key)
            }
            TerminalEndKeys::Wide(keys) => self.get_with_keys(keys, key),
        }
    }

    fn get_with_keys<Key: Copy + Into<u128> + PartialEq>(
        &self,
        keys: &[Key],
        key: Key,
    ) -> &[IndexedEnd] {
        let mut slot = hash_terminal_bits(key.into()) & self.mask;
        loop {
            let encoded = self.slots[slot];
            if encoded == 0 {
                return &[];
            }
            let index = encoded as usize - 1;
            if keys[index] == key {
                let (start, end) = self.ranges[index];
                return &self.ends[start..end];
            }
            slot = (slot + 1) & self.mask;
        }
    }
}

fn hash_terminal_bits(bits: u128) -> usize {
    let mut value = bits as u64 ^ (bits >> 64) as u64;
    value ^= value >> 30;
    value = value.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value ^= value >> 27;
    value = value.wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^= value >> 31;
    value as usize
}

#[inline(never)]
pub fn bench(inference:&InferenceResult,k:usize,selected:Option<&[bool]>,queries:&[u128],repeats:usize) {
    let before=LIVE.load(Ordering::Relaxed);
    PEAK.store(before, Ordering::Relaxed);
    let cpu_start=cpu(); let wall_start=Instant::now();
    let index=TerminalEndIndex::build_selected(inference,k,selected);
    let build_wall_s=wall_start.elapsed().as_secs_f64(); let build_cpu_s=cpu()-cpu_start;
    let construction_peak_bytes=PEAK.load(Ordering::Relaxed)-before;
    let live_bytes=LIVE.load(Ordering::Relaxed)-before;
    let key_bytes = match &index.keys { TerminalEndKeys::Narrow(keys)=>keys.capacity()*8,TerminalEndKeys::Wide(keys)=>keys.capacity()*16 };
    let capacity_bytes=key_bytes + index.ranges.capacity()*std::mem::size_of::<(usize,usize)>() + index.ends.capacity()*std::mem::size_of::<IndexedEnd>() + index.slots.capacity()*4;
    assert_eq!(live_bytes,capacity_bytes);
    let cpu_start=cpu(); let wall_start=Instant::now();
    let mut checksum=0_u64;
    for _ in 0..repeats {
        for &key in queries {
            let hits=std::hint::black_box(index.get(std::hint::black_box(key)));
            checksum=checksum.wrapping_add(hits.len() as u64);
            for end in hits {checksum=checksum.wrapping_add((end.transcript as u64).wrapping_mul(3)+matches!(end.side,EndSide::Suffix) as u64);}
        }
    }
    let lookup_wall_s=wall_start.elapsed().as_secs_f64(); let lookup_cpu_s=cpu()-cpu_start;
    println!("{{\"build_cpu_s\":{build_cpu_s},\"build_wall_s\":{build_wall_s},\"lookup_cpu_s\":{lookup_cpu_s},\"lookup_wall_s\":{lookup_wall_s},\"key_bytes\":{key_bytes},\"capacity_bytes\":{capacity_bytes},\"construction_peak_bytes\":{construction_peak_bytes},\"keys\":{},\"ends\":{},\"checksum\":{checksum}}}",index.keys.len(),index.ends.len());
}
}

fn main(){
 let args=std::env::args().collect::<Vec<_>>();
 let mode=&args[1];let k=args[2].parse::<usize>().unwrap();let n=args[3].parse::<usize>().unwrap();let kind=&args[4];
 let mut state=17_u64;let mut transcripts:Vec<Transcript>=Vec::with_capacity(n);
 for id in 0..n {
  let sequence=if kind=="duplicates"&&id%4!=0 { transcripts[id-id%4].sequence.clone() } else {(0..(2*k+12)).map(|_|{state^=state<<13;state^=state>>7;state^=state<<17;b"ACGT"[(state>>20) as usize&3]}).collect()};
  transcripts.push(Transcript{sequence});
 }
 let inference=InferenceResult{transcripts};
 let mask=(0..n).map(|i|i%10==0).collect::<Vec<_>>();let selected=if kind=="selected"{Some(mask.as_slice())}else{None};
 let mut queries=Vec::with_capacity(n*3);
 for value in &inference.transcripts {
  let key=mintx_kmer::encode_kmer(&value.sequence[..k]).unwrap();queries.push(key);
  queries.push(key^0xDEAD_BEEF);
  queries.push(mintx_kmer::encode_kmer(&value.sequence[value.sequence.len()-k..]).unwrap());
 }
 let repeats=(6_000_000/queries.len()).max(1);
 if mode=="baseline" {baseline::bench(&inference,k,selected,&queries,repeats)}else{candidate::bench(&inference,k,selected,&queries,repeats)}
}
