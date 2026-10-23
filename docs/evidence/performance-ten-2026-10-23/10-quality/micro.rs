
#[cfg(alloc_counts)]
mod allocations {
    use std::alloc::{GlobalAlloc, Layout, System};
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering::Relaxed};
    pub static ENABLED: AtomicBool = AtomicBool::new(false);
    pub static COUNT: AtomicUsize = AtomicUsize::new(0);
    pub static BYTES: AtomicUsize = AtomicUsize::new(0);
    struct Meter;
    unsafe impl GlobalAlloc for Meter {
        unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
            if ENABLED.load(Relaxed) { COUNT.fetch_add(1,Relaxed); BYTES.fetch_add(layout.size(),Relaxed); }
            System.alloc(layout)
        }
        unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
            if ENABLED.load(Relaxed) { COUNT.fetch_add(1,Relaxed); BYTES.fetch_add(layout.size(),Relaxed); }
            System.alloc_zeroed(layout)
        }
        unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, size: usize) -> *mut u8 {
            if ENABLED.load(Relaxed) { COUNT.fetch_add(1,Relaxed); BYTES.fetch_add(size,Relaxed); }
            System.realloc(ptr,layout,size)
        }
        unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) { System.dealloc(ptr,layout) }
    }
    #[global_allocator] static ALLOCATOR: Meter = Meter;
}
use std::collections::VecDeque;
use std::hint::black_box;
use std::time::Instant;
type Result<T> = std::result::Result<T, String>;
macro_rules! bail { ($($arg:tt)*) => { return Err(format!($($arg)*)) }; }
fn encode_base(base: u8) -> Option<u8> {
    match base {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' | b'U' | b'u' => Some(3),
        _ => None,
    }
}

struct WindowQualityMinima {
    positions: [usize; 64],
    qualities: [u8; 64],
    head: usize,
    tail: usize,
}

impl WindowQualityMinima {
    fn new() -> Self {
        Self {
            positions: [0; 64],
            qualities: [0; 64],
            head: 0,
            tail: 0,
        }
    }

    fn clear(&mut self) {
        self.head = 0;
        self.tail = 0;
    }

    fn push(&mut self, position: usize, quality: u8, start: usize) -> u8 {
        while self.head != self.tail && self.positions[self.head] < start {
            self.head = (self.head + 1) & 63;
        }
        while self.head != self.tail {
            let back = self.tail.wrapping_sub(1) & 63;
            if self.qualities[back] < quality {
                break;
            }
            self.tail = back;
        }
        self.positions[self.tail] = position;
        self.qualities[self.tail] = quality;
        self.tail = (self.tail + 1) & 63;
        self.qualities[self.head]
    }
}


#[inline(never)]
fn baseline(seq: &[u8], qual: Option<&[u8]>, k: usize) -> Result<Vec<u8>> {
    if let Some(qual) = qual {
        if qual.len() != seq.len() {
            bail!(
                "sequence/quality length mismatch: {} != {}",
                seq.len(),
                qual.len()
            );
        }
    }
    if seq.len() < k {
        return Ok(Vec::new());
    }
    let mut output = vec![0_u8; seq.len() - k + 1];
    let mut minima = VecDeque::<(usize, u8)>::with_capacity(k);
    for (index, &base) in seq.iter().enumerate() {
        if encode_base(base).is_none() {
            minima.clear();
            continue;
        }
        let quality = qual
            .map(|values| values[index].saturating_sub(33).min(60))
            .unwrap_or(40);
        while minima.back().is_some_and(|&(_, value)| value >= quality) {
            minima.pop_back();
        }
        minima.push_back((index, quality));
        let start = index.saturating_add(1).saturating_sub(k);
        while minima
            .front()
            .is_some_and(|&(position, _)| position < start)
        {
            minima.pop_front();
        }
        if index + 1 >= k {
            output[start] = minima.front().map(|value| value.1).unwrap_or(0);
        }
    }
    Ok(output)
}

#[inline(never)]
fn candidate(seq: &[u8], qual: Option<&[u8]>, k: usize) -> Result<Vec<u8>> {
    if let Some(qual) = qual {
        if qual.len() != seq.len() {
            bail!(
                "sequence/quality length mismatch: {} != {}",
                seq.len(),
                qual.len()
            );
        }
    }
    if seq.len() < k {
        return Ok(Vec::new());
    }
    let mut output = vec![0_u8; seq.len() - k + 1];
    if (1..=63).contains(&k) {
        let mut minima = WindowQualityMinima::new();
        for (index, &base) in seq.iter().enumerate() {
            if encode_base(base).is_none() {
                minima.clear();
                continue;
            }
            let quality = qual
                .map(|values| values[index].saturating_sub(33).min(60))
                .unwrap_or(40);
            let start = index.saturating_add(1).saturating_sub(k);
            let minimum = minima.push(index, quality, start);
            if index + 1 >= k {
                output[start] = minimum;
            }
        }
        return Ok(output);
    }
    let mut minima = VecDeque::<(usize, u8)>::with_capacity(k);
    for (index, &base) in seq.iter().enumerate() {
        if encode_base(base).is_none() {
            minima.clear();
            continue;
        }
        let quality = qual
            .map(|values| values[index].saturating_sub(33).min(60))
            .unwrap_or(40);
        while minima.back().is_some_and(|&(_, value)| value >= quality) {
            minima.pop_back();
        }
        minima.push_back((index, quality));
        let start = index.saturating_add(1).saturating_sub(k);
        while minima
            .front()
            .is_some_and(|&(position, _)| position < start)
        {
            minima.pop_front();
        }
        if index + 1 >= k {
            output[start] = minima.front().map(|value| value.1).unwrap_or(0);
        }
    }
    Ok(output)
}

fn random(state: &mut u64) -> u64 { *state ^= *state << 13; *state ^= *state >> 7; *state ^= *state << 17; *state }
fn fixture(name: &str) -> Vec<(Vec<u8>, Option<Vec<u8>>, usize)> {
    let mut state=785347u64;
    let (n, k, style) = match name {
        "random150" => (150,27,0), "random300" => (300,31,0), "random63" => (150,63,0),
        "plateau" => (150,27,1), "ascending" => (150,27,2), "descending" => (150,27,3),
        "invalid" => (150,27,4), "fasta" => (150,27,5), "long" => (10_000,63,0),
        "k1" => (150,1,0), "k0" => (150,0,0), "fallback64" => (150,64,0), "fallback127" => (150,127,0), "short" => (20,27,0), "empty" => (0,27,0), _ => panic!("case") };
    (0..64).map(|_| {
        let mut seq=Vec::with_capacity(n); let mut qual=Vec::with_capacity(n);
        for i in 0..n { seq.push(if style==4 && random(&mut state)%17==0 { b'N' } else { b"ACGT"[(random(&mut state)%4) as usize] });
            qual.push(match style { 1|5=>b'I', 2=>33+(i%61) as u8, 3=>93-(i%61) as u8, _=>33+(random(&mut state)%61) as u8 }); }
        (seq, if style==5 {None} else {Some(qual)}, k)
    }).collect()
}
fn verify() {
    let mut state=72859;
    let alphabet=b"ACGTacgtUuNnX-";
    let mut cases=0usize;
    for n in [0,1,2,3,26,27,31,62,63,64,65,127,150,300,10000] {
      for style in 0..8 {
       let seq:Vec<_>=(0..n).map(|i|match style { 0=>b'A',1=>b'N',2=>alphabet[i%alphabet.len()],_=>alphabet[(random(&mut state)%alphabet.len() as u64) as usize] }).collect();
       let qual:Vec<_>=(0..n).map(|i|match style {0=>73,1=>0,2=>(i%256) as u8,3=>255,4=>33+(i%61) as u8,5=>93-(i%61) as u8,_=>random(&mut state) as u8}).collect();
       for k in (0..=65).chain([127,usize::MAX]) {
        for q in [None,Some(&qual[..])] { assert_eq!(baseline(&seq,q,k),candidate(&seq,q,k),"n={n} style={style} k={k}");cases+=1; }
        let wrong=vec![33;n+1];assert_eq!(baseline(&seq,Some(&wrong),k),candidate(&seq,Some(&wrong),k));cases+=1;
       }
      }
    }
    for _ in 0..10000 {
      let n=(random(&mut state)%600) as usize;let k=(random(&mut state)%80) as usize;
      let seq:Vec<_>=(0..n).map(|_|alphabet[(random(&mut state)%alphabet.len() as u64) as usize]).collect();
      let qual:Vec<_>=(0..n).map(|_|random(&mut state) as u8).collect();
      assert_eq!(baseline(&seq,Some(&qual),k),candidate(&seq,Some(&qual),k)); cases+=1;
    }
    println!("verified={cases}");
}
fn main() {
 let args:Vec<_>=std::env::args().collect();
 if args[1]=="verify" { verify();return; }
 let data=fixture(&args[2]); let loops:usize=args[3].parse().unwrap();
 let run:fn(&[u8],Option<&[u8]>,usize)->Result<Vec<u8>>=if args[1]=="baseline" {baseline} else {candidate};
 #[cfg(alloc_counts)] allocations::ENABLED.store(true,std::sync::atomic::Ordering::Relaxed);
 let start=Instant::now();let mut checksum=0u64;
 for _ in 0..loops { for (seq,qual,k) in &data { let output=run(black_box(seq),black_box(qual.as_deref()),black_box(*k)).unwrap(); checksum=checksum.wrapping_add(black_box(output).iter().map(|&x|x as u64).sum::<u64>()); } }
 #[cfg(alloc_counts)] { allocations::ENABLED.store(false,std::sync::atomic::Ordering::Relaxed); println!("allocations={} bytes={}",allocations::COUNT.load(std::sync::atomic::Ordering::Relaxed),allocations::BYTES.load(std::sync::atomic::Ordering::Relaxed)); }
 println!("{} {} {:?} {}",args[1],args[2],start.elapsed(),checksum);
}
