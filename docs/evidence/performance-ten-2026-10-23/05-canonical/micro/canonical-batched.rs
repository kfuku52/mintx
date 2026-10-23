use std::hint::black_box;
use std::time::Instant;

#[derive(Debug, Clone, Copy, Eq, PartialEq, Hash, Ord, PartialOrd)]
struct OrientedUnitig { id: usize, forward: bool }
impl OrientedUnitig {
    fn reverse(self) -> Self { Self { id: self.id, forward: !self.forward } }
}

#[cfg(track)]
mod allocation {
    use std::alloc::{GlobalAlloc, Layout, System};
    use std::sync::atomic::{AtomicBool, AtomicU64, Ordering::Relaxed};
    pub struct Tracker;
    pub static ACTIVE: AtomicBool = AtomicBool::new(false);
    pub static ALLOCS: AtomicU64 = AtomicU64::new(0);
    pub static REALLOCS: AtomicU64 = AtomicU64::new(0);
    pub static BYTES: AtomicU64 = AtomicU64::new(0);
    unsafe impl GlobalAlloc for Tracker {
        unsafe fn alloc(&self, l: Layout) -> *mut u8 {
            let p = unsafe { System.alloc(l) };
            if ACTIVE.load(Relaxed) { ALLOCS.fetch_add(1, Relaxed); BYTES.fetch_add(l.size() as u64, Relaxed); }
            p
        }
        unsafe fn dealloc(&self, p: *mut u8, l: Layout) { unsafe { System.dealloc(p,l) } }
        unsafe fn realloc(&self, p: *mut u8, l: Layout, n: usize) -> *mut u8 {
            let q = unsafe { System.realloc(p,l,n) };
            if ACTIVE.load(Relaxed) { REALLOCS.fetch_add(1, Relaxed); BYTES.fetch_add(n as u64, Relaxed); }
            q
        }
    }
}
#[cfg(track)]
#[global_allocator]
static TRACKER: allocation::Tracker = allocation::Tracker;

#[cfg(baseline)]
#[inline(never)]
fn canonical_path(path: Vec<OrientedUnitig>) -> Vec<OrientedUnitig> {
    let reverse = path.iter().rev().map(|u|u.reverse()).collect::<Vec<_>>();
    if reverse < path { reverse } else { path }
}
#[cfg(not(baseline))]
#[inline(never)]
fn canonical_path(mut path: Vec<OrientedUnitig>) -> Vec<OrientedUnitig> {
    if path.iter().rev().map(|u|u.reverse()).cmp(path.iter().copied()).is_lt() {
        path.reverse();
        for u in &mut path { *u=u.reverse(); }
    }
    path
}

fn template(i: usize, mode: &str) -> Vec<OrientedUnitig> {
    let len = match mode { "short" | "overcap" | "classes-repeated" | "classes-unique" => i % 4 + 1, "mixed" => [1,2,3,4,8,16,64,128][i%8], "palindrome" => 128, _ => panic!("unknown workload") };
    let mut p:Vec<_>=(0..len).map(|j|OrientedUnitig{id:(i*7+j*23)%4093,forward:(i/4+j)%2==0}).collect();
    if mode=="palindrome" { for j in 0..len/2 { p[len-1-j]=p[j].reverse(); } }
    if i%2==0 { p.reverse(); for u in &mut p { *u=u.reverse(); } }
    p
}
fn input(p: &[OrientedUnitig], mode:&str) -> Vec<OrientedUnitig> {
    if mode=="short" || mode.starts_with("classes-") { let mut v=Vec::new(); for &u in p {v.push(u)} v }
    else if mode=="overcap" {let mut v=Vec::with_capacity(4096);v.extend_from_slice(p);v}
    else {p.to_vec()}
}
fn main() {
    let a:Vec<_>=std::env::args().collect();
    let mode=&a[1]; let iterations:usize=a[2].parse().unwrap();
    let batches:usize=a.get(3).map(|n|n.parse().unwrap()).unwrap_or(1);
    let templates:Vec<_>=(0..1024).map(|i|template(i,mode)).collect();
    let mut capacity=0;let mut hash=0u64;
    let start=Instant::now();
    #[cfg(track)] allocation::ACTIVE.store(true,std::sync::atomic::Ordering::Relaxed);
    for _batch in 0..batches {
    let mut classes:Vec<(Vec<OrientedUnitig>,u32)>=Vec::new();
    let mut index=std::collections::HashMap::<Vec<OrientedUnitig>,usize>::new();
    for i in 0..iterations {
        let mut p=input(black_box(&templates[i%templates.len()]),mode);
        if mode=="classes-unique" { for u in &mut p {u.id+=i*8192;} }
        let mut out=canonical_path(p);
        if mode.starts_with("classes-") {
            let slot=if let Some(&slot)=index.get(&out) {slot} else {
                let slot=classes.len();
                #[cfg(not(baseline))] out.shrink_to_fit();
                index.insert(out.clone(),slot);
                classes.push((out,0));slot
            };
            classes[slot].1=classes[slot].1.saturating_add(1);
            hash=hash.wrapping_add(slot as u64);
            continue;
        }
        capacity+=out.capacity();
        hash=hash.wrapping_add((out.len() as u64).wrapping_mul(131).wrapping_add(out.first().map_or(0,|u|(u.id*2+usize::from(u.forward)) as u64)).wrapping_add(out.last().map_or(0,|u|(u.id*2+usize::from(u.forward)) as u64)));
        black_box(&out);
    }
    if mode.starts_with("classes-") {
        capacity+=classes.iter().map(|c|c.0.capacity()).sum::<usize>();
        black_box(&classes);black_box(&index);
    }
    }
    #[cfg(track)] allocation::ACTIVE.store(false,std::sync::atomic::Ordering::Relaxed);
    println!("{{\"mode\":\"{mode}\",\"iterations\":{iterations},\"batches\":{batches},\"elapsed_s\":{},\"retained_capacity_elements_sum\":{capacity},\"hash\":{hash}}}", start.elapsed().as_secs_f64());
    #[cfg(track)] println!("{{\"allocs\":{},\"reallocs\":{},\"allocated_bytes\":{}}}",allocation::ALLOCS.load(std::sync::atomic::Ordering::Relaxed),allocation::REALLOCS.load(std::sync::atomic::Ordering::Relaxed),allocation::BYTES.load(std::sync::atomic::Ordering::Relaxed));
}
