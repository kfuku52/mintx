use std::alloc::{GlobalAlloc, Layout, System};
use std::hint::black_box;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;
struct Counter;
static ALLOCATIONS: AtomicUsize = AtomicUsize::new(0);
#[global_allocator]
static A: Counter = Counter;
unsafe impl GlobalAlloc for Counter {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        ALLOCATIONS.fetch_add(1, Ordering::Relaxed);
        System.alloc(layout)
    }
    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        ALLOCATIONS.fetch_add(1, Ordering::Relaxed);
        System.alloc_zeroed(layout)
    }
    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) { System.dealloc(ptr, layout); }
    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, size: usize) -> *mut u8 {
        ALLOCATIONS.fetch_add(1, Ordering::Relaxed);
        System.realloc(ptr, layout, size)
    }
}
#[inline(never)]
fn baseline(n: usize, classes: &[(Vec<usize>, f64)], iterations: usize) -> Vec<f64> {
    let mut abundance = vec![1.0 / n as f64; n];
    for _ in 0..iterations {
        let mut next = vec![0.0; n];
        for (compatible, count) in classes {
            let denominator = compatible.iter().map(|&index| abundance[index]).sum::<f64>();
            if denominator <= f64::EPSILON { continue; }
            for &index in compatible { next[index] += count * abundance[index] / denominator; }
        }
        let total = next.iter().sum::<f64>();
        if total <= f64::EPSILON { break; }
        for value in &mut next { *value /= total; }
        abundance = next;
    }
    abundance
}
#[inline(never)]
fn candidate(n: usize, classes: &[(Vec<usize>, f64)], iterations: usize) -> Vec<f64> {
    let mut abundance = vec![1.0 / n as f64; n];
    let mut next = vec![0.0; n];
    for _ in 0..iterations {
        next.fill(0.0);
        for (compatible, count) in classes {
            let denominator = compatible.iter().map(|&index| abundance[index]).sum::<f64>();
            if denominator <= f64::EPSILON { continue; }
            for &index in compatible { next[index] += count * abundance[index] / denominator; }
        }
        let total = next.iter().sum::<f64>();
        if total <= f64::EPSILON { break; }
        for value in &mut next { *value /= total; }
        std::mem::swap(&mut abundance, &mut next);
    }
    abundance
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let n = args[2].parse::<usize>().unwrap();
    let class_count = args[3].parse::<usize>().unwrap();
    let iterations = args[4].parse::<usize>().unwrap();
    let repetitions = args[5].parse::<usize>().unwrap();
    let classes: Vec<_> = (0..class_count).map(|i| {
        let compatible: Vec<_> = (0..1 + i % 4).map(|j| (i * 6361 + j * 23) % n).collect();
        (compatible, (1 + i % 19) as f64)
    }).collect();
    let left = baseline(n, &classes, iterations);
    let right = candidate(n, &classes, iterations);
    assert!(left.iter().zip(&right).all(|(a,b)|a.to_bits()==b.to_bits()));
    let kernel: fn(usize, &[(Vec<usize>,f64)],usize)->Vec<f64> = if args[1] == "baseline" { baseline } else { candidate };
    let before = ALLOCATIONS.load(Ordering::Relaxed);
    let probe = black_box(kernel(n, black_box(&classes), iterations));
    let allocations = ALLOCATIONS.load(Ordering::Relaxed) - before;
    drop(probe);
    let started = Instant::now();
    let mut checksum = 0_u64;
    for _ in 0..repetitions {
        let output = black_box(kernel(n, black_box(&classes), iterations));
        checksum ^= output.iter().enumerate().fold(0_u64, |h,(i,x)|h.wrapping_add((i as u64+1).wrapping_mul(x.to_bits())));
    }
    println!("{{\"mode\":\"{}\",\"n\":{},\"classes\":{},\"iterations\":{},\"repetitions\":{},\"seconds\":{},\"allocations_per_call\":{},\"checksum\":{},\"bit_equivalent\":true}}", args[1],n,class_count,iterations,repetitions,started.elapsed().as_secs_f64(),allocations,checksum);
}
