use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicU64, Ordering};
use std::hint::black_box;
use std::time::Instant;

static ALLOCS: AtomicU64 = AtomicU64::new(0);
static BYTES: AtomicU64 = AtomicU64::new(0);
struct Counting;
unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        ALLOCS.fetch_add(1, Ordering::Relaxed);
        BYTES.fetch_add(layout.size() as u64, Ordering::Relaxed);
        System.alloc(layout)
    }
    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) { System.dealloc(ptr, layout) }
    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        ALLOCS.fetch_add(1, Ordering::Relaxed);
        BYTES.fetch_add(new_size as u64, Ordering::Relaxed);
        System.realloc(ptr, layout, new_size)
    }
}
#[cfg(count_allocations)]
#[global_allocator]
static ALLOCATOR: Counting = Counting;

#[derive(Debug, Clone, Copy, Eq, PartialEq, Hash, Ord, PartialOrd)]
struct OrientedUnitig { id: usize, forward: bool }
impl OrientedUnitig {
    fn reverse(self) -> Self { Self { id: self.id, forward: !self.forward } }
}

#[inline(never)]
fn contains_path(container: &[OrientedUnitig], needle: &[OrientedUnitig]) -> bool {
    if needle.is_empty() || needle.len() > container.len() {
        return false;
    }
    if container
        .windows(needle.len())
        .any(|window| window == needle)
    {
        return true;
    }
    if needle.len() == 1 {
        return container.contains(&needle[0].reverse());
    }
    if needle.len() <= 8 {
        let mut reverse = [needle[0]; 8];
        for (slot, unitig) in reverse.iter_mut().zip(needle.iter().rev()) {
            *slot = unitig.reverse();
        }
        return container
            .windows(needle.len())
            .any(|window| window == &reverse[..needle.len()]);
    }
    let reverse = needle
        .iter()
        .rev()
        .map(|unitig| unitig.reverse())
        .collect::<Vec<_>>();
    container
        .windows(reverse.len())
        .any(|window| window == reverse)
}

fn rc(x: &[OrientedUnitig]) -> Vec<OrientedUnitig> { x.iter().rev().map(|x| x.reverse()).collect() }
fn u(id: usize) -> OrientedUnitig { OrientedUnitig { id, forward: true } }

fn fixture(name: &str, index: usize) -> (Vec<OrientedUnitig>, Vec<OrientedUnitig>) {
    let (n, m) = match name {
        "single_reverse" | "single_miss" => (32, 1),
        "forward_early" | "forward_late" | "reverse_short" | "miss_short" | "partial_short" => (64, 4),
        "reverse_long" | "miss_long" | "partial_long" | "partial_first_long" | "partial_middle_long" | "forward_long" => (1024, 256),
        "reverse_long_container" | "miss_long_container" => (16384, 8),
        "reverse_huge" | "miss_huge" => (4096, 2048),
        "empty" => (32, 0),
        "oversize" => (4, 8),
        _ if name.starts_with("boundary_") => (if name.contains("repeat") { 4096 } else { 64 }, name.rsplit('_').next().unwrap().parse().unwrap()),
        _ => panic!("unknown case {name}"),
    };
    let mut container = (0..n).map(|i| u(i + index * 32768)).collect::<Vec<_>>();
    let needle = match name {
        "forward_early" | "forward_long" => container[..m].to_vec(),
        "forward_late" => container[n-m..].to_vec(),
        "reverse_short" | "single_reverse" | "reverse_long" | "reverse_long_container" | "reverse_huge" => rc(&container[n-m..]),
        _ if name.starts_with("boundary_reverse_") => rc(&container[n-m..]),
        _ if name.starts_with("partial_") || name.starts_with("boundary_partial_") || name.starts_with("boundary_repeat_partial_") => {
            container.fill(u(index));
            let mut needle = vec![u(index).reverse(); m];
            let missing = match name { "partial_first_long" => m - 1, "partial_middle_long" => m / 2, _ if name.starts_with("boundary_") => m / 2, _ => 0 };
            needle[missing].id = usize::MAX;
            needle
        },
        _ => vec![u(usize::MAX-index).reverse(); m],
    };
    (container, needle)
}

unsafe extern "C" { fn clock() -> i64; }
fn main() {
    let args = std::env::args().collect::<Vec<_>>();
    let name = &args[1];
    let iterations: usize = args[2].parse().unwrap();
    let fixtures = (0..64).map(|i| fixture(name, i)).collect::<Vec<_>>();
    let mut matches = 0usize;
    // Allocate fixtures and warm instruction/data caches before measurement.
    for _ in 0..128 { for (c, n) in fixtures.iter().take(1) { black_box(contains_path(black_box(c), black_box(n))); } }
    let allocs = ALLOCS.load(Ordering::Relaxed);
    let bytes = BYTES.load(Ordering::Relaxed);
    let cpu_start = unsafe { clock() };
    let start = Instant::now();
    for i in 0..iterations {
        let (container, needle) = &fixtures[i % fixtures.len()];
        matches += black_box(contains_path(black_box(container), black_box(needle))) as usize;
    }
    let wall = start.elapsed().as_secs_f64();
    let cpu = (unsafe { clock() } - cpu_start) as f64 / 1_000_000.0;
    let allocs = ALLOCS.load(Ordering::Relaxed) - allocs;
    let bytes = BYTES.load(Ordering::Relaxed) - bytes;
    println!("{{\"case\":\"{name}\",\"iterations\":{iterations},\"wall_s\":{wall},\"cpu_s\":{cpu},\"allocs\":{allocs},\"bytes\":{bytes},\"matches\":{matches}}}");
}
