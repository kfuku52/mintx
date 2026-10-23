include!("../lib.rs");
use std::alloc::{GlobalAlloc, Layout, System};
use std::hint::black_box;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use mintx_cdbg::{spectrum_from_counts, BidirectedGraph, GraphOptions};
use mintx_kmer::reverse_complement_sequence;
struct CountingAllocator;
static COUNT_ON: AtomicBool = AtomicBool::new(false);
static ALLOC_CALLS: AtomicUsize = AtomicUsize::new(0);
static ALLOC_BYTES: AtomicUsize = AtomicUsize::new(0);
static REALLOC_CALLS: AtomicUsize = AtomicUsize::new(0);
static LIVE_BYTES: AtomicUsize = AtomicUsize::new(0);
static PEAK_BYTES: AtomicUsize = AtomicUsize::new(0);
unsafe impl GlobalAlloc for CountingAllocator {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let p = System.alloc(layout);
        if !p.is_null() && COUNT_ON.load(Ordering::Relaxed) {
            ALLOC_CALLS.fetch_add(1, Ordering::Relaxed);
            ALLOC_BYTES.fetch_add(layout.size(), Ordering::Relaxed);
            let live = LIVE_BYTES.fetch_add(layout.size(), Ordering::Relaxed) + layout.size();
            PEAK_BYTES.fetch_max(live, Ordering::Relaxed);
        }
        p
    }
    unsafe fn dealloc(&self, p: *mut u8, layout: Layout) { System.dealloc(p, layout); if COUNT_ON.load(Ordering::Relaxed) { LIVE_BYTES.fetch_sub(layout.size(), Ordering::Relaxed); } }
    unsafe fn realloc(&self, p: *mut u8, layout: Layout, size: usize) -> *mut u8 {
        let p = System.realloc(p, layout, size);
        if !p.is_null() && COUNT_ON.load(Ordering::Relaxed) {
            REALLOC_CALLS.fetch_add(1, Ordering::Relaxed);
            ALLOC_BYTES.fetch_add(size, Ordering::Relaxed);
            let live = if size >= layout.size() { LIVE_BYTES.fetch_add(size - layout.size(), Ordering::Relaxed) + size - layout.size() } else { LIVE_BYTES.fetch_sub(layout.size() - size, Ordering::Relaxed) - (layout.size() - size) };
            PEAK_BYTES.fetch_max(live, Ordering::Relaxed);
        }
        p
    }
}
#[global_allocator] static ALLOCATOR: CountingAllocator = CountingAllocator;
unsafe extern "C" { fn clock() -> i64; }
fn cpu_time() -> f64 { unsafe { clock() as f64 / 1_000_000.0 } }
fn frozen_thread(index: &PlacementIndex, seq: &[u8], graph: &UnitigGraph) -> ThreadedRead {
        let mut hits = Vec::<PlacementHit>::new();
        for_each_canonical_kmer(seq, index.k, |read_offset, canonical| {
            let Some(metadata) = index.lookup(canonical.bits) else {
                return;
            };
            let placement = decode_placement(metadata);
            let unitig = OrientedUnitig {
                id: placement.unitig,
                forward: canonical.forward == placement.canonical_forward,
            };
            let unitig_len = graph.store.unitigs[unitig.id].len;
            let unitig_offset = if unitig.forward {
                placement.offset
            } else {
                unitig_len.saturating_sub(index.k + placement.offset)
            };
            if let Some(last) = hits.last_mut().filter(|hit| hit.unitig == unitig) {
                last.last_unitig_offset = unitig_offset;
                last.last_read_offset = read_offset;
            } else {
                hits.push(PlacementHit {
                    unitig,
                    first_unitig_offset: unitig_offset,
                    last_unitig_offset: unitig_offset,
                    first_read_offset: read_offset,
                    last_read_offset: read_offset,
                });
            }
        });
        let selected = longest_graph_compatible_segment(&hits, graph);
        let Some(first) = selected.first() else {
            return ThreadedRead {
                read_len: seq.len(),
                ..ThreadedRead::default()
            };
        };
        let last = selected.last().unwrap();
        let mut path = Vec::new();
        for hit in selected {
            if path.last() != Some(&hit.unitig) {
                path.push(hit.unitig);
            }
        }
        ThreadedRead {
            path,
            first_unitig_offset: first.first_unitig_offset,
            last_unitig_offset: last.last_unitig_offset,
            first_read_offset: first.first_read_offset,
            last_read_offset: last.last_read_offset,
            read_len: seq.len(),
        }
    }


fn dna(state: &mut u64, len: usize) -> Vec<u8> {
    (0..len).map(|_| { *state ^= *state << 13; *state ^= *state >> 7; *state ^= *state << 17; b"ACGT"[(*state >> 33) as usize & 3] }).collect()
}
fn make_graph() -> (UnitigGraph, Vec<Vec<u8>>) {
    let mut state = 0xa76b_e579_84c6_233b;
    let mut sequences = Vec::new();
    for n in 0..128 {
        let sequence = dna(&mut state, 1800);
        let mut variant = sequence.clone();
        for j in [240, 400, 620, 900, 1150, 1420] { variant[j] = b"ACGT"[(n + j) & 3]; }
        sequences.push(sequence);
        sequences.push(variant);
    }
    let counts = sequences.iter().flat_map(|seq| seq.windows(27).map(|window| (window, 5))).collect::<Vec<_>>();
    let graph = UnitigGraph::build(&BidirectedGraph::from_spectrum(&spectrum_from_counts(&counts, 27), 27, GraphOptions::default()).unwrap()).unwrap();
    (graph, sequences)
}
fn hit_count(index: &PlacementIndex, read: &[u8], graph: &UnitigGraph) -> usize {
    let mut last = None;
    let mut count = 0;
    for_each_canonical_kmer(read, index.k, |_, key| {
        if let Some(metadata) = index.lookup(key.bits) {
            let placement = decode_placement(metadata);
            let unitig = OrientedUnitig { id: placement.unitig, forward: key.forward == placement.canonical_forward };
            assert!(unitig.id < graph.store.len());
            if last != Some(unitig) { count += 1; last = Some(unitig); }
        }
    });
    count
}
fn checksum(value: &ThreadedRead) -> usize {
    value.path.iter().fold(0usize, |x, v| x.wrapping_mul(31).wrapping_add(v.id * 2 + v.forward as usize))
        .wrapping_add(value.first_unitig_offset * 7).wrapping_add(value.last_unitig_offset * 13)
        .wrapping_add(value.first_read_offset * 17).wrapping_add(value.last_read_offset * 19).wrapping_add(value.read_len * 23)
}
fn run_case(mode: &str, case: &str, repetitions: usize, graph: &UnitigGraph, sequences: &[Vec<u8>], index: &PlacementIndex) {
    let mut reads = Vec::new();
    if case == "short-dense" || case == "short-scattered" || case == "long-dense" {
        for sequence in sequences {
            let len = if case == "long-dense" { 1800 } else { 150 };
            for start in [0, 210, 350, 570, 850, 1100, 1390, 1600] {
                let start = start.min(sequence.len() - len);
                let mut read = sequence[start..start + len].to_vec();
                if case == "short-scattered" { for j in (27..read.len()).step_by(38) { read[j] = b'N'; } }
                reads.push(read.clone()); reads.push(reverse_complement_sequence(&read));
            }
        }
    } else if case == "nohit" {
        let mut state = 0xfa8a_6573_7841_e9a1;
        for _ in 0..4096 { reads.push(dna(&mut state, 150)); }
    } else {
        let n: usize = case.parse().unwrap();
        let mut anchors = Vec::new();
        for id in 0..graph.store.len() {
            let sequence = graph.store.sequence(id, true);
            for window in sequence.windows(27) {
                if hit_count(&index, window, &graph) > 0 { anchors.push(window.to_vec()); break; }
            }
        }
        for start in 0..128 {
            let mut read = Vec::new();
            for j in 0..n { if j > 0 { read.push(b'N'); } read.extend_from_slice(&anchors[(start + j) % anchors.len()]); }
            reads.push(read.clone()); reads.push(reverse_complement_sequence(&read));
        }
    }
    let mut min_hits = usize::MAX; let mut max_hits = 0; let mut hits_sum = 0;
    for read in &reads {
        let hits = hit_count(&index, read, &graph); min_hits = min_hits.min(hits); max_hits = max_hits.max(hits); hits_sum += hits;
        let a = frozen_thread(&index, read, &graph); let b = index.thread_with_offsets(read, &graph);
        assert_eq!(a.path, b.path);
        assert_eq!((a.first_unitig_offset, a.last_unitig_offset, a.first_read_offset, a.last_read_offset, a.read_len),
            (b.first_unitig_offset, b.last_unitig_offset, b.first_read_offset, b.last_read_offset, b.read_len));
    }
    let thread = if mode == "baseline" { frozen_thread } else { PlacementIndex::thread_with_offsets };
    let calls = reads.len() * repetitions;
    let mut check = 0usize;
    for read in &reads { check = check.wrapping_add(checksum(&thread(&index, read, &graph))); }
    ALLOC_CALLS.store(0, Ordering::Relaxed); REALLOC_CALLS.store(0, Ordering::Relaxed); ALLOC_BYTES.store(0, Ordering::Relaxed);
    LIVE_BYTES.store(0, Ordering::Relaxed); PEAK_BYTES.store(0, Ordering::Relaxed);
    COUNT_ON.store(true, Ordering::Relaxed);
    for read in &reads { black_box(thread(black_box(&index), black_box(read), black_box(&graph))); }
    COUNT_ON.store(false, Ordering::Relaxed);
    assert_eq!(LIVE_BYTES.load(Ordering::Relaxed), 0);
    println!("{{\"mode\":\"{}\",\"case\":\"{}\",\"logical_peak_heap_bytes\":{}}}", mode, case, PEAK_BYTES.load(Ordering::Relaxed));
    let allocations = ALLOC_CALLS.load(Ordering::Relaxed); let reallocations = REALLOC_CALLS.load(Ordering::Relaxed); let alloc_bytes = ALLOC_BYTES.load(Ordering::Relaxed);
    let start_cpu = cpu_time(); let start = Instant::now();
    for _ in 0..repetitions { for read in &reads { black_box(thread(black_box(&index), black_box(read), black_box(&graph))); } }
    let wall = start.elapsed().as_secs_f64(); let cpu = cpu_time() - start_cpu;
    println!("{{\"mode\":\"{}\",\"case\":\"{}\",\"cpu_s\":{},\"wall_s\":{},\"checksum\":{},\"calls\":{},\"allocation_probe_calls\":{},\"allocations\":{},\"reallocations\":{},\"allocation_requested_bytes\":{},\"min_hits\":{},\"max_hits\":{},\"mean_hits\":{},\"inline_bytes\":{},\"old_vector_bytes\":{}}}",
        mode, case, cpu, wall, check, calls, reads.len(), allocations, reallocations, alloc_bytes, min_hits, max_hits, hits_sum as f64 / reads.len() as f64,
        4 * size_of::<Option<PlacementHit>>() + 2 * size_of::<Vec<OrientedUnitig>>(), size_of::<Vec<PlacementHit>>());
}

fn main() {
    let args = std::env::args().collect::<Vec<_>>();
    let (graph, sequences) = make_graph();
    let index = PlacementIndex::build(&graph, 27);
    if args[2] == "all" {
        for (case, repetitions) in [("short-dense", 1), ("short-scattered", 1), ("nohit", 1), ("3", 1), ("4", 1), ("5", 1), ("long-dense", 1), ("512", 1)] {
            run_case(&args[1], case, repetitions, &graph, &sequences, &index);
        }
    } else { run_case(&args[1], &args[2], args[3].parse().unwrap(), &graph, &sequences, &index); }
}
