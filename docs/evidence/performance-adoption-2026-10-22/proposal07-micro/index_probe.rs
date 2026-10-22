use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::time::Instant;
use mintx_cdbg::{BidirectedGraph, GraphOptions, UnitigGraph};
use mintx_evidence::PlacementIndex;
use mintx_kmer::Spectrum;
struct Counting;
static ENABLED: AtomicBool = AtomicBool::new(false);
static ALLOCS: AtomicUsize = AtomicUsize::new(0);
static REALLOCS: AtomicUsize = AtomicUsize::new(0);
static LIVE: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);
fn add(n: usize) { let live=LIVE.fetch_add(n,Ordering::Relaxed)+n; PEAK.fetch_max(live,Ordering::Relaxed); }
unsafe impl GlobalAlloc for Counting {
 unsafe fn alloc(&self,l:Layout)->*mut u8 {let p=System.alloc(l);if !p.is_null()&&ENABLED.load(Ordering::Relaxed){ALLOCS.fetch_add(1,Ordering::Relaxed);add(l.size());}p}
 unsafe fn alloc_zeroed(&self,l:Layout)->*mut u8 {let p=System.alloc_zeroed(l);if !p.is_null()&&ENABLED.load(Ordering::Relaxed){ALLOCS.fetch_add(1,Ordering::Relaxed);add(l.size());}p}
 unsafe fn dealloc(&self,p:*mut u8,l:Layout){if ENABLED.load(Ordering::Relaxed){LIVE.fetch_sub(l.size(),Ordering::Relaxed);}System.dealloc(p,l)}
 unsafe fn realloc(&self,p:*mut u8,l:Layout,n:usize)->*mut u8 {let q=System.realloc(p,l,n);if !q.is_null()&&ENABLED.load(Ordering::Relaxed){REALLOCS.fetch_add(1,Ordering::Relaxed);if n>=l.size(){add(n-l.size())}else{LIVE.fetch_sub(l.size()-n,Ordering::Relaxed);}}q}
}
#[global_allocator] static GLOBAL:Counting=Counting;
fn main(){
 let k:usize=std::env::args().nth(1).unwrap().parse().unwrap();
 let empty=BidirectedGraph::from_spectrum(&Spectrum::default(),k,GraphOptions::default()).unwrap();
 let mut graph=UnitigGraph::build(&empty).unwrap();let mut rng=238475u64;
 for _ in 0..1000 {let seq=(0..1126).map(|_|{rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;b"ACGT"[(rng&3)as usize]}).collect::<Vec<_>>();graph.store.push(&seq,0,0,4.0,40.0,0).unwrap();}
 ENABLED.store(true,Ordering::SeqCst);let t=Instant::now();let index=PlacementIndex::build(&graph,k);let elapsed=t.elapsed().as_secs_f64();ENABLED.store(false,Ordering::SeqCst);
 println!("{{\"k\":{},\"occurrences\":{},\"seconds\":{},\"allocs\":{},\"reallocs\":{},\"logical_peak_bytes\":{},\"logical_live_bytes\":{},\"index_bytes\":{},\"unique_kmers\":{}}}",k,1000*(1126-k+1),elapsed,ALLOCS.load(Ordering::Relaxed),REALLOCS.load(Ordering::Relaxed),PEAK.load(Ordering::Relaxed),LIVE.load(Ordering::Relaxed),index.memory_bytes(),index.unique_kmers());std::hint::black_box(index);
}
