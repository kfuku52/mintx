use std::collections::HashSet;
use std::hint::black_box;
use std::time::Instant;
use std::sync::atomic::{AtomicU64,Ordering};
static LAST_WALL_NS: AtomicU64 = AtomicU64::new(0);
// Darwin _time.h declares CLOCK_PROCESS_CPUTIME_ID = 12.
extern "C" { fn clock_gettime_nsec_np(clock: i32) -> u64; }
fn cpu_time_ns() -> u64 { unsafe {clock_gettime_nsec_np(12)} }

#[derive(Clone,Copy,Debug,Eq,PartialEq,Hash)]
struct OrientedUnitig { id: usize, forward: bool }
struct Unitig {len:usize}
struct Store {unitigs:Vec<Unitig>}
struct UnitigGraph {store:Store, successors:Vec<Vec<OrientedUnitig>>}
impl UnitigGraph {fn successors(&self,u:OrientedUnitig)-> &[OrientedUnitig] {&self.successors[u.id*2+usize::from(!u.forward)]}}
fn node(n:usize)-> OrientedUnitig {OrientedUnitig{id:n/2,forward:n%2==0}}
fn graph(n:usize, edges:&[(usize,usize)]) -> UnitigGraph {let mut graph=UnitigGraph{store:Store{unitigs:(0..n.div_ceil(2)).map(|i|Unitig{len:3+(i%5)}).collect()},successors:vec![vec![];n]}; for &(a,b) in edges {graph.successors[a].push(node(b));} graph}
mod baseline {use super::*;pub(super) fn unique_bridge(
    start: OrientedUnitig,
    target: OrientedUnitig,
    graph: &UnitigGraph,
    k: usize,
    max_hops: usize,
    max_bases: usize,
) -> Option<Vec<OrientedUnitig>> {
    if start == target {
        return Some(vec![start]);
    }
    let mut solutions = Vec::new();
    let mut path = vec![start];
    let mut seen = HashSet::from([start]);
    enumerate_bridges(
        target,
        graph,
        k,
        max_hops,
        max_bases,
        0,
        &mut path,
        &mut seen,
        &mut solutions,
    );
    (solutions.len() == 1).then(|| solutions.pop().unwrap())
}

pub(super) fn enumerate_bridges(
    target: OrientedUnitig,
    graph: &UnitigGraph,
    k: usize,
    max_hops: usize,
    max_bases: usize,
    internal_bases: usize,
    path: &mut Vec<OrientedUnitig>,
    seen: &mut HashSet<OrientedUnitig>,
    solutions: &mut Vec<Vec<OrientedUnitig>>,
) {
    if solutions.len() > 1 || path.len().saturating_sub(1) >= max_hops {
        return;
    }
    let current = *path.last().unwrap();
    for &next in graph.successors(current) {
        if next == target {
            let mut solution = path.clone();
            solution.push(next);
            solutions.push(solution);
            if solutions.len() > 1 {
                return;
            }
            continue;
        }
        if !seen.insert(next) {
            continue;
        }
        let next_internal_bases =
            internal_bases.saturating_add(graph.store.unitigs[next.id].len.saturating_sub(k));
        if next_internal_bases > max_bases {
            seen.remove(&next);
            continue;
        }
        path.push(next);
        enumerate_bridges(
            target,
            graph,
            k,
            max_hops,
            max_bases,
            next_internal_bases,
            path,
            seen,
            solutions,
        );
        path.pop();
        seen.remove(&next);
    }
}
}
mod candidate {use super::*;pub(super) fn unique_bridge(
    start: OrientedUnitig,
    target: OrientedUnitig,
    graph: &UnitigGraph,
    k: usize,
    max_hops: usize,
    max_bases: usize,
) -> Option<Vec<OrientedUnitig>> {
    if start == target {
        return Some(vec![start]);
    }
    let mut solutions = Vec::new();
    let mut path = vec![start];
    // Short searches already keep every visited node in path. Avoid allocating
    // and hashing a second copy, while retaining constant-time lookup for long paths.
    let mut seen = (max_hops > 32).then(|| HashSet::from([start]));
    enumerate_bridges(
        target,
        graph,
        k,
        max_hops,
        max_bases,
        0,
        &mut path,
        &mut seen,
        &mut solutions,
    );
    (solutions.len() == 1).then(|| solutions.pop().unwrap())
}

pub(super) fn enumerate_bridges(
    target: OrientedUnitig,
    graph: &UnitigGraph,
    k: usize,
    max_hops: usize,
    max_bases: usize,
    internal_bases: usize,
    path: &mut Vec<OrientedUnitig>,
    seen: &mut Option<HashSet<OrientedUnitig>>,
    solutions: &mut Vec<Vec<OrientedUnitig>>,
) {
    if solutions.len() > 1 || path.len().saturating_sub(1) >= max_hops {
        return;
    }
    let current = *path.last().unwrap();
    for &next in graph.successors(current) {
        if next == target {
            let mut solution = path.clone();
            solution.push(next);
            solutions.push(solution);
            if solutions.len() > 1 {
                return;
            }
            continue;
        }
        let already_seen = match seen {
            Some(seen) => !seen.insert(next),
            None => path.contains(&next),
        };
        if already_seen {
            continue;
        }
        let next_internal_bases =
            internal_bases.saturating_add(graph.store.unitigs[next.id].len.saturating_sub(k));
        if next_internal_bases > max_bases {
            if let Some(seen) = seen {
                seen.remove(&next);
            }
            continue;
        }
        path.push(next);
        enumerate_bridges(
            target,
            graph,
            k,
            max_hops,
            max_bases,
            next_internal_bases,
            path,
            seen,
            solutions,
        );
        path.pop();
        if let Some(seen) = seen {
            seen.remove(&next);
        }
    }
}
}

fn compare(g:&UnitigGraph,s:usize,t:usize,h:usize,b:usize,cases:&mut u64,hist:&mut [u64;3]) {
 let a=baseline::unique_bridge(node(s),node(t),g,3,h,b);let z=candidate::unique_bridge(node(s),node(t),g,3,h,b);assert_eq!(a,z,"unique: {s} {t} {h} {b}");
 let mut ap=vec![node(s)];let mut az=vec![];let mut seen=HashSet::from([node(s)]);baseline::enumerate_bridges(node(t),g,3,h,b,0,&mut ap,&mut seen,&mut az);
 let mut zp=vec![node(s)];let mut zz=vec![];let mut zseen=(h>32).then(||HashSet::from([node(s)]));candidate::enumerate_bridges(node(t),g,3,h,b,0,&mut zp,&mut zseen,&mut zz);assert_eq!(az,zz,"all: {s} {t} {h} {b}");assert_eq!(ap,zp);hist[az.len().min(2)]+=1;*cases+=1;
}
fn validate()->(u64,[u64;3]) {
 let mut cases=0;let mut hist=[0;3];
 for mask in 0..512 {let edges=(0..9).filter(|i|mask&(1<<i)!=0).map(|i|(i/3,i%3)).collect::<Vec<_>>();let g=graph(4,&edges);
  for s in 0..4 {for t in 0..4 {for h in [0,1,2,3,4,8,64] {for b in [0,1,2,4,8,usize::MAX] {compare(&g,s,t,h,b,&mut cases,&mut hist);}}}}
 }
 // Deterministic random oriented cyclic/branching graph with larger paths.
 let mut seed=0x71a849e37c1_u64;
 for _ in 0..1000 {let mut edges=vec![];for a in 0..16 {for b in 0..16 {seed^=seed<<13;seed^=seed>>7;seed^=seed<<17;if seed%31==0 {edges.push((a,b));}}}let g=graph(16,&edges);
  for _ in 0..32 {seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);let s=seed as usize%16;let t=(seed>>8) as usize%16;let h=[0,1,2,4,8,16,32,64][(seed>>16) as usize%8];let b=[0,1,4,16,64,usize::MAX][(seed>>24) as usize%6];compare(&g,s,t,h,b,&mut cases,&mut hist);}
 }
 (cases,hist)
}
fn elapsed(use_new:bool,g:&UnitigGraph,h:usize,b:usize,iters:usize)->f64 {let now=Instant::now();let cpu_start=cpu_time_ns();for _ in 0..iters {let value=if use_new {candidate::unique_bridge(black_box(node(0)),black_box(node(g.successors.len()-1)),black_box(g),black_box(3),black_box(h),black_box(b))}else {baseline::unique_bridge(black_box(node(0)),black_box(node(g.successors.len()-1)),black_box(g),black_box(3),black_box(h),black_box(b))};black_box(value);}LAST_WALL_NS.store(now.elapsed().as_nanos() as u64,Ordering::Relaxed);(cpu_time_ns()-cpu_start) as f64*1e-9}
fn main(){let(cases,hist)=validate();print!("{{\"equivalence_cases\":{cases},\"solution_histogram\":{hist:?},\"rows\":[");let mut first=true;
 for depth in [4,8,16,32,64,128,256,512] {for kind in ["linear","cycle","absent","base_limited"] {let n=depth+2;let mut edges=(0..n-1).map(|i|(i,i+1)).collect::<Vec<_>>();if kind=="cycle" {for i in 1..n-1 {edges.push((i,i-1));}} if kind=="absent" {edges.retain(|&(_,b)|b!=n-1);}let g=graph(n,&edges);let b=if kind=="base_limited" {4}else{usize::MAX};let h=n+1;
  let warm=elapsed(false,&g,h,b,1024).max(1e-6);let iters=((0.005/warm*1024.0) as usize).clamp(128,500000);
  let _=elapsed(false,&g,h,b,iters);let _=elapsed(true,&g,h,b,iters);
  for rep in 0..7 {for use_new in if rep%2==0 {[false,true]}else{[true,false]} {let seconds=elapsed(use_new,&g,h,b,iters);let wall_seconds=LAST_WALL_NS.load(Ordering::Relaxed) as f64*1e-9;if !first {print!(",");}first=false;print!("{{\"depth\":{depth},\"kind\":\"{kind}\",\"version\":\"{}\",\"repeat\":{rep},\"iterations\":{iters},\"cpu_seconds\":{seconds},\"wall_seconds\":{wall_seconds},\"ns_per_call\":{}}}",if use_new {"candidate"}else{"baseline"},seconds*1e9/iters as f64);}}
 }} println!("]}}");}
