from pathlib import Path
out=Path(__file__).resolve().parent
lab=Path('/tmp/mintx-perf-20261023')
parts=[]
for mode,folder in [('baseline','baseline'),('candidate','candidate-07')]:
 s=(lab/folder/'crates/mintx-v2/src/lib.rs').read_text()
 a=s.index('#[derive(Debug, Clone, Copy, Eq, PartialEq, Hash)]\nenum EndSide')
 b=s.index('\n#[derive(Debug, Default, Clone)]\nstruct EndConsensus',a)
 body=s[a:b]
 stats='''let key_bytes = index.keys.capacity()*std::mem::size_of::<u128>();''' if mode=='baseline' else '''let key_bytes = match &index.keys { TerminalEndKeys::Narrow(keys)=>keys.capacity()*8,TerminalEndKeys::Wide(keys)=>keys.capacity()*16 };'''
 parts.append('mod '+mode+' { use super::*;\n'+body+'''
#[inline(never)]
pub fn bench(inference:&InferenceResult,k:usize,selected:Option<&[bool]>,queries:&[u128],repeats:usize) {
    let before=LIVE.load(Ordering::Relaxed);
    PEAK.store(before, Ordering::Relaxed);
    let cpu_start=cpu(); let wall_start=Instant::now();
    let index=TerminalEndIndex::build_selected(inference,k,selected);
    let build_wall_s=wall_start.elapsed().as_secs_f64(); let build_cpu_s=cpu()-cpu_start;
    let construction_peak_bytes=PEAK.load(Ordering::Relaxed)-before;
    let live_bytes=LIVE.load(Ordering::Relaxed)-before;
    '''+stats+'''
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
    println!("{{\\"build_cpu_s\\":{build_cpu_s},\\"build_wall_s\\":{build_wall_s},\\"lookup_cpu_s\\":{lookup_cpu_s},\\"lookup_wall_s\\":{lookup_wall_s},\\"key_bytes\\":{key_bytes},\\"capacity_bytes\\":{capacity_bytes},\\"construction_peak_bytes\\":{construction_peak_bytes},\\"keys\\":{},\\"ends\\":{},\\"checksum\\":{checksum}}}",index.keys.len(),index.ends.len());
}
}\n''')
prefix=r'''use std::alloc::{GlobalAlloc,Layout,System};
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
'''
suffix=r'''
fn main(){
 let args=std::env::args().collect::<Vec<_>>();
 let mode=&args[1];let k=args[2].parse::<usize>().unwrap();let n=args[3].parse::<usize>().unwrap();let kind=&args[4];
 let mut state=17_u64;let mut transcripts=Vec::with_capacity(n);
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
'''
suffix=suffix.replace('let mut transcripts=Vec::with_capacity(n);','let mut transcripts:Vec<Transcript>=Vec::with_capacity(n);')
(out/'terminal_micro.rs').write_text(prefix+'\n'.join(parts)+suffix)
