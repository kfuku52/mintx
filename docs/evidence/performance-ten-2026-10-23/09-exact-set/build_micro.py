from pathlib import Path
import hashlib, json
out=Path(__file__).resolve().parent/'micro';out.mkdir(exist_ok=True)
base=Path('/tmp/mintx-perf-20261023')
main=r'''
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
'''
metadata={}
for name,tree in [('baseline','baseline'),('candidate','candidate-09')]:
    original=(base/tree/'crates/mintx-kmer/src/lib.rs').read_text()
    body=original[original.index('pub const MAX_K'):original.index('/// Correct isolated substitutions')]
    body=body.replace('anyhow::anyhow!("exact k-mer membership table is too large")','String::from("exact k-mer membership table is too large")')
    source='#![allow(dead_code)]\nuse std::mem::size_of;\ntype Result<T> = std::result::Result<T,String>;\nfn validate_k(k: usize) -> Result<()> {assert!((3..=63).contains(&k));Ok(())}\n'+body+main
    (out/f'{name}.rs').write_text(source)
    metadata[name]={'original_source_sha256':hashlib.sha256(original.encode()).hexdigest(),'micro_source_sha256':hashlib.sha256(source.encode()).hexdigest()}
(out/'sources.json').write_text(json.dumps(metadata,indent=2)+'\n')
