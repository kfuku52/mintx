use mintx_kmer::{CountOptions, ExactBucketCounter};
use std::hint::black_box;
use std::path::PathBuf;
use std::time::Instant;
fn random(state:&mut u64)->u64 { *state ^= *state << 13; *state ^= *state >> 7; *state ^= *state << 17; *state }
fn main()->Result<(),Box<dyn std::error::Error>> {
 let args:Vec<_>=std::env::args().collect();let name=&args[1];let loops:usize=args[2].parse()?;let work=PathBuf::from(&args[3]);
 let k=if name=="random63" {63} else {27};let mut state=881729u64;
 let reads:Vec<_>=(0..16).map(|_| {
  let seq:Vec<_>=(0..150).map(|_|if name=="invalid" && random(&mut state)%17==0 {b'N'} else {b"ACGT"[(random(&mut state)%4) as usize]}).collect();
  let qual:Vec<_>=(0..150).map(|_|if name=="plateau" || name=="fasta" {73} else {33+(random(&mut state)%61) as u8}).collect();
  (seq,if name=="fasta" {None} else {Some(qual)})
 }).collect();
 let mut counter=ExactBucketCounter::new(CountOptions {k,buckets:64,work_dir:work.clone(),keep_temps:true,..CountOptions::default()})?;
 let start=Instant::now();
 for _ in 0..loops {for (seq,qual) in &reads {counter.ingest(black_box(seq),black_box(qual.as_deref()))?;}}
 drop(counter);let elapsed=start.elapsed().as_secs_f64();
 let run=std::fs::read_dir(&work)?.next().unwrap()?.path();let mut digest=1469598103934665603u64;let mut bytes=0u64;
 for index in 0..64 {let data=std::fs::read(run.join(format!("bucket-{index:05}.obs")))?;bytes+=data.len() as u64;for b in data {digest=(digest^b as u64).wrapping_mul(1099511628211);}}
 std::fs::remove_dir_all(work)?;
 println!("{{\"inner_wall\":{elapsed},\"digest\":{digest},\"bytes\":{bytes}}}");Ok(())
}
