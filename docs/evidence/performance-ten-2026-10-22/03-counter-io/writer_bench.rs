use std::env;
use std::fs::{self,File};
use std::io::{self,BufWriter,Write};
use std::time::Instant;
struct CountingFile { file:File, writes:u64 }
impl Write for CountingFile {
 fn write(&mut self, data:&[u8])->io::Result<usize>{ self.writes+=1; self.file.write(data) }
 fn flush(&mut self)->io::Result<()>{self.file.flush()}
}
fn main()->io::Result<()> {
 let args:Vec<String>=env::args().collect();
 let capacity:usize=args[1].parse().unwrap();
 let records:u64=args[2].parse().unwrap();
 let width:usize=args[3].parse().unwrap();
 let dir=&args[4]; fs::create_dir_all(dir)?;
 let mut writers:Vec<_>=(0..64).map(|i|{
  let file=File::create(format!("{dir}/bucket-{i:02}"))?;
  Ok(BufWriter::with_capacity(capacity,CountingFile{file,writes:0}))
 }).collect::<io::Result<_>>()?;
 let start=Instant::now();
 let mut rng=42u64;
 for _ in 0..records {
  rng^=rng<<13; rng^=rng>>7; rng^=rng<<17;
  let bucket=(rng>>48) as usize &63;
  let mut record=[0u8;17]; record[..8].copy_from_slice(&rng.to_le_bytes());
  record[8..16].copy_from_slice(&rng.rotate_left(19).to_le_bytes());record[16]=35;
  writers[bucket].write_all(&record[..width])?;
 }
 for writer in &mut writers { writer.flush()?; }
 let elapsed=start.elapsed().as_secs_f64();
 let writes:u64=writers.iter().map(|x|x.get_ref().writes).sum();
 println!("{{\"capacity\":{capacity},\"records\":{records},\"width\":{width},\"wall_seconds\":{elapsed},\"underlying_write_calls\":{writes}}}");
 Ok(())
}
