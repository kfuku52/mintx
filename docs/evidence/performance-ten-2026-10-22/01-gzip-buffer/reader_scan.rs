use std::path::PathBuf;
use mintx_io::Reader;
fn main() -> anyhow::Result<()> {
 let args: Vec<String> = std::env::args().skip(1).collect();
 let loops: usize = args[0].parse()?;
 let mut checksum = 0xcbf29ce484222325_u64;
 let mut records = 0_u64;
 let mut bases = 0_u64;
 for _ in 0..loops {
  for path in &args[1..] {
   let mut reader = Reader::from_path(&PathBuf::from(path))?;
   while let Some(record) = reader.next_record()? {
    records+=1; bases+=record.seq.len() as u64;
    for data in [record.id.as_bytes(), record.seq.as_slice(), record.qual.as_deref().unwrap_or(&[])] {
     for &b in data { checksum = (checksum ^ b as u64).wrapping_mul(0x100000001b3); }
     checksum = (checksum ^ 255).wrapping_mul(0x100000001b3);
    }
   }
  }
 }
 println!("{records} {bases} {checksum:016x}");
 Ok(())
}
