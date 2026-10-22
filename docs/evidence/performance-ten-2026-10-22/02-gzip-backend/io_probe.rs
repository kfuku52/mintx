use std::path::Path;
use mintx_io::Reader;
fn main() -> anyhow::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let repeats: usize = args.get(2).map(|v| v.parse().unwrap()).unwrap_or(1);
    let mut checksum = 0xcbf29ce484222325_u64;
    let mut records = 0_u64;
    let mut bases = 0_u64;
    for _ in 0..repeats {
        let mut reader = Reader::from_path(Path::new(&args[1]))?;
        while let Some(record) = reader.next_record()? {
            records += 1;
            bases += record.seq.len() as u64;
            for byte in record.id.as_bytes().iter().chain(record.seq.iter()).chain(record.qual.as_deref().unwrap_or(&[]).iter()) {
                checksum = (checksum ^ (*byte as u64)).wrapping_mul(0x100000001b3);
            }
        }
    }
    println!("{records} {bases} {checksum:016x}");
    Ok(())
}
