use std::io::{self, BufWriter, Write};
use std::path::Path;

use mintx_io::Reader;

#[cfg(feature = "alloc-count")]
mod alloc {
    use std::alloc::{GlobalAlloc, Layout, System};
    use std::sync::atomic::{AtomicU64, Ordering};

    pub struct CountAlloc;
    pub static CALLS: AtomicU64 = AtomicU64::new(0);
    pub static BYTES: AtomicU64 = AtomicU64::new(0);
    unsafe impl GlobalAlloc for CountAlloc {
        unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
            CALLS.fetch_add(1, Ordering::Relaxed);
            BYTES.fetch_add(layout.size() as u64, Ordering::Relaxed);
            System.alloc(layout)
        }
        unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
            System.dealloc(ptr, layout);
        }
        unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, size: usize) -> *mut u8 {
            CALLS.fetch_add(1, Ordering::Relaxed);
            BYTES.fetch_add(size as u64, Ordering::Relaxed);
            System.realloc(ptr, layout, size)
        }
    }
    pub fn reset() {
        CALLS.store(0, Ordering::Relaxed);
        BYTES.store(0, Ordering::Relaxed);
    }
    pub fn totals() -> (u64, u64) {
        (CALLS.load(Ordering::Relaxed), BYTES.load(Ordering::Relaxed))
    }
}

#[cfg(feature = "alloc-count")]
#[global_allocator]
static ALLOC: alloc::CountAlloc = alloc::CountAlloc;

fn main() -> anyhow::Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let dump = args[0] == "dump";
    let loops: usize = args[1].parse()?;
    let mut checksum = 0xcbf29ce484222325_u64;
    let mut records = 0_u64;
    let mut bases = 0_u64;
    let mut stdout = BufWriter::new(io::stdout().lock());
    #[cfg(feature = "alloc-count")]
    alloc::reset();
    for _ in 0..loops {
        for path in &args[2..] {
            let mut reader = Reader::from_path(Path::new(path))?;
            while let Some(record) = reader.next_record()? {
                records += 1;
                bases += record.seq.len() as u64;
                for data in [
                    record.id.as_bytes(),
                    record.seq.as_slice(),
                    record.qual.as_deref().unwrap_or(&[]),
                ] {
                    if dump {
                        stdout.write_all(&(data.len() as u64).to_le_bytes())?;
                        stdout.write_all(data)?;
                    } else {
                        for &b in data {
                            checksum = (checksum ^ b as u64).wrapping_mul(0x100000001b3);
                        }
                        checksum = (checksum ^ 255).wrapping_mul(0x100000001b3);
                    }
                }
                if dump {
                    stdout.write_all(&[u8::from(record.qual.is_some())])?;
                }
            }
        }
    }
    if !dump {
        writeln!(stdout, "{records} {bases} {checksum:016x}")?;
    }
    #[cfg(feature = "alloc-count")]
    {
        let (calls, bytes) = alloc::totals();
        eprintln!("allocation_calls={calls} allocation_bytes={bytes}");
    }
    Ok(())
}
