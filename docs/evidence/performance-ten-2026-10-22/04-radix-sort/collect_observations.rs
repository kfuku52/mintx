use std::path::PathBuf;
use mintx_io::Reader;
use mintx_kmer::{CountOptions,ExactBucketCounter};
fn main()->Result<(),Box<dyn std::error::Error>> {
 let a:Vec<_>=std::env::args().collect();let opts=CountOptions{k:27,threads:8,keep_temps:true,work_dir:PathBuf::from(&a[2]),..Default::default()};let mut counter=ExactBucketCounter::new(opts)?;
 let mut reader=Reader::from_path(&PathBuf::from(&a[1]))?;let mut n=0;
 while let Some(record)=reader.next_record()?{counter.ingest(&record.seq,record.qual.as_deref())?;n+=1;}
 let spectrum=counter.finish()?;println!("records={} observations={}",n,spectrum.observations);Ok(())
}
