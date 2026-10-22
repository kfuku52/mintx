#[derive(Debug)]
struct ProbeStats { elapsed_s:f64, entries:usize, signature:u64, total_count:u64, total_quality:u64, total_anchor:u64, aggregate_files:usize, aggregate_bytes:u64 }
#[allow(dead_code)]
mod baseline {
 include!("/tmp/mintx-adoption-20261022/baseline/crates/mintx-kmer/src/lib.rs");

    pub fn run(input: &std::path::Path, dir: &std::path::Path, cap: usize, keep: bool, min_count: u32) -> anyhow::Result<super::ProbeStats> {
        std::fs::create_dir_all(dir)?;
        let path = dir.join("bucket-00000.obs");
        std::fs::copy(input, &path)?;
        let options = CountOptions {
            k: 27, buckets: 1, max_records_in_memory: cap,
            min_count, rescue_min_count: 2, rescue_min_mean_quality: 30,
            rescue_min_anchor_count: 1, work_dir: dir.to_path_buf(),
            keep_temps: keep, threads: 1,
        };
        let started = std::time::Instant::now();
        let entries = finish_compact_narrow_bucket(&options, dir, &path, 0)?;
        let elapsed_s = started.elapsed().as_secs_f64();
        let mut signature = 0xcbf29ce484222325_u64;
        let mut total_count = 0_u64;
        let mut total_quality = 0_u64;
        let mut total_anchor = 0_u64;
        for entry in &entries {
            for value in [entry.bits as u64, (entry.bits >> 64) as u64, entry.count as u64, entry.quality_sum, entry.anchor_count as u64] {
                signature = (signature ^ value).wrapping_mul(0x100000001b3);
            }
            total_count += entry.count as u64;
            total_quality += entry.quality_sum;
            total_anchor += entry.anchor_count as u64;
        }
        let mut aggregate_files = 0;
        let mut aggregate_bytes = 0;
        for entry in std::fs::read_dir(dir)? {
            let path = entry?.path();
            if path.extension().is_some_and(|ext| ext == "agg") {
                aggregate_files += 1;
                aggregate_bytes += std::fs::metadata(path)?.len();
            }
        }
        Ok(super::ProbeStats { elapsed_s, entries: entries.len(), signature, total_count, total_quality, total_anchor, aggregate_files, aggregate_bytes })
    }
}
#[allow(dead_code)]
mod candidate {
 include!("/tmp/mintx-adoption-20261022/candidate-10/crates/mintx-kmer/src/lib.rs");

    pub fn run(input: &std::path::Path, dir: &std::path::Path, cap: usize, keep: bool, min_count: u32) -> anyhow::Result<super::ProbeStats> {
        std::fs::create_dir_all(dir)?;
        let path = dir.join("bucket-00000.obs");
        std::fs::copy(input, &path)?;
        let options = CountOptions {
            k: 27, buckets: 1, max_records_in_memory: cap,
            min_count, rescue_min_count: 2, rescue_min_mean_quality: 30,
            rescue_min_anchor_count: 1, work_dir: dir.to_path_buf(),
            keep_temps: keep, threads: 1,
        };
        let started = std::time::Instant::now();
        let entries = finish_compact_narrow_bucket(&options, dir, &path, 0)?;
        let elapsed_s = started.elapsed().as_secs_f64();
        let mut signature = 0xcbf29ce484222325_u64;
        let mut total_count = 0_u64;
        let mut total_quality = 0_u64;
        let mut total_anchor = 0_u64;
        for entry in &entries {
            for value in [entry.bits as u64, (entry.bits >> 64) as u64, entry.count as u64, entry.quality_sum, entry.anchor_count as u64] {
                signature = (signature ^ value).wrapping_mul(0x100000001b3);
            }
            total_count += entry.count as u64;
            total_quality += entry.quality_sum;
            total_anchor += entry.anchor_count as u64;
        }
        let mut aggregate_files = 0;
        let mut aggregate_bytes = 0;
        for entry in std::fs::read_dir(dir)? {
            let path = entry?.path();
            if path.extension().is_some_and(|ext| ext == "agg") {
                aggregate_files += 1;
                aggregate_bytes += std::fs::metadata(path)?.len();
            }
        }
        Ok(super::ProbeStats { elapsed_s, entries: entries.len(), signature, total_count, total_quality, total_anchor, aggregate_files, aggregate_bytes })
    }
}

mod budget_probe {
    include!("/tmp/mintx-adoption-20261022/candidate-10/crates/mintx-kmer/src/lib.rs");
    pub fn run(input: &std::path::Path, cap: usize, min_count: u32) -> anyhow::Result<()> {
        let records=std::fs::metadata(input)?.len()/8;
        if records>=cap as u64 {
            println!("{{\"eligible\":false,\"reason\":\"full_or_multiple_chunk\",\"input_capacity_bytes\":{},\"output_capacity_bytes\":0,\"budget_bytes\":{}}}",cap*8,cap*8);
            return Ok(());
        }
        let bytes=std::fs::read(input)?;
        let mut observations=Vec::with_capacity(bytes.len()/8);
        for word in bytes.chunks_exact(8) { observations.push(u64::from_le_bytes(word.try_into().unwrap())); }
        drop(bytes);
        observations.sort_unstable();
        let options=CountOptions { k:27,buckets:1,max_records_in_memory:cap,min_count,rescue_min_count:2,rescue_min_mean_quality:30,rescue_min_anchor_count:1,keep_temps:false,threads:1,..Default::default() };
        let output=collect_compact_bucket_within_budget(&observations, observations.capacity(), &options);
        let input_bytes=observations.capacity()*std::mem::size_of::<u64>();
        let output_bytes=output.as_ref().map_or(0,|v|v.capacity()*std::mem::size_of::<KmerCount>());
        println!("{{\"eligible\":{},\"input_capacity_bytes\":{},\"output_capacity_bytes\":{},\"combined_capacity_bytes\":{},\"budget_bytes\":{},\"output_entries\":{}}}",output.is_some(),input_bytes,output_bytes,input_bytes+output_bytes,cap*8,output.as_ref().map_or(0,Vec::len));
        Ok(())
    }
}

fn main() -> anyhow::Result<()> {
    let args=std::env::args().collect::<Vec<_>>();
    let cap=args[3].parse::<usize>()?;
    let keep=args[4].parse::<bool>()?;
    let min_count=args[6].parse::<u32>()?;
    let input=std::path::Path::new(&args[2]);
    let dir=std::path::Path::new(&args[5]);
    if args[1]=="budget" { return budget_probe::run(input,cap,min_count); }
    let stats=match args[1].as_str() {
        "baseline" => baseline::run(input,dir,cap,keep,min_count)?,
        "candidate" => candidate::run(input,dir,cap,keep,min_count)?,
        _ => anyhow::bail!("unknown implementation"),
    };
    println!("{{\"finish_s\":{},\"entries\":{},\"signature\":{},\"total_count\":{},\"total_quality\":{},\"total_anchor\":{},\"aggregate_files\":{},\"aggregate_bytes\":{}}}", stats.elapsed_s,stats.entries,stats.signature,stats.total_count,stats.total_quality,stats.total_anchor,stats.aggregate_files,stats.aggregate_bytes);
    Ok(())
}
