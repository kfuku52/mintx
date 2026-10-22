#[derive(Debug)]
struct ProbeStats { elapsed_s:f64, entries:usize, signature:u64, total_count:u64, total_quality:u64, total_anchor:u64, aggregate_files:usize, aggregate_bytes:u64 }
#[allow(dead_code)]
mod baseline {
 include!("/tmp/mintx-perf-20261022/baseline/crates/mintx-kmer/src/lib.rs");

    pub fn run(input: &std::path::Path, dir: &std::path::Path, cap: usize, keep: bool) -> anyhow::Result<super::ProbeStats> {
        std::fs::create_dir_all(dir)?;
        let path = dir.join("bucket-00000.obs");
        std::fs::copy(input, &path)?;
        let options = CountOptions {
            k: 27, buckets: 1, max_records_in_memory: cap,
            min_count: 3, rescue_min_count: 2, rescue_min_mean_quality: 30,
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
 include!("/tmp/mintx-perf-20261022/candidate-10/crates/mintx-kmer/src/lib.rs");

    pub fn run(input: &std::path::Path, dir: &std::path::Path, cap: usize, keep: bool) -> anyhow::Result<super::ProbeStats> {
        std::fs::create_dir_all(dir)?;
        let path = dir.join("bucket-00000.obs");
        std::fs::copy(input, &path)?;
        let options = CountOptions {
            k: 27, buckets: 1, max_records_in_memory: cap,
            min_count: 3, rescue_min_count: 2, rescue_min_mean_quality: 30,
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

fn main() -> anyhow::Result<()> {
    let args=std::env::args().collect::<Vec<_>>();
    let cap=args[3].parse::<usize>()?;
    let keep=args[4].parse::<bool>()?;
    let input=std::path::Path::new(&args[2]);
    let dir=std::path::Path::new(&args[5]);
    let stats=match args[1].as_str() {
        "baseline" => baseline::run(input,dir,cap,keep)?,
        "candidate" => candidate::run(input,dir,cap,keep)?,
        _ => anyhow::bail!("unknown implementation"),
    };
    println!("{{\"finish_s\":{},\"entries\":{},\"signature\":{},\"total_count\":{},\"total_quality\":{},\"total_anchor\":{},\"aggregate_files\":{},\"aggregate_bytes\":{}}}", stats.elapsed_s,stats.entries,stats.signature,stats.total_count,stats.total_quality,stats.total_anchor,stats.aggregate_files,stats.aggregate_bytes);
    Ok(())
}
