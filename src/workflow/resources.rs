use super::*;

pub fn estimate(local: Option<&manifest::Local>, bases: Option<u64>) -> Result<Value> {
    let (n, basis) = if let Some(l) = local {
        let mut n = 0.;
        for path in &l.reads {
            let ext = path
                .extension()
                .unwrap_or_default()
                .to_string_lossy()
                .to_ascii_lowercase();
            let factor = match ext.as_str() {
                "gz" | "bz2" => 2.,
                "sra" | "sralite" | "bam" => 4.,
                "fa" | "fasta" | "fna" => 1.,
                _ => 0.45,
            };
            n += path.metadata()?.len() as f64 * factor;
        }
        (n, "file sizes and format multipliers")
    } else if let Some(n) = bases.filter(|n| *n > 0) {
        (n as f64, "ENA base_count")
    } else {
        return Ok(json!({"warning":"insufficient depth or unreadable inputs, resources unknown"}));
    };
    Ok(
        json!({"bases":n.ceil(),"basis":basis,"memory_MiB":(512.+n*2./1048576.).ceil(),
        "scratch_MiB":(n*4./1048576.).ceil(),"seconds":(5.+n/1e6).ceil(),
        "warning":if n<1e6{"very low depth, assembly may fail. Rough estimate only"}else{"uncalibrated short-read heuristic, excludes downloads, markers and long-read clustering"}}),
    )
}
