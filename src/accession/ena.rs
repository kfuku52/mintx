//! ENA's three semicolon-separated columns describe the same files in the
//! same order. Keep each tuple together when putting the mates in read order.
use std::{fs, io::Write, path::Path, time::Duration};

use anyhow::{bail, ensure, Context, Result};
use serde_json::Value;

use super::{checksum, regular_size, taxonomy, Archive, Resolved};

const MAX_REPORT: u64 = 64 << 10;
const FASTQ: &str = "ftp.sra.ebi.ac.uk/vol1/fastq/";

struct Report {
    files: Vec<(String, Archive)>,
    tax_id: Option<u32>,
}

fn column<'a>(row: &'a Value, key: &str, count: usize) -> Result<Vec<&'a str>> {
    let values: Vec<_> = row[key].as_str().unwrap_or_default().split(';').collect();
    ensure!(
        values.len() == count && values.iter().all(|s| !s.is_empty()),
        "incomplete or ambiguous ENA {key}: expected {count} entries with no orphan reads"
    );
    Ok(values)
}

impl Report {
    fn parse(bytes: &[u8], run: &str) -> Result<Self> {
        let report: Value = serde_json::from_slice(bytes).context("invalid ENA file report")?;
        let [row] = report.as_array().map(Vec::as_slice).unwrap_or_default() else {
            bail!("expected exactly one ENA file report for {run}");
        };
        ensure!(
            row["run_accession"] == run,
            "mismatched ENA run accession for {run}"
        );
        let suffixes: &[&str] = match row["library_layout"].as_str() {
            Some("SINGLE") => &[""],
            Some("PAIRED") => &["_1", "_2"],
            _ => bail!("expected SINGLE or PAIRED ENA library_layout for {run}"),
        };
        let count = suffixes.len();
        let paths = column(row, "fastq_ftp", count)?;
        let hashes = column(row, "fastq_md5", count)?;
        let sizes = column(row, "fastq_bytes", count)?;
        let mut files = Vec::with_capacity(count);
        for i in 0..count {
            let path = paths[i]
                .strip_prefix("https://")
                .or_else(|| paths[i].strip_prefix("ftp://"))
                .unwrap_or(paths[i]);
            let (dir, name) = path
                .strip_prefix(FASTQ)
                .and_then(|p| p.rsplit_once('/'))
                .context("unsupported ENA FASTQ host or path")?;
            ensure!(
                dir.rsplit('/').next() == Some(run)
                    && dir
                        .split('/')
                        .all(|s| !s.is_empty() && s.bytes().all(|b| b.is_ascii_alphanumeric())),
                "invalid ENA FASTQ directory for {run}"
            );
            let size = sizes[i]
                .parse::<u64>()
                .ok()
                .filter(|&n| n > 0 && n < u64::MAX && sizes[i].bytes().all(|c| c.is_ascii_digit()))
                .context("invalid ENA fastq_bytes")?;
            files.push((
                name.to_owned(),
                Archive {
                    size,
                    md5: checksum(hashes[i]).context("invalid ENA fastq_md5")?,
                    urls: vec![format!("https://{path}")],
                },
            ));
        }
        files.sort_by(|a, b| a.0.cmp(&b.0));
        for ((name, _), suffix) in files.iter().zip(suffixes) {
            ensure!(
                *name == format!("{run}{suffix}.fastq.gz"),
                "ambiguous or orphan ENA FASTQ: expected {run}{suffix}.fastq.gz"
            );
        }
        Ok(Self {
            files,
            tax_id: taxonomy::positive_id(&row["tax_id"]),
        })
    }

    fn verified(&self, dir: &Path) -> Result<bool> {
        for (name, file) in &self.files {
            if !file.matches(&dir.join(name))? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn resolve(&self, dir: &Path, run: &str, online: bool) -> Resolved {
        Resolved {
            path: dir.join(&self.files[0].0),
            right: self.files.get(1).map(|(name, _)| dir.join(name)),
            genetic_code: self
                .tax_id
                .and_then(|id| taxonomy::genetic_code(dir, run, online, Some(id))),
        }
    }
}

pub(super) fn fetch(dir: &Path, run: &str) -> Result<Resolved> {
    let marker = dir.join("filereport.json");
    if let Some(len) = regular_size(&marker)? {
        let cached = if len <= MAX_REPORT {
            Report::parse(&fs::read(&marker)?, run)
        } else {
            Err(anyhow::anyhow!("oversized file report"))
        };
        match cached {
            Ok(report) if report.verified(dir)? => {
                eprintln!("mintx: verified cached ENA FASTQ for {run}");
                return Ok(report.resolve(dir, run, false));
            }
            Ok(_) => eprintln!("mintx: cached ENA FASTQ for {run} failed verification, refreshing"),
            Err(e) => eprintln!("mintx: invalid cached ENA report for {run}: {e:#}"),
        }
    }
    let url = format!("https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}&result=read_run&fields=run_accession,library_layout,fastq_ftp,fastq_md5,fastq_bytes,tax_id&format=json");
    let bytes = crate::http::get(&url, MAX_REPORT, Duration::from_secs(60))
        .context("ENA FASTQ lookup failed")?;
    let report = Report::parse(&bytes, run)?;
    for (name, file) in &report.files {
        file.install(dir, name)?;
    }
    // Publish the report only after every file has passed size and MD5 checks.
    let mut tmp = tempfile::NamedTempFile::new_in(dir)?;
    tmp.write_all(&bytes)?;
    tmp.persist(marker)?;
    Ok(report.resolve(dir, run, true))
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn reject_wrong_run_unsafe_paths_and_incomplete_or_ambiguous_mates() {
        let root = format!("{FASTQ}ERR123/ERR123456");
        let first = format!("{root}/ERR123456_1.fastq.gz");
        let second = format!("{root}/ERR123456_2.fastq.gz");
        let orphan = format!("{root}/ERR123456.fastq.gz");
        let md5 = "e80b5017098950fc58aad83c8c14978e";
        let row = json!({
            "run_accession": "ERR123456", "library_layout": "PAIRED",
            "fastq_ftp": format!("{first};{second}"),
            "fastq_bytes": "6;6", "fastq_md5": format!("{md5};{md5}")
        });
        let valid =
            |report: Value| Report::parse(report.to_string().as_bytes(), "ERR123456").is_ok();
        assert!(valid(json!([row])));
        assert!(!valid(json!([row, row])));
        for (field, bad) in [
            ("run_accession", "ERR123457"),
            ("library_layout", "SINGLE"),
            ("library_layout", "unknown"),
            ("fastq_bytes", "6"),
            ("fastq_bytes", "0;6"),
            ("fastq_bytes", "6;18446744073709551615"),
            ("fastq_md5", &format!("{md5};invalid")),
            ("fastq_ftp", &first),
            ("fastq_ftp", &format!("{first};{first}")),
            ("fastq_ftp", &format!("{first};{orphan}")),
            ("fastq_ftp", &format!("{first};{second};{orphan}")),
            (
                "fastq_ftp",
                &format!("https://other.example/{first};{second}"),
            ),
            (
                "fastq_ftp",
                &format!("{first};{}", second.replace("ERR123/", "../")),
            ),
            (
                "fastq_ftp",
                &format!("{first};{}", second.replace("ERR123456_", "ERR123457_")),
            ),
        ] {
            let mut broken = row.clone();
            broken[field] = json!(bad);
            assert!(!valid(json!([broken])), "accepted {field}={bad}");
        }
    }
}
