//! ENA's three semicolon-separated columns describe the same files in the
//! same order. Keep each tuple together when putting the mates in read order.
use std::{fs, path::Path, time::Duration};

use anyhow::{bail, ensure, Context, Result};
use serde_json::Value;

use super::{checksum, regular_size, taxonomy, Archive, Offer, Resolved};

const MAX_REPORT: u64 = 64 << 10;
const FASTQ: &str = "ftp.sra.ebi.ac.uk/vol1/fastq/";

struct Report {
    files: Vec<(String, Archive)>,
    tax_id: Option<u32>,
}

// An absent column cannot provide a download. A supplied column still
// declares the number of files, even if a different column is unavailable.
pub(super) fn check_listing(row: &Value, run: &str, paired: bool) -> Result<()> {
    let suffixes: &[&str] = if paired { &["_1", "_2"] } else { &[""] };
    for key in ["fastq_bytes", "fastq_md5"] {
        if !row[key].is_null() && row[key] != "" {
            column(row, key, suffixes.len())
                .with_context(|| format!("conflicting ENA FASTQ layout for {run}"))?;
        }
    }
    let paths = &row["fastq_ftp"];
    if paths.is_null() || paths == "" {
        return Ok(());
    }
    let mut names = Vec::new();
    for path in paths.as_str().context("invalid ENA fastq_ftp")?.split(';') {
        let (dir, name) = path.rsplit_once('/').context("invalid ENA FASTQ path")?;
        ensure!(
            dir.rsplit('/').next() == Some(run),
            "conflicting ENA directory for {run}"
        );
        names.push(name);
    }
    names.sort_unstable();
    ensure!(
        names.iter().copied().eq(suffixes
            .iter()
            .map(|suffix| format!("{run}{suffix}.fastq.gz"))),
        "conflicting ENA FASTQ layout for {run}"
    );
    Ok(())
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
        let super::Receipt(report) =
            serde_json::from_slice(bytes).context("invalid ENA file report")?;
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
                    expected: Some((size, checksum(hashes[i]).context("invalid ENA fastq_md5")?)),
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

    fn resolve_cached(&self, dir: &Path, run: &str) -> Resolved {
        Resolved {
            path: dir.join(&self.files[0].0),
            right: self.files.get(1).map(|(name, _)| dir.join(name)),
            genetic_code: self
                .tax_id
                .and_then(|id| taxonomy::cached_code(dir, run, Some(id))),
        }
    }
}

pub(super) fn cached(dir: &Path, run: &str) -> Result<Option<Resolved>> {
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
                return Ok(Some(report.resolve_cached(dir, run)));
            }
            Ok(_) => eprintln!("mintx: cached ENA FASTQ for {run} failed verification, refreshing"),
            Err(e) => eprintln!("mintx: invalid cached ENA report for {run}: {e:#}"),
        }
    }
    Ok(None)
}

pub(super) fn fetch(run: &str, timeout: Duration, catalog: bool) -> Result<Vec<u8>> {
    let ids = if catalog { taxonomy::ID_FIELDS } else { "" };
    let url = format!("https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}&result=read_run&fields=run_accession,library_layout,fastq_ftp,fastq_md5,fastq_bytes,tax_id{ids}&format=json");
    crate::http::get(&url, MAX_REPORT, timeout).context("ENA FASTQ lookup failed")
}

pub(super) fn offer(bytes: Vec<u8>, run: &str) -> Result<Offer> {
    let report = Report::parse(&bytes, run)?;
    Ok(Offer {
        files: report.files,
        record: bytes,
        tax_id: report.tax_id,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn declared_bulk_rna_rejects_conflicting_run_metadata() {
        let run = "ERR123456";
        let policy = super::super::CatalogPolicy {
            taxid: 42,
            ..Default::default()
        };
        let row = json!({"run_accession":run,"tax_id":"42","library_layout":"SINGLE",
            "library_strategy":"RNA-Seq","library_source":"TRANSCRIPTOMIC",
            "sample_accession":"SRS1","secondary_sample_accession":"SAMN7"});
        let observe =
            |item: &Value| taxonomy::observe(json!([item]).to_string().as_bytes(), run, &policy);
        assert_eq!(observe(&row).unwrap(), Some(42));
        for (key, value) in [
            ("library_source", "GENOMIC"),
            ("library_strategy", "WGS"),
            ("taxid", "43"),
        ] {
            let mut bad = row.clone();
            bad[key] = json!(value);
            assert!(observe(&bad).is_err(), "{key}");
        }
    }

    #[test]
    fn taxon_observation_requires_consistent_inventory_even_without_a_download() {
        let run = "ERR123456";
        let path = format!("{FASTQ}ERR123/{run}/{run}");
        let hash = "e80b5017098950fc58aad83c8c14978e";
        for paired in [false, true] {
            let policy = super::super::CatalogPolicy {
                taxid: 42,
                paired,
                download: true,
                ..Default::default()
            };
            let observe =
                |row: &Value| taxonomy::observe(json!([row]).to_string().as_bytes(), run, &policy);
            let layout = if paired { "PAIRED" } else { "SINGLE" };
            let mut row = json!({"run_accession":run,"tax_id":42,"library_layout":layout});
            assert_eq!(observe(&row).unwrap(), Some(42));
            let single = [format!("{path}.fastq.gz"), "6".to_owned(), hash.to_owned()];
            let pair = [
                format!("{path}_2.fastq.gz;{path}_1.fastq.gz"),
                "6;7".to_owned(),
                format!("{hash};{hash}"),
            ];
            let (good, bad) = if paired {
                (pair, single)
            } else {
                (single, pair)
            };
            let fields = ["fastq_ftp", "fastq_bytes", "fastq_md5"];
            for (field, value) in fields.into_iter().zip(good) {
                row[field] = json!(value);
            }
            assert_eq!(observe(&row).unwrap(), Some(42));
            assert!(Report::parse(json!([row]).to_string().as_bytes(), run).is_ok());
            for (field, value) in fields.into_iter().zip(bad) {
                let mut broken = row.clone();
                broken[field] = json!(value);
                assert!(observe(&broken).is_err(), "{field}: {broken}");
                broken["fastq_ftp"] = json!("");
                if field != "fastq_ftp" {
                    assert!(observe(&broken).is_err(), "{field}: {broken}");
                }
            }
            for (field, value) in [
                ("identifier", json!("ERR123457")),
                ("accession", json!("ERR123457")),
                ("bundle", json!("ERR123457")),
                ("taxId", json!("43")),
                ("geneticCode", json!(6)),
            ] {
                let mut broken = row.clone();
                broken[field] = value;
                assert!(observe(&broken).is_err(), "{field}: {broken}");
            }
        }
    }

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
