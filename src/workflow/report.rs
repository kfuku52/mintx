use super::*;
use crate::sample::state::Inputs;
use batch::Status;

#[derive(clap::Args, Debug)]
pub struct Args {
    /// Existing workflow run directory.
    #[arg(long)]
    batch: PathBuf,
    /// Repeat for annotation output directories to include.
    #[arg(long)]
    annotation: Vec<PathBuf>,
    /// Fresh directory for report.html and status.json.
    #[arg(short, long)]
    output: PathBuf,
}

fn escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&#39;")
}

fn detail(out: &mut File, title: &str, data: &Value) -> Result<()> {
    writeln!(
        out,
        "<details><summary>{title}</summary><pre>{}</pre></details>",
        escape(&serde_json::to_string_pretty(data)?)
    )?;
    Ok(())
}

pub const OUTPUTS: [&str; 2] = ["status.json", "report.html"];

fn track(path: &Path) -> Result<Option<Inputs>> {
    let Some(m) = crate::db::entry_metadata(path)? else {
        return Ok(None);
    };
    ensure!(m.is_file(), "unexpected report destination");
    let mut file = Inputs::default();
    file.add(path)?;
    Ok(Some(file))
}

fn verify_versions(path: &Path, proof: &Value, owner: &str, before: Option<&str>) -> Result<()> {
    let name = path.file_name().context("missing report name")?;
    let versions = &proof["versions"];
    ensure!(
        proof["sha256"] == seal(&(owner, name, versions))?
            && versions
                .as_array()
                .is_some_and(|a| a.contains(&json!(before))),
        "unrelated or changed report: {}",
        path.display()
    );
    Ok(())
}

// Bind the previous and proposed content to this plan. An interruption
// between the two renames leaves either version valid on the next resume.
fn replace(
    path: &Path,
    owner: Option<&str>,
    write: impl FnOnce(&mut File) -> Result<()>,
) -> Result<()> {
    use std::io::Seek;
    let Some(owner) = owner else {
        return write_file(path, None, write);
    };
    let name = path.file_name().context("missing report name")?;
    let receipt = mintx_io::paths::append_suffix(path, ".sha256.json");
    let existing = track(path)?;
    let proof = track(&receipt)?;
    let before = existing.as_ref().map(|_| digest(path)).transpose()?;
    if let Some(tracked) = &proof {
        verify_versions(path, &read_json(&receipt)?, owner, before.as_deref())?;
        tracked.verify()?;
    } else {
        ensure!(existing.is_none(), "untracked report: {}", path.display());
    }
    write_file(path, existing.as_ref(), |f| {
        write(f)?;
        f.rewind()?;
        let mut sha = sha2::Sha256::default();
        std::io::copy(f, &mut sha)?;
        let after = format!("{:x}", sha2::Digest::finalize(sha));
        let versions = json!([before, after]);
        let data = json!({"versions":versions,"sha256":seal(&(owner,name,&versions))?});
        write_file(&receipt, proof.as_ref(), |r| {
            Ok(serde_json::to_writer(r, &data)?)
        })
    })
}

pub fn checkpoint(dir: &Path, status: &[Status], owner: Option<&str>) -> Result<()> {
    replace(&dir.join("status.json"), owner, |f| {
        Ok(serde_json::to_writer_pretty(f, status)?)
    })
}

const TITLE: &str = r#"<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>MinTx batch</title>
<style>
*{box-sizing:border-box}
body{margin:0 auto;max-width:78rem;font:15px/1.55 system-ui,sans-serif;color:#183740;background:#f3f7f7;padding:clamp(12px,3vw,44px)}
header{display:flex;flex-wrap:wrap;align-items:center;justify-content:space-between;gap:12px;margin-bottom:24px}
header p, h1,h2,h3{margin:0}h1{font-size:1.9rem;letter-spacing:-.03em}
.tag{font-weight:700;text-transform:uppercase;font-size:.78rem;color:#14655c;letter-spacing:.09em}
.tally{font-size:1.15rem;font-weight:600}
.overflow,article{background:white;border:1px solid #d5e2e2;border-radius:12px;overflow:auto}
table{width:100%;font-variant-numeric:tabular-nums;font-size:.91rem;border-collapse:collapse}
th,td{padding:12px;text-align:right;white-space:nowrap}
th:first-child,thead th:nth-child(2),td:nth-child(2){text-align:left}thead{font-size:.82rem;background:#e6efee}
tbody tr+tr,details+details{border-top:1px solid #e1eaeb}
tbody tr:hover{background:#f4fafa}
a,summary{color:#00645d}a{font-weight:600;text-underline-offset:.2em}
article{margin:18px 0;padding:clamp(14px,2.2vw,28px);overflow-wrap:anywhere}
article:target{border-color:#00736e}h2{font-size:1.18rem}h3{margin-top:1em}
pre{white-space:pre-wrap;overflow-wrap:anywhere;font-size:.85rem;padding:1em;background:#f3f7f7}
summary{cursor:pointer;padding:7px 0;font-weight:500}.failed{color:#a3321d}
.source{font:13px/1.6 ui-monospace,monospace;color:#526871}
.state{color:#00645d}.note{color:#526871;font-size:.88rem}
@media print{body{background:white;padding:0}table{font-size:10px}th,td{padding:5px}}
</style></head><body>"#;

fn successful(dir: &Path, s: &Status) -> Result<Sample> {
    let root = dir.join(&s.key);
    let mut pins = Inputs::default();
    let path = root.join("summary.json");
    pins.add(&path)?;
    pins.add(&root.join("run.json"))?;
    ensure!(
        s.summary_sha256.as_deref() == Some(digest(&path)?.as_str()),
        "changed batch summary for {}",
        s.key
    );
    let sample = Sample::open(&root)?;
    pins.verify()?;
    Ok(sample)
}

fn overview(out: &mut File, dir: &Path, status: &[Status]) -> Result<()> {
    writeln!(out,"<div class=overflow><table><thead><tr><th>Job / sample</th><th>State</th><th>Short reads in</th><th>Retained</th><th>Long reads</th><th>Transcripts</th><th>Bases</th><th>Full C %</th><th>Stage s</th><th>Peak MiB</th></tr></thead><tbody>")?;
    for (i, s) in status.iter().enumerate() {
        ensure!(s.key == format!("{:04}", i + 1), "invalid job index");
        if s.error.is_some() || s.state == "pending" {
            writeln!(out, "<tr><th><a href=\"#job{0}\">{0}</a></th><td class=failed>{1}</td><td colspan=8>Unavailable</td></tr>",s.key,escape(&s.state))?;
            continue;
        }
        let v = successful(dir, s)?.summary;
        let name = v["provenance"]["manifest"]["sample"]
            .as_str()
            .context("missing sample")?;
        write!(
            out,
            "<tr><th><a href=\"#job{0}\">{0} · {1}</a></th><td class=state>{2}</td>",
            s.key,
            escape(name),
            escape(&s.state)
        )?;
        let a = &v["assembly"];
        let reads = |phase: &str| {
            a["runs"]
                .as_array()?
                .iter()
                .map(|r| r[phase]["reads"].as_f64())
                .sum::<Option<f64>>()
        };
        let long = a["long_runs"].as_array().and_then(|runs| {
            runs.iter()
                .map(|r| r["reads"].as_f64())
                .sum::<Option<f64>>()
        });
        for value in [
            reads("before"),
            reads("after"),
            long,
            a["report"]["output_records"].as_f64(),
            a["report"]["output_bases"].as_f64(),
            v["markers"]["full"]["C_pct"].as_f64(),
            v["resources"]["stage_total_us"].as_f64().map(|n| n / 1e6),
            v["resources"]["peak_rss_bytes"]
                .as_f64()
                .map(|n| n / 1048576.),
        ] {
            let text = match value {
                Some(n) if n.fract() == 0. => format!("{n:.0}"),
                Some(n) => format!("{n:.3}"),
                None => "—".to_string(),
            };
            write!(out, "<td>{text}</td>")?;
        }
        writeln!(out, "</tr>")?;
    }
    writeln!(out, "</tbody></table></div><p class=note>Full C % measures complete markers in the full assembly. Stage time sums measured steps. Peak memory is the process high-water mark. A dash indicates unavailable data.</p>")?;
    Ok(())
}

fn annotation_count(dir: &Path, record: &Value, abundance: &[Vec<String>]) -> Result<usize> {
    let path = dir.join("annotations.tsv");
    let mut pins = Inputs::default();
    pins.add(&path)?;
    let alignments = dir.join("alignments.tsv");
    pins.add(&alignments)?;
    ensure!(
        record["annotations_sha256"] == digest(&path)?,
        "damaged annotation table"
    );
    ensure!(
        record["alignments_sha256"] == digest(&alignments)?,
        "damaged alignment evidence"
    );
    let search = &record["search"];
    ensure!(
        search["schema"] == 1
            && search["hits_sha256"] == record["hits_sha256"]
            && search["catalog_sha256"] == record["catalog_sha256"]
            && search["genetic_code"] == record["genetic_code"],
        "annotation search provenance mismatch"
    );
    let rows = table(&path, annotation::HEADER)?;
    ensure!(rows.len() == abundance.len(), "incomplete annotation table");
    let (mut aligned, mut mapped) = (0, 0);
    for (r, q) in rows.iter().zip(abundance) {
        ensure!(
            r[0] == q[0] && record["source"] == r[1],
            "annotation ID or source mismatch"
        );
        match r[8].as_str() {
            "no_hit" => continue,
            "unmapped" => (),
            "inferred" | "inferred_uncertain" => mapped += 1,
            _ => anyhow::bail!("invalid annotation status"),
        }
        aligned += 1;
    }
    ensure!(
        record["aligned"] == aligned && record["mapped"] == mapped,
        "invalid annotation counts"
    );
    pins.verify()?;
    Ok(mapped)
}

pub fn write(
    dir: &Path,
    out: &Path,
    status: &[Status],
    annotations: &[PathBuf],
    owner: Option<&str>,
) -> Result<()> {
    let mut rates = HashMap::new();
    for p in annotations {
        let v: Value = read_json(&p.join("annotation.json"))?;
        let root = PathBuf::from(v["sample"].as_str().context("invalid annotation")?);
        ensure!(
            rates.insert(root, (p, v)).is_none(),
            "duplicate sample annotation"
        );
    }
    if out != dir {
        checkpoint(out, status, owner)?
    }
    replace(&out.join("report.html"), owner, |f| {
        let failed = status.iter().filter(|s| s.error.is_some()).count();
        writeln!(f,"{TITLE}<header><div><p class=tag>MinTx · bulk RNA</p><h1>Batch quality report</h1></div><p class=tally>{} jobs · {failed} failed</p></header>",status.len())?;
        overview(f, dir, status)?;
        for s in status {
            writeln!(
                f,
                "<article id=job{}><h2>{} · {}</h2><p class=source>{}</p>",
                s.key,
                s.key,
                escape(&s.state),
                escape(&s.source)
            )?;
            detail(f, "Planning estimate", &s.estimate)?;
            if s.state == "pending" {
                writeln!(f, "</article>")?;
                continue;
            }
            if let Some(err) = &s.error {
                writeln!(f, "<pre class=failed>{}</pre></article>", escape(err))?;
                continue;
            }
            let sample = successful(dir, s)?;
            let v = &sample.summary;
            let name = v["provenance"]["manifest"]["sample"]
                .as_str()
                .context("missing sample")?;
            let long = sample.long_only();
            let abundance = sample.abundance()?;
            let mut values = abundance
                .iter()
                .map(|r| number(&r[if long { 2 } else { 3 }]))
                .collect::<Result<Vec<_>>>()?;
            ensure!(!values.is_empty(), "missing abundance");
            values.sort_by(f64::total_cmp);
            let n = values.len();
            let rate = if let Some((p, a)) = rates.remove(&sample.root.canonicalize()?) {
                ensure!(
                    a["catalog_sha256"] == digest(&sample.catalog()?)?
                        && a["total"] == n
                        && a["genetic_code"] == v["provenance"]["taxonomy"]["genetic_code"],
                    "annotation catalog mismatch"
                );
                let mapped = annotation_count(p, &a, &abundance)?;
                format!(
                    "{mapped}/{n} ({:.1}%) with mapped terms",
                    100. * mapped as f64 / n as f64
                )
            } else {
                "unavailable".into()
            };
            writeln!(f,"<h3>{}</h3><p>{n} transcripts · annotation rate {rate}</p>
                <p>Abundance distribution ({}) · {} zero · median {:.3} · p90 {:.3} · max {:.3}</p>",
                escape(name),if long{"long CPM"}else{"short TPM"},values.partition_point(|v|*v==0.),values[(n-1)/2],values[(n-1)*9/10],values[n-1])?;
            let assembly = &v["assembly"];
            if !long {
                detail(
                    f,
                    "Short-read QC before and after trimming",
                    &assembly["runs"],
                )?
            }
            if !assembly["long_runs"].is_null() {
                detail(
                    f,
                    "Long insert QC (no sample-level trimming)",
                    &assembly["long_runs"],
                )?
            }
            detail(f, "Assembly and processing totals", &assembly["report"])?;
            detail(f, "Coding and controls", &v["products"])?;
            detail(f, "Marker completeness", &v["markers"])?;
            detail(f, "Measured resources", &v["resources"])?;
            writeln!(f, "</article>")?;
        }
        ensure!(
            rates.is_empty(),
            "annotation does not match a successful batch job"
        );
        writeln!(f, "</body></html>")?;
        Ok(())
    })
}
pub fn run(a: Args) -> Result<()> {
    let dir = absolute(&a.batch)?;
    let path = dir.join("status.json");
    let plan_path = dir.join("batch.json");
    let mut tracked = Inputs::default();
    tracked.add(&path)?;
    tracked.add(&plan_path)?;
    let plan: Value = read_json(&plan_path)?;
    let status: Vec<Status> = read_json(&path)?;
    ensure!(
        plan["jobs"]
            .as_array()
            .is_some_and(|jobs| jobs.len() == status.len()),
        "batch status count mismatch"
    );
    verify_versions(
        &path,
        &read_json(&dir.join("status.json.sha256.json"))?,
        &seal(&plan)?,
        Some(&digest(&path)?),
    )?;
    publish(&a.output, |out| {
        write(&dir, out, &status, &a.annotation, None)?;
        tracked.verify()
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn destination_changed_while_writing_is_preserved() -> Result<()> {
        for prior in [false, true] {
            let dir = tempfile::tempdir()?;
            let path = dir.path().join("report.html");
            if prior {
                replace(&path, Some("plan"), |f| Ok(writeln!(f, "{TITLE}\nold")?))?;
            }
            let result = replace(&path, Some("plan"), |file| {
                if prior {
                    fs::rename(&path, dir.path().join("old"))?;
                }
                fs::write(&path, "unrelated")?;
                writeln!(file, "{TITLE}\nnew")?;
                Ok(())
            });
            assert!(result.is_err());
            assert_eq!(fs::read(&path)?, b"unrelated");
        }
        Ok(())
    }
}
