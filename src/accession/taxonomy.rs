//! ENA identifies the taxon by run, independent of the archive's quality format.
use std::{fs, io::Read, path::Path, process::Stdio};

use anyhow::{bail, ensure, Context, Result};
use mintx_v3::representatives::GeneticCode;
use serde_json::{json, Value};

use super::{curl, regular_size};

const MAX_RESPONSE: u64 = 64 * 1024;

fn ena(url: &str) -> Result<Value> {
    let mut child = curl()
        .args([
            "--max-time",
            "5",
            "--max-filesize",
            &MAX_RESPONSE.to_string(),
        ])
        .arg(url)
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .context("start curl for ENA metadata")?;
    // Also bound chunked responses on curl versions that only check Content-Length.
    let mut bytes = Vec::new();
    let read = child
        .stdout
        .take()
        .unwrap()
        .take(MAX_RESPONSE + 1)
        .read_to_end(&mut bytes);
    let status = child.wait()?;
    read?;
    ensure!(bytes.len() as u64 <= MAX_RESPONSE, "oversized ENA response");
    ensure!(status.success(), "ENA lookup failed ({status})");
    serde_json::from_slice(&bytes).context("invalid ENA JSON")
}

fn positive_id(value: &Value) -> Option<u32> {
    match value {
        Value::String(s) if matches!(s.as_bytes().first(), Some(b'1'..=b'9')) => s.parse().ok(),
        _ => u32::try_from(value.as_u64()?).ok().filter(|&n| n > 0),
    }
}

fn run_tax_id(row: &Value, run: &str) -> Result<u32> {
    ensure!(row["run_accession"] == run, "mismatched run accession");
    positive_id(&row["tax_id"]).context("missing or invalid tax_id")
}

fn nuclear_code(taxon: &Value) -> Result<GeneticCode> {
    positive_id(&taxon["geneticCode"])
        .context("missing or invalid nuclear geneticCode")?
        .to_string()
        .parse()
        .map_err(anyhow::Error::msg)
}

fn lookup(run: &str) -> Result<(u32, GeneticCode)> {
    let report = ena(&format!(
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}&result=read_run&fields=run_accession,tax_id&format=json"
    ))?;
    let [row] = report.as_array().map(Vec::as_slice).unwrap_or_default() else {
        bail!("expected exactly one run in the ENA file report");
    };
    let id = run_tax_id(row, run)?;
    let taxon = ena(&format!(
        "https://www.ebi.ac.uk/ena/taxonomy/rest/tax-id/{id}"
    ))?;
    ensure!(
        positive_id(&taxon["taxId"]) == Some(id),
        "mismatched ENA taxId"
    );
    Ok((id, nuclear_code(&taxon)?))
}

fn cached(path: &Path, size: u64, run: &str) -> Result<(u32, GeneticCode)> {
    ensure!(size <= 1024, "oversized ENA cache entry");
    let entry: Value = serde_json::from_slice(&fs::read(path)?)?;
    Ok((run_tax_id(&entry, run)?, nuclear_code(&entry)?))
}

// Called under the per-run lock. A verified archive hit must stay fully offline,
// even for a cache created before metadata was recorded.
fn resolve(dir: &Path, run: &str, allow_lookup: bool) -> Result<(u32, GeneticCode)> {
    let path = dir.join("ena-taxonomy.json");
    if let Some(size) = regular_size(&path)? {
        match cached(&path, size, run) {
            Err(e) if allow_lookup => {
                eprintln!("mintx: warning: ignoring invalid ENA cache for {run}: {e:#}");
            }
            result => return result,
        }
    }
    ensure!(
        allow_lookup,
        "no cached ENA metadata, keeping archive reuse offline"
    );
    let (id, code) = lookup(run)?;
    let entry = json!({"run_accession": run, "tax_id": id, "geneticCode": code.number()});
    let mut tmp = tempfile::NamedTempFile::new_in(dir)?;
    serde_json::to_writer(&mut tmp, &entry)?;
    tmp.persist(path)?;
    Ok((id, code))
}

pub(super) fn genetic_code(dir: &Path, run: &str, allow_lookup: bool) -> Option<GeneticCode> {
    match resolve(dir, run, allow_lookup) {
        Ok((id, code)) => {
            eprintln!(
                "mintx: {run} ENA taxon {id}, nuclear genetic code {}",
                code.number()
            );
            Some(code)
        }
        Err(e) => {
            eprintln!("mintx: warning: no ENA genetic code for {run}: {e:#}");
            None
        }
    }
}
