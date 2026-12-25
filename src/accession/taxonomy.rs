//! ENA identifies the taxon by run, independent of the archive's quality format.
use std::{fs, path::Path, time::Duration};

use anyhow::{bail, ensure, Context, Result};
use mintx_v3::representatives::GeneticCode;
use serde_json::{json, Value};

use super::regular_size;

const MAX_RESPONSE: u64 = 64 * 1024;

fn ena(url: &str) -> Result<Value> {
    let bytes =
        crate::http::get(url, MAX_RESPONSE, Duration::from_secs(5)).context("ENA lookup failed")?;
    serde_json::from_slice(&bytes).context("invalid ENA JSON")
}

pub(super) fn positive_id(value: &Value) -> Option<u32> {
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

fn lookup_id(run: &str) -> Result<u32> {
    let report = ena(&format!(
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}&result=read_run&fields=run_accession,tax_id&format=json"
    ))?;
    let [row] = report.as_array().map(Vec::as_slice).unwrap_or_default() else {
        bail!("expected exactly one run in the ENA file report");
    };
    run_tax_id(row, run)
}

fn lookup_code(id: u32) -> Result<GeneticCode> {
    let taxon = ena(&format!(
        "https://www.ebi.ac.uk/ena/taxonomy/rest/tax-id/{id}"
    ))?;
    ensure!(
        positive_id(&taxon["taxId"]) == Some(id),
        "mismatched ENA taxId"
    );
    nuclear_code(&taxon)
}

fn cached(path: &Path, size: u64, run: &str, tax_id: Option<u32>) -> Result<(u32, GeneticCode)> {
    ensure!(size <= 1024, "oversized ENA cache entry");
    let entry: Value = serde_json::from_slice(&fs::read(path)?)?;
    let id = run_tax_id(&entry, run)?;
    ensure!(
        tax_id.is_none_or(|expected| id == expected),
        "cached ENA taxon disagrees with file report"
    );
    Ok((id, nuclear_code(&entry)?))
}

// Called under the per-run lock. A verified archive hit must stay fully offline,
// even for a cache created before metadata was recorded.
fn resolve(
    dir: &Path,
    run: &str,
    allow_lookup: bool,
    tax_id: Option<u32>,
) -> Result<(u32, GeneticCode)> {
    let path = dir.join("ena-taxonomy.json");
    if let Some(size) = regular_size(&path)? {
        match cached(&path, size, run, tax_id) {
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
    let id = match tax_id {
        Some(id) => id,
        None => lookup_id(run)?,
    };
    let code = lookup_code(id)?;
    let entry = json!({"run_accession": run, "tax_id": id, "geneticCode": code.number()});
    let mut tmp = tempfile::NamedTempFile::new_in(dir)?;
    serde_json::to_writer(&mut tmp, &entry)?;
    tmp.persist(path)?;
    Ok((id, code))
}

pub(super) fn genetic_code(
    dir: &Path,
    run: &str,
    allow_lookup: bool,
    tax_id: Option<u32>,
) -> Option<GeneticCode> {
    match resolve(dir, run, allow_lookup, tax_id) {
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
