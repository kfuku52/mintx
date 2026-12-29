//! ENA identifies the taxon by run, independent of the archive's quality format.
use std::{fs, path::Path, time::Duration};

use anyhow::{bail, ensure, Context, Result};
use mintx_v3::representatives::GeneticCode;
use serde_json::{json, Value};

use super::{cache::Cache, http, regular_size};

pub(super) const FILE: &str = "ena-taxonomy.json";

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

fn run_url(run: &str) -> String {
    format!(
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}&result=read_run&fields=run_accession,tax_id&format=json"
    )
}

fn lookup_id(run: &str) -> Result<u32> {
    parse_run_id(ena(&run_url(run))?, run)
}

fn parse_run_id(report: Value, run: &str) -> Result<u32> {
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

fn report(run: &str, result: Result<(u32, GeneticCode)>) -> Option<GeneticCode> {
    match result {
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

// A verified archive hit stays offline even with missing or invalid metadata.
pub(super) fn cached_code(dir: &Path, run: &str, tax_id: Option<u32>) -> Option<GeneticCode> {
    let path = dir.join(FILE);
    let result = regular_size(&path)
        .and_then(|size| size.context("no cached ENA metadata, keeping archive reuse offline"))
        .and_then(|size| cached(&path, size, run, tax_id));
    report(run, result)
}

pub(super) fn genetic_code(
    cache: &mut Cache,
    run: &str,
    tax_id: Option<u32>,
) -> Result<Option<GeneticCode>> {
    let path = cache.dir.join(FILE);
    if let Some(size) = regular_size(&path)? {
        match cached(&path, size, run, tax_id) {
            Ok(entry) => return Ok(report(run, Ok(entry))),
            Err(e) if e.is::<std::io::Error>() => return Err(e),
            Err(e) => eprintln!("mintx: warning: ignoring invalid ENA cache for {run}: {e:#}"),
        }
    }
    let result = tax_id
        .map_or_else(|| lookup_id(run), Ok)
        .and_then(|id| Ok((id, lookup_code(id)?)));
    match result {
        Ok((id, code)) => {
            let entry = json!({"run_accession": run, "tax_id": id, "geneticCode": code.number()});
            cache.publish(&path, &serde_json::to_vec(&entry)?)?;
        }
        Err(e) if http::local_failure(&e) => return Err(e),
        Err(_) => {} // A remote taxonomy failure is only a warning.
    }
    Ok(report(run, result))
}

// On selected runs a TaxID is useful even if the subsequent code query
// fails. A cached run ID must agree with any new ENA offer.
pub(super) const RUN: &str = "workflow-taxon.json";

pub(super) fn workflow_code(
    cache: &mut Cache,
    run: &str,
    observed: Option<u32>,
) -> Result<Option<GeneticCode>> {
    if let Some(size) = regular_size(&cache.dir.join(FILE))? {
        return Ok(Some(cached(&cache.dir.join(FILE), size, run, observed)?.1));
    }
    let path = cache.dir.join(RUN);
    let id = if let Some(size) = regular_size(&path)? {
        ensure!(size <= 1024, "oversized run taxonomy record");
        let row: Value = serde_json::from_slice(&fs::read(&path)?)?;
        let id = run_tax_id(&row, run)?;
        ensure!(
            observed.is_none_or(|v| v == id),
            "conflicting provider TaxIDs"
        );
        id
    } else {
        let id = match observed {
            Some(id) => id,
            None => match crate::http::get(&run_url(run), MAX_RESPONSE, Duration::from_secs(5)) {
                Ok(bytes) => parse_run_id(serde_json::from_slice(&bytes)?, run)?,
                Err(e) if http::local_failure(&e) => return Err(e),
                Err(e) => {
                    eprintln!("mintx: warning: no ENA TaxID for {run}: {e:#}");
                    return Ok(None);
                }
            },
        };
        cache.recheck()?;
        crate::workflow::save(&path, &json!({"run_accession":run,"tax_id":id}))?;
        id
    };
    genetic_code(cache, run, Some(id))
}
