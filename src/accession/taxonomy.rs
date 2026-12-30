//! ENA identifies the taxon by run, independent of the archive's quality format.
use std::{
    collections::HashMap,
    fs,
    path::Path,
    sync::{Arc, Mutex},
    time::Duration,
};

use anyhow::{bail, ensure, Context, Result};
use mintx_v3::representatives::GeneticCode;
use serde_json::{json, Value};

use super::{cache::Cache, ddbj, http, regular_size, CatalogPolicy, ReadSource, Receipt};
use crate::sample::state::Inputs;

pub(super) const FILE: &str = "ena-taxonomy.json";

const MAX_RESPONSE: u64 = 64 * 1024;

fn ena(url: &str) -> Result<Value> {
    let bytes =
        crate::http::get(url, MAX_RESPONSE, Duration::from_secs(5)).context("ENA lookup failed")?;
    let Receipt(value) = serde_json::from_slice(&bytes).context("invalid ENA JSON")?;
    Ok(value)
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

fn run_url(run: &str, catalog: bool) -> String {
    let fields = if catalog { ID_FIELDS } else { "" };
    let layout = if catalog { ",library_layout" } else { "" };
    format!(
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}&result=read_run&fields=run_accession,tax_id{layout}{fields}&format=json"
    )
}

fn lookup_id(run: &str) -> Result<u32> {
    parse_run_id(ena(&run_url(run, false))?, run)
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
    let Receipt(entry) = serde_json::from_slice(&fs::read(path)?)?;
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
        let super::Receipt(row) = serde_json::from_slice(&fs::read(&path)?)?;
        let id = run_tax_id(&row, run)?;
        ensure!(
            observed.is_none_or(|v| v == id),
            "conflicting provider TaxIDs"
        );
        id
    } else {
        let id = match observed {
            Some(id) => id,
            None => {
                match crate::http::get(&run_url(run, false), MAX_RESPONSE, Duration::from_secs(5)) {
                    Ok(bytes) => run_tax_id(&super::report_row(&bytes)?, run)?,
                    Err(e) if http::local_failure(&e) => return Err(e),
                    Err(e) => {
                        eprintln!("mintx: warning: no ENA TaxID for {run}: {e:#}");
                        return Ok(None);
                    }
                }
            }
        };
        cache.recheck()?;
        crate::workflow::save(&path, &json!({"run_accession":run,"tax_id":id}))?;
        id
    };
    genetic_code(cache, run, Some(id))
}

enum RowKind {
    Inventory,
    Repair,
    TaxonReceipt,
}

// Every named taxon and layout has to agree, including fields on an
// unusable file report and on a provider that will not transfer reads.
fn check_row(
    row: &Value,
    run: &str,
    taxid: u32,
    policy: Option<&CatalogPolicy>,
    kind: RowKind,
) -> Result<Option<u32>> {
    ensure!(row["run_accession"] == run, "mismatched taxonomy run");
    let report = !matches!(kind, RowKind::TaxonReceipt);
    if let Some(policy) = policy {
        // A taxonomy-only response may omit layout. An inventory cannot.
        ensure!(
            !matches!(kind, RowKind::Inventory) || row.get("library_layout").is_some(),
            "missing provider layout for {run}"
        );
        policy.check_run(run, row, report)?;
        super::ena::check_listing(row, run, policy.paired)?;
    }
    if report && (row["tax_id"].is_null() || row["tax_id"] == "") {
        return Ok(None);
    }
    let id = positive_id(&row["tax_id"]).context("invalid provider TaxID")?;
    ensure!(
        id == taxid,
        "{run} provider TaxID {id} differs from selection {taxid}"
    );
    Ok(Some(id))
}

pub(super) fn observe(bytes: &[u8], run: &str, policy: &CatalogPolicy) -> Result<Option<u32>> {
    let rows: Vec<Receipt> = serde_json::from_slice(bytes)?;
    match rows.as_slice() {
        [] => Ok(None),
        [Receipt(row)] => check_row(row, run, policy.taxid, Some(policy), RowKind::Inventory),
        _ => bail!("ambiguous ENA report for {run}"),
    }
}

#[derive(Default)]
pub(super) struct Evidence {
    snapshot: Inputs,
    pub has_taxon: bool,
    pub has_code: bool,
}

impl Evidence {
    pub fn read(
        root: &Path,
        run: &str,
        taxid: u32,
        policy: Option<&CatalogPolicy>,
    ) -> Result<Self> {
        let mut evidence = Self::default();
        if policy.is_some() {
            evidence.snapshot.cache_run(root, run)?;
        }
        for source in [ReadSource::Ena, ReadSource::Ddbj, ReadSource::Sra] {
            let dir = source.dir(root, run);
            let marker = match source {
                ReadSource::Ena => Some("filereport.json"),
                ReadSource::Ddbj if policy.is_some() => Some(ddbj::MARKER),
                _ => None,
            };
            for name in marker
                .into_iter()
                .chain([FILE, RUN])
                .chain(policy.map(|_| IDENTITY))
            {
                let path = dir.join(name);
                let Some(size) = regular_size(&path)? else {
                    if policy.is_some() {
                        evidence.snapshot.absent(&path);
                    }
                    continue;
                };
                let limit = match name {
                    "filereport.json" => MAX_RESPONSE,
                    ddbj::MARKER | IDENTITY => 4096,
                    _ => 1024,
                };
                ensure!(size <= limit, "oversized provider record for {run}");
                evidence.snapshot.add(&path)?;
                let bytes = fs::read(&path)?;
                if name == ddbj::MARKER {
                    let saved: Vec<(String, u64, String)> = serde_json::from_slice(&bytes)?;
                    let names: Vec<_> = saved.into_iter().map(|(n, _, _)| n).collect();
                    ddbj::layout(run, &names)?;
                    policy.unwrap().check_ddbj_layout(run, names.len())?;
                    continue;
                }
                let (row, kind) = if name == "filereport.json" {
                    (super::report_row(&bytes)?, RowKind::Inventory)
                } else {
                    let Receipt(row) = serde_json::from_slice(&bytes)?;
                    (row, RowKind::TaxonReceipt)
                };
                if name == IDENTITY {
                    // A discovery TaxID constrains retries, even by itself.
                    // Only the ENA report or taxonomy records set has_taxon.
                    ensure!(
                        row["run_accession"] == run
                            && (row.get("tax_id").is_some()
                                || FIELDS.iter().any(|field| {
                                    row[*field].as_str().is_some_and(|s| !s.is_empty())
                                })),
                        "invalid identity receipt for {run}"
                    );
                    policy.unwrap().check_run(run, &row, false)?;
                    continue;
                }
                evidence.has_taxon |= check_row(&row, run, taxid, policy, kind)?.is_some();
                if policy.is_some() && name == FILE {
                    ensure!(
                        positive_id(&row["geneticCode"]) == Some(1),
                        "conflicting nuclear code for {run}"
                    );
                    evidence.has_code = true;
                }
            }
        }
        evidence.verify()?;
        Ok(evidence)
    }

    pub fn verify(&self) -> Result<()> {
        self.snapshot.verify()
    }

    // Only identity constraints can be saved before an acquisition or
    // repair finishes. Watch the new receipt across the next request,
    // including a switch to another provider after a transfer error.
    pub fn record_identity(
        &mut self,
        root: &Path,
        cache: &mut Cache,
        run: &str,
        policy: &CatalogPolicy,
    ) -> Result<()> {
        self.verify()?;
        cache.recheck()?;
        if publish_identity(cache, run, policy)? {
            *self = Self::read(root, run, policy.taxid, Some(policy))?;
            cache.recheck()?;
        }
        Ok(())
    }

    pub fn pin(&self, pins: &mut Inputs) -> Result<()> {
        pins.pin_references(&self.snapshot)
    }
}

// Unavailable code metadata is optional. Contradictory or ambiguous
// metadata is fatal and must never become a trusted run or code receipt.
pub(super) fn catalog_code(run: &str, policy: &CatalogPolicy) -> Result<Option<GeneticCode>> {
    let url = format!(
        "https://www.ebi.ac.uk/ena/taxonomy/rest/tax-id/{}",
        policy.taxid
    );
    let bytes = match http::get(&url, MAX_RESPONSE, Duration::from_secs(5)) {
        Ok(bytes) => bytes,
        Err(e) if http::local_failure(&e) => return Err(e),
        Err(e) => {
            eprintln!("mintx: warning: no ENA genetic code for {run}: {e:#}");
            return Ok(None);
        }
    };
    let Receipt(row) = serde_json::from_slice(&bytes)?;
    // This endpoint describes the species. Only RUN records can bind
    // sample, experiment and library fields to the requested accession.
    policy.check_taxids(run, &row, false)?;
    ensure!(
        positive_id(&row["taxId"]) == Some(policy.taxid),
        "mismatched ENA taxId for {run}"
    );
    let code = nuclear_code(&row)?;
    ensure!(code.number() == 1, "conflicting nuclear code for {run}");
    Ok(Some(code))
}

pub(super) fn observe_taxon(run: &str, policy: &CatalogPolicy) -> Result<Option<u32>> {
    let url = run_url(run, true);
    let bytes =
        http::get(&url, MAX_RESPONSE, Duration::from_secs(5)).context("missing provider TaxID")?;
    check_row(
        &super::report_row(&bytes)?,
        run,
        policy.taxid,
        Some(policy),
        RowKind::Repair,
    )
}

pub(super) fn publish_catalog(
    cache: &mut Cache,
    run: &str,
    policy: &CatalogPolicy,
    code: Option<GeneticCode>,
) -> Result<()> {
    publish_identity(cache, run, policy)?;
    let mut row = json!({"run_accession":run,"tax_id":policy.taxid});
    let path = cache.dir.join(RUN);
    if regular_size(&path)?.is_none() {
        cache.publish(&path, &serde_json::to_vec(&row)?)?;
    }
    if let Some(code) = code {
        row["geneticCode"] = json!(code.number());
        cache.publish(&cache.dir.join(FILE), &serde_json::to_vec(&row)?)?;
    }
    Ok(())
}

// Receipts record direct observations even if the offer cannot transfer.
pub(super) const IDENTITY: &str = "workflow-identity.json";
pub(super) const ID_FIELDS: &str =
    ",sample_accession,secondary_sample_accession,experiment_accession,library_strategy,library_source,instrument_platform";
const FIELDS: [&str; 8] = [
    "sample_accession",
    "secondary_sample_accession",
    "experiment_accession",
    "library_name",
    "library_layout",
    "library_strategy",
    "library_source",
    "instrument_platform",
];

// ENA can return either accession in either column. Use the same keys for
// forward and reverse bindings and for merging evidence from multiple offers.
fn binding(field: &'static str, value: &str) -> (&'static str, String) {
    let upper = value.to_ascii_uppercase();
    match field {
        "sample_accession" | "secondary_sample_accession" => {
            if upper.starts_with("SAM") {
                return ("sample_accession", upper);
            }
            if ["SRS", "ERS", "DRS"].iter().any(|p| upper.starts_with(p)) {
                return ("secondary_sample_accession", upper);
            }
        }
        "experiment_accession" | "library_strategy" | "library_source" | "instrument_platform" => {
            return (field, upper)
        }
        _ => {}
    }
    (field, value.into())
}

#[derive(Default, Debug)]
struct Bindings {
    declared: HashMap<(&'static str, String), String>,
    provider: HashMap<(&'static str, String), String>,
    records: HashMap<String, Value>,
}

// Parallel discovery and all cache paths share one set of declarations.
// Persist only direct observations for a RUN, never IDs inferred from its peers.
#[derive(Default, Clone, Debug)]
pub(crate) struct CatalogIdentities(Arc<Mutex<Bindings>>);

impl CatalogIdentities {
    pub(super) fn observe(
        &self,
        policy: &CatalogPolicy,
        run: &str,
        row: &Value,
        observed_taxid: Option<u32>,
    ) -> Result<()> {
        let mut ids = self.0.lock().unwrap();
        let new_record = || json!({"run_accession":run});
        if let Some(id) = observed_taxid {
            ids.records.entry(run.into()).or_insert_with(new_record)["tax_id"] = json!(id);
        }
        for field in FIELDS {
            if row[field].is_null() || row[field] == "" {
                continue;
            }
            let value = row[field]
                .as_str()
                .with_context(|| format!("invalid {field} for {run}"))?;
            ensure!(
                value.trim() == value && value.len() <= 512 && !value.contains(char::is_control),
                "invalid {field} for {run}"
            );
            let (key, value) = binding(field, value);
            let declared: &str = match key {
                "sample_accession" | "secondary_sample_accession" => &policy.sample,
                // Sequencing platforms belong to individual technical runs.
                "instrument_platform" => run,
                _ => &policy.library,
            };
            let previous = ids
                .declared
                .entry((key, declared.to_owned()))
                .or_insert_with(|| value.clone());
            ensure!(
                *previous == value,
                "conflicting {field} for {run} in {declared}"
            );
            // Only accessions have unique owners.
            if key.ends_with("_accession") {
                let owner = ids
                    .provider
                    .entry((key, value.clone()))
                    .or_insert_with(|| declared.to_owned());
                ensure!(
                    owner == declared,
                    "{field} {value} assigned to multiple IDs at {run}"
                );
            }
            let record = ids.records.entry(run.into()).or_insert_with(new_record);
            record[key] = Value::String(value);
        }
        Ok(())
    }
}

fn publish_identity(cache: &mut Cache, run: &str, policy: &CatalogPolicy) -> Result<bool> {
    let record = policy
        .identities
        .0
        .lock()
        .unwrap()
        .records
        .get(run)
        .cloned();
    if let Some(row) = record {
        let path = cache.dir.join(IDENTITY);
        let bytes = serde_json::to_vec(&row)?;
        ensure!(bytes.len() <= 4096, "oversized identity receipt for {run}");
        if regular_size(&path)?.is_none() || fs::read(&path)? != bytes {
            cache.publish(&path, &bytes)?;
            return Ok(true);
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn incomplete_repair_preserves_identity_without_relaxing_inventory_or_receipts() {
        let run = "DRR016127";
        for missing in [Value::Null, json!("")] {
            let policy = CatalogPolicy {
                taxid: 42,
                ..Default::default()
            };
            let check = |row: &Value, kind| check_row(row, run, 42, Some(&policy), kind);
            let mut row = json!({"run_accession":run,"tax_id":missing});
            assert!(check(&row, RowKind::Inventory).is_err());
            assert!(check(&row, RowKind::TaxonReceipt).is_err());
            row["sample_accession"] = json!("SAMD7");
            assert_eq!(check(&row, RowKind::Repair).unwrap(), None);
            row["tax_id"] = json!("invalid");
            assert!(check(&row, RowKind::Repair).is_err());
            row["tax_id"] = json!(42);
            row["sample_accession"] = json!("SAMD8");
            assert!(check(&row, RowKind::Repair).is_err());
            row["sample_accession"] = json!("SAMD7");
            assert_eq!(check(&row, RowKind::Repair).unwrap(), Some(42));
        }
    }
}
