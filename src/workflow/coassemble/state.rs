use super::*;
use crate::sample::state::State;

/// Rebuild the exact summary using the locked, ordered checkpoint chain.
/// The returned guard protects files through the dependent publication.
pub(crate) fn verify(sample: &Sample) -> Result<State<'_>> {
    let plan = &sample.summary["provenance"];
    ensure!(
        plan["mode"] == "coassembly" && plan["mintx_version"] == env!("CARGO_PKG_VERSION"),
        "expected compatible coassembly catalog"
    );
    let libs = plan["resolved"]
        .as_array()
        .context("missing resolved libraries")?;
    let mut raw = HashSet::new();
    for lib in libs {
        for run in lib["runs"].as_array().context("missing resolved runs")? {
            for key in ["left", "right"] {
                if let Some(p) = run[key].as_str() {
                    raw.insert(PathBuf::from(p));
                }
            }
        }
    }
    let quant = plan["quant"].as_bool().context("missing quant policy")?;
    let gzip = plan["gzip"]
        .as_bool()
        .context("missing compression policy")?;
    let markers = !plan["lineage"].is_null();
    let stages = coassembly::stages(libs.len(), quant, markers, gzip);
    let names: Vec<_> = stages.iter().map(|s| s.0).collect();
    let mut locked = State::completed(&sample.root, plan.clone(), &names)?;
    if !quant {
        locked.expect_no_stage("quant");
    }
    if !markers {
        locked.expect_absent("markers", &["completeness.tsv", "markers.tsv"]);
    }
    let mut summary = json!({"schema":1});
    for (name, files) in stages {
        let result = locked.stage(name, &files, |_| anyhow::bail!("incomplete catalog"))?;
        summary[if name == "quant" {
            "quantification"
        } else {
            name
        }] = result;
    }
    let mut locked = locked.finalize(summary)?;
    ensure!(
        evidence(&sample.root.join("summary.json"))? == sample.summary,
        "catalog changed during verification"
    );
    if let Some(cache) = plan["sra_cache"].as_str() {
        let root = Path::new(cache);
        ensure!(root.is_absolute(), "invalid catalog cache path");
        // Check the same provider fields on read-only replay, including
        // older reports without a separate workflow identity receipt.
        // No payload lookup, cache creation or network access here.
        let manifest = plan::Plan::deserialize(&plan["manifest"])?;
        let identities = crate::accession::CatalogIdentities::default();
        for lib in &manifest.libraries {
            let policy = cache::policy(&manifest, lib, &identities);
            for run in lib.runs.iter().filter(|r| r.source == "accession") {
                locked.cache_run(root, &run.id)?;
                ensure!(
                    policy.check_existing(root, &run.id)?,
                    "missing provider TaxID for {}",
                    run.id
                );
            }
        }
    }
    locked.retained(&raw)?;
    coassembly::verify_archives(plan, libs, &locked)?;
    Ok(locked)
}
