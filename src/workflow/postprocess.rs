//! A separate checkpoint chain for marker evaluation of a saved catalog.
use super::*;
use crate::sample::{
    state::{Inputs, State},
    taxonomy,
};
use mintx_v3::{completeness::valid_name, MemoryLimit};

#[derive(clap::Args, Debug)]
pub struct Args {
    /// Completed coassembly root. Raw runs may have been removed.
    #[arg(long)]
    catalog: PathBuf,
    #[arg(long)]
    db_dir: PathBuf,
    /// Explicit versioned local lineage.
    #[arg(long)]
    lineage: String,
    #[arg(short, long, default_value = "4")]
    threads: NonZeroUsize,
    #[arg(long)]
    max_memory: Option<MemoryLimit>,
    #[arg(short, long)]
    output: PathBuf,
    /// Verify the existing postprocessing directory and continue if incomplete.
    #[arg(long)]
    resume: bool,
}

pub fn run(a: Args) -> Result<()> {
    let memory = a.max_memory.unwrap_or_default();
    memory.check("marker startup")?;
    let db = absolute(&a.db_dir)?;
    ensure!(
        valid_name(&a.lineage) && db.is_dir(),
        "expected database and versioned lineage"
    );
    let sample = Sample::open(&a.catalog)?;
    // Retained archives are replayed inside guard(). Protect the requested
    // assessment DB too, even if the assembly used a different lineage.
    if let Some(image) = decoder_paths(&sample.summary["provenance"]["vdb"]).next() {
        let paths = taxonomy::lineage_paths(&db, &a.lineage);
        let output = absolute(&a.output)?;
        coassemble::check_decoder(image, paths.iter().chain([&output]), Some(&paths))?;
    }
    let guard = sample
        .guard(&a.output)?
        .context("expected a completed coassembly")?;
    let output = guard.output()?;
    let mut inputs = Inputs::default();
    let summary = sample.root.join("summary.json");
    let full = sample.artifact("assembly", "full.fa");
    let reps = sample.artifact("assembly", "representatives.fa");
    for p in [&summary, &full, &reps] {
        inputs.add(p)?;
    }
    let lineage = taxonomy::select(
        &db,
        std::slice::from_ref(&a.lineage),
        output,
        &mut inputs,
        memory,
    )?
    .context("explicit lineage unavailable offline")?;
    let code = sample.summary["provenance"]["taxonomy"]["genetic_code"]
        .to_string()
        .parse()
        .map_err(anyhow::Error::msg)?;
    let plan = json!({"schema":1,"mode":"catalog-markers","mintx_version":env!("CARGO_PKG_VERSION"),
        "catalog":sample.root,"summary_sha256":digest(&summary)?,"genetic_code":sample.summary["provenance"]["taxonomy"]["genetic_code"],
        "selection":"standard","threads":a.threads,"max_memory_bytes":memory.bytes(),
        "db_dir":db,"lineage":lineage.name,"path":lineage.path,"sha256":lineage.hash});
    guard.verify()?;
    let mut state = State::open(output, a.resume, inputs, plan, &["markers"])?;
    let markers = state.stage(
        "markers",
        &["completeness.tsv".into(), "markers.tsv".into()],
        |dir| {
            crate::completeness::sample(
                full,
                reps,
                (dir.join("completeness.tsv"), dir.join("markers.tsv")),
                code,
                a.threads,
                a.max_memory,
                lineage.load(memory)?,
            )?;
            guard.verify()?;
            Ok(json!({"status":"assessed","selection":"standard"}))
        },
    )?;
    guard.verify()?;
    state.finish(json!({"schema":1,"markers":markers}))
}
