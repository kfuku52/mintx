//! Offline, per-sample workflow. This command never resolves accessions.
#[path = "sample_coassembly.rs"]
pub(crate) mod coassembly;
#[path = "sample_long.rs"]
mod long;
#[path = "sample_products.rs"]
mod products;
#[path = "sample_reads.rs"]
pub(crate) mod reads;
#[path = "sample_state.rs"]
pub(crate) mod state;
#[path = "sample_taxonomy.rs"]
pub(crate) mod taxonomy;

use anyhow::{ensure, Context, Result};
use mintx_io::open_text;
use mintx_v3::{
    representatives::{GeneticCode, OrfStarts},
    Config, Library, MemoryLimit, Organism, RepresentativeOutput,
};
pub(crate) use reads::adapter;
use reads::{Manifest, ShortLibrary, Trim};
use serde_json::{json, Value};
use std::{
    collections::BTreeMap,
    io::BufRead,
    num::NonZeroUsize,
    path::{Path, PathBuf},
    time::Instant,
};
use taxonomy::{Mode, Taxonomy};

// Streaming SHA-256 for the large sample inputs. Keep the read framing
// and lowercase hex representation independent of the hash backend.
#[derive(Clone)]
struct SampleDigest(ring::digest::Context);

impl Default for SampleDigest {
    fn default() -> Self {
        Self(ring::digest::Context::new(&ring::digest::SHA256))
    }
}

impl SampleDigest {
    fn update(&mut self, bytes: &[u8]) {
        self.0.update(bytes);
    }

    fn sequence(&mut self, bases: &[u8]) {
        self.0.update(&(bases.len() as u64).to_le_bytes());
        self.0.update(bases);
    }

    fn finish(self) -> String {
        use std::fmt::Write;
        let mut hex = String::with_capacity(64);
        for byte in self.0.finish().as_ref() {
            write!(hex, "{byte:02x}").unwrap();
        }
        hex
    }
}

#[derive(clap::Args, Debug)]
pub struct Args {
    /// Sample JSON. Run paths are relative to this file.
    #[arg(long)]
    manifest: PathBuf,
    /// New directory, or a matching previous directory with --resume.
    #[arg(short, long)]
    output: PathBuf,
    /// Verify completed stages and continue from the first missing stage.
    #[arg(long)]
    resume: bool,
    /// Gzip FASTA, GFA and TSV files. Keep JSON metadata plain.
    #[arg(long)]
    gzip: bool,
    /// Cooperative process RSS budget, e.g. 2G.
    #[arg(long, value_name = "SIZE")]
    max_memory: Option<MemoryLimit>,
    /// Existing directory for assembly and quantification scratch files.
    #[arg(long)]
    scratch_dir: Option<PathBuf>,
    /// Frozen NCBI nodes.dmp, names.dmp and optional merged.dmp.
    #[arg(long)]
    taxdump: Option<PathBuf>,
    /// Explicit assembly mode (eukaryote or prokaryote).
    #[arg(long)]
    organism: Option<Organism>,
    /// Explicit NCBI nuclear translation table.
    #[arg(long)]
    genetic_code: Option<GeneticCode>,
    /// Initiation policy (atg or table).
    #[arg(long)]
    orf_starts: Option<OrfStarts>,
    /// Read-only DB with MinTx completeness indices or named lineage directories.
    #[arg(long)]
    db_dir: Option<PathBuf>,
    /// Fail before assembly if no matching offline marker lineage is available.
    #[arg(long)]
    require_markers: bool,
    /// Try the nearest available taxonomic ancestor with specific.
    #[arg(long, value_enum, default_value = "broad")]
    lineage_mode: Mode,
    /// Specific selection with explicit taxid and versioned lineage TSV.
    #[arg(long, requires = "db_dir", conflicts_with = "lineage")]
    lineage_map: Option<PathBuf>,
    /// Require this versioned lineage, overriding taxonomy.
    #[arg(long, requires = "db_dir")]
    lineage: Option<String>,
    /// Optional FASTA of known contaminants for exact sequence screening.
    #[arg(long)]
    contaminants: Option<PathBuf>,
    /// Short library only. Auto clips artifacts. On requires per-base scores.
    #[arg(long, value_enum, default_value = "auto")]
    trim: Trim,
    /// Minimum transcript length.
    #[arg(short='l',long,default_value_t=mintx_v3::DEFAULT_MIN_LEN)]
    min_len: usize,
    /// Short and hybrid graph k or zero for automatic selection.
    #[arg(short, long, default_value_t = 0)]
    k: usize,
    /// Worker thread budget.
    #[arg(short,long,default_value_t=NonZeroUsize::new(mintx_v3::DEFAULT_THREADS).unwrap())]
    threads: NonZeroUsize,
    #[command(flatten)]
    profile: crate::profile::ProfileArgs,
    #[command(flatten)]
    phase: crate::phase::PhaseArgs,
}

const GRAPH: &[&str] = &[
    "representatives.fa",
    "map.tsv",
    "graph.gfa",
    "filtered.fa",
    "confidence.tsv",
];
const EVIDENCE: &[&str] = &["long-evidence.tsv"];
const LONG_GROUPS: &[&str] = &["representatives.fa", "map.tsv", "groups.tsv"];
const PRODUCTS: &[&str] = &["orfs.tsv", "cds.fa", "proteins.fa", "contamination.tsv"];
const QUANT: &[&str] = &["transcripts.tsv", "groups.tsv"];
const MARKERS: &[&str] = &["completeness.tsv", "markers.tsv"];

fn expect_sample_layout(state: &mut state::State<'_>, short: bool, long: bool) {
    if !short {
        state.expect_absent("assembly", GRAPH);
        state.expect_no_stage("quant");
    } else if long {
        state.expect_absent("long-quant", LONG_GROUPS);
    } else {
        state.expect_absent("assembly", EVIDENCE);
        state.expect_no_stage("long-quant");
    }
}

/// Replay only committed artifacts of an ordinary sample. Reconstruct
/// the expected inventory from the mode, never from untrusted filenames
/// in a summary. Only raw reads can be retired.
pub(crate) fn completed_sample<'a>(root: &'a Path, saved: &Value) -> Result<state::State<'a>> {
    let plan = &saved["provenance"];
    let (short, long) = match plan["mode"].as_str() {
        None | Some("short") => (true, false),
        Some("hybrid") => (true, true),
        Some("long") => (false, true),
        _ => anyhow::bail!("unexpected sample mode"),
    };
    let markers = !plan["taxonomy"]["selected"].is_null();
    let mut assembly = vec!["full.fa", "report.tsv"];
    if short {
        assembly.extend_from_slice(GRAPH);
    }
    if long {
        assembly.extend_from_slice(EVIDENCE);
    }
    let mut stages = vec![("assembly", "assembly", assembly)];
    if long {
        let mut outputs = vec!["transcripts.tsv"];
        if !short {
            outputs.extend_from_slice(LONG_GROUPS);
        }
        stages.push(("long-quant", "long_quantification", outputs));
    }
    stages.push(("products", "products", PRODUCTS.to_vec()));
    if short {
        stages.push(("quant", "quantification", QUANT.to_vec()));
    }
    stages.push((
        "markers",
        "markers",
        if markers { MARKERS.to_vec() } else { vec![] },
    ));
    let names: Vec<_> = stages.iter().map(|s| s.0).collect();
    let mut state = state::State::completed(root, plan.clone(), &names)?;
    expect_sample_layout(&mut state, short, long);
    if !markers {
        state.expect_absent("markers", MARKERS);
    }
    let mut summary = json!({"schema":1});
    for (stage, key, names) in stages {
        let files = names
            .into_iter()
            .map(|name| {
                if plan["gzip"] == true {
                    format!("{name}.gz")
                } else {
                    name.into()
                }
            })
            .collect::<Vec<_>>();
        summary[key] = state.stage(stage, &files, |_| anyhow::bail!("incomplete sample"))?;
    }
    let mut state = state.finalize(summary)?;
    let manifest: Manifest = serde_json::from_value(plan["manifest"].clone())?;
    let mut raw = std::collections::HashSet::new();
    if let Some(short) = manifest.short() {
        for run in &short.runs {
            raw.insert(run.left.clone());
            raw.extend(run.right.iter().cloned());
        }
    }
    if let Some(long) = manifest.long() {
        raw.extend(long.runs.iter().map(|run| run.path.clone()));
    }
    state.retained(&raw)?;
    if manifest.needs_vdb() {
        verify_retained_vdb(&manifest, plan, &saved["assembly"], &state)?;
    }
    ensure!(
        state::read_record(std::fs::File::open(root.join("summary.json"))?)? == *saved,
        "sample changed during verification"
    );
    Ok(state)
}

impl Args {
    fn filename(&self, name: &str) -> String {
        if self.gzip {
            format!("{name}.gz")
        } else {
            name.to_owned()
        }
    }

    fn files(&self, names: &[&str]) -> Vec<String> {
        names.iter().map(|name| self.filename(name)).collect()
    }

    fn artifact(&self, stage: &str, name: &str) -> PathBuf {
        self.output.join(stage).join(self.filename(name))
    }

    fn memory(&self) -> MemoryLimit {
        self.max_memory.unwrap_or_default()
    }
}

// The v3 report has named modes and flags. All remaining sample fields
// are unsigned counts, sizes, identifiers of translation tables or timings.
fn assembly_field(key: &str, value: &str) -> Result<Value> {
    Ok(match key {
        "engine"
        | "long_platform"
        | "long_sort"
        | "mate_overlap"
        | "organism"
        | "high_depth_mode"
        | "fragment_storage_mode"
        | "fragment_storage"
        | "orf_starts" => json!(value),
        "correction" | "deep_support" | "keep_short_fragments" | "prune_shallow_fragments" => {
            json!(value.parse::<bool>()?)
        }
        _ => json!(value.parse::<u64>()?),
    })
}

pub(crate) fn assembly_report(path: &Path) -> Result<Value> {
    let mut report = json!({});
    for line in open_text(path)?.lines() {
        let line = line?;
        let (key, value) = line.split_once('\t').context("invalid assembly report")?;
        report[key] =
            assembly_field(key, value).with_context(|| format!("invalid assembly field {key}"))?;
    }
    Ok(report)
}

fn graph_config(args: &Args, left: &Path, tax: &Taxonomy, dir: &Path) -> Config {
    let path = |name| dir.join(args.filename(name));
    let mut cfg = Config::new(left, path("full.fa"));
    cfg.representatives = Some(RepresentativeOutput {
        fasta: path("representatives.fa"),
        map: Some(path("map.tsv")),
    });
    cfg.gfa = Some(path("graph.gfa"));
    cfg.filtered = Some(path("filtered.fa"));
    cfg.confidence = Some(path("confidence.tsv"));
    cfg.report = Some(path("report.tsv"));
    cfg.scratch_dir = args.scratch_dir.clone();
    cfg.k = args.k;
    cfg.min_len = args.min_len;
    cfg.threads = args.threads.get();
    cfg.organism = tax.organism;
    cfg.genetic_code = tax.code;
    cfg.orf_starts = args.orf_starts;
    cfg
}

fn assemble_graph(
    args: &Args,
    m: &ShortLibrary,
    tax: &Taxonomy,
    dir: &Path,
    long: Option<&mintx_v3::long::LongReads>,
) -> Result<Value> {
    let path = |name| dir.join(args.filename(name));
    let cfg = graph_config(args, &m.runs[0].left, tax, dir);
    let (stream, reports) = reads::stream(m, args.trim);
    let stats = mintx_v3::assemble_stream_with_long(&cfg, stream, long, args.memory())?;
    ensure!(
        stats.output_records > 0,
        "no transcripts, check depth and --min-len"
    );
    ensure!(
        reports.borrow().len() == m.runs.len(),
        "incomplete assembly pass"
    );
    let report = assembly_report(&path("report.tsv"))?;
    let reports = reports.borrow();
    let (fragments, reads, bases) = reads::retained(&reports);
    ensure!(
        report["input_records"] == reads && report["input_bases"] == bases,
        "assembly input totals disagree with run QC"
    );
    Ok(
        json!({"runs":*reports,"retained_fragments":fragments,"report":report,"selection":"standard"}),
    )
}

#[derive(Default)]
struct Totals {
    rows: u64,
    zero: u64,
    unique: u64,
    tpm: f64,
    count: f64,
}

fn totals(path: &Path, group: bool) -> Result<Totals> {
    let mut lines = open_text(path)?.lines();
    lines.next().context("missing quantification header")??;
    let mut sum = Totals::default();
    for line in lines {
        let line = line?;
        let f: Vec<_> = line.split('\t').collect();
        ensure!(f.len() == 7, "invalid quantification row");
        let (count, tpm) = if group { (f[3], f[4]) } else { (f[4], f[3]) };
        let count = count.parse::<f64>()?;
        let tpm = tpm.parse::<f64>()?;
        ensure!(
            count.is_finite() && tpm.is_finite() && count >= 0. && tpm >= 0.,
            "invalid estimate"
        );
        sum.rows += 1;
        sum.zero += u64::from(tpm == 0.);
        sum.count += count;
        sum.tpm += tpm;
        if !group {
            sum.unique += f[5].parse::<u64>()?;
        }
    }
    Ok(sum)
}

fn quantify(
    args: &Args,
    m: &ShortLibrary,
    organism: Organism,
    assembly: &Value,
    dir: &Path,
) -> Result<Value> {
    let tx = dir.join(args.filename("transcripts.tsv"));
    let groups = dir.join(args.filename("groups.tsv"));
    let (stream, reports) = reads::stream(m, args.trim);
    quantify_stream(args, m, organism, assembly, (tx, groups), (stream, reports))
}

type Stream = (
    mintx_io::reads::Reads,
    std::rc::Rc<std::cell::RefCell<Vec<reads::Report>>>,
);

fn quantify_stream(
    args: &Args,
    m: &ShortLibrary,
    organism: Organism,
    assembly: &Value,
    (tx, groups): (PathBuf, PathBuf),
    (stream, reports): Stream,
) -> Result<Value> {
    let mut library = Library::new(&m.runs[0].left, None);
    library.scratch = args.scratch_dir.as_deref();
    let fit = mintx_v3::quant::quantify_sample(
        &args.artifact("assembly", "full.fa"),
        (library, stream),
        &tx,
        args.threads.get(),
        (&args.artifact("assembly", "map.tsv"), &groups),
        args.memory(),
        organism,
    )?;
    ensure!(
        json!(*reports.borrow()) == assembly["runs"],
        "preprocessed fragments differ from assembly"
    );
    let q = fit.stats;
    ensure!(
        assembly["retained_fragments"] == q.fragments,
        "quantification fragment count disagrees with run QC"
    );
    let t = totals(&tx, false)?;
    let g = totals(&groups, true)?;
    ensure!(
        assembly["report"]["output_records"] == t.rows
            && assembly["report"]["representative_records"] == g.rows,
        "quantification catalog size mismatch"
    );
    for table in [&t, &g] {
        let tolerance = (table.rows + 1) as f64 * 1e-6;
        let expected = if q.assigned == 0 { 0. } else { 1e6 };
        ensure!(
            (table.count - q.assigned as f64).abs() <= tolerance
                && (table.tpm - expected).abs() <= tolerance,
            "quantification totals mismatch"
        );
    }
    ensure!(
        q.fragments > 0 && t.unique <= q.assigned && q.assigned <= q.fragments,
        "invalid assignment counts"
    );
    let [end1, end2, gc] = fit.bias_strengths;
    // An archive singleton can be either surviving mate. Only intact pairs
    // have a known R1 orientation in a PE library.
    let strands = if m.paired() {
        &fit.paired_strands
    } else {
        &fit.strands
    };
    Ok(json!({
        "fragments": q.fragments,
        "assigned": q.assigned,
        "unassigned": q.fragments - q.assigned,
        "unique": t.unique,
        "ambiguous": q.assigned - t.unique,
        "assignment_fraction": q.assigned as f64 / q.fragments as f64,
        "unique_fraction": t.unique as f64 / q.fragments as f64,
        "unique_fraction_of_assigned": (q.assigned > 0).then(|| t.unique as f64 / q.assigned as f64),
        "iterations": q.iterations, "converged": q.converged,
        "transcripts": t.rows, "zero_tpm": t.zero, "groups": g.rows, "zero_group_tpm": g.zero,
        "bias": {
            "mode": "auto", "end1_strength": end1, "end2_strength": end2,
            "gc_strength": gc, "neutral_reason": fit.neutral_reason
        },
        "strandedness": products::strand(&args.artifact("products", "orfs.tsv"), strands)?
    }))
}

fn assess(args: &Args, tax: &Taxonomy, dir: &Path, selection: &str) -> Result<Value> {
    let Some(lineage) = &tax.markers else {
        return Ok(json!({"status":"unavailable","reason":"no matching offline lineage"}));
    };
    let summary = dir.join(args.filename("completeness.tsv"));
    crate::completeness::sample(
        args.artifact("assembly", "full.fa"),
        args.artifact(selection, "representatives.fa"),
        (summary.clone(), dir.join(args.filename("markers.tsv"))),
        tax.code,
        args.threads,
        args.max_memory,
        lineage.load(args.memory())?,
    )?;
    let mut lines = open_text(&summary)?.lines();
    let header = lines.next().context("missing completeness header")??;
    let mut result = json!({"status":"assessed","selection":if selection == "assembly" {"standard"} else {"long-quant"}});
    for set in ["full", "representatives"] {
        let line = lines.next().context("missing assessment")??;
        let mut row = json!({});
        let mut fields = line.split('\t');
        for key in header.split('\t') {
            let v = fields.next().context("short completeness row")?;
            row[key] = match key {
                "set" | "estimator" | "lineage" | "creation_date" | "source_sha256"
                | "mintx_version" => json!(v),
                "C_pct" | "S_pct" | "D_pct" | "F_pct" | "M_pct" => {
                    let pct = v.parse::<f64>()?;
                    ensure!((0.0..=100.0).contains(&pct), "invalid marker percentage");
                    json!(pct)
                }
                _ => json!(v.parse::<u64>()?),
            };
        }
        ensure!(fields.next().is_none(), "extra completeness columns");
        ensure!(row["set"] == set, "invalid assessment order");
        result[set] = row;
    }
    ensure!(lines.next().transpose()?.is_none(), "extra assessment rows");
    Ok(result)
}

// Check the spelling before even a metadata lookup. Windows accepts either
// separator for UNC paths, and verbatim UNC bypasses normal path parsing.
// Keep verbatim local drives such as those returned by canonicalize().
pub(crate) fn require_local(path: &Path) -> Result<()> {
    let bytes = path.as_os_str().as_encoded_bytes();
    if let [b'/' | b'\\', b'/' | b'\\', ..] = bytes {
        ensure!(
            matches!(bytes, [b'\\', b'\\', b'?', b'\\', drive, b':', b'\\', ..] if drive.is_ascii_alphabetic()),
            "expected a local path, network paths are unsupported"
        );
    }
    Ok(())
}

pub fn run(args: Args) -> Result<()> {
    run_checked(args, None, false, None)
}

pub(crate) fn replay_hashes(assembly: &Value) -> Result<BTreeMap<String, String>> {
    let mut hashes = BTreeMap::new();
    for key in ["runs", "long_runs"] {
        for report in assembly[key].as_array().into_iter().flatten() {
            let run = report["run"].as_str().context("missing replay run")?;
            let hash = report["replay_sha256"]
                .as_str()
                .context("missing read digest")?;
            ensure!(
                hashes.insert(run.into(), hash.into()).is_none(),
                "duplicate replay run"
            );
        }
    }
    ensure!(!hashes.is_empty(), "missing read digests");
    Ok(hashes)
}

// Share the same pinned paths, decoder identity and offline lifetime for
// both saved formats. A fully retired set does not need a working decoder.
fn retained_archive<'a>(
    plan: &'a Value,
    state: &'a state::State<'a>,
) -> impl FnMut(&Path) -> Result<Option<mintx_io::reads::Reads>> + 'a {
    let mut offline = None;
    move |declared| {
        let Some(path) = state.retained_read(state::utf8(declared)?) else {
            return Ok(None);
        };
        // Ordinary VDB replay also checks long BAMs in mixed samples.
        // They do not need VDB, even if all SRA peers have been retired.
        if reads::extension(declared, "bam") {
            return mintx_io::reads::Reads::long_bam(path).map(Some);
        }
        if offline.is_none() {
            // retained() checked the file stamp and digest. Bind this load
            // to that exact image, even if the original sample used discovery.
            let decoder =
                coassembly::Decoder::prepare(Some(plan))?.context(coassembly::REQUIRE_DECODER)?;
            state.verify_decoder(&decoder.path)?;
            decoder.probe()?;
            decoder.loaded(&mut state::Inputs::default(), Some(plan))?;
            offline = Some(mintx_io::reads::offline_vdb().context("catalog requires offline VDB")?);
        }
        mintx_io::reads::Reads::sra(path).map(Some)
    }
}

fn long_digest(mut stream: mintx_io::reads::Reads) -> Result<String> {
    let mut digest = SampleDigest::default();
    while let Some(seq) = stream.next_sequence()? {
        digest.sequence(&seq);
    }
    Ok(digest.finish())
}

// Ordinary samples recorded retained inserts and per-run short QC. Each
// surviving archive must reproduce its own report even with missing peers.
fn verify_retained_vdb(
    manifest: &Manifest,
    plan: &Value,
    assembly: &Value,
    state: &state::State<'_>,
) -> Result<()> {
    let mut open = retained_archive(plan, state);
    if let Some(short) = manifest.short() {
        let trim = serde_json::from_value(plan["trim"].clone())?;
        for (i, run) in short.runs.iter().enumerate() {
            if mintx_io::reads::is_archive(&run.left) {
                if let Some(input) = open(&run.left)? {
                    let report = reads::archive_report(run, input, trim, short.paired())?;
                    ensure!(
                        assembly["runs"][i] == json!(report),
                        "decoded reads changed for run {}: short-run reports differ",
                        run.id
                    );
                }
            }
        }
    }
    if let Some(long) = manifest.long() {
        for (i, run) in long.runs.iter().enumerate() {
            if mintx_io::reads::is_archive(&run.path) {
                if let Some(input) = open(&run.path)? {
                    let report = &assembly["long_runs"][i];
                    ensure!(
                        report["run"] == run.id && report["replay_sha256"] == long_digest(input)?,
                        "decoded reads changed for run {}",
                        run.id
                    );
                }
            }
        }
    }
    state.verify()
}

// VDB may consult indirect local references. A stable archive and library
// identity do not guarantee that the same biological inserts are decoded.
fn verify_vdb_reads(
    m: &Manifest,
    trim: Trim,
    hashes: &BTreeMap<String, String>,
    short_reports: &Value,
) -> Result<()> {
    use mintx_io::reads::{is_archive, Fragment, Reads};
    if let Some(short) = m
        .short()
        .filter(|s| s.runs.iter().any(|r| is_archive(&r.left)))
    {
        let (mut stream, reports) = reads::stream(short, trim);
        let mut fragment = Fragment::default();
        while stream.next_fragment_into(&mut fragment)? {}
        // The retained-fragment digest excludes clipped tails and dropped
        // fragments. They still contribute to the pre-trim QC report.
        ensure!(
            &json!(*reports.borrow()) == short_reports,
            "decoded reads changed: short-run reports differ"
        );
    }
    if let Some(long) = m.long() {
        for run in long.runs.iter().filter(|r| is_archive(&r.path)) {
            let digest = long_digest(Reads::long(&run.path)?)?;
            ensure!(
                hashes.get(&run.id) == Some(&digest),
                "decoded reads changed for run {}",
                run.id
            );
        }
    }
    Ok(())
}

fn vdb_override() -> Result<Option<PathBuf>> {
    let library = std::env::var_os("MINTX_VDB_LIBRARY").map(PathBuf::from);
    if let Some(path) = &library {
        require_local(path)?;
        // A bare soname can resolve through the loader's search path
        // to a different file from a same-named working-directory entry.
        ensure!(
            path.is_absolute() && path.is_file(),
            "sample requires MINTX_VDB_LIBRARY to be an absolute path to a regular file"
        );
    }
    Ok(library)
}

fn vdb_settings(library: Option<&Path>) -> Result<Value> {
    let library = serde_json::to_value(library).context("non-UTF8 VDB library path")?;
    let schema = serde_json::to_value(std::env::var_os("VDB_SCHEMA").map(PathBuf::from))
        .context("non-UTF8 VDB schema path")?;
    Ok(json!({"library_override":library,"schema":schema,"remote_access":false}))
}

// Automatic discovery can supply a second spelling through the loader.
// Let each saved format pin that path alongside the canonical image.
fn vdb_identity(mut reference: impl FnMut(&Path, Option<&Path>) -> Result<()>) -> Result<Value> {
    let library = vdb_override()?;
    if let Some(path) = &library {
        reference(path, None)?;
    }
    #[cfg(unix)]
    let loaded = mintx_io::reads::vdb_library_path()?;
    #[cfg(not(unix))]
    let loaded = library
        .clone()
        .context("sample requires an absolute MINTX_VDB_LIBRARY on this platform")?;
    let library_path = loaded.canonicalize()?;
    state::utf8(&library_path)?;
    if let Some(path) = &library {
        ensure!(
            same_file::is_same_file(path, &library_path)?,
            "loaded VDB library differs from MINTX_VDB_LIBRARY"
        );
    } else {
        reference(&library_path, Some(&loaded))?;
    }
    let mut identity = vdb_settings(library.as_deref())?;
    identity["library_path"] = json!(library_path);
    Ok(identity)
}

pub(crate) fn run_checked(
    mut args: Args,
    expected: Option<(&Value, &BTreeMap<String, String>, &Value)>,
    verify_resumed_reads: bool,
    prepared: Option<&state::Inputs>,
) -> Result<()> {
    let start = Instant::now();
    Config::validate_lengths(args.k, args.min_len)?;
    args.memory().check("sample startup")?;
    require_local(&args.output)?;
    // All path fields in the JSON plan must be losslessly representable.
    for p in std::iter::once(&args.manifest)
        .chain(&args.taxdump)
        .chain(&args.db_dir)
        .chain(&args.lineage_map)
        .chain(&args.contaminants)
        .chain(&args.scratch_dir)
    {
        require_local(p)?;
        state::utf8(p)?;
    }
    let mut inputs = state::Inputs::default();
    // Preserve the request in the plan, but use only the checked, absolute
    // directory for every assembly and quantification spill.
    let scratch_dir = args.scratch_dir.take();
    args.scratch_dir = scratch_dir
        .as_deref()
        .map(|p| inputs.scratch(p))
        .transpose()?;
    let mut hashes = json!({});
    let mut reference = |p: &Path, inputs: &mut state::Inputs| -> Result<()> {
        inputs.add(p)?;
        hashes[state::utf8(p)?] = json!(crate::db::fingerprint(p)?);
        Ok(())
    };
    reference(&args.manifest, &mut inputs)?;
    let m = Manifest::load(&args.manifest, args.trim, &mut inputs)?;
    // The workflow already reserved and hashed these files. Bridge its
    // snapshot to the sample's own input tracking before using the plan.
    if let Some(prepared) = prepared {
        prepared.verify()?;
    }
    let short = m.short();
    args.profile.check(short.is_some())?;
    args.phase
        .check(short.is_some(), m.long().is_some(), args.memory())?;
    let mut long = m
        .long()
        .map(|l| long::Plan::new(l, short.is_some()))
        .transpose()?;
    ensure!(
        short.is_some() || (args.k == 0 && args.trim == Trim::Auto),
        "nonzero -k and --trim on/off require a short library"
    );
    for p in args.lineage_map.iter().chain(&args.contaminants) {
        reference(p, &mut inputs)?;
    }
    let vdb = m
        .needs_vdb()
        .then(|| {
            vdb_identity(|path, loaded| {
                reference(path, &mut inputs)?;
                if let Some(alias) = loaded {
                    inputs.add(alias)?;
                }
                Ok(())
            })
        })
        .transpose()?;
    let _offline = vdb
        .as_ref()
        .map(|_| mintx_io::reads::offline_vdb().context("sample requires offline VDB access"))
        .transpose()?;
    if let Some(root) = &args.taxdump {
        let paths = ["nodes.dmp", "names.dmp", "merged.dmp"].map(|name| root.join(name));
        let reserved = paths
            .each_ref()
            .map(|path| ("taxdump file", Some(path.as_path())));
        mintx_io::paths::validate_paths(&reserved, &[], Some(("output", &args.output)))?;
        let [nodes, names, merged] = paths;
        inputs.add(&nodes)?;
        inputs.add(&names)?;
        if crate::db::entry_metadata(&merged)?.is_some() {
            inputs.add(&merged)?;
        } else {
            inputs.absent(&merged);
        }
    }
    let tax = taxonomy::resolve(&args, m.taxid, &mut inputs)?;
    let sidecars = [
        ("profile-out", args.profile.profile_out.as_deref()),
        ("phased-out", args.phase.phased_out.as_deref()),
    ];
    let requested = sidecars.iter().any(|(_, p)| p.is_some());
    if requested {
        for path in sidecars.iter().filter_map(|&(_, p)| p) {
            require_local(path)?;
        }
        inputs.check_sidecars(&args.output, &sidecars, args.resume)?;
    }
    ensure!(
        !args.require_markers || tax.markers.is_some(),
        "--require-markers needs a matching offline lineage in --db-dir"
    );
    let starts = args.orf_starts.unwrap_or_else(|| tax.code.default_starts());
    let mut plan = json!({
        "schema": 1, "mintx_version": env!("CARGO_PKG_VERSION"), "manifest": m,
        "references_sha256": hashes, "vdb": vdb, "taxonomy": tax.info,
        "db_dir": args.db_dir, "taxdump": args.taxdump,
        "lineage_mode": format!("{:?}",args.lineage_mode).to_lowercase(),
        "lineage_map": args.lineage_map, "lineage": args.lineage, "contaminants": args.contaminants,
        "gzip": args.gzip, "require_markers": args.require_markers,
        "max_memory_bytes": args.memory().bytes(),
        "scratch_dir": scratch_dir, "scratch_path": args.scratch_dir,
        "orf_starts": format!("{starts:?}").to_lowercase(),
        "explicit_starts": args.orf_starts.is_some(),
        "threads": args.threads.get(), "min_len": args.min_len
    });
    let mut stages = vec!["assembly"];
    let mut assembly_files = args.files(&["full.fa", "report.tsv"]);
    if let Some(l) = &long {
        eprintln!("mintx sample: experimental long RNA support requires basecalled, split, adapter-trimmed inserts");
        assembly_files.extend(args.files(EVIDENCE));
        plan["mode"] = json!(if short.is_some() { "hybrid" } else { "long" });
        plan["long_policy"] = l.policy();
        stages.push("long-quant");
    }
    stages.push("products");
    if short.is_some() {
        assembly_files.extend(args.files(GRAPH));
        plan["short_study"] = json!(mintx_v3::SHORT_STUDY);
        plan["fragment_clipping"] = json!("post_overlap_v1");
        plan["trim"] = json!(args.trim);
        plan["k"] = json!(args.k);
        stages.push("quant");
    }
    stages.push("markers");
    if long.is_some() {
        plan["stage_order"] = json!(stages);
    }
    if let Some((saved, hashes, reports)) = expected {
        // Check resolved options, taxonomy, selected lineage and library identities
        // before spending time on an offline replay. State adds file stamps below.
        for (key, value) in plan.as_object().unwrap() {
            ensure!(saved.get(key) == Some(value), "stale replay field: {key}");
        }
        if m.needs_vdb() {
            verify_vdb_reads(&m, args.trim, hashes, reports)?;
        }
    }
    let mut state = state::State::open(&args.output, args.resume, inputs, plan, &stages)?;
    let startup_us = start.elapsed().as_micros();
    expect_sample_layout(&mut state, short.is_some(), long.is_some());
    let assembly = state.stage("assembly", &assembly_files, |dir| {
        let mut result = match &mut long {
            Some(l) => l.assemble(&args, short, &tax, dir)?,
            None => assemble_graph(
                &args,
                short.context("missing short library")?,
                &tax,
                dir,
                None,
            )?,
        };
        result["startup_us"] = json!(startup_us);
        Ok(result)
    })?;
    if let Some((_, hashes, reports)) = expected {
        ensure!(
            &replay_hashes(&assembly)? == hashes && &assembly["runs"] == reports,
            "decoded reads differ from replay"
        );
    } else if verify_resumed_reads && m.needs_vdb() {
        // An interrupted workflow may have an assembly but no replay file yet.
        verify_vdb_reads(&m, args.trim, &replay_hashes(&assembly)?, &assembly["runs"])?;
    }
    let mut summary = json!({"schema":1});
    if let Some(l) = &long {
        let mut files = args.files(&["transcripts.tsv"]);
        if short.is_none() {
            files.extend(args.files(LONG_GROUPS));
        }
        summary["long_quantification"] = state.stage("long-quant", &files, |dir| {
            l.quantify(&args, &tax, starts, &assembly, dir)
        })?;
    }
    let selection = if short.is_some() {
        "assembly"
    } else {
        "long-quant"
    };
    summary["products"] = state.stage("products", &args.files(PRODUCTS), |dir| {
        products::export(&args, dir, tax.code, starts, selection)
    })?;
    if let Some(s) = short {
        summary["quantification"] = state.stage("quant", &args.files(QUANT), |dir| {
            quantify(&args, s, tax.organism, &assembly, dir)
        })?;
    }
    summary["assembly"] = assembly;
    let outputs = if tax.markers.is_some() {
        args.files(MARKERS)
    } else {
        state.expect_absent("markers", MARKERS);
        vec![]
    };
    summary["markers"] = state.stage("markers", &outputs, |dir| {
        assess(&args, &tax, dir, selection)
    })?;
    // Recompute on request, including on resume. Neither the request nor
    // the result belongs to the immutable plan or the checkpoint chain.
    let prepared = short.filter(|_| requested).map(|library| -> Result<_> {
        let runs: Vec<_> = library
            .runs
            .iter()
            .map(|r| crate::profile::Run {
                left: &r.left,
                right: r.right.as_deref(),
                interleaved: r.interleaved,
            })
            .collect();
        let fasta = args.artifact("assembly", "full.fa");
        args.profile.prepare(
            &runs,
            crate::profile::Study {
                fasta: &fasta,
                code: tax.code,
                starts,
                memory: args.memory(),
                assembly_limit: None,
                paired: Some(library.paired()),
                sample_products: Some(&summary["products"]),
            },
            args.phase.phased_out.as_deref(),
            args.threads.get(),
        )
    });
    // Seal even if an optional replay failed. Never publish results of
    // a failed sample validation or overwrite a different resumed file.
    state.finish(summary)?;
    if let Some(result) = prepared {
        let mut pending = Vec::new();
        for file in result? {
            let exists = file
                .verify_sample(args.resume)
                .with_context(|| format!("checking --{} {}", file.flag, file.path.display()))?;
            if !exists {
                pending.push(file);
            }
        }
        for file in pending {
            mintx_io::output::with_new_outputs(std::iter::once(file.path.to_owned()), || {
                file.publish()
            })?;
        }
    }
    Ok(())
}
