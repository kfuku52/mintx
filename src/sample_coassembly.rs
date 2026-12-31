//! Adapter between the workflow plan and the ordinary sample stages.
use super::*;
use crate::workflow::coassemble::{Args as Request, Library as Source};
use mintx_io::reads::{is_archive, Fragment, Reads};
use std::collections::HashMap;

impl Source {
    fn stream(&self) -> Stream {
        reads::stream_with_policy(
            &self.reads,
            self.trim,
            Some(reads::Policy {
                bases: self.input_bases,
                reverse: self.orientation == "reverse",
                decoded: self
                    .archive_sha256
                    .iter()
                    .chain(&self.fastq_sha256)
                    .map(|(id, hash)| (id.clone(), hash.clone()))
                    .collect(),
            }),
        )
    }
    pub(crate) fn archive(&self) -> bool {
        self.reads.runs.iter().any(|r| is_archive(&r.left))
    }
}

// Check the directories that supply *each* lookup, including those in
// relative link targets and those left via ".." or another symlink.
fn check_lookup_path(path: &Path, roots: &[PathBuf]) -> Result<()> {
    fn walk(path: &Path, at: &mut PathBuf, roots: &[PathBuf], links: &mut usize) -> Result<()> {
        for part in path.components() {
            if part == std::path::Component::ParentDir {
                at.pop();
                continue;
            }
            at.push(part);
            if !matches!(part, std::path::Component::Normal(_)) {
                continue;
            }
            let Some(meta) = crate::db::entry_metadata(at)? else {
                continue;
            };
            if meta.is_symlink() {
                *links += 1;
                ensure!(
                    *links <= 40,
                    "too many symbolic links in VDB library or cache path"
                );
                let target = std::fs::read_link(&*at)?;
                require_local(&target)?;
                at.pop();
                walk(&target, at, roots, links)?;
            } else if meta.is_dir() && !roots.is_empty() {
                let dir = at.canonicalize()?;
                ensure!(
                    !roots.iter().any(|root| dir.starts_with(root)),
                    "VDB library lookup crosses protected directory {}",
                    dir.display()
                );
            }
        }
        Ok(())
    }
    walk(path, &mut PathBuf::new(), roots, &mut 0)
}

pub(crate) fn check_decoder_lookup<'a>(
    path: &Path,
    resources: impl Iterator<Item = &'a Path>,
    lineage: Option<&Path>,
) -> Result<()> {
    require_local(path)?;
    ensure!(path.is_absolute(), "expected absolute VDB library path");
    let mut reserved = Vec::new();
    let mut roots = Vec::new();
    for dir in resources {
        require_local(dir)?;
        ensure!(dir.is_absolute(), "invalid catalog resource path");
        reserved.push(("catalog resource", Some(dir)));
        if dir.is_dir() {
            roots.push(dir.canonicalize()?);
        }
    }
    mintx_io::paths::validate_paths(&reserved, &[("VDB library", Some(path))], None)?;
    check_lookup_path(path, &roots)?;
    if let Some(dir) = lineage {
        // Compare only files in the builder's inventory. Package managers
        // can legitimately hard-link the decoder elsewhere on the device.
        let image = same_file::Handle::from_path(path)?;
        for name in crate::db::lineage_files(dir)? {
            let file = dir.join(name);
            let meta = file.symlink_metadata()?;
            ensure!(meta.is_file(), "invalid lineage file {}", file.display());
            #[cfg(unix)]
            if std::os::unix::fs::MetadataExt::nlink(&meta) == 1 {
                continue;
            }
            ensure!(
                same_file::Handle::from_path(&file)? != image,
                "VDB library aliases lineage file {}",
                file.display()
            );
        }
    }
    Ok(())
}

fn check_decoder_environment(path: &Path) -> Result<()> {
    require_local(path)?;
    // dyld can replace even an absolute name before dladdr can report it.
    #[cfg(target_os = "macos")]
    for key in [
        "DYLD_LIBRARY_PATH",
        "DYLD_FRAMEWORK_PATH",
        "DYLD_VERSIONED_LIBRARY_PATH",
        "DYLD_VERSIONED_FRAMEWORK_PATH",
        "DYLD_ROOT_PATH",
        "DYLD_IMAGE_SUFFIX",
    ] {
        ensure!(
            std::env::var_os(key).is_none(),
            "unset {key} for VDB library loading"
        );
    }
    // glibc expands dynamic string tokens inside dlopen filenames.
    #[cfg(target_os = "linux")]
    ensure!(
        !state::utf8(path)?.contains('$'),
        "invalid VDB library path"
    );
    Ok(())
}

// mintx-io uses exactly one loader argument when the override is present.
// Never call its discovery path here, including for an online FASTQ offer.
pub(crate) struct Decoder {
    pub path: PathBuf,
    identity: Value,
}

pub(crate) const REQUIRE_DECODER: &str =
    "catalog SRA input requires an absolute MINTX_VDB_LIBRARY path to the VDB library";

impl Decoder {
    pub fn prepare(saved: Option<&Value>) -> Result<Option<Self>> {
        let Some(path) = std::env::var_os("MINTX_VDB_LIBRARY")
            .map(PathBuf::from)
            .filter(|p| p.is_absolute())
        else {
            ensure!(
                saved.is_none(),
                "changed VDB library override: {REQUIRE_DECODER}"
            );
            return Ok(None);
        };
        let mut identity = vdb_settings(Some(&path))?;
        let mut expected = saved.map(|plan| plan["vdb"].clone());
        if let Some(vdb) = &mut expected {
            // Prior automatic discovery is replayable only by explicitly
            // selecting the recorded canonical image. Keep provenance intact.
            if vdb.get("library_override") == Some(&Value::Null) {
                vdb["library_override"] = vdb["library_path"].clone();
            }
            ensure!(
                vdb["library_override"] == identity["library_override"],
                "changed VDB library override"
            );
        }
        require_local(&path)?;
        if !path.try_exists()? && saved.is_none() {
            return Ok(None);
        }
        ensure!(path.is_file(), "{REQUIRE_DECODER}");
        check_decoder_environment(&path)?;
        identity["library_path"] = serde_json::to_value(path.canonicalize()?)?;
        if let Some(plan) = saved {
            let name = state::utf8(&path)?;
            let hashes = if plan["mode"] == "coassembly" {
                &plan["input_sha256"]
            } else {
                &plan["references_sha256"]
            };
            ensure!(
                expected.as_ref() == Some(&identity)
                    && plan["files"][name]["path"] == identity["library_path"]
                    && hashes[name].is_string(),
                "changed VDB identity"
            );
        }
        Ok(Some(Self { path, identity }))
    }

    pub fn probe(&self) -> Result<()> {
        ensure!(
            vdb_override()?.as_ref() == Some(&self.path),
            "changed VDB library override"
        );
        mintx_io::reads::check_vdb()
    }

    pub fn loaded(&self, inputs: &mut state::Inputs, saved: Option<&Value>) -> Result<Value> {
        let actual = vdb_identity(|path, loaded| pin_decoder(inputs, path, loaded))?;
        ensure!(actual == self.identity, "changed VDB identity");
        Ok(saved.map_or(actual, |plan| plan["vdb"].clone()))
    }
}

fn pin_decoder(inputs: &mut state::Inputs, path: &Path, loaded: Option<&Path>) -> Result<()> {
    inputs.add(path)?;
    if let Some(alias) = loaded {
        // dladdr can return a relative search path. Keep any symlinks
        // in that spelling, but make the catalog independent of cwd.
        require_local(alias)?;
        inputs.add(&std::path::absolute(alias)?)?;
    }
    Ok(())
}

fn settings(a: &Request) -> Args {
    Args {
        manifest: a.plan.clone(),
        output: a.output.clone(),
        resume: a.resume,
        gzip: a.gzip,
        max_memory: a.max_memory,
        scratch_dir: a.scratch_dir.clone(),
        taxdump: None,
        organism: Some(Organism::Eukaryote),
        genetic_code: Some(GeneticCode::Standard),
        orf_starts: Some(a.orf_starts),
        db_dir: a.db_dir.clone(),
        require_markers: a.lineage.is_some(),
        lineage_mode: Mode::Broad,
        lineage_map: None,
        lineage: a.lineage.clone(),
        contaminants: None,
        trim: Trim::Auto,
        min_len: a.min_len,
        k: a.k,
        threads: a.threads,
        profile: Default::default(),
        phase: Default::default(),
    }
}

// Technical runs share a stream. Keep libraries separate through adaptive
// clipping and overlap consensus, exactly as in the quantification replay.
fn assemble(args: &Args, libs: &[Source], tax: &Taxonomy, dir: &Path) -> Result<Value> {
    let cfg = graph_config(args, &libs[0].reads.runs[0].left, tax, dir);
    let (streams, reports): (Vec<_>, Vec<_>) = libs.iter().map(Source::stream).unzip();
    let stats = mintx_v3::assemble_libraries(&cfg, streams, args.memory())?;
    ensure!(
        stats.output_records > 0,
        "no transcripts, check depth and --min-len"
    );
    let report = assembly_report(&dir.join(args.filename("report.tsv")))?;
    let mut libraries = vec![];
    let (mut fragments, mut records, mut bases) = (0, 0, 0);
    for (lib, runs) in libs.iter().zip(reports) {
        let runs = runs.borrow();
        ensure!(
            runs.len() == lib.reads.runs.len(),
            "incomplete library pass"
        );
        let (f, r, b) = reads::retained(&runs);
        fragments += f;
        records += r;
        bases += b;
        libraries.push(
            json!({"sample":lib.sample,"library":lib.reads.library,"tissue":lib.tissue,
            "layout":lib.reads.layout,"orientation":lib.orientation,"trim":lib.trim,"input_bases":lib.input_bases,
            "runs":*runs,"retained_fragments":f,"retained_reads":r,"retained_bases":b}),
        );
    }
    ensure!(
        report["input_records"] == records && report["input_bases"] == bases,
        "joint assembly totals disagree with library QC"
    );
    Ok(
        json!({"libraries":libraries,"retained_fragments":fragments,"report":report,"selection":"standard"}),
    )
}

fn quant_names(i: usize) -> [String; 2] {
    ["transcripts", "groups"].map(|kind| format!("{:04}.{kind}.tsv", i + 1))
}

fn quant(args: &Args, libs: &[Source], assembly: &Value, dir: &Path) -> Result<Value> {
    let mut results = vec![];
    for (i, lib) in libs.iter().enumerate() {
        let [tx, group] = quant_names(i).map(|n| args.filename(&n));
        let mut source = assembly["libraries"][i].clone();
        source["report"] = assembly["report"].clone();
        let mut fit = quantify_stream(
            args,
            &lib.reads,
            Organism::Eukaryote,
            &source,
            (dir.join(&tx), dir.join(&group)),
            lib.stream(),
        )?;
        if lib.orientation == "reverse" {
            fit["strandedness"]["basis"]=json!("Normalized orientation: original R2 for intact pairs or reverse-complemented SE. Archive singletons in PE excluded. Fit remains unstranded.");
        }
        results.push(
            json!({"sample":lib.sample,"library":lib.reads.library,"tissue":lib.tissue,
            "transcripts":tx,"groups":group,"fit":fit}),
        );
    }
    Ok(json!(results))
}

pub(crate) fn stages(
    count: usize,
    quant: bool,
    markers: bool,
    gzip: bool,
) -> Vec<(&'static str, Vec<String>)> {
    let name = |s: &str| if gzip { format!("{s}.gz") } else { s.into() };
    let list = |files: &[&str]| files.iter().map(|s| name(s)).collect::<Vec<_>>();
    let mut graph = list(&["full.fa", "report.tsv"]);
    graph.extend(list(GRAPH));
    let mut stages = vec![("assembly", graph), ("products", list(PRODUCTS))];
    if quant {
        stages.push((
            "quant",
            (0..count).flat_map(quant_names).map(|s| name(&s)).collect(),
        ));
    }
    stages.push(("markers", if markers { list(MARKERS) } else { vec![] }));
    stages
}

// Use the same biological fragment framing across containers and passes.
// VDB has no portable read names. Lite has no per-base quality evidence.
impl SampleDigest {
    // Bind the label evidence used in preflight, including CASAVA fields
    // that the reader discards after validating the mate positions.
    pub(super) fn fastq_fragment(&mut self, f: &Fragment, input: &Reads) {
        let labels = if f.right.is_some() {
            let [left, right] = input.paired_mate_labels();
            u8::from(left) | (u8::from(right) << 1)
        } else {
            input.single_mate_label().unwrap_or(0)
        };
        self.update(&[u8::from(f.right.is_some()), labels]);
        for r in std::iter::once(&f.left).chain(&f.right) {
            self.sequence(r.id.as_bytes());
            self.read(r, true);
        }
    }

    pub(super) fn fragment(&mut self, f: &Fragment, scores: bool) {
        self.update(&[u8::from(f.right.is_some())]);
        for r in std::iter::once(&f.left).chain(&f.right) {
            self.read(r, scores);
        }
    }

    fn read(&mut self, r: &mintx_io::Record, scores: bool) {
        self.sequence(&r.seq);
        if scores {
            self.sequence(r.qual.as_deref().unwrap_or_default());
        }
    }
}

#[path = "workflow/coassemble/validate.rs"]
mod validate;

// A VDB cursor can consult other local files. Reproduce the full pre-trim
// digest even for a partially retired library, without opening its peers.
pub(crate) fn verify_archives(
    plan: &Value,
    libs: &[Value],
    state: &state::State<'_>,
) -> Result<()> {
    let mut open = retained_archive(plan, state);
    for lib in libs {
        for run in lib["runs"].as_array().context("missing runs")? {
            let name = run["left"].as_str().context("missing input path")?;
            let declared = Path::new(name);
            if !is_archive(declared) {
                continue;
            }
            let id = run["id"].as_str().context("missing archive run")?;
            let expected = lib["archive_sha256"][id]
                .as_str()
                .context("missing archive digest")?;
            let Some(mut input) = open(declared)? else {
                continue;
            };
            let lite = reads::extension(declared, "sralite");
            input.omit_sra_spot_ids();
            let mut digest = SampleDigest::default();
            let mut f = Fragment::default();
            while reads::read_short(&mut input, lite, &mut f)? {
                digest.fragment(&f, !lite);
            }
            ensure!(
                expected == digest.finish(),
                "decoded archive reads changed for run {id}"
            );
        }
    }
    state.verify()
}

pub(crate) fn run(
    a: &Request,
    taxid: u32,
    mut libs: Vec<Source>,
    mut inputs: state::Inputs,
    mut plan: Value,
    saved: Option<&Value>,
    protected: &[PathBuf],
) -> Result<()> {
    let args = settings(a);
    let archives = libs.iter().any(Source::archive);
    let tax = taxonomy::resolve(&args, taxid, &mut inputs)?;
    plan["taxonomy"] = tax.info.clone();
    let hashes = inputs.fingerprints()?;
    plan["input_sha256"] = json!(hashes);
    if let Some(old) = saved {
        ensure!(
            old["taxonomy"] == plan["taxonomy"] && old["input_sha256"] == plan["input_sha256"],
            "stale sample: inputs or parameters differ from run.json"
        );
    }
    inputs.verify()?;
    let _offline = if archives {
        Some(mintx_io::reads::offline_vdb().context("coassembly requires offline VDB")?)
    } else {
        None
    };
    let any_lite = libs
        .iter()
        .flat_map(|lib| &lib.reads.runs)
        .any(|run| reads::extension(&run.left, "sralite"));
    // Determine ownership in declaration order, including when independent
    // FASTQ decoders finish out of order. Mates in the same run still go
    // through the decoded mate checks below.
    let mut owner = HashMap::new();
    for (i, lib) in libs.iter().enumerate() {
        for (j, run) in lib.reads.runs.iter().enumerate() {
            for p in std::iter::once(&run.left).chain(&run.right) {
                owner.entry(&hashes[p]).or_insert((i, j));
            }
        }
    }
    // VDB uses process-wide offline state. Under a cooperative memory
    // limit keep a single decoder, as before. Bound open files and buffers
    // even with many libraries or a large thread request.
    let width = if archives || a.max_memory.is_some() {
        1
    } else {
        a.threads
            .get()
            .min(std::thread::available_parallelism().map_or(1, usize::from))
            .min(4)
    };
    validate::check_libraries(&mut libs, width, |i, lib| {
        let mut library = validate::Library::new(lib, archives, any_lite);
        for (j, run) in lib.reads.runs.iter().enumerate() {
            for p in std::iter::once(&run.left).chain(&run.right) {
                // Earlier decoders ran since the stored-byte hash was taken.
                // Do not pin a transient alias in the immutable run plan.
                inputs.verify_file(p)?;
                ensure!(
                    owner[&hashes[p]] == (i, j),
                    "duplicate read file content: {}",
                    p.display()
                );
            }
            let hash = library
                .read(run)
                .with_context(|| format!("validate run {}", run.id))?;
            if is_archive(&run.left) {
                if let Some(old) = saved {
                    ensure!(
                        old["resolved"][i]["archive_sha256"][&run.id] == hash,
                        "decoded archive reads changed for run {}",
                        run.id
                    );
                }
                lib.archive_sha256.insert(run.id.clone(), hash);
            } else {
                lib.fastq_sha256.insert(run.id.clone(), hash);
            }
        }
        Ok(library)
    })?;
    drop(owner);
    drop(hashes);
    plan["resolved"] = json!(libs);
    let files = stages(libs.len(), a.quant, tax.markers.is_some(), a.gzip);
    let names: Vec<_> = files.iter().map(|s| s.0).collect();
    // Acquisition and full archive validation can run for hours. Recheck
    // the current resources against the bound destination before creating it.
    a.check_paths(protected)?;
    let mut state = state::State::open(&a.output, a.resume, inputs, plan, &names)?;
    if !a.quant {
        state.expect_no_stage("quant");
    }
    if tax.markers.is_none() {
        state.expect_absent("markers", MARKERS);
    }
    let mut summary = json!({"schema":1});
    for (stage, outputs) in files {
        let result = state.stage(stage, &outputs, |dir| match stage {
            "assembly" => assemble(&args, &libs, &tax, dir),
            "products" => products::export(&args, dir, tax.code, a.orf_starts, "assembly"),
            "quant" => quant(&args, &libs, &summary["assembly"], dir),
            "markers" => assess(&args, &tax, dir, "assembly"),
            _ => unreachable!(),
        })?;
        if stage == "assembly" && a.resume && archives {
            for (i, lib) in libs.iter().enumerate().filter(|(_, l)| l.archive()) {
                let (mut stream, reports) = lib.stream();
                let mut f = Fragment::default();
                while stream.next_fragment_into(&mut f)? {}
                ensure!(
                    json!(*reports.borrow()) == result["libraries"][i]["runs"],
                    "decoded archive reads changed"
                );
            }
        }
        summary[if stage == "quant" {
            "quantification"
        } else {
            stage
        }] = result;
    }
    state.finish(summary)
}
