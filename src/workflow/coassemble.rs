//! One graph for a frozen, ordered set of biological libraries.
mod cache;
mod plan;
mod state;

use super::*;
use crate::sample::{
    coassembly,
    reads::{self, Trim},
    state::Inputs,
};
use mintx_v3::{representatives::OrfStarts, MemoryLimit};

#[derive(clap::Args, Debug)]
pub struct Args {
    /// Frozen schema-1 library plan. Relative read paths use its parent.
    /// For SRA set MINTX_VDB_LIBRARY to an absolute library path.
    #[arg(long)]
    pub plan: PathBuf,
    #[arg(short, long)]
    pub output: PathBuf,
    /// Verify the immutable plan and resume from the last committed stage.
    #[arg(long)]
    pub resume: bool,
    /// Verified accession cache. Offline unless --download is explicit.
    #[arg(long)]
    sra_cache: Option<PathBuf>,
    /// Allow public acquisition for new catalogs only.
    #[arg(long, requires = "sra_cache")]
    download: bool,
    /// Replay each library independently against the joint reference.
    #[arg(long)]
    pub quant: bool,
    #[arg(long)]
    pub gzip: bool,
    #[arg(short, long, default_value_t = 0)]
    pub k: usize,
    #[arg(short='l',long,default_value_t=mintx_v3::DEFAULT_MIN_LEN)]
    pub min_len: usize,
    #[arg(short, long, default_value = "4")]
    pub threads: NonZeroUsize,
    #[arg(long)]
    pub scratch_dir: Option<PathBuf>,
    #[arg(long)]
    pub max_memory: Option<MemoryLimit>,
    #[arg(long, default_value = "atg")]
    pub orf_starts: OrfStarts,
    /// Read-only local marker database.
    #[arg(long, requires = "lineage")]
    pub db_dir: Option<PathBuf>,
    /// Explicit versioned lineage for MinTx marker estimates.
    #[arg(long, requires = "db_dir")]
    pub lineage: Option<String>,
}

#[derive(Serialize)]
pub(crate) struct Library {
    pub sample: String,
    pub tissue: String,
    #[serde(flatten)]
    pub reads: reads::ShortLibrary,
    pub trim: Trim,
    pub orientation: String,
    pub input_bases: u64,
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub archive_sha256: BTreeMap<String, String>,
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub fastq_sha256: BTreeMap<String, String>,
}

// Match taxonomy::select's index precedence. Only an unpacked selection
// needs individual file identities in addition to the reserved paths.
pub(super) fn check_decoder<'a>(
    image: &Path,
    protected: impl Iterator<Item = &'a PathBuf>,
    db: Option<&[PathBuf; 2]>,
) -> Result<()> {
    let lineage = if let Some([index, dir]) = db {
        (crate::db::index_metadata(index)?.is_none() && dir.is_dir()).then_some(dir.as_path())
    } else {
        None
    };
    coassembly::check_decoder_lookup(image, protected.map(PathBuf::as_path), lineage)
}

impl Args {
    pub(crate) fn check_paths(&self, protected: &[PathBuf]) -> Result<()> {
        let mut reserved: Vec<_> = protected
            .iter()
            .map(|p| ("catalog input", Some(p.as_path())))
            .collect();
        if let Some(cache) = &self.sra_cache {
            mintx_io::paths::validate_paths(&reserved, &[], Some(("cache", cache)))?;
            reserved.push(("cache", Some(cache)));
        }
        mintx_io::paths::validate_paths(&reserved, &[], Some(("output", &self.output)))
    }
}

pub fn run(mut a: Args) -> Result<()> {
    mintx_v3::Config::validate_lengths(a.k, a.min_len)?;
    a.max_memory
        .unwrap_or_default()
        .check("coassembly startup")?;
    a.plan = input(&a.plan)?;
    a.output = absolute(&a.output)?;
    for p in [&mut a.scratch_dir, &mut a.db_dir].into_iter().flatten() {
        *p = absolute(p)?;
    }
    if let Some(name) = &a.lineage {
        ensure!(
            mintx_v3::completeness::valid_name(name),
            "expected versioned lineage"
        );
    }
    let mut inputs = Inputs::default();
    let mut protected = vec![a.plan.clone()];
    let db = if let (Some(dir), Some(name)) = (&a.db_dir, &a.lineage) {
        ensure!(dir.is_dir(), "invalid database");
        Some(crate::sample::taxonomy::lineage_paths(dir, name))
    } else {
        None
    };
    protected.extend(db.iter().flatten().cloned());
    let scratch_request = a.scratch_dir.clone();
    a.scratch_dir = scratch_request
        .as_deref()
        .map(|p| inputs.scratch(p))
        .transpose()?;
    protected.extend(a.scratch_dir.iter().cloned());
    let plan = plan::Plan::open(&a.plan, &mut inputs, &mut protected)?;
    a.output = inputs.bind_output(&a.output)?;
    let saved = if a.resume {
        ensure!(
            a.output.symlink_metadata()?.is_dir(),
            "invalid catalog directory"
        );
        Some(evidence(&a.output.join("run.json"))?)
    } else {
        mintx_io::paths::require_absent("output", &a.output)?;
        None
    };
    a.sra_cache = a
        .sra_cache
        .as_deref()
        .map(|path| cache::root(path, saved.as_ref()))
        .transpose()?;
    a.check_paths(&protected)?;
    let mut request = json!({"schema":1,"mintx_version":env!("CARGO_PKG_VERSION"),"mode":"coassembly",
        "manifest":plan, "plan":a.plan, "plan_sha256":digest(&a.plan)?,
        "sra_cache":a.sra_cache, "gzip":a.gzip, "quant":a.quant,
        "k":a.k, "threads":a.threads,"min_len":a.min_len,"scratch_dir":scratch_request,"scratch_path":a.scratch_dir,
        "max_memory_bytes":a.max_memory.unwrap_or_default().bytes(),
        "db_dir":a.db_dir,"lineage":a.lineage,
        "orf_starts":format!("{:?}",a.orf_starts).to_lowercase(),
        "short_study":mintx_v3::SHORT_STUDY,"fragment_clipping":"per_library_post_overlap_v1"});
    if let Some(old) = &saved {
        for (k, v) in request.as_object().unwrap() {
            ensure!(old.get(k) == Some(v), "stale coassembly setting: {k}");
        }
    }
    // A pinned FASTQ provider needs no native discovery, even if the
    // original invocation allowed downloads.
    let declares = |source: &str| {
        plan.libraries
            .iter()
            .flat_map(|lib| &lib.runs)
            .any(|run| run.source == source)
    };
    let local_archive = declares("sra");
    let required = local_archive || saved.as_ref().is_some_and(|p| p.get("vdb").is_some());
    let candidate = if required || saved.is_none() && declares("accession") {
        coassembly::Decoder::prepare(saved.as_ref())?
    } else {
        None
    };
    ensure!(
        !required || candidate.is_some(),
        "{}",
        coassembly::REQUIRE_DECODER
    );
    let mut decoder_inputs = Inputs::default();
    if let Some(image) = &candidate {
        check_decoder(
            &image.path,
            protected.iter().chain(&a.sra_cache).chain([&a.output]),
            db.as_ref(),
        )?;
        if let Some(old) = &saved {
            decoder_inputs.add_saved_decoder(old)?;
        } else {
            decoder_inputs.add(&image.path)?;
        }
    }
    // Reserve even an unavailable absolute override against new writes.
    if let Some(path) = std::env::var_os("MINTX_VDB_LIBRARY")
        .map(PathBuf::from)
        .filter(|p| p.is_absolute())
    {
        protected.push(absolute(&path)?);
    }
    a.check_paths(&protected)?;
    for run in plan
        .libraries
        .iter()
        .flat_map(|l| &l.runs)
        .filter(|r| r.source == "accession")
    {
        let root = a
            .sra_cache
            .as_deref()
            .context("accessions require --sra-cache")?;
        crate::accession::preflight_catalog_cache(
            root,
            &run.id,
            candidate.as_ref().map(|image| image.path.as_path()),
        )?;
    }
    let mut decoder = None;
    if let Some(image) = candidate {
        inputs.verify()?;
        decoder_inputs.verify()?;
        // Symbol lookup can fail after native initialization. Check the
        // snapshot on both paths before allowing any provider work.
        let result = image.probe();
        decoder_inputs.verify()?;
        decoder = Some(match result {
            Ok(()) => {
                let vdb = image.loaded(&mut decoder_inputs, saved.as_ref())?;
                for path in decoder_paths(&vdb) {
                    if !protected.iter().any(|p| p == path) {
                        protected.push(path.to_owned());
                    }
                }
                if local_archive {
                    inputs.pin_references(&decoder_inputs)?;
                }
                Ok(vdb)
            }
            Err(e) if required => return Err(e),
            Err(e) => Err(e),
        });
    }
    inputs.verify()?;
    a.check_paths(&protected)?;
    let vdb_available = decoder.as_ref().is_some_and(Result::is_ok);
    let libs = cache::resolve(
        &a,
        &plan,
        &mut inputs,
        &protected,
        saved.as_ref(),
        vdb_available,
    )?;
    if libs.iter().any(Library::archive) {
        request["vdb"] = decoder.context(coassembly::REQUIRE_DECODER)??;
        if !local_archive {
            inputs.pin_references(&decoder_inputs)?;
        }
    }
    coassembly::run(
        &a,
        plan.taxid,
        libs,
        inputs,
        request,
        saved.as_ref(),
        &protected,
    )
}

pub(crate) use state::verify;
