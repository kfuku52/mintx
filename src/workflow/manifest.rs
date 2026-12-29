use super::*;
use crate::sample::{
    reads::{Manifest, Trim},
    state::Inputs,
};
use clap::Parser;

// Typed replay data, never a user-provided command or argument vector.
#[derive(clap::Args, Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Options {
    /// Local NCBI taxdump, or supply both --organism and --genetic-code.
    #[arg(long)]
    taxdump: Option<PathBuf>,
    #[arg(long,value_parser=["eukaryote","prokaryote"])]
    organism: Option<String>,
    #[arg(long)]
    genetic_code: Option<u8>,
    #[arg(long,value_parser=["table","atg"])]
    orf_starts: Option<String>,
    /// Read-only local marker database.
    #[arg(long)]
    db_dir: Option<PathBuf>,
    #[arg(long, requires = "db_dir")]
    lineage: Option<String>,
    #[arg(long, requires = "db_dir")]
    require_markers: bool,
    #[arg(long)]
    contaminants: Option<PathBuf>,
    #[arg(long)]
    scratch_dir: Option<PathBuf>,
    #[arg(long)]
    max_memory: Option<String>,
    #[arg(long,default_value="auto",value_parser=["auto","on","off"])]
    trim: String,
    #[arg(long)]
    gzip: bool,
    #[arg(short, long, default_value_t = 0)]
    k: usize,
    #[arg(short='l',long,default_value_t=mintx_v3::DEFAULT_MIN_LEN)]
    min_len: usize,
    #[arg(short, long, default_value = "4")]
    threads: NonZeroUsize,
}
impl Options {
    pub fn references(&self) -> Result<Vec<PathBuf>> {
        let mut files: Vec<_> = self
            .contaminants
            .iter()
            .chain(&self.db_dir)
            .cloned()
            .collect();
        if let Some(library) = std::env::var_os("MINTX_VDB_LIBRARY")
            .map(PathBuf::from)
            .filter(|p| p.is_absolute())
        {
            crate::sample::require_local(&library)?;
            files.push(library);
        }
        if let Some(dir) = &self.taxdump {
            files.extend(["nodes.dmp", "names.dmp", "merged.dmp"].map(|f| dir.join(f)));
        }
        if let Some(root) = &self.db_dir {
            // Each intermediate directory may resolve outside the DB root.
            let cache = root.join("completeness");
            let indices = cache.join(mintx_v3::completeness::FORMAT);
            if let Some(name) = &self.lineage {
                ensure!(
                    mintx_v3::completeness::valid_name(name),
                    "expected versioned lineage"
                );
                files.push(indices.join(format!("{name}.idx")));
                files.push(root.join(name));
            }
            files.extend([cache, indices]);
        }
        Ok(files)
    }

    pub fn resolve(&mut self) -> Result<()> {
        for path in [
            &mut self.taxdump,
            &mut self.db_dir,
            &mut self.contaminants,
            &mut self.scratch_dir,
        ]
        .into_iter()
        .flatten()
        {
            *path = absolute(path)?;
        }
        Ok(())
    }
    pub fn execute(
        &self,
        local: &Local,
        output: &Path,
        resume: bool,
        expected: Option<&Replay>,
    ) -> Result<()> {
        let mut args = vec![
            "mintx".into(),
            "sample".into(),
            format!("--manifest={}", local.path.display()),
            format!("--output={}", absolute(output)?.display()),
            format!("--trim={}", self.trim),
            format!("--min-len={}", self.min_len),
            format!("-k{}", self.k),
            format!("--threads={}", self.threads),
        ];
        for (name, p) in [
            ("taxdump", &self.taxdump),
            ("db-dir", &self.db_dir),
            ("scratch-dir", &self.scratch_dir),
            ("contaminants", &self.contaminants),
        ] {
            if let Some(p) = p {
                args.push(format!("--{name}={}", absolute(p)?.display()))
            }
        }
        for (name, s) in [
            ("organism", &self.organism),
            ("orf-starts", &self.orf_starts),
            ("max-memory", &self.max_memory),
            ("lineage", &self.lineage),
        ] {
            if let Some(s) = s {
                args.push(format!("--{name}={s}"))
            }
        }
        if let Some(code) = self.genetic_code {
            args.push(format!("--genetic-code={code}"))
        }
        for (flag, on) in [
            ("--gzip", self.gzip),
            ("--require-markers", self.require_markers),
            ("--resume", resume),
        ] {
            if on {
                args.push(flag.into())
            }
        }
        let crate::Command::Sample(sample) = crate::Cli::try_parse_from(args)?.command else {
            unreachable!()
        };
        crate::sample::run_checked(
            *sample,
            expected.map(|job| (&job.provenance, &job.replay_sha256, &job.short_reports)),
            resume,
            Some(&local.inputs),
        )
    }
}

pub struct Local {
    pub path: PathBuf,
    pub manifest: Manifest,
    pub reads: Vec<PathBuf>,
    pub inputs: Inputs,
}
impl Local {
    pub fn open(path: &Path) -> Result<Self> {
        let path = input(path)?;
        let mut inputs = Inputs::default();
        inputs.add(&path)?;
        let manifest = Manifest::load(&path, Trim::Auto, &mut inputs)?;
        if manifest.needs_vdb() {
            if let Some(library) = std::env::var_os("MINTX_VDB_LIBRARY") {
                let path = Path::new(&library);
                crate::sample::require_local(path)?;
                ensure!(path.is_absolute(), "expected absolute VDB library path");
                inputs.add(path)?;
            }
        }
        let reads = Self::paths(&manifest);
        Ok(Self {
            path,
            manifest,
            reads,
            inputs,
        })
    }
    fn paths(manifest: &Manifest) -> Vec<PathBuf> {
        let mut reads = Vec::new();
        if let Some(short) = manifest.short() {
            for run in &short.runs {
                reads.push(run.left.clone());
                reads.extend(run.right.clone());
            }
        }
        if let Some(long) = manifest.long() {
            reads.extend(long.runs.iter().map(|r| r.path.clone()));
        }
        reads
    }

    // Reserve even missing reads before the first checkpoint. Job-level
    // validation still reports malformed or unavailable manifests individually.
    pub fn declared(path: &Path) -> Vec<PathBuf> {
        let mut paths = vec![path.to_owned()];
        if let Ok(m) = read_json::<Manifest>(path) {
            let base = path.parent().unwrap();
            paths.extend(
                Self::paths(&m)
                    .iter()
                    .filter(|p| absolute(p).is_ok())
                    .map(|p| base.join(p)),
            );
        }
        paths
    }

    pub fn hashes(&self) -> Result<BTreeMap<PathBuf, String>> {
        let result = std::iter::once(&self.path)
            .chain(&self.reads)
            .map(|p| Ok((p.clone(), digest(p)?)))
            .collect::<Result<_>>()?;
        self.inputs.verify()?;
        Ok(result)
    }
    pub fn name(&self) -> Result<String> {
        let value = serde_json::to_value(&self.manifest)?;
        let name = value["sample"].as_str().context("missing sample name")?;
        label(name)?;
        Ok(name.into())
    }
}

#[derive(Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Replay {
    pub options: Options,
    pub manifest: PathBuf,
    pub inputs_sha256: BTreeMap<PathBuf, String>,
    pub replay_sha256: BTreeMap<String, String>,
    pub short_reports: Value,
    pub provenance: Value,
    pub executable_sha256: String,
}
impl Replay {
    pub fn load(path: &Path) -> Result<Self> {
        let v: Value = read_json(path)?;
        ensure!(
            v["schema"] == 1 && v["sha256"] == seal(&v["job"])?,
            "invalid replay checksum"
        );
        Ok(serde_json::from_value(v["job"].clone())?)
    }
    pub fn save(&self, path: &Path) -> Result<()> {
        let job = serde_json::to_value(self)?;
        save(path, &json!({"schema":1,"job":job,"sha256":seal(&job)?}))
    }
}

pub fn replay(path: &Path, output: &Path) -> Result<()> {
    let mut job = Replay::load(path)?;
    job.options.resolve()?;
    let local = Local::open(&job.manifest)?;
    ensure!(
        job.executable_sha256 == digest(&std::env::current_exe()?)?
            && job.inputs_sha256 == local.hashes()?,
        "stale replay inputs or executable"
    );
    let refs = job.options.references()?;
    let protected: Vec<_> = refs
        .iter()
        .map(|p| ("reference", Some(p.as_path())))
        .collect();
    let guard =
        || mintx_io::paths::validate_paths(&protected, &[], Some(("replay output", output)));
    absolute(output)?;
    guard()?;
    stage(output, |dir| {
        let root = dir.join("sample");
        job.options.execute(&local, &root, false, Some(&job))?;
        let held = same_file::Handle::from_path(&root)?;
        let sample = Sample::open(&root)?;
        local.inputs.verify()?;
        ensure!(
            sample.summary["provenance"] == job.provenance,
            "replay file identities changed"
        );
        guard()?;
        Ok(Some((root, held)))
    })
}
