use super::*;
use crate::sample::state::Inputs;
use manifest::{Local, Options, Replay};
use metadata::Selected;

#[derive(clap::Args, Debug)]
pub struct Args {
    /// Repeat for multiple local sample JSON files.
    #[arg(
        long,
        required_unless_present = "selection",
        conflicts_with = "selection"
    )]
    manifest: Vec<PathBuf>,
    /// selection.json from workflow metadata.
    #[arg(long)]
    selection: Option<PathBuf>,
    /// Opt into public resolution for selected runs without local paths.
    #[arg(long, requires = "selection")]
    sra_cache: Option<PathBuf>,
    #[command(flatten)]
    options: Options,
    /// Print one planning estimate per item without acquisition or assembly.
    #[arg(long, conflicts_with = "resume")]
    estimate_only: bool,
    /// Validate the batch and all existing sample checkpoints before reuse.
    #[arg(long)]
    resume: bool,
    #[arg(short, long, required_unless_present = "estimate_only")]
    output: Option<PathBuf>,
}

// Try named fields before falling back to an error row. Going through
// Value first would silently keep the last of two duplicate fields.
#[derive(Deserialize)]
#[serde(untagged)]
enum Entry {
    Positional(Vec<Value>),
    Named(Selected),
    Malformed(Value),
}

#[derive(Serialize)]
enum Job {
    Local(PathBuf),
    Selected(Selected),
    Invalid {
        row: Value,
        #[serde(skip)]
        error: String,
    },
}

enum Prepared {
    Manifest(Box<Local>),
    Selection(Box<Inputs>),
}
impl Job {
    fn label(&self) -> String {
        match self {
            Self::Local(p) => p.display().to_string(),
            Self::Selected(s) => s.run.clone(),
            Self::Invalid { row, .. } => row["run"].as_str().unwrap_or("invalid selection").into(),
        }
    }
    fn prepare(&self, protected: &mut Vec<PathBuf>) -> Result<Prepared> {
        match self {
            Self::Local(path) => match Local::open(path) {
                Ok(local) => {
                    protected.push(path.clone());
                    protected.extend(local.reads.iter().cloned());
                    Ok(Prepared::Manifest(Box::new(local)))
                }
                Err(e) => {
                    protected.extend(Local::declared(path));
                    Err(e)
                }
            },
            Self::Selected(s) => {
                let reads = s.left.iter().chain(&s.right);
                protected.extend(reads.clone().cloned());
                let mut inputs = Inputs::default();
                for p in reads {
                    inputs.add_read(p, &s.run)?;
                }
                Ok(Prepared::Selection(Box::new(inputs)))
            }
            Self::Invalid { row, error } => {
                for key in ["left", "right"] {
                    if let Some(path) = row[key].as_str().map(Path::new) {
                        if path.is_absolute() && absolute(path).is_ok() {
                            protected.push(path.to_owned());
                        }
                    }
                }
                anyhow::bail!("{error}")
            }
        }
    }
    fn resolve(
        &self,
        prepared: Prepared,
        dir: &Path,
        key: &str,
        cache: Option<&Path>,
        protected: &[PathBuf],
    ) -> Result<Local> {
        let (s, pinned_reads) = match (self, prepared) {
            (Self::Local(_), Prepared::Manifest(local)) => {
                local.inputs.verify()?;
                return Ok(*local);
            }
            (Self::Selected(s), Prepared::Selection(pinned)) => (s, pinned),
            _ => anyhow::bail!("invalid job preparation"),
        };
        pinned_reads.verify()?;
        let path = dir.join(format!("{key}.input.json"));
        let saved: Option<Value> = match crate::db::entry_metadata(&path)? {
            Some(meta) => {
                ensure!(meta.is_file(), "expected regular resolved manifest");
                Some(read_json(&path)?)
            }
            None => None,
        };
        let public = if s.left.is_none() {
            let cache = cache
                .context("public run requires explicit --sra-cache or local metadata paths")?;
            let pinned = saved
                .as_ref()
                .map(|v| {
                    v["runs"][0]["left"]
                        .as_str()
                        .map(Path::new)
                        .context("missing saved public path")
                })
                .transpose()?;
            Some(crate::accession::ShortDownload::workflow(
                &s.run,
                s.taxid.get(),
                cache,
                pinned,
                &path,
                protected,
                None,
            )?)
        } else {
            None
        };
        let (left, right) = match &public {
            Some(p) => (&p.reads.path, &p.reads.right),
            None => (s.left.as_ref().unwrap(), &s.right),
        };
        let expected = json!({"sample":s.run,"taxid":s.taxid,"library_type":"bulk-rna","library":s.run,
            "layout":s.layout,"runs":[{"id":s.run,"left":left,"right":right}]});
        if let Some(saved) = saved {
            ensure!(saved == expected, "stale resolved selection");
        } else {
            save(&path, &expected)?;
        }
        let local = Local::open(&path)?;
        ensure!(
            read_json::<Value>(&path)? == expected,
            "resolved manifest changed"
        );
        local.inputs.verify()?;
        pinned_reads.verify()?;
        if let Some(p) = public {
            p.recheck()?;
        }
        Ok(local)
    }
}

#[derive(Serialize, Deserialize)]
pub struct Status {
    pub key: String,
    pub source: String,
    pub estimate: Value,
    pub state: String,
    pub error: Option<String>,
    pub summary_sha256: Option<String>,
}

fn execute(
    dir: &Path,
    key: &str,
    job: (&Job, Result<Prepared>),
    options: &Options,
    cache: Option<&Path>,
    protected: &[PathBuf],
    exe: &str,
) -> Result<&'static str> {
    let (job, prepared) = job;
    let prepared = prepared?;
    let root = dir.join(key);
    let replay = dir.join(format!("{key}.replay.json"));
    let previous = if crate::db::entry_metadata(&replay)?.is_some() {
        Some(Replay::load(&replay)?)
    } else {
        None
    };
    let resume = crate::db::entry_metadata(&root)?.is_some();
    let finished = root.join("summary.json").is_file();
    ensure!(previous.is_none() || finished, "missing completed sample");
    if resume && matches!(job, Job::Selected(_)) {
        ensure!(
            dir.join(format!("{key}.input.json"))
                .symlink_metadata()?
                .is_file(),
            "missing resolved manifest"
        );
    }
    let local = job.resolve(prepared, dir, key, cache, protected)?;
    let hashes = local.hashes()?;
    if let Some(saved) = &previous {
        ensure!(
            saved.inputs_sha256 == hashes
                && saved.manifest == local.path
                && saved.options == *options
                && saved.executable_sha256 == exe,
            "stale inputs or options"
        );
    }
    options.execute(&local, &root, resume, previous.as_ref())?;
    local.inputs.verify()?;
    let sample = Sample::open(&root)?;
    let record = Replay {
        options: options.clone(),
        manifest: local.path,
        inputs_sha256: hashes,
        replay_sha256: crate::sample::replay_hashes(&sample.summary["assembly"])?,
        short_reports: sample.summary["assembly"]["runs"].clone(),
        provenance: sample.summary["provenance"].clone(),
        executable_sha256: exe.into(),
    };
    if let Some(old) = previous {
        ensure!(record == old, "stale job provenance")
    } else {
        record.save(&replay)?
    }
    Ok(if finished {
        "verified"
    } else if resume {
        "resumed"
    } else {
        "completed"
    })
}

fn guard_batch(dir: &Path, protected: &[PathBuf]) -> Result<()> {
    let inputs: Vec<_> = protected
        .iter()
        .map(|p| ("batch input", Some(p.as_path())))
        .collect();
    // Check the entire tree (including missing names) and aliases via
    // hard links to the only entries the batch can replace.
    let paths = report::OUTPUTS
        .into_iter()
        .flat_map(|name| {
            let p = dir.join(name);
            [mintx_io::paths::append_suffix(&p, ".sha256.json"), p]
        })
        .collect::<Vec<_>>();
    let files: Vec<_> = paths
        .iter()
        .map(|p| ("batch report", Some(p.as_path())))
        .collect();
    mintx_io::paths::validate_paths(&inputs, &[], Some(("batch directory", dir)))?;
    mintx_io::paths::validate_paths(&inputs, &files, None)
}

pub fn run(mut a: Args) -> Result<()> {
    a.options.resolve()?;
    let cache = a.sra_cache.as_deref().map(absolute).transpose()?;
    let mut jobs = vec![];
    if let Some(p) = &a.selection {
        let mut seen = HashSet::new();
        for entry in read_json::<Vec<Entry>>(p)? {
            jobs.push(match entry {
                Entry::Named(s) => match s.validate().and_then(|_| {
                    ensure!(seen.insert(s.run.clone()), "duplicate selected run");
                    Ok(())
                }) {
                    Ok(()) => Job::Selected(s),
                    Err(e) => Job::Invalid {
                        row: json!(s),
                        error: format!("{e:#}"),
                    },
                },
                Entry::Malformed(row) => Job::Invalid {
                    error: serde_json::from_value::<Selected>(row.clone())
                        .err()
                        .map_or_else(|| "duplicate selection field".into(), |e| e.to_string()),
                    row,
                },
                Entry::Positional(values) => Job::Invalid {
                    row: Value::Array(values),
                    error: "expected selection object".into(),
                },
            });
        }
    } else {
        let mut seen = HashSet::new();
        for p in a.manifest {
            match absolute(&p) {
                Ok(path) if seen.insert(path.canonicalize().unwrap_or_else(|_| path.clone())) => {
                    jobs.push(Job::Local(path))
                }
                Ok(path) => jobs.push(Job::Invalid {
                    row: json!({"run":path}),
                    error: "duplicate manifest".into(),
                }),
                Err(e) => jobs.push(Job::Invalid {
                    row: json!({"run":p.display().to_string()}),
                    error: format!("{e:#}"),
                }),
            }
        }
    }
    ensure!(!jobs.is_empty(), "no selected samples");
    let mut protected = a.options.references()?;
    protected.extend(a.selection);
    let mut prepared = Vec::new();
    let mut status = vec![];
    for (i, job) in jobs.iter().enumerate() {
        let ready = job.prepare(&mut protected);
        let estimate = match (&ready, job) {
            (Ok(Prepared::Manifest(l)), _) => resources::estimate(Some(l), None),
            (Ok(_), Job::Selected(s)) => resources::estimate(None, s.bases),
            (Err(e), _) => Ok(json!({"warning":format!("insufficient input: {e:#}")})),
            _ => unreachable!(),
        }
        .unwrap_or_else(|e| json!({"warning":format!("insufficient input: {e:#}")}));
        prepared.push(ready);
        let key = format!("{:04}", i + 1);
        eprintln!("estimate {key} {estimate}");
        status.push(Status {
            key,
            source: job.label(),
            estimate,
            state: "pending".into(),
            error: None,
            summary_sha256: None,
        });
    }
    if a.estimate_only {
        return Ok(());
    }
    let dir = absolute(&a.output.context("missing batch output")?)?;
    let exe = digest(&std::env::current_exe()?)?;
    let plan = json!({"schema":1,"version":env!("CARGO_PKG_VERSION"),"executable_sha256":exe,"options":a.options,"jobs":jobs,"cache":cache});
    let path = dir.join("batch.json");
    let owner = seal(&plan)?;
    guard_batch(&dir, &protected)?;
    if !a.resume {
        fs::create_dir(&dir)?;
        save(&path, &plan)?;
    }
    ensure!(
        dir.symlink_metadata()?.is_dir() && path.symlink_metadata()?.is_file(),
        "invalid batch directory"
    );
    let lock = File::open(&path)?;
    let held = same_file::Handle::from_path(&dir)?;
    let verify = || -> Result<()> {
        ensure!(
            dir.symlink_metadata()?.is_dir()
                && same_file::Handle::from_path(&dir)? == held
                && path.symlink_metadata()?.is_file()
                && same_file::Handle::from_path(&path)?
                    == same_file::Handle::from_file(lock.try_clone()?)?,
            "batch directory or plan was replaced"
        );
        guard_batch(&dir, &protected)
    };
    lock.try_lock().context("batch already in use")?;
    ensure!(
        serde_json::from_reader::<_, Value>(&lock)? == plan,
        "stale batch request or executable"
    );
    let mut failed = 0;
    for (i, job) in jobs.iter().zip(prepared).enumerate() {
        verify()?;
        let item = &mut status[i];
        match execute(
            &dir,
            &item.key,
            job,
            &a.options,
            cache.as_deref(),
            &protected,
            &exe,
        ) {
            Ok(state) => {
                item.state = state.into();
                item.summary_sha256 = Some(digest(&dir.join(&item.key).join("summary.json"))?);
            }
            Err(e) => {
                failed += 1;
                item.state = "failed".into();
                eprintln!("job {} failed: {e:#}", item.key);
                item.error = Some(format!("{e:#}"));
            }
        }
        verify()?;
        report::checkpoint(&dir, &status, Some(&owner))?;
    }
    verify()?;
    report::write(&dir, &dir, &status, &[], Some(&owner))?;
    ensure!(
        failed == 0,
        "{failed} of {} samples failed, see report.html",
        jobs.len()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reservation_excludes_nonlocal_reads_and_pins_the_consumed_manifest() -> Result<()> {
        let tmp = tempfile::tempdir()?;
        let d = tmp.path();
        let path = d.join("manifest.json");
        let put = |left: &str| {
            fs::write(
                &path,
                json!({"sample":"test","library_type":"bulk-rna",
            "taxid":1,"library":"L","layout":"SE","runs":[{"id":"r","left":left}]})
                .to_string(),
            )
        };
        let job = Job::Local(path.clone());
        for p in [
            r"\\server\share\r.fq",
            "//server/share/r.fq",
            "https://example.invalid/r.fq",
        ] {
            put(p)?;
            let mut protected = vec![];
            assert!(job.prepare(&mut protected).is_err());
            assert_eq!(protected, std::slice::from_ref(&path));
        }
        fs::write(d.join("read.fq"), "read")?;
        put("read.fq")?;
        let mut protected = vec![];
        let ready = job.prepare(&mut protected)?;
        fs::write(d.join("other.fq"), "replacement")?;
        put("other.fq")?;
        assert!(job.resolve(ready, d, "0001", None, &protected).is_err());
        Ok(())
    }
}
