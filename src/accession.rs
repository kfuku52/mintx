//! Resolve public run accessions before handing real paths to the assembler.
//! As in amalgkit, a stable, locked partial survives interruptions. Only
//! mirrors of the same size and digest can contribute to that file.
use std::{
    env, fs, io,
    path::{Path, PathBuf},
    time::Duration,
};

use anyhow::{ensure, Context, Result};
use clap::Args;
use mintx_v3::representatives::GeneticCode;
use serde_json::Value;

use crate::http::{self, digest, regular_size};

mod auto;
mod cache;
mod ddbj;
mod ena;
mod taxonomy;

pub struct Resolved {
    pub path: PathBuf,
    pub right: Option<PathBuf>,
    /// Nuclear code from a public run only. Local inputs have no inferred code.
    pub genetic_code: Option<GeneticCode>,
}

impl Resolved {
    fn local(path: PathBuf) -> Self {
        Self {
            path,
            right: None,
            genetic_code: None,
        }
    }
}

#[derive(Args, Debug)]
pub struct Download {
    /// Cache for verified public runs and resumable downloads (default $XDG_CACHE_HOME/mintx/sra or ~/.cache/mintx/sra).
    #[arg(long, value_name = "DIR", help_heading = "SRA accessions")]
    sra_cache: Option<PathBuf>,
    /// Request SRA Lite for all run accessions (simplified qualities, no fallback).
    #[arg(long, help_heading = "SRA accessions")]
    sra_lite: bool,
    // Both hybrid plans share this command. Retain their directories even
    // after the first plan has resolved and released its run lock.
    #[arg(skip)]
    protected_dirs: std::sync::Mutex<Vec<PathBuf>>,
    // Unlike output files, local inputs may be shared between selected jobs.
    #[arg(skip)]
    workflow_inputs: Vec<PathBuf>,
}

#[derive(Clone, Copy, Debug, clap::ValueEnum, PartialEq)]
pub(crate) enum ReadSource {
    Auto,
    Ena,
    Ddbj,
    Sra,
}

#[derive(Args, Debug)]
pub struct ShortDownload {
    #[command(flatten)]
    pub common: Download,
    /// Public short runs use verified caches first in auto mode, then probe and
    /// switch between ENA FASTQ.gz, DDBJ FASTQ.bz2 and SRA (requires VDB).
    /// Pin a source to disable timing probes and switching. --sra-lite forces SRA.
    #[arg(
        long,
        value_enum,
        default_value = "auto",
        requires = "left",
        help_heading = "SRA accessions"
    )]
    read_source: ReadSource,
}

fn accession(path: &Path) -> Option<String> {
    let name = path.to_str()?.to_ascii_uppercase();
    let (prefix, number) = name.split_at_checked(3)?;
    (matches!(prefix, "SRR" | "DRR" | "ERR")
        && !number.is_empty()
        && number.bytes().all(|b| b.is_ascii_digit()))
    .then_some(name)
}

struct Run<'a> {
    name: String,
    directory: Option<&'a Path>,
}

fn run_candidate(input: &Path) -> Result<Option<Run<'_>>> {
    let Some(name) = accession(input) else {
        return Ok(None);
    };
    // Distinguish an absent entry from a symlink with a missing target.
    let meta = match input.symlink_metadata() {
        Err(e) if e.kind() == io::ErrorKind::NotFound => {
            return Ok(Some(Run {
                name,
                directory: None,
            }));
        }
        Ok(meta) if meta.is_symlink() => input.metadata(),
        result => result,
    }
    .with_context(|| format!("failed to inspect local input {}", input.display()))?;
    Ok(meta.is_dir().then_some(Run {
        name,
        directory: Some(input),
    }))
}

/// Protect every eligible destination before either hybrid library transfers.
pub(crate) struct RunCache {
    root: PathBuf,
    sources: Vec<ReadSource>,
    outputs: Vec<(&'static str, PathBuf)>,
}

impl Download {
    fn check_paths(&self, dir: &Path, outputs: &[(&str, Option<&Path>)]) -> Result<()> {
        crate::validate_cache_outputs(dir, outputs)?;
        if !self.workflow_inputs.is_empty() {
            let inputs: Vec<_> = self
                .workflow_inputs
                .iter()
                .map(|p| ("batch input", Some(p.as_path())))
                .collect();
            let check = |path: &Path| {
                mintx_io::paths::validate_paths(&inputs, &[], Some(("run cache", path)))
            };
            // create_dir_all can materialize an absent input even if ".."
            // later leaves that component out of the final cache path.
            let resolved = crate::walk_directories(dir, |p| {
                if !p.try_exists()? {
                    check(p)?;
                }
                Ok(())
            })?;
            check(&resolved)?;
        }
        Ok(())
    }

    fn protect(&self, dir: PathBuf, outputs: &[(&str, Option<&Path>)]) -> Result<()> {
        self.check_paths(&dir, outputs)?;
        self.protected_dirs.lock().unwrap().push(dir);
        Ok(())
    }

    fn recheck_outputs(&self, cache: &RunCache) -> Result<()> {
        let outputs: Vec<_> = cache
            .outputs
            .iter()
            .map(|(label, path)| (*label, Some(path.as_path())))
            .collect();
        for dir in self.protected_dirs.lock().unwrap().iter() {
            self.check_paths(dir, &outputs)?;
        }
        Ok(())
    }
}

impl ReadSource {
    fn dir(self, root: &Path, run: &str) -> PathBuf {
        match self {
            Self::Ena => root.join("ena"),
            Self::Ddbj => root.join("ddbj"),
            Self::Sra => root.to_owned(),
            Self::Auto => unreachable!(),
        }
        .join(run)
    }

    fn label(self) -> &'static str {
        match self {
            Self::Ena => "ENA",
            Self::Ddbj => "DDBJ",
            Self::Sra => "SRA",
            Self::Auto => "auto",
        }
    }
}

pub(crate) enum ReadPlan {
    Local(Resolved),
    Public(String, RunCache),
}

impl ReadPlan {
    pub fn resolve(self, download: &Download) -> Result<Resolved> {
        match self {
            Self::Local(reads) => Ok(reads),
            Self::Public(run, cache) => download.resolve_run(&run, &cache),
        }
    }
}

// Keep the verified cache locked until the sample has tracked both read files.
pub(crate) struct WorkflowReads {
    pub reads: Resolved,
    cache: cache::Cache,
    evidence: crate::sample::state::Inputs,
}

impl WorkflowReads {
    pub fn recheck(&self) -> Result<()> {
        self.evidence.verify()?;
        self.cache.recheck()
    }
}

impl ShortDownload {
    /// Resolve an explicit metadata accession even when a local namesake exists.
    /// A previously published path pins its provider and must verify offline.
    pub(crate) fn workflow(
        run: &str,
        taxid: u32,
        root: &Path,
        saved: Option<&Path>,
        output: &Path,
        inputs: &[PathBuf],
    ) -> Result<WorkflowReads> {
        let download = Download {
            sra_cache: Some(root.to_owned()),
            sra_lite: false,
            protected_dirs: Default::default(),
            workflow_inputs: inputs
                .iter()
                .cloned()
                .chain(output.parent().map(Path::to_owned))
                .collect(),
        };
        let candidate = Run {
            name: accession(Path::new(run)).context("invalid public run")?,
            directory: None,
        };
        let plan = download.plan_run(candidate, ReadSource::Auto, &[("workflow", Some(output))])?;
        let left = match saved {
            Some(path) => path.to_owned(),
            None => plan.resolve(&download)?.path,
        };
        let source = [ReadSource::Ena, ReadSource::Ddbj, ReadSource::Sra]
            .into_iter()
            .find(|s| left.parent() == Some(s.dir(root, run).as_path()))
            .context("resolved path outside the selected run cache")?;
        // Even a pinned provider goes through the same path checks as a
        // fresh transfer, including SRA when the VDB runtime is unavailable.
        download.check_paths(&source.dir(root, run), &[("workflow", Some(output))])?;
        let mut cache = cache::Cache::open(root, source, run, download.extension())?;
        cache.watch_taxonomy()?;
        let dir = &cache.dir;
        let reads = match source {
            ReadSource::Ena => ena::cached(dir, run)?,
            ReadSource::Ddbj => ddbj::cached(dir, run)?,
            ReadSource::Sra => download.cached_sra(dir, run)?,
            ReadSource::Auto => unreachable!(),
        }
        .context("stale or unverified public reads")?;
        ensure!(left == reads.path, "stale resolved public path");

        // The normal assembler consumes only the genetic code. A selected
        // sample also needs the run TaxID, even if code lookup failed.
        let check_taxon = |row: &Value, optional: bool| -> Result<()> {
            ensure!(row["run_accession"] == run, "mismatched taxonomy run");
            let field = &row["tax_id"];
            if optional && (field.is_null() || field == "") {
                return Ok(());
            }
            let id = taxonomy::positive_id(field).context("invalid provider TaxID")?;
            ensure!(
                id == taxid,
                "{run} provider TaxID {id} differs from selection {taxid}"
            );
            Ok(())
        };
        // A run's taxon is independent of which provider supplied its
        // reads. Check available records even on a pinned offline retry.
        let mut evidence = crate::sample::state::Inputs::default();
        let report = ReadSource::Ena.dir(root, run).join("filereport.json");
        if let Some(size) = regular_size(&report)? {
            ensure!(size <= 64 * 1024, "oversized ENA file report");
            evidence.add(&report)?;
            let rows: Vec<Value> = serde_json::from_slice(&fs::read(report)?)?;
            ensure!(rows.len() == 1, "expected one ENA run");
            check_taxon(&rows[0], true)?;
        }
        for provider in [ReadSource::Ena, ReadSource::Ddbj, ReadSource::Sra] {
            let dir = provider.dir(root, run);
            for tax in [taxonomy::FILE, taxonomy::RUN].map(|name| dir.join(name)) {
                if let Some(size) = regular_size(&tax)? {
                    ensure!(size <= 1024, "oversized ENA taxonomy record");
                    evidence.add(&tax)?;
                    check_taxon(&serde_json::from_slice(&fs::read(tax)?)?, false)?;
                }
            }
        }
        let result = WorkflowReads {
            reads,
            cache,
            evidence,
        };
        result.recheck()?;
        Ok(result)
    }

    pub fn plan(
        &self,
        input: PathBuf,
        right: Option<PathBuf>,
        interleaved: bool,
        trim_quality: bool,
        outputs: &[(&'static str, Option<&Path>)],
    ) -> Result<ReadPlan> {
        let Some(run) = run_candidate(&input)? else {
            return Ok(ReadPlan::Local(Resolved {
                right,
                ..Resolved::local(input)
            }));
        };
        ensure!(
            right.is_none() && !interleaved,
            "public runs include their own layout, omit -2 and --interleaved"
        );
        ensure!(
            !self.common.sra_lite || !trim_quality,
            "--trim-quality needs per-base qualities, unavailable in SRA Lite"
        );
        ensure!(
            !self.common.sra_lite || matches!(self.read_source, ReadSource::Auto | ReadSource::Sra),
            "--sra-lite cannot be combined with --read-source {}",
            self.read_source.label().to_ascii_lowercase()
        );
        self.common.plan_run(run, self.read_source, outputs)
    }
}

impl Download {
    pub fn plan_long(
        &self,
        input: PathBuf,
        outputs: &[(&'static str, Option<&Path>)],
    ) -> Result<ReadPlan> {
        match run_candidate(&input)? {
            Some(run) => self.plan_run(run, ReadSource::Sra, outputs),
            None => Ok(ReadPlan::Local(Resolved::local(input))),
        }
    }

    fn plan_run(
        &self,
        candidate: Run<'_>,
        source: ReadSource,
        outputs: &[(&'static str, Option<&Path>)],
    ) -> Result<ReadPlan> {
        let run = candidate.name.as_str();
        if let (None, Some(input)) = (&self.sra_cache, candidate.directory) {
            // Accept the directory layout produced by prefetch.
            let archive = input.join(format!("{run}.{}", self.extension()));
            ensure!(
                archive.is_file(),
                "missing {} in local run directory",
                archive.display()
            );
            self.protect(input.to_owned(), outputs)?;
            return Ok(ReadPlan::Local(Resolved::local(archive)));
        }

        let sources = match source {
            ReadSource::Auto if self.sra_lite => vec![ReadSource::Sra],
            ReadSource::Auto => {
                let mut sources = vec![ReadSource::Ena, ReadSource::Ddbj];
                if mintx_io::reads::check_vdb().is_ok() {
                    sources.push(ReadSource::Sra);
                }
                sources
            }
            pinned => vec![pinned],
        };
        let root = self
            .sra_cache
            .clone()
            .or_else(|| {
                env::var_os("XDG_CACHE_HOME")
                    .filter(|s| !s.is_empty())
                    .map(PathBuf::from)
                    .or_else(|| env::home_dir().map(|p| p.join(".cache")))
                    .map(|p| p.join("mintx/sra"))
            })
            .context("set --sra-cache to a writable directory")?;
        for source in &sources {
            self.protect(source.dir(&root, run), outputs)?;
        }
        let cache = RunCache {
            root,
            sources,
            outputs: outputs
                .iter()
                .filter_map(|&(label, path)| Some((label, path?.to_owned())))
                .collect(),
        };
        Ok(ReadPlan::Public(candidate.name, cache))
    }

    fn resolve_run(&self, run: &str, cache: &RunCache) -> Result<Resolved> {
        if cache.sources == [ReadSource::Sra] {
            mintx_io::reads::check_vdb()?;
        }
        // Either transfer can introduce an output alias to either library.
        self.recheck_outputs(cache)?;
        let reads = auto::resolve(self, run, cache)
            .with_context(|| format!("could not obtain {run} in {}", cache.root.display()))?;
        self.recheck_outputs(cache)?;
        Ok(reads)
    }

    fn extension(&self) -> &'static str {
        if self.sra_lite {
            "sralite"
        } else {
            "sra"
        }
    }

    fn cached_sra(&self, dir: &Path, run: &str) -> Result<Option<Resolved>> {
        let name = format!("{run}.{}", self.extension());
        let path = dir.join(&name);
        let marker = dir.join(format!("{name}.verified"));
        if let (Some(len), Some(1..=128)) = (regular_size(&path)?, regular_size(&marker)?) {
            let saved = fs::read(&marker)?;
            let saved = String::from_utf8_lossy(&saved);
            if let Some((size, md5)) = saved.trim_end().split_once(' ') {
                if len > 0 && size.parse::<u64>() == Ok(len) && digest(&path)? == md5 {
                    eprintln!("mintx: verified cached {}", path.display());
                    return Ok(Some(Resolved {
                        path,
                        right: None,
                        genetic_code: taxonomy::cached_code(dir, run, None),
                    }));
                }
            }
            eprintln!("mintx: cached {name} failed verification, downloading again");
        }
        Ok(None)
    }
}

/// Metadata for one whole library from a single provider.
struct Offer {
    files: Vec<(String, Archive)>,
    record: Vec<u8>,
    tax_id: Option<u32>,
}

fn locate(run: &str, lite: bool, timeout: Duration) -> Result<Archive> {
    let url = format!("https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc={run}&accept-alternate-locations=yes&includeall=yes");
    let data = http::get(&url, 4 << 20, timeout).context("NCBI lookup failed")?;
    Archive::parse(
        &serde_json::from_slice(&data).context("invalid NCBI response")?,
        run,
        lite,
    )
}

fn checksum(value: &str) -> Result<String> {
    ensure!(
        value.len() == 32 && value.bytes().all(|b| b.is_ascii_hexdigit()),
        "invalid MD5"
    );
    Ok(value.to_ascii_lowercase())
}

struct Archive {
    expected: Option<(u64, String)>,
    urls: Vec<String>,
}

impl Archive {
    fn download<'a>(&'a self, name: &'a str) -> http::Download<'a> {
        http::Download {
            name,
            size: self.expected.as_ref().map(|e| e.0),
            md5: self.expected.as_ref().map(|e| e.1.as_str()),
            urls: &self.urls,
        }
    }

    fn parse(response: &Value, run: &str, lite: bool) -> Result<Self> {
        let result = &response["result"][0];
        ensure!(
            result["bundle"] == run && result["status"] == 200,
            "NCBI could not resolve {run}: {}",
            result["msg"]
        );
        let file = result["files"]
            .as_array()
            .into_iter()
            .flatten()
            .find(|f| {
                f["accession"] == run
                    && f["type"] == "sra"
                    && f.get("noqual").map_or(!lite, |noqual| noqual == lite)
            })
            .with_context(|| {
                format!(
                    "no public {} archive for {run}",
                    if lite { "SRA Lite" } else { "full-quality SRA" }
                )
            })?;
        let size = file["size"]
            .as_u64()
            .filter(|&n| n > 0 && n < u64::MAX)
            .context("missing SRA size")?;
        let md5 = checksum(file["md5"].as_str().unwrap_or_default())
            .context("missing or invalid SRA checksum")?;
        let urls: Vec<_> = file["locations"]
            .as_array()
            .into_iter()
            .flatten()
            .filter(|l| l["payRequired"] != true && l["rehydrationRequired"] != true)
            .filter_map(|l| l["link"].as_str())
            .filter(|url| {
                // Validate the entire URI before either transport sees it.
                // Invalid remote bytes must not surface as a local spawn error.
                let Some((host, _)) = url.strip_prefix("https://").and_then(|s| s.split_once('/'))
                else {
                    return false;
                };
                url.parse::<ureq::http::Uri>().is_ok()
                    && !url.contains(['#', '\\'])
                    && host
                        .bytes()
                        .all(|b| b.is_ascii_alphanumeric() || b".-".contains(&b))
                    && (host.ends_with(".ncbi.nlm.nih.gov")
                        || host.ends_with(".s3.amazonaws.com")
                        || host == "storage.googleapis.com")
            })
            .map(str::to_owned)
            .collect();
        ensure!(
            !urls.is_empty(),
            "no supported public download location for {run}"
        );
        Ok(Self {
            expected: Some((size, md5)),
            urls,
        })
    }

    fn matches(&self, path: &Path) -> Result<bool> {
        let Some((size, md5)) = &self.expected else {
            return Ok(false);
        };
        Ok(regular_size(path)? == Some(*size) && digest(path)? == *md5)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_literal_run_accessions_trigger_lookup() {
        for (arg, expected) in [
            ("SRR123", "SRR123"),
            ("err1234567", "ERR1234567"),
            ("DRR001", "DRR001"),
        ] {
            assert_eq!(accession(Path::new(arg)).as_deref(), Some(expected));
        }
        for arg in [
            "SRR",
            "SRX123",
            "SRR123.sra",
            "./SRR123",
            "SRR123/x",
            "SRR12\n",
            "SRR1?acc=DRR2",
        ] {
            assert_eq!(accession(Path::new(arg)), None);
        }
    }

    #[test]
    fn metadata_respects_quality_and_public_https_mirrors() {
        let mut response = serde_json::json!({"result":[{"bundle":"ERR123","status":200,"files":[{
            "type":"sra", "accession":"ERR123", "size":6, "noqual":true,
            "md5":"e80b5017098950fc58aad83c8c14978e",
            "locations":[
                {"link":"http://sra.ncbi.nlm.nih.gov/file"},
                {"link":"https://unrelated.example/file"},
                {"link":"https://sra.ncbi.nlm.nih.gov/file\0more"},
                {"link":"https://sra.ncbi.nlm.nih.gov/file\nmore"},
                {"link":"https://sra.ncbi.nlm.nih.gov/file name"},
                {"link":"https://sra.ncbi.nlm.nih.gov@other.ncbi.nlm.nih.gov/file"},
                {"payRequired":true,"link":"https://storage.googleapis.com/file"},
                {"link":"https://sra.ncbi.nlm.nih.gov/file"}
            ]
        }]}]});
        assert!(Archive::parse(&response, "ERR123", false).is_err());
        assert!(Archive::parse(&response, "ERR124", true).is_err());
        let archive = Archive::parse(&response, "ERR123", true).unwrap();
        assert_eq!(archive.urls, ["https://sra.ncbi.nlm.nih.gov/file"]);
        response["result"][0]["files"][0]["noqual"] = serde_json::json!("true");
        assert!(Archive::parse(&response, "ERR123", false).is_err());
        response["result"][0]["files"][0]["noqual"] = serde_json::json!(true);
        response["result"][0]["files"][0]["md5"] = serde_json::json!("bad");
        assert!(Archive::parse(&response, "ERR123", true).is_err());
    }
}
