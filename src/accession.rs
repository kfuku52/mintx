//! Resolve public run accessions before handing real paths to the assembler.
//! As in amalgkit, a stable, locked partial survives interruptions. Only
//! mirrors of the same size and digest can contribute to that file.
use std::{
    env, fs,
    fs::{File, OpenOptions},
    io::{self, Write},
    path::{Path, PathBuf},
    time::Duration,
};

use anyhow::{ensure, Context, Result};
use clap::Args;
use mintx_v3::representatives::GeneticCode;
use serde_json::Value;

use crate::http::{self, digest, regular_size};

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
}

#[derive(Clone, Copy, Debug, clap::ValueEnum, PartialEq)]
pub(crate) enum ReadSource {
    Auto,
    Ena,
    Sra,
}

#[derive(Args, Debug)]
pub struct ShortDownload {
    #[command(flatten)]
    pub common: Download,
    /// Public short runs: auto uses SRA with libncbi-vdb, otherwise ENA FASTQ.gz.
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

/// Select the source and its paths once, before either hybrid library transfers.
pub(crate) struct RunCache {
    root: PathBuf,
    ena: Option<PathBuf>,
    dir: PathBuf,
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

impl ShortDownload {
    pub fn plan(
        &self,
        input: PathBuf,
        right: Option<PathBuf>,
        interleaved: bool,
        trim_quality: bool,
        outputs: &[(&str, Option<&Path>)],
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
            !self.common.sra_lite || self.read_source != ReadSource::Ena,
            "--sra-lite cannot be combined with --read-source ena"
        );
        self.common.plan_run(run, self.read_source, outputs)
    }
}

impl Download {
    pub fn plan_long(&self, input: PathBuf, outputs: &[(&str, Option<&Path>)]) -> Result<ReadPlan> {
        match run_candidate(&input)? {
            Some(run) => self.plan_run(run, ReadSource::Sra, outputs),
            None => Ok(ReadPlan::Local(Resolved::local(input))),
        }
    }

    fn plan_run(
        &self,
        candidate: Run<'_>,
        source: ReadSource,
        outputs: &[(&str, Option<&Path>)],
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
            crate::validate_cache_outputs(input, outputs)?;
            return Ok(ReadPlan::Local(Resolved::local(archive)));
        }

        // Only auto needs VDB discovery to identify the cache to protect.
        let use_ena = match source {
            ReadSource::Ena => true,
            ReadSource::Auto if !self.sra_lite => mintx_io::reads::check_vdb().is_err(),
            _ => false,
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
        let ena = use_ena.then(|| root.join("ena"));
        let dir = ena.as_ref().unwrap_or(&root).join(run);
        crate::validate_cache_outputs(&dir, outputs)?;
        Ok(ReadPlan::Public(
            candidate.name,
            RunCache { root, ena, dir },
        ))
    }

    fn resolve_run(&self, run: &str, cache: &RunCache) -> Result<Resolved> {
        if cache.ena.is_none() {
            mintx_io::reads::check_vdb()?;
        }
        fs::create_dir_all(&cache.root)?;
        if let Some(ena) = &cache.ena {
            private_dir(ena)?;
        }
        let dir = &cache.dir;
        private_dir(dir)?;
        let lock = lock_run(dir, run)?;
        if cache.ena.is_some() {
            ena::fetch(dir, run, &lock)
        } else {
            self.fetch(dir, run, &lock)
        }
        .with_context(|| format!("could not obtain {run} in {}", dir.display()))
    }

    fn extension(&self) -> &'static str {
        if self.sra_lite {
            "sralite"
        } else {
            "sra"
        }
    }

    fn fetch(&self, dir: &Path, run: &str, lock: &File) -> Result<Resolved> {
        let name = format!("{run}.{}", self.extension());
        let path = dir.join(&name);
        let marker = dir.join(format!("{name}.verified"));
        if let (Some(len), Some(1..=128)) = (regular_size(&path)?, regular_size(&marker)?) {
            let saved = fs::read(&marker)?;
            let saved = String::from_utf8_lossy(&saved);
            if let Some((size, md5)) = saved.trim_end().split_once(' ') {
                if len > 0 && size.parse::<u64>() == Ok(len) && digest(&path)? == md5 {
                    eprintln!("mintx: verified cached {}", path.display());
                    return Ok(Resolved {
                        path,
                        right: None,
                        genetic_code: taxonomy::genetic_code(dir, run, false, None),
                    });
                }
            }
            eprintln!("mintx: cached {name} failed verification, downloading again");
        }
        let archive = locate(run, self.sra_lite)?;
        let record = format!("{} {}\n", archive.size, archive.md5);
        install(dir, lock, &[(name, archive)], &marker, record.as_bytes())?;
        Ok(Resolved {
            path,
            right: None,
            genetic_code: taxonomy::genetic_code(dir, run, true, None),
        })
    }
}

fn private_dir(dir: &Path) -> Result<()> {
    let mut builder = fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        builder.mode(0o700);
    }
    if let Err(e) = builder.create(dir) {
        if e.kind() != io::ErrorKind::AlreadyExists {
            return Err(e.into());
        }
    }
    let meta = dir.symlink_metadata()?;
    ensure!(
        meta.is_dir(),
        "expected a cache directory at {}",
        dir.display()
    );
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        ensure!(
            meta.mode() & 0o077 == 0,
            "cache subdirectory must be private: {}",
            dir.display()
        );
    }
    Ok(())
}

fn lock_run(dir: &Path, run: &str) -> Result<File> {
    let lock_path = dir.join(".lock");
    regular_size(&lock_path)?;
    let lock = OpenOptions::new()
        .append(true)
        .create(true)
        .open(&lock_path)?;
    lock.try_lock()
        .with_context(|| format!("cannot lock cache for {run}, check for a concurrent download"))?;
    verify_run_lock(&lock, &lock_path)?;
    Ok(lock)
}

// The lock belongs to the open file, even if its directory entry changes.
fn verify_run_lock(lock: &File, path: &Path) -> Result<()> {
    let held = lock.metadata()?;
    let current = path
        .symlink_metadata()
        .with_context(|| format!("failed to recheck cache lock {}", path.display()))?;
    ensure!(
        held.is_file() && current.is_file(),
        "not a regular cache lock: {}",
        path.display()
    );
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        ensure!(
            held.dev() == current.dev() && held.ino() == current.ino(),
            "cache lock replaced: {}",
            path.display()
        );
        ensure!(
            held.nlink() == 1 && current.nlink() == 1,
            "linked cache lock: {}",
            path.display()
        );
    }
    Ok(())
}

fn locate(run: &str, lite: bool) -> Result<Archive> {
    let url = format!("https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc={run}&accept-alternate-locations=yes&includeall=yes");
    let data = http::get(&url, 4 << 20, Duration::from_secs(60)).context("NCBI lookup failed")?;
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
    size: u64,
    md5: String,
    urls: Vec<String>,
}

impl Archive {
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
                let Some((host, _)) = url.strip_prefix("https://").and_then(|s| s.split_once('/'))
                else {
                    return false;
                };
                host.bytes()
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
        Ok(Self { size, md5, urls })
    }

    fn matches(&self, path: &Path) -> Result<bool> {
        Ok(self.verified_metadata(path)?.is_some())
    }

    fn verified_metadata(&self, path: &Path) -> Result<Option<fs::Metadata>> {
        let Some(meta) = http::regular_metadata(path)?.filter(|meta| meta.len() == self.size)
        else {
            return Ok(None);
        };
        // A replacement during hashing must not become the installer's baseline.
        Ok((digest(path)? == self.md5).then_some(meta))
    }
}

// Reading a payload (including the digest above) can update its access time.
fn same_payload(before: &fs::Metadata, now: &fs::Metadata) -> bool {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if before.dev() != now.dev()
            || before.ino() != now.ino()
            || before.ctime() != now.ctime()
            || before.ctime_nsec() != now.ctime_nsec()
        {
            return false;
        }
    }
    before.len() == now.len() && before.modified().ok() == now.modified().ok()
}

fn check_unchanged(
    path: &Path,
    expected: Option<&fs::Metadata>,
    current: Option<&fs::Metadata>,
) -> Result<()> {
    let unchanged = match (expected, current) {
        (None, None) => true,
        (Some(before), Some(now)) => same_payload(before, now),
        _ => false,
    };
    ensure!(unchanged, "cached file changed: {}", path.display());
    Ok(())
}

fn install(
    dir: &Path,
    lock: &File,
    files: &[(String, Archive)],
    marker: &Path,
    record: &[u8],
) -> Result<()> {
    // Include missing and stale destinations before even the first digest.
    let paths: Vec<_> = files
        .iter()
        .map(|(name, _)| dir.join(name))
        .chain(std::iter::once(marker.to_owned()))
        .collect();
    let snapshot = || {
        paths
            .iter()
            .map(|path| http::regular_metadata(path))
            .collect::<Result<Vec<_>>>()
    };
    let mut expected = snapshot()?;
    let recheck = |expected: &[Option<fs::Metadata>]| -> Result<()> {
        verify_run_lock(lock, &dir.join(".lock"))?;
        let current = snapshot()?;
        for (i, path) in paths.iter().enumerate() {
            check_unchanged(path, expected[i].as_ref(), current[i].as_ref())?;
        }
        Ok(())
    };

    for (i, (name, file)) in files.iter().enumerate() {
        let path = &paths[i];
        if let Some(meta) = file.verified_metadata(path)? {
            check_unchanged(path, expected[i].as_ref(), Some(&meta))?;
            continue;
        }
        let partial = dir.join(format!(".{name}.{}-{}.part", file.size, file.md5));
        http::Download {
            name,
            size: Some(file.size),
            md5: Some(&file.md5),
            urls: &file.urls,
        }
        .fetch(&partial)?;
        recheck(&expected)?;
        fs::rename(partial, path)?;
        // Renaming the verified partial can itself change its ctime.
        let installed = http::regular_metadata(path)?
            .filter(|meta| meta.len() == file.size)
            .with_context(|| format!("cached file changed: {}", path.display()))?;
        expected[i] = Some(installed);
    }
    // Publish the record last, even when all payloads were already in place.
    let mut tmp = tempfile::NamedTempFile::new_in(dir)?;
    tmp.write_all(record)?;
    recheck(&expected)?;
    tmp.persist(marker)?;
    Ok(())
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
