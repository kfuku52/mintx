//! Resolve public run accessions before handing real paths to the assembler.
//! As in amalgkit, a stable, locked partial survives interruptions. Only
//! mirrors of the same size and digest can contribute to that file.
use std::{
    env, fs,
    fs::{File, OpenOptions},
    io::{self, Read, Write},
    path::{Path, PathBuf},
    process::{Command, Stdio},
    thread,
    time::Duration,
};

use anyhow::{bail, ensure, Context, Result};
use clap::Args;
use mintx_v3::representatives::GeneticCode;
use serde_json::Value;

mod taxonomy;

pub struct Resolved {
    pub path: PathBuf,
    /// Nuclear code from a public run only. Local inputs have no inferred code.
    pub genetic_code: Option<GeneticCode>,
}

impl Resolved {
    fn local(path: PathBuf) -> Self {
        Self {
            path,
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

fn accession(path: &Path) -> Option<String> {
    let name = path.to_str()?.to_ascii_uppercase();
    let (prefix, number) = name.split_at_checked(3)?;
    (matches!(prefix, "SRR" | "DRR" | "ERR")
        && !number.is_empty()
        && number.bytes().all(|b| b.is_ascii_digit()))
    .then_some(name)
}

impl Download {
    pub fn resolve_short(
        &self,
        input: PathBuf,
        right: Option<&Path>,
        interleaved: bool,
        trim_quality: bool,
    ) -> Result<PathBuf> {
        Ok(self
            .resolve_short_with_code(input, right, interleaved, trim_quality)?
            .path)
    }

    pub fn resolve_short_with_code(
        &self,
        input: PathBuf,
        right: Option<&Path>,
        interleaved: bool,
        trim_quality: bool,
    ) -> Result<Resolved> {
        if accession(&input).is_some() && !input.is_file() {
            ensure!(
                right.is_none() && !interleaved,
                "SRA runs include their own layout, omit -2 and --interleaved"
            );
            ensure!(
                !self.sra_lite || !trim_quality,
                "--trim-quality needs per-base qualities, unavailable in SRA Lite"
            );
        }
        self.resolve_with_code(input)
    }

    pub fn resolve(&self, input: PathBuf) -> Result<PathBuf> {
        Ok(self.resolve_with_code(input)?.path)
    }

    pub fn resolve_with_code(&self, input: PathBuf) -> Result<Resolved> {
        let Some(run) = accession(&input) else {
            return Ok(Resolved::local(input));
        };
        if input.is_file() {
            return Ok(Resolved::local(input));
        }
        if self.sra_cache.is_none() && input.is_dir() {
            // Accept the directory layout produced by prefetch.
            let archive = input.join(format!("{run}.{}", self.extension()));
            ensure!(
                archive.is_file(),
                "missing {} in local run directory",
                archive.display()
            );
            return Ok(Resolved::local(archive));
        }
        mintx_io::reads::check_vdb()?;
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
        self.fetch(&root, &run)
            .with_context(|| format!("could not obtain {run} in {}", root.display()))
    }

    fn extension(&self) -> &'static str {
        if self.sra_lite {
            "sralite"
        } else {
            "sra"
        }
    }

    fn fetch(&self, root: &Path, run: &str) -> Result<Resolved> {
        fs::create_dir_all(root)?;
        let dir = root.join(run);
        let mut builder = fs::DirBuilder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            builder.mode(0o700);
        }
        if let Err(e) = builder.create(&dir) {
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
        let lock_path = dir.join(".lock");
        regular_size(&lock_path)?;
        let lock = OpenOptions::new()
            .append(true)
            .create(true)
            .open(lock_path)?;
        lock.try_lock().with_context(|| {
            format!("cannot lock cache for {run}, check for a concurrent download")
        })?;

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
                        genetic_code: taxonomy::genetic_code(&dir, run, false),
                    });
                }
            }
            eprintln!("mintx: cached {name} failed verification, downloading again");
        }
        let archive = locate(run, self.sra_lite)?;
        // A crash after the payload rename but before writing the marker is recoverable.
        if !archive.matches(&path)? {
            let partial = dir.join(format!(".{name}.{}-{}.part", archive.size, archive.md5));
            archive.download(&partial, &name)?;
            fs::rename(&partial, &path)?;
        }
        let mut tmp = tempfile::NamedTempFile::new_in(&dir)?;
        writeln!(tmp, "{} {}", archive.size, archive.md5)?;
        tmp.persist(marker)?;
        Ok(Resolved {
            path,
            genetic_code: taxonomy::genetic_code(&dir, run, true),
        })
    }
}

// Never append through links left in a cache or open a pipe as an archive.
fn regular_size(path: &Path) -> Result<Option<u64>> {
    let meta = match path.symlink_metadata() {
        Ok(m) => m,
        Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(e.into()),
    };
    ensure!(
        meta.is_file(),
        "not a regular cache file: {}",
        path.display()
    );
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        ensure!(meta.nlink() == 1, "linked cache file: {}", path.display());
    }
    Ok(Some(meta.len()))
}

fn digest(path: &Path) -> Result<String> {
    let mut md5 = md5::Context::new();
    io::copy(&mut File::open(path)?, &mut md5)?;
    Ok(format!("{:x}", md5.finalize()))
}

fn curl() -> Command {
    let mut cmd = Command::new("curl");
    cmd.args([
        "-q",
        "--globoff",
        "--fail",
        "--silent",
        "--show-error",
        "--proto",
        "=https",
        "--connect-timeout",
        "20",
        "--speed-limit",
        "1",
        "--speed-time",
        "60",
    ]);
    cmd
}

fn locate(run: &str, lite: bool) -> Result<Archive> {
    let url = format!("https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc={run}&accept-alternate-locations=yes&includeall=yes");
    let output = curl()
        .args([
            "--retry",
            "3",
            "--max-time",
            "60",
            "--max-filesize",
            "4194304",
        ])
        .arg(url)
        .output()
        .context("run curl to locate the SRA archive")?;
    ensure!(
        output.status.success(),
        "NCBI lookup failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    Archive::parse(
        &serde_json::from_slice(&output.stdout).context("invalid NCBI response")?,
        run,
        lite,
    )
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
                    && f["noqual"].as_bool().unwrap_or(false) == lite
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
        let md5 = file["md5"]
            .as_str()
            .filter(|s| s.len() == 32 && s.bytes().all(|b| b.is_ascii_hexdigit()))
            .context("missing or invalid SRA checksum")?
            .to_ascii_lowercase();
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
        Ok(regular_size(path)? == Some(self.size) && digest(path)? == self.md5)
    }

    fn download(&self, path: &Path, name: &str) -> Result<()> {
        for attempt in 0..4 {
            let mut offset = regular_size(path)?.unwrap_or(0);
            if offset >= self.size {
                if self.matches(path)? {
                    return Ok(());
                }
                eprintln!("mintx: discarding invalid partial {name}");
                fs::remove_file(path)?;
                offset = 0;
            }
            if attempt > 0 {
                thread::sleep(Duration::from_secs(1 << (attempt - 1)));
            }
            eprintln!(
                "mintx: fetching {name} from byte {offset}/{} (attempt {}/4)",
                self.size,
                attempt + 1
            );
            let mut file = OpenOptions::new().append(true).create(true).open(path)?;
            // curl checks the HTTP range before forwarding bytes. Only this
            // process writes the file, so an orphaned curl cannot race a restart.
            let mut child = curl()
                .args(["--max-time", "86400", "--continue-at", &offset.to_string()])
                .arg(&self.urls[attempt % self.urls.len()])
                .stdout(Stdio::piped())
                .spawn()
                .context("start curl for SRA download")?;
            let copied = io::copy(
                &mut child.stdout.take().unwrap().take(self.size - offset + 1),
                &mut file,
            );
            let status = child.wait()?;
            copied?;
            let len = file.metadata()?.len();
            if len >= self.size {
                if self.matches(path)? {
                    file.sync_all()?;
                    return Ok(());
                }
                eprintln!("mintx: size or MD5 mismatch for {name}, restarting");
                drop(file);
                fs::remove_file(path)?;
            } else if offset > 0 && matches!(status.code(), Some(33 | 36)) {
                eprintln!("mintx: server refused resume, restarting {name}");
                drop(file);
                fs::remove_file(path)?;
            } else {
                eprintln!(
                    "mintx: incomplete {name} ({len}/{} bytes, {status})",
                    self.size
                );
            }
        }
        bail!("could not verify {name} after four attempts. Rerun to resume any retained partial download")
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
                {"payRequired":true,"link":"https://storage.googleapis.com/file"},
                {"link":"https://sra.ncbi.nlm.nih.gov/file"}
            ]
        }]}]});
        assert!(Archive::parse(&response, "ERR123", false).is_err());
        assert!(Archive::parse(&response, "ERR124", true).is_err());
        let archive = Archive::parse(&response, "ERR123", true).unwrap();
        assert_eq!(archive.urls, ["https://sra.ncbi.nlm.nih.gov/file"]);
        response["result"][0]["files"][0]["md5"] = serde_json::json!("bad");
        assert!(Archive::parse(&response, "ERR123", true).is_err());
    }
}
