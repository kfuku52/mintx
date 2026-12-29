use super::*;
use same_file::Handle;
use sha2::{Digest, Sha256};
use std::io::{BufReader, BufWriter};

pub fn absolute(path: &Path) -> Result<PathBuf> {
    crate::sample::require_local(path)?;
    let s = path.to_str().context("expected UTF-8 path")?;
    ensure!(
        !s.trim().is_empty() && s != "-" && !s.contains("://") && !s.contains(char::is_control),
        "expected local path"
    );
    Ok(std::env::current_dir()?.join(path))
}

pub fn input(path: &Path) -> Result<PathBuf> {
    let path = absolute(path)?;
    ensure!(path.is_file(), "expected regular file {}", path.display());
    Ok(path)
}

pub fn digest(path: &Path) -> Result<String> {
    crate::db::fingerprint(&input(path)?)
}

pub fn seal(v: &impl Serialize) -> Result<String> {
    Ok(format!("{:x}", Sha256::digest(serde_json::to_vec(v)?)))
}

pub fn read_json<T: serde::de::DeserializeOwned>(path: &Path) -> Result<T> {
    serde_json::from_reader(BufReader::new(File::open(input(path)?)?))
        .with_context(|| format!("invalid JSON {}", path.display()))
}

pub fn save(path: &Path, value: &impl Serialize) -> Result<()> {
    write_file(path, None, |f| {
        let mut out = BufWriter::new(f);
        serde_json::to_writer_pretty(&mut out, value)?;
        Ok(out.flush()?)
    })
}

pub fn writer(path: &Path) -> Result<BufWriter<File>> {
    Ok(BufWriter::new(File::create_new(path)?))
}

// Only replace an entry tracked before writing. A moved temporary file
// no longer owns its old name, including on the error path.
pub fn write_file(
    path: &Path,
    old: Option<&crate::sample::state::Inputs>,
    write: impl FnOnce(&mut File) -> Result<()>,
) -> Result<()> {
    let mut tmp = tempfile::Builder::new()
        .disable_cleanup(true)
        .tempfile_in(path.parent().context("invalid destination")?)?;
    let ready = write(tmp.as_file_mut());
    ensure!(
        tmp.path().symlink_metadata()?.is_file()
            && Handle::from_path(tmp.path())? == Handle::from_file(tmp.as_file().try_clone()?)?,
        "temporary output was replaced"
    );
    tmp.disable_cleanup(false);
    ready?;
    if let Some(old) = old {
        ensure!(
            path.symlink_metadata()?.is_file(),
            "report destination changed"
        );
        old.verify()?;
        tmp.persist(path)?;
    } else {
        tmp.persist_noclobber(path)?;
    }
    Ok(())
}

fn install_directory(from: &Path, to: &Path) -> Result<()> {
    #[cfg(any(target_os = "linux", target_os = "macos"))]
    {
        use rustix::fs::{renameat_with, RenameFlags, CWD};
        renameat_with(CWD, from, CWD, to, RenameFlags::NOREPLACE)?;
        Ok(())
    }
    #[cfg(windows)]
    {
        use std::os::windows::ffi::OsStrExt;
        let wide = |p: &Path| p.as_os_str().encode_wide().chain([0]).collect::<Vec<_>>();
        let (from, to) = (wide(from), wide(to));
        // SAFETY: both terminated strings live through the call. MoveFileW
        // fails when a destination exists, including an empty directory.
        if unsafe { windows_sys::Win32::Storage::FileSystem::MoveFileW(from.as_ptr(), to.as_ptr()) }
            == 0
        {
            return Err(std::io::Error::last_os_error().into());
        }
        Ok(())
    }
    #[cfg(not(any(target_os = "linux", target_os = "macos", windows)))]
    anyhow::bail!(
        "exclusive directory rename unavailable: {} -> {}",
        from.display(),
        to.display()
    )
}

pub fn publish(path: &Path, write: impl FnOnce(&Path) -> Result<()>) -> Result<()> {
    stage(path, |dir| {
        write(dir)?;
        Ok(None)
    })
}

// Replay builds a normal sample in a new child directory. Only move
// that child after checking its complete provenance and directory identity.
pub fn stage(
    path: &Path,
    prepare: impl FnOnce(&Path) -> Result<Option<(PathBuf, Handle)>>,
) -> Result<()> {
    let path = absolute(path)?;
    let absent = || mintx_io::paths::require_absent("output", &path);
    absent()?;
    let tmp = tempfile::Builder::new()
        .prefix(".mintx-in-progress-")
        .disable_cleanup(true)
        .tempdir_in(path.parent().context("invalid output")?)?;
    let held = Handle::from_path(tmp.path())?;
    let verify = |dir: &Path, expected: &Handle| -> Result<()> {
        ensure!(
            dir.symlink_metadata()?.is_dir() && Handle::from_path(dir)? == *expected,
            "workflow staging directory was replaced"
        );
        Ok(())
    };
    let result = prepare(tmp.path()).and_then(|child| {
        absent()?;
        verify(tmp.path(), &held)?;
        let (from, expected) = match &child {
            Some((dir, owner)) => {
                ensure!(dir.parent() == Some(tmp.path()), "invalid staged sample");
                verify(dir, owner)?;
                (dir.as_path(), owner)
            }
            None => (tmp.path(), &held),
        };
        install_directory(from, &path)?;
        verify(&path, expected)
    });
    if verify(tmp.path(), &held).is_ok() {
        // A failed writer may have encountered someone else's file.
        // Never recursively delete an unverified inventory.
        let _ = fs::remove_dir(tmp.path());
    }
    result
}

// Pin the actual writers before handing their files to later stages.
// Compare the on-disk content with bytes hashed by each writer and retain
// the identity through publication, even across subsequent fit passes.
pub fn produce<T>(
    pins: &mut crate::sample::state::Inputs,
    files: &[&Path],
    run: impl FnOnce() -> Result<T>,
) -> Result<T> {
    let ((result, actual), expected) =
        mintx_io::output::with_tracked_outputs(files.iter().map(|p| p.to_path_buf()), || {
            let result = run()?;
            let mut hashes = Vec::new();
            for &file in files {
                pins.add(file)?;
                hashes.push(digest(file)?);
            }
            Ok((result, hashes))
        })?;
    ensure!(
        actual == expected,
        "workflow product changed during writing"
    );
    Ok(result)
}

pub fn lines(path: &Path) -> Result<impl Iterator<Item = std::io::Result<String>>> {
    Ok(mintx_io::open_text(&input(path)?)?.lines())
}

pub fn fields(line: &str, n: usize) -> Result<Vec<&str>> {
    let mut row = Vec::with_capacity(n);
    row.extend(line.split('\t'));
    ensure!(
        row.len() == n && row.iter().all(|v| !v.contains(char::is_control)),
        "expected {n} TSV columns"
    );
    Ok(row)
}

pub struct Table {
    input: Box<dyn BufRead>,
    line: String,
    width: usize,
}

impl Table {
    pub fn open(path: &Path, header: &str) -> Result<Self> {
        let mut rows = Self {
            input: mintx_io::open_text(&input(path)?)?,
            line: String::new(),
            width: header.split('\t').count(),
        };
        ensure!(
            rows.read_line()? == Some(header),
            "invalid header in {}",
            path.display()
        );
        Ok(rows)
    }

    fn read_line(&mut self) -> Result<Option<&str>> {
        self.line.clear();
        if self.input.read_line(&mut self.line)? == 0 {
            return Ok(None);
        }
        // Match BufRead::lines, including a bare CR at EOF.
        if self.line.ends_with('\n') {
            self.line.pop();
            if self.line.ends_with('\r') {
                self.line.pop();
            }
        }
        Ok(Some(&self.line))
    }

    pub fn next_row(&mut self) -> Result<Option<Vec<&str>>> {
        let width = self.width;
        self.read_line()?
            .map(|line| fields(line, width))
            .transpose()
    }

    fn collect(mut self) -> Result<Vec<Vec<String>>> {
        let mut rows = Vec::new();
        while let Some(row) = self.next_row()? {
            rows.push(row.into_iter().map(str::to_owned).collect());
        }
        Ok(rows)
    }
}

pub fn table(path: &Path, header: &str) -> Result<Vec<Vec<String>>> {
    Table::open(path, header)?.collect()
}

pub fn number(s: &str) -> Result<f64> {
    let v = s.parse::<f64>()?;
    ensure!(
        v.is_finite() && v >= 0.,
        "invalid nonnegative quantity: {s}"
    );
    Ok(v)
}

pub fn label(s: &str) -> Result<()> {
    ensure!(
        !s.is_empty() && s.trim() == s && !s.contains(char::is_control),
        "invalid label"
    );
    Ok(())
}

pub struct Fasta {
    reader: mintx_io::Reader,
    ids: HashSet<String>,
}

impl Fasta {
    pub fn open(path: &Path) -> Result<Self> {
        Ok(Self {
            reader: mintx_io::Reader::from_path(&input(path)?)?,
            ids: HashSet::new(),
        })
    }

    pub fn next_record(&mut self) -> Result<Option<mintx_io::Record>> {
        let Some(r) = self.reader.next_record()? else {
            return Ok(None);
        };
        label(&r.id)?;
        ensure!(
            r.qual.is_none() && !r.seq.is_empty() && self.ids.insert(r.id.clone()),
            "empty, duplicate or non-FASTA record: {}",
            r.id
        );
        Ok(Some(r))
    }
}

pub fn fasta(path: &Path) -> Result<Vec<mintx_io::Record>> {
    let mut reader = Fasta::open(path)?;
    let mut records = vec![];
    while let Some(r) = reader.next_record()? {
        records.push(r);
    }
    Ok(records)
}

pub struct Sample {
    pub root: PathBuf,
    pub summary: Value,
}
impl Sample {
    pub fn open(root: &Path) -> Result<Self> {
        let root = absolute(root)?;
        let summary: Value = read_json(&root.join("summary.json"))?;
        let plan: Value = read_json(&root.join("run.json"))?;
        ensure!(
            summary["schema"] == 1
                && summary["validation"]["catalog_map"] == "matched"
                && summary["provenance"] == plan,
            "invalid finished sample"
        );
        Ok(Self { root, summary })
    }
    pub fn artifact(&self, stage: &str, file: &str) -> PathBuf {
        let name = if self.summary["provenance"]["gzip"] == true {
            format!("{file}.gz")
        } else {
            file.into()
        };
        self.root.join(stage).join(name)
    }
    pub fn path(&self, stage: &str, file: &str) -> Result<PathBuf> {
        let path = self.artifact(stage, file);
        let name = path
            .file_name()
            .and_then(|n| n.to_str())
            .context("invalid product name")?;
        ensure!(
            self.summary["stages"][stage]["outputs"][name]["sha256"] == digest(&path)?,
            "damaged sample product: {name}"
        );
        Ok(path)
    }
    pub fn long_only(&self) -> bool {
        self.summary["provenance"]["mode"] == "long"
    }
    pub fn catalog(&self) -> Result<PathBuf> {
        self.path("assembly", "full.fa")
    }
    pub fn abundance(&self) -> Result<Vec<Vec<String>>> {
        self.abundance_rows()?.collect()
    }
    pub fn abundance_rows(&self) -> Result<Table> {
        let (stage, header) = if self.long_only() {
            (
                "long-quant",
                "Name\tLength\tCPM\tNumReads\tUniqueReads\tAmbiguousReads\tOverhangReads",
            )
        } else {
            ("quant", quant::HEADER)
        };
        Table::open(&self.path(stage, "transcripts.tsv")?, header)
    }
    pub fn orfs(&self) -> Result<Table> {
        Table::open(&self.path("products","orfs.tsv")?,"transcript\tstrand\tstart\tend\tcompleteness\tgenetic_code\torf_starts\taa\tuncertainty")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn artifacts_must_match_the_writer_through_later_passes() -> Result<()> {
        let tmp = tempfile::tempdir()?;
        for name in ["0001.tsv", "100.fa", "100.report.tsv", "100.markers.tsv"] {
            let p = tmp.path().join(name);
            let mut outputs = crate::sample::state::Inputs::default();
            produce(&mut outputs, &[&p], || {
                mintx_io::output::atomic(&p, |w| Ok(w.write_all(b"original")?))
            })?;
            outputs.verify()?;
            fs::rename(&p, p.with_extension("moved"))?;
            fs::write(&p, b"replaced")?;
            assert!(outputs.verify().is_err());
            assert_eq!(fs::read(&p)?, b"replaced");
        }
        Ok(())
    }

    #[test]
    fn replaced_staging_directory_is_neither_published_nor_deleted() -> Result<()> {
        for success in [true, false] {
            let root = tempfile::tempdir()?;
            let out = root.path().join("result");
            let mut replacement = PathBuf::new();
            let result = publish(&out, |dir| {
                fs::rename(dir, root.path().join("moved"))?;
                fs::create_dir(dir)?;
                replacement = dir.join("sentinel");
                fs::write(&replacement, "keep")?;
                ensure!(success, "writer failed");
                Ok(())
            });
            assert!(result.is_err());
            assert!(!out.exists());
            assert_eq!(fs::read(replacement)?, b"keep");
        }
        Ok(())
    }

    #[test]
    fn racing_empty_destination_survives_publication() -> Result<()> {
        let root = tempfile::tempdir()?;
        let out = root.path().join("result");
        let mut held = None;
        let result = publish(&out, |dir| {
            fs::write(dir.join("output"), "data")?;
            fs::create_dir(&out)?;
            held = Some(same_file::Handle::from_path(&out)?);
            Ok(())
        });
        assert!(result.is_err());
        assert_eq!(held.unwrap(), same_file::Handle::from_path(out)?);
        Ok(())
    }
}
