//! Stage each result beside its destination. Select compression by the final
//! name and finish the stream before atomically replacing the destination.
use std::fs::{create_dir_all, File};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{ensure, Context, Result};
use flate2::{write::GzEncoder, Compression};
use tempfile::{NamedTempFile, TempPath};

pub struct Output {
    path: PathBuf,
    stream: Stream,
}

enum Stream {
    Plain(BufWriter<StagedFile>),
    Gzip(Box<BufWriter<GzEncoder<StagedFile>>>),
}

struct StagedFile {
    file: File,
    path: Option<TempPath>,
}

impl StagedFile {
    // TempPath unlinks by name on drop. Disarm it until we verify the entry.
    fn take_checked_path(&mut self) -> Result<TempPath> {
        let mut path = self.path.take().unwrap();
        path.disable_cleanup(true);
        let entry = path.symlink_metadata()?;
        ensure!(entry.is_file(), "not a regular file");
        #[cfg(unix)]
        let same = {
            use std::os::unix::fs::MetadataExt;
            let held = self.file.metadata()?;
            entry.dev() == held.dev() && entry.ino() == held.ino()
        };
        #[cfg(windows)]
        let same = {
            use same_file::Handle;
            Handle::from_file(self.file.try_clone()?)? == Handle::from_path(&path)?
        };
        #[cfg(any(unix, windows))]
        ensure!(same, "file was replaced");
        path.disable_cleanup(false);
        Ok(path)
    }
}

impl Drop for StagedFile {
    fn drop(&mut self) {
        if self.path.is_some() {
            let _ = self.take_checked_path();
        }
    }
}

impl Write for StagedFile {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.file.write(buf)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.file.flush()
    }
}

impl Output {
    pub fn new(path: &Path) -> Result<Self> {
        let dir = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        create_dir_all(dir).with_context(|| format!("creating {}", dir.display()))?;
        let (file, staged_path) = NamedTempFile::new_in(dir)?.into_parts();
        let temp = StagedFile {
            file,
            path: Some(staged_path),
        };
        let stream = if crate::is_gzip(path) {
            let encoder = GzEncoder::new(temp, Compression::fast());
            Stream::Gzip(Box::new(BufWriter::new(encoder)))
        } else {
            Stream::Plain(BufWriter::new(temp))
        };
        Ok(Self {
            path: path.to_owned(),
            stream,
        })
    }

    pub fn finish(self) -> Result<()> {
        let mut temp = match self.stream {
            Stream::Plain(writer) => writer.into_inner().map_err(|e| e.into_error())?,
            Stream::Gzip(writer) => writer.into_inner().map_err(|e| e.into_error())?.finish()?,
        };
        // Direct callers can skip preflight, and the destination may have changed.
        crate::paths::check_output("output", &self.path, &self.path)?;
        // The staging name can still change between this check and the rename.
        let staged = temp
            .take_checked_path()
            .with_context(|| format!("cannot verify staged file for {}", self.path.display()))?;
        if let Err(err) = staged.persist(&self.path) {
            // Recheck the name on drop before cleaning up a failed rename.
            temp.path = Some(err.path);
            return Err(err.error).with_context(|| format!("publishing {}", self.path.display()));
        }
        Ok(())
    }
}

impl Write for Output {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match &mut self.stream {
            Stream::Plain(w) => w.write(buf),
            Stream::Gzip(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match &mut self.stream {
            Stream::Plain(w) => w.flush(),
            Stream::Gzip(w) => w.flush(),
        }
    }
}

pub fn atomic(path: &Path, emit: impl FnOnce(&mut Output) -> Result<()>) -> Result<()> {
    let mut output = Output::new(path)?;
    emit(&mut output)?;
    output.finish()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    #[cfg(unix)]
    use std::process::Command;

    fn staged_output(path: &Path) -> Result<(Output, PathBuf)> {
        fs::write(path, "previous")?;
        let mut output = Output::new(path)?;
        output.write_all(b"current")?;
        output.flush()?;
        let staged = fs::read_dir(path.parent().unwrap())?
            .map(|e| e.unwrap().path())
            .find(|p| p != path)
            .unwrap();
        Ok((output, staged))
    }

    fn assert_rejected(output: Output, path: &Path) -> Result<()> {
        let err = output.finish().unwrap_err().to_string();
        assert!(
            err.contains("staged") && err.contains(&path.display().to_string()),
            "{err}"
        );
        assert_eq!(fs::read(path)?, b"previous");
        Ok(())
    }

    #[cfg(any(unix, windows))]
    #[test]
    fn abandoned_output_cleans_up_only_its_own_file() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("result");
        let (output, staged) = staged_output(&path)?;
        drop(output);
        assert!(!staged.try_exists()?);

        let (output, staged) = staged_output(&path)?;
        fs::rename(&staged, dir.path().join("moved"))?;
        fs::write(&staged, "another")?;
        drop(output);
        assert_eq!(fs::read(staged)?, b"another");
        assert_eq!(fs::read(path)?, b"previous");
        Ok(())
    }

    #[cfg(any(unix, windows))]
    #[test]
    fn finish_preserves_replacement_at_staging_path() -> Result<()> {
        for name in ["result", "result.gz"] {
            for replacement in ["another", ""] {
                let dir = tempfile::tempdir()?;
                let path = dir.path().join(name);
                let (output, staged) = staged_output(&path)?;
                fs::rename(&staged, dir.path().join("moved"))?;
                fs::write(&staged, replacement)?;
                assert_rejected(output, &path)?;
                assert_eq!(fs::read(&staged)?, replacement.as_bytes());
            }
        }
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn finish_preserves_links_and_fifo_at_staging_path() -> Result<()> {
        use std::os::unix::fs::{symlink, MetadataExt};

        for kind in ["symlink", "hardlink", "fifo"] {
            let dir = tempfile::tempdir()?;
            let path = dir.path().join("result");
            let (output, staged) = staged_output(&path)?;
            let moved = dir.path().join("moved");
            fs::rename(&staged, &moved)?;
            match kind {
                "symlink" => symlink(&moved, &staged)?,
                "hardlink" => fs::hard_link(&path, &staged)?,
                "fifo" => assert!(Command::new("mkfifo").arg(&staged).status()?.success()),
                _ => unreachable!(),
            }
            let before = staged.symlink_metadata()?;
            assert_rejected(output, &path)?;
            assert_eq!(staged.symlink_metadata()?.ino(), before.ino());
        }
        Ok(())
    }

    #[test]
    fn finish_rejects_missing_staging_entry() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("result");
        let (output, staged) = staged_output(&path)?;
        fs::remove_file(&staged)?;
        assert_rejected(output, &path)?;
        assert!(!staged.try_exists()?);
        Ok(())
    }

    #[test]
    fn finish_publishes_plain_and_gzip_outputs() -> Result<()> {
        use std::io::Read;

        for name in ["result", "result.gz"] {
            let dir = tempfile::tempdir()?;
            let path = dir.path().join(name);
            let (output, staged) = staged_output(&path)?;
            output.finish()?;
            let mut contents = String::new();
            crate::open_text(&path)?.read_to_string(&mut contents)?;
            assert_eq!(contents, "current");
            assert!(!staged.try_exists()?);
        }
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn finish_preserves_fifo_that_replaced_destination_during_write() -> Result<()> {
        use std::os::unix::fs::FileTypeExt;

        let dir = tempfile::tempdir()?;
        let path = dir.path().join("result.gz");
        fs::write(&path, "previous")?;
        let mut output = Output::new(&path)?;
        output.write_all(b"replacement")?;
        fs::remove_file(&path)?;
        assert!(Command::new("mkfifo").arg(&path).status()?.success());

        let err = output.finish().unwrap_err();
        assert!(err.to_string().contains("not a regular file"), "{err}");
        assert!(path.symlink_metadata()?.file_type().is_fifo());
        assert_eq!(fs::read_dir(dir.path())?.count(), 1);
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn atomic_checks_the_symlink_target_but_replaces_only_the_link() -> Result<()> {
        use std::os::unix::fs::symlink;

        let dir = tempfile::tempdir()?;
        let target = dir.path().join("target");
        let link = dir.path().join("link");
        symlink("target", &link)?;
        assert!(Command::new("mkfifo").arg(&target).status()?.success());
        assert!(atomic(&link, |_| Ok(())).is_err());
        assert!(link.is_symlink());

        fs::remove_file(&target)?;
        fs::write(&target, b"previous")?;
        atomic(&link, |out| Ok(out.write_all(b"new")?))?;
        assert!(!link.is_symlink());
        assert_eq!(fs::read(link)?, b"new");
        assert_eq!(fs::read(target)?, b"previous");
        Ok(())
    }

    #[test]
    fn gzip_finish_error_preserves_destination_and_cleans_up() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("result.gz");
        fs::write(&path, "previous")?;
        // An empty gzip stream still has to write its header and trailer.
        // Give the encoder a read-only file so those writes fail at finish.
        let temp = NamedTempFile::new_in(dir.path())?;
        let reader = fs::File::open(temp.path())?;
        let temp = StagedFile {
            file: reader,
            path: Some(temp.into_temp_path()),
        };
        let encoder = GzEncoder::new(temp, Compression::fast());
        let output = Output {
            path: path.clone(),
            stream: Stream::Gzip(Box::new(BufWriter::new(encoder))),
        };
        assert!(output.finish().is_err());
        assert_eq!(fs::read(path)?, b"previous");
        assert_eq!(fs::read_dir(dir.path())?.count(), 1);
        Ok(())
    }
}
