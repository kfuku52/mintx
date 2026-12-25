//! Stage each result beside its destination. Select compression by the final
//! name and finish the stream before atomically replacing the destination.
use std::fs::create_dir_all;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use flate2::{write::GzEncoder, Compression};
use tempfile::NamedTempFile;

pub struct Output {
    path: PathBuf,
    stream: Stream,
}

enum Stream {
    Plain(BufWriter<NamedTempFile>),
    Gzip(Box<BufWriter<GzEncoder<NamedTempFile>>>),
}

impl Output {
    pub fn new(path: &Path) -> Result<Self> {
        let dir = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        create_dir_all(dir).with_context(|| format!("creating {}", dir.display()))?;
        let temp = NamedTempFile::new_in(dir)?;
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
        let temp = match self.stream {
            Stream::Plain(writer) => writer.into_inner().map_err(|e| e.into_error())?,
            Stream::Gzip(writer) => writer.into_inner().map_err(|e| e.into_error())?.finish()?,
        };
        temp.persist(&self.path)
            .with_context(|| format!("publishing {}", self.path.display()))?;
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

    #[test]
    fn gzip_finish_error_preserves_destination_and_cleans_up() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("result.gz");
        fs::write(&path, "previous")?;
        // An empty gzip stream still has to write its header and trailer.
        // Give the encoder a read-only file so those writes fail at finish.
        let temp = NamedTempFile::new_in(dir.path())?;
        let reader = fs::File::open(temp.path())?;
        let temp = NamedTempFile::from_parts(reader, temp.into_temp_path());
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
