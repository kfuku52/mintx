//! Check compressed input bytes, including decoder lookahead, before
//! reusing decoded fragments from a FASTX pass with the same read limit.
use super::{validate_layout, Data, ReadLimit, Reader, Reads};
use anyhow::{ensure, Context, Result};
use sha2::{Digest, Sha256};
use std::cell::RefCell;
use std::fs::File;
use std::io::{self, Read};
use std::path::{Path, PathBuf};
use std::rc::Rc;

#[derive(Default)]
struct Fingerprint {
    digest: Sha256,
    bytes: u64,
    eof: bool,
}

struct Tracked {
    file: File,
    state: Rc<RefCell<Fingerprint>>,
}

impl Read for Tracked {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.file.read(buf)?;
        if !buf.is_empty() && Rc::strong_count(&self.state) > 1 {
            let mut state = self.state.borrow_mut();
            state.digest.update(&buf[..n]);
            state.bytes += n as u64;
            state.eof = n == 0;
        }
        Ok(n)
    }
}

/// A check for the compressed bytes read from each original gzip path.
pub struct GzipFingerprint(Vec<(PathBuf, Rc<RefCell<Fingerprint>>)>);

impl GzipFingerprint {
    /// Recheck the compressed prefix, plus EOF if previously reached.
    /// Unlimited passes require EOF. Only pass a limit if both readers
    /// use that same limit. Fall back to normal reading on any failure.
    pub fn unchanged(self, limit: Option<ReadLimit>) -> bool {
        self.0.into_iter().all(|(path, state)| {
            let Ok(state) = Rc::try_unwrap(state) else {
                return false;
            };
            let state = state.into_inner();
            if state.bytes == 0 || (!state.eof && limit.is_none()) || !path.is_file() {
                return false;
            }
            let Ok(file) = File::open(path) else {
                return false;
            };
            let mut bytes = file.take(state.bytes + u64::from(state.eof));
            let mut digest = Sha256::new();
            matches!(io::copy(&mut bytes, &mut digest), Ok(n) if n == state.bytes)
                && digest.finalize() == state.digest.finalize()
        })
    }
}

impl Reads {
    /// Like `short` for regular gzip FASTX inputs, recording a fingerprint
    /// as the decoder reads. Dropping the check stops the extra work.
    pub fn fingerprinted_gzip(
        left: &Path,
        right: Option<&Path>,
        interleaved: bool,
    ) -> Result<(Self, GzipFingerprint)> {
        validate_layout(left, right, interleaved)?;
        let mut check = GzipFingerprint(Vec::new());
        let mut open = |path: &Path| -> Result<Reader> {
            ensure!(
                crate::is_gzip(path) && path.is_file(),
                "expected regular gzip FASTX input"
            );
            let file =
                File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
            let state = Rc::new(RefCell::new(Fingerprint::default()));
            check.0.push((path.to_owned(), state.clone()));
            Ok(Reader::from_bufread(crate::gzip_input(Tracked {
                file,
                state,
            })))
        };
        let data = Data::Fastx(open(left)?, right.map(open).transpose()?, interleaved);
        Ok((Self::from_data(data), check))
    }
}
