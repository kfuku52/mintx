//! Check the open partial, its checkpoint and the path that will be published.
use super::{Download, Partial, Prefix, Sha256};
use anyhow::{ensure, Context, Result};
use sha2::Digest;
use std::{
    fs::{self, OpenOptions},
    io::{self, Read, Seek},
    path::Path,
};

pub fn regular_size(path: &Path) -> Result<Option<u64>> {
    Ok(regular_metadata(path)?.map(|meta| meta.len()))
}

pub(crate) fn regular_metadata(path: &Path) -> Result<Option<fs::Metadata>> {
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
    Ok(Some(meta))
}

// Appending, truncating and renaming can change timestamps, but never
// authorize a change of permissions or ownership.
fn same_access(before: &fs::Metadata, now: &fs::Metadata) -> bool {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if before.uid() != now.uid() || before.gid() != now.gid() {
            return false;
        }
    }
    before.permissions() == now.permissions()
}

// Reading a payload can update atime. Our rename can also change ctime,
// but it must preserve the identity, size and modification time.
fn same_payload(before: &fs::Metadata, now: &fs::Metadata, renamed: bool) -> bool {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if before.dev() != now.dev()
            || before.ino() != now.ino()
            || (!renamed
                && (before.ctime(), before.ctime_nsec()) != (now.ctime(), now.ctime_nsec()))
        {
            return false;
        }
    }
    #[cfg(not(unix))]
    let _ = renamed;
    same_access(before, now)
        && before.len() == now.len()
        && before.modified().ok() == now.modified().ok()
}

pub(crate) fn check_unchanged(
    path: &Path,
    expected: Option<&fs::Metadata>,
    current: Option<&fs::Metadata>,
) -> Result<()> {
    let unchanged = match (expected, current) {
        (None, None) => true,
        (Some(before), Some(now)) => same_payload(before, now, false),
        _ => false,
    };
    ensure!(unchanged, "cached file changed: {}", path.display());
    Ok(())
}

pub(crate) struct Receipt {
    pub sha256: String,
    pub tag: Option<String>,
    pub metadata: fs::Metadata,
}

impl Receipt {
    pub fn installed(&self, path: &Path) -> Result<fs::Metadata> {
        regular_metadata(path)?
            .filter(|now| same_payload(&self.metadata, now, true))
            .with_context(|| format!("cached file changed: {}", path.display()))
    }
}

// Keep the cache's pre-probe snapshots until the downloader takes over
// these two paths. The callback continues checking the rest of the run.
pub(crate) struct RunGuard<'a> {
    pub partial: Option<fs::Metadata>,
    pub checkpoint: Option<fs::Metadata>,
    pub recheck: &'a dyn Fn() -> Result<()>,
}

impl<'a> Partial<'a> {
    pub(super) fn open_files(
        path: &Path,
        spec: &Download,
        limit: u64,
        guard: Option<RunGuard<'a>>,
    ) -> Result<(Self, fs::Metadata)> {
        let recheck: &dyn Fn() -> Result<()> = match &guard {
            Some(run) => run.recheck,
            None => &|| Ok(()),
        };
        recheck()?;
        let marker = path.with_extension("part.resume");
        let checkpoint = regular_metadata(&marker)?;
        let original = regular_metadata(path)?;
        if let Some(run) = guard {
            check_unchanged(path, run.partial.as_ref(), original.as_ref())?;
            check_unchanged(&marker, run.checkpoint.as_ref(), checkpoint.as_ref())?;
        }
        let mut options = OpenOptions::new();
        options
            .read(true)
            .append(true)
            .create_new(original.is_none());
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            options.mode(0o600);
        }
        let file = options.open(path)?;
        let before = file.metadata()?;
        if let Some(original) = original {
            check_unchanged(path, Some(&original), Some(&before))?;
        } else {
            ensure!(before.len() == 0, "new partial changed: {}", path.display());
        }
        let partial = Self {
            recheck,
            file,
            opened: before.clone(),
            marker,
            checkpoint,
            identity: spec.identity()?,
            digest_known: spec.md5.is_some(),
            limit,
            prefix: Prefix::default(),
        };
        Ok((partial, before))
    }

    fn check_checkpoint(&self) -> Result<()> {
        (self.recheck)()?;
        check_unchanged(
            &self.marker,
            self.checkpoint.as_ref(),
            regular_metadata(&self.marker)?.as_ref(),
        )
    }

    pub(super) fn check_snapshot(&self, path: &Path, before: &fs::Metadata) -> Result<()> {
        self.check_checkpoint()?;
        check_unchanged(path, Some(before), regular_metadata(path)?.as_ref())
    }

    pub(super) fn check_partial(&self, path: &Path, expected: Option<u64>) -> Result<fs::Metadata> {
        self.check_checkpoint()?;
        let len = self.prefix.offset;
        let written = self.file.metadata()?;
        let current = regular_metadata(path)?.context("partial size changed during download")?;
        ensure!(
            expected.is_none_or(|size| size == len) && written.len() == len && current.len() == len,
            "partial size changed during download"
        );
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            ensure!(
                written.dev() == current.dev() && written.ino() == current.ino(),
                "partial file replaced during download: {}",
                path.display()
            );
        }
        ensure!(
            same_access(&self.opened, &written) && same_access(&self.opened, &current),
            "partial permissions or ownership changed during download: {}",
            path.display()
        );
        Ok(current)
    }

    // Our own appends change the timestamps. Before switching or
    // restarting, compare the retained bytes to what we actually received.
    pub(super) fn verify_prefix(&mut self, path: &Path) -> Result<()> {
        let before = self.check_partial(path, None)?;
        if self.prefix.offset == 0 {
            return Ok(());
        }
        self.file.rewind()?;
        let mut hash = Sha256::new();
        let n = io::copy(&mut (&self.file).take(self.prefix.offset), &mut hash)?;
        ensure!(
            n == self.prefix.offset && hash.finalize() == self.prefix.hash.clone().finalize(),
            "partial changed during download: {}",
            path.display()
        );
        self.check_snapshot(path, &before)
    }

    pub(super) fn finish(mut self, path: &Path, metadata: fs::Metadata) -> Result<Receipt> {
        self.file.sync_all()?;
        // Carry the snapshot taken before verification through installation.
        let current = self.check_partial(path, None)?;
        check_unchanged(path, Some(&metadata), Some(&current))?;
        self.forget()?;
        Ok(Receipt {
            metadata,
            sha256: format!("{:x}", self.prefix.hash.finalize()),
            // A completed chunked body has a measured length even when
            // it had no declared total suitable for a partial checkpoint.
            tag: self.prefix.tag,
        })
    }
}
