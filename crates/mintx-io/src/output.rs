//! Stage each result beside its destination. Select compression by the final
//! name and finish the stream before publishing it.
use std::fs::{create_dir_all, File, FileType};
use std::io::{self, BufWriter, Seek, Write};
use std::path::{Path, PathBuf};
use std::time::SystemTime;

use anyhow::{ensure, Context, Result};
use flate2::{write::GzEncoder, Compression};
use sha2::{Digest, Sha256};
use tempfile::TempPath;

thread_local! {
    static NEW_OUTPUTS: std::cell::RefCell<Vec<NewOutput>> = const { std::cell::RefCell::new(Vec::new()) };
}

struct NewOutput {
    path: PathBuf,
    track: bool,
    finished: Option<(File, DestinationEntry, String)>,
}

struct Scope(usize);

impl Scope {
    fn new(paths: impl Iterator<Item = PathBuf>, track: bool) -> Self {
        NEW_OUTPUTS.with_borrow_mut(|list| {
            let start = list.len();
            list.extend(paths.map(|path| NewOutput {
                path,
                track,
                finished: None,
            }));
            Self(start)
        })
    }
}

impl Drop for Scope {
    fn drop(&mut self) {
        NEW_OUTPUTS.with_borrow_mut(|list| list.truncate(self.0));
    }
}

/// Require new entries for the listed output names on the calling thread.
/// This covers files staged late (e.g. after fitting) without reserving
/// empty files or changing the replacement policy for explicit outputs.
pub fn with_new_outputs<T>(paths: impl Iterator<Item = PathBuf>, write: impl FnOnce() -> T) -> T {
    let _scope = Scope::new(paths, false);
    write()
}

/// Keep each writer's file open through the caller's inventory and hashing.
/// All listed absolute paths must be finished once on the calling thread.
/// Return the SHA-256 of the emitted bytes in path order for comparison
/// with the inventory, including any gzip header and trailer.
pub fn with_tracked_outputs<T>(
    paths: impl Iterator<Item = PathBuf>,
    write_and_inventory: impl FnOnce() -> Result<T>,
) -> Result<(T, Vec<String>)> {
    let scope = Scope::new(paths, true);
    let result = write_and_inventory()?;
    NEW_OUTPUTS.with_borrow_mut(|list| {
        let mut digests = Vec::new();
        for output in &mut list[scope.0..] {
            let path = &output.path;
            let (_held, entry, digest) = output
                .finished
                .take()
                .with_context(|| format!("missing output writer for {}", path.display()))?;
            ensure!(
                destination_entry(path)? == Some(entry),
                "finished output changed before sealing: {}",
                path.display()
            );
            #[cfg(windows)]
            ensure!(
                same_file::Handle::from_file(_held.try_clone()?)?
                    == same_file::Handle::from_path(path)?,
                "finished output replaced before sealing: {}",
                path.display()
            );
            digests.push(digest);
        }
        Ok((result, digests))
    })
}

pub struct Output {
    path: PathBuf,
    initial_entry: Option<DestinationEntry>,
    stream: Stream,
}

#[derive(PartialEq, Eq)]
struct DestinationEntry {
    kind: FileType,
    len: u64,
    modified: SystemTime,
    #[cfg(unix)]
    device: u64,
    #[cfg(unix)]
    inode: u64,
    #[cfg(unix)]
    changed: (i64, i64),
}

fn destination_entry(path: &Path) -> Result<Option<DestinationEntry>> {
    // Publishing replaces the entry itself, including a dangling symlink.
    let context = || format!("failed to inspect output path {}", path.display());
    let meta = match path.symlink_metadata() {
        Ok(meta) => meta,
        Err(err) if err.kind() == io::ErrorKind::NotFound => return Ok(None),
        Err(err) => return Err(err).with_context(context),
    };
    Ok(Some(entry_from_metadata(meta).with_context(context)?))
}

fn entry_from_metadata(meta: std::fs::Metadata) -> io::Result<DestinationEntry> {
    #[cfg(unix)]
    use std::os::unix::fs::MetadataExt;
    Ok(DestinationEntry {
        kind: meta.file_type(),
        len: meta.len(),
        modified: meta.modified()?,
        #[cfg(unix)]
        device: meta.dev(),
        #[cfg(unix)]
        inode: meta.ino(),
        #[cfg(unix)]
        changed: (meta.ctime(), meta.ctime_nsec()),
    })
}

enum Stream {
    Plain(BufWriter<StagedFile>),
    Gzip(Box<BufWriter<GzEncoder<StagedFile>>>),
}

struct StagedFile {
    file: File,
    path: Option<TempPath>,
    written: u64,
    digest: Option<Box<Sha256>>,
}

impl StagedFile {
    fn new_in(dir: &Path) -> io::Result<Self> {
        // Append at the current end so later writes neither fill a truncation
        // gap nor overwrite an external append.
        let (file, path) = tempfile::Builder::new()
            .append(true)
            .tempfile_in(dir)?
            .into_parts();
        Ok(Self {
            file,
            path: Some(path),
            written: 0,
            digest: None,
        })
    }

    fn check_stage(&self, destination: &Path) -> Result<()> {
        #[cfg(unix)]
        use std::os::unix::fs::MetadataExt;

        let context = || {
            format!(
                "cannot verify staged file size for {}",
                destination.display()
            )
        };
        let expected = self.written;
        let position = (&self.file).stream_position().with_context(context)?;
        let metadata = self.file.metadata().with_context(context)?;
        #[cfg(unix)]
        ensure!(
            metadata.nlink() <= 1,
            "staged file for {} has multiple hard links",
            destination.display()
        );
        // After an append the cursor follows the new end, even if another
        // handle changed the size. Only net size changes are detectable.
        let actual = metadata.len();
        ensure!(
            actual == expected && position == actual,
            "staged file for {} changed size (expected {expected} bytes, found {actual}, cursor at {position})",
            destination.display()
        );
        Ok(())
    }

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

    fn publish(
        mut self,
        path: &Path,
        initial: Option<DestinationEntry>,
        current: Option<DestinationEntry>,
    ) -> Result<()> {
        // Report staging errors first because a hard link at the staging path
        // can also change the destination's ctime. Neither name is locked.
        self.check_stage(path)?;
        let staged = self
            .take_checked_path()
            .with_context(|| format!("cannot verify staged file for {}", path.display()))?;
        let changed = || format!("output path {} changed during write", path.display());
        if current != initial {
            self.path = Some(staged);
            anyhow::bail!(changed());
        }
        // Enforce absence at publication. An existing entry can still change
        // between the metadata check and replacement.
        let result = if initial.is_none() {
            staged.persist_noclobber(path)
        } else {
            staged.persist(path)
        };
        if let Err(err) = result {
            // Recheck the name on drop before cleaning up a failed publication.
            self.path = Some(err.path);
            if initial.is_none() && err.error.kind() == io::ErrorKind::AlreadyExists {
                return Err(err.error).with_context(changed);
            }
            return Err(err.error).with_context(|| format!("publishing {}", path.display()));
        }
        NEW_OUTPUTS.with_borrow_mut(|list| {
            if let Some(output) = list.iter_mut().rev().find(|o| o.track && o.path == path) {
                ensure!(
                    output.finished.is_none(),
                    "duplicate output writer for {}",
                    path.display()
                );
                let digest = self.digest.take().context("untracked output writer")?;
                output.finished = Some((
                    self.file.try_clone()?,
                    entry_from_metadata(self.file.metadata()?)?,
                    format!("{:x}", digest.finalize()),
                ));
            }
            Ok(())
        })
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
        // Count and hash only successful writes below buffering and gzip framing.
        let n = self.file.write(buf)?;
        self.written += n as u64;
        if let Some(digest) = &mut self.digest {
            digest.update(&buf[..n]);
        }
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.file.flush()
    }
}

impl Output {
    /// Stage a file beside its destination. Relative paths use the working
    /// directory at creation even if it changes before [`Self::finish`].
    pub fn new(path: &Path) -> Result<Self> {
        let require_new = NEW_OUTPUTS.with_borrow(|list| list.iter().any(|o| o.path == path));
        // Keep the original components for symlink/.. traversal, trailing
        // directory syntax and replacement of the final entry itself.
        let path = if path.is_absolute() {
            path.to_owned()
        } else {
            std::env::current_dir()
                .with_context(|| {
                    format!("getting working directory for output {}", path.display())
                })?
                .join(path)
        };
        let dir = path.parent().unwrap_or(&path);
        create_dir_all(dir).with_context(|| format!("creating {}", dir.display()))?;
        let track = NEW_OUTPUTS.with_borrow(|list| list.iter().any(|o| o.track && o.path == path));
        let initial_entry = destination_entry(&path)?;
        ensure!(
            !(require_new || track) || initial_entry.is_none(),
            "default output {} already exists",
            path.display()
        );
        let mut temp = StagedFile::new_in(dir)?;
        if track {
            temp.digest = Some(Box::default());
        }
        let stream = if crate::is_gzip(&path) {
            let encoder = GzEncoder::new(temp, Compression::fast());
            Stream::Gzip(Box::new(BufWriter::new(encoder)))
        } else {
            Stream::Plain(BufWriter::new(temp))
        };
        Ok(Self {
            path,
            initial_entry,
            stream,
        })
    }

    /// Finish and publish the staged file. On Unix, reject extra hard links
    /// to the stage. These checks are best effort and can miss changes after
    /// inspection or same-size edits without an extra link.
    pub fn finish(self) -> Result<()> {
        // Check before draining buffers and again in publish after gzip framing.
        let file = match &self.stream {
            Stream::Plain(writer) => writer.get_ref(),
            Stream::Gzip(writer) => writer.get_ref().get_ref(),
        };
        file.check_stage(&self.path)?;
        let temp = match self.stream {
            Stream::Plain(writer) => writer.into_inner().map_err(|e| e.into_error())?,
            Stream::Gzip(writer) => writer.into_inner().map_err(|e| e.into_error())?.finish()?,
        };
        // Direct callers can skip preflight, and the destination may have changed.
        crate::paths::check_output("output", &self.path, &self.path)?;
        let current = destination_entry(&self.path)?;
        temp.publish(&self.path, self.initial_entry, current)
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
    use std::process::Command;

    #[test]
    fn new_output_policy_preserves_late_entries_and_is_scoped() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("late.tsv");
        with_new_outputs(std::iter::once(path.clone()), || -> Result<()> {
            fs::write(&path, "late")?;
            assert!(Output::new(&path).is_err());
            assert_eq!(fs::read(&path)?, b"late");
            Ok(())
        })?;
        atomic(&path, |out| Ok(out.write_all(b"explicit")?))?;
        assert_eq!(fs::read(path)?, b"explicit");
        Ok(())
    }

    fn staging_path(path: &Path) -> Result<PathBuf> {
        Ok(fs::read_dir(path.parent().unwrap())?
            .map(|e| e.unwrap().path())
            .find(|p| p != path)
            .unwrap())
    }

    fn staged_output(path: &Path) -> Result<(Output, PathBuf)> {
        fs::write(path, "previous")?;
        let mut output = Output::new(path)?;
        output.write_all(b"current")?;
        output.flush()?;
        Ok((output, staging_path(path)?))
    }

    fn assert_staging_error(output: Output, path: &Path) {
        let err = output.finish().unwrap_err().to_string();
        assert!(
            err.contains("staged") && err.contains(&path.display().to_string()),
            "{err}"
        );
    }

    fn assert_rejected(output: Output, path: &Path) -> Result<()> {
        assert_staging_error(output, path);
        assert_eq!(fs::read(path)?, b"previous");
        Ok(())
    }

    fn assert_destination_changed(output: Output, path: &Path) {
        assert_changed_error(output.finish().unwrap_err(), path);
    }

    fn assert_changed_error(err: anyhow::Error, path: &Path) {
        let err = err.to_string();
        assert!(
            err.contains("changed") && err.contains(&path.display().to_string()),
            "{err}"
        );
    }

    #[test]
    fn relative_outputs_survive_a_cwd_change() -> Result<()> {
        use std::{env, io::Read};

        // Only the child running this single test may change the process cwd.
        const SECOND: &str = "MINTX_OUTPUT_TEST_SECOND_DIR";
        let args = [
            "--exact",
            "output::tests::relative_outputs_survive_a_cwd_change",
        ];
        if let Some(second) = env::var_os(SECOND) {
            assert!(env::args_os().skip(1).eq(args));
            let start = |name: &str| -> Result<Output> {
                let mut output = Output::new(Path::new(name))?;
                output.write_all(b"ours")?;
                Ok(output)
            };
            let plain = start("result")?;
            let gzip = start("sub/result.gz")?;
            let existing = start("new/../existing")?;
            let created = start("created")?;
            let edited = start("edited")?;
            fs::write("created", b"external")?;
            fs::write("edited", b"external")?;
            env::set_current_dir(second)?;
            plain.finish()?;
            gzip.finish()?;
            existing.finish()?;
            assert_destination_changed(created, Path::new("created"));
            assert_destination_changed(edited, Path::new("edited"));
            return Ok(());
        }

        let first = tempfile::tempdir()?;
        let second = tempfile::tempdir()?;
        fs::write(first.path().join("existing"), b"old")?;
        fs::write(first.path().join("edited"), b"old")?;
        fs::create_dir(second.path().join("sub"))?;
        fs::write(second.path().join("sub/result.gz"), b"keep")?;
        let child = Command::new(env::current_exe()?)
            .args(args)
            .current_dir(first.path())
            .env(SECOND, second.path())
            .output()?;
        assert!(child.status.success(), "{child:?}");
        for name in ["result", "sub/result.gz", "existing"] {
            let mut contents = String::new();
            crate::open_text(&first.path().join(name))?.read_to_string(&mut contents)?;
            assert_eq!(contents, "ours");
        }
        for name in ["created", "edited"] {
            assert_eq!(fs::read(first.path().join(name))?, b"external");
        }
        #[cfg(unix)]
        assert!(first.path().join("new").is_dir());
        assert_eq!(fs::read_dir(first.path().join("sub"))?.count(), 1);
        assert_eq!(fs::read_dir(second.path())?.count(), 1);
        assert_eq!(fs::read(second.path().join("sub/result.gz"))?, b"keep");
        Ok(())
    }

    #[test]
    fn first_writer_to_finish_keeps_the_destination() -> Result<()> {
        use std::io::Read;

        for name in ["result", "result.gz"] {
            for existing in [false, true] {
                let dir = tempfile::tempdir()?;
                let path = dir.path().join(name);
                if existing {
                    fs::write(&path, b"old")?;
                }
                let mut first = Output::new(&path)?;
                first.write_all(b"first")?;
                let mut second = Output::new(&path)?;
                second.write_all(b"second")?;
                second.finish()?;
                assert_destination_changed(first, &path);
                let mut contents = String::new();
                crate::open_text(&path)?.read_to_string(&mut contents)?;
                assert_eq!(contents, "second");
                assert_eq!(fs::read_dir(dir.path())?.count(), 1);
            }
        }
        Ok(())
    }

    fn check_late_entry(path: &Path, create: impl FnOnce() -> io::Result<()>) -> Result<()> {
        let dir = path.parent().unwrap();
        let mut temp = StagedFile::new_in(dir)?;
        temp.write_all(b"ours")?;
        // The competing entry arrives after finish's last destination lookup.
        let current = destination_entry(path)?;
        create()?;
        let err = temp.publish(path, None, current).unwrap_err();
        assert_eq!(
            err.downcast_ref::<io::Error>().unwrap().kind(),
            io::ErrorKind::AlreadyExists
        );
        assert_changed_error(err, path);
        assert_eq!(fs::read_dir(dir)?.count(), 1);
        Ok(())
    }

    #[test]
    fn publication_preserves_a_late_file() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("result");
        check_late_entry(&path, || fs::write(&path, b"theirs"))?;
        assert_eq!(fs::read(path)?, b"theirs");
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn publication_preserves_a_late_dangling_link() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("result");
        check_late_entry(&path, || std::os::unix::fs::symlink("missing", &path))?;
        assert_eq!(fs::read_link(path)?, Path::new("missing"));
        Ok(())
    }

    #[test]
    fn concurrent_writers_to_an_absent_path_have_one_winner() -> Result<()> {
        use std::{io::Read, sync::Barrier, thread};

        for name in ["result", "result.gz"] {
            let dir = tempfile::tempdir()?;
            let path = dir.path().join(name);
            let mut writers = Vec::new();
            for i in 0..10 {
                let contents = format!("writer {i}");
                let mut output = Output::new(&path)?;
                output.write_all(contents.as_bytes())?;
                output.flush()?;
                writers.push((contents, output));
            }
            let start = &Barrier::new(writers.len());
            let mut winners = Vec::new();
            thread::scope(|scope| {
                let mut handles = Vec::new();
                for (contents, output) in writers {
                    handles.push(scope.spawn(move || {
                        start.wait();
                        (contents, output.finish())
                    }));
                }
                for handle in handles {
                    let (contents, result) = handle.join().unwrap();
                    match result {
                        Ok(()) => winners.push(contents),
                        Err(err) => assert_changed_error(err, &path),
                    }
                }
            });
            let mut contents = String::new();
            crate::open_text(&path)?.read_to_string(&mut contents)?;
            assert_eq!(winners, [contents], "{name}");
            assert_eq!(fs::read_dir(dir.path())?.count(), 1);
        }
        Ok(())
    }

    #[test]
    fn finish_preserves_deletion_and_same_length_edit() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("result");
        let (output, staged) = staged_output(&path)?;
        fs::remove_file(&path)?;
        assert_destination_changed(output, &path);
        assert!(!path.try_exists()?);
        assert!(!staged.try_exists()?);

        let (output, staged) = staged_output(&path)?;
        let mut file = File::create(&path)?;
        file.write_all(b"external")?;
        file.set_modified(std::time::UNIX_EPOCH)?;
        drop(file);
        assert_destination_changed(output, &path);
        assert_eq!(fs::read(&path)?, b"external");
        assert!(!staged.try_exists()?);
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn finish_preserves_replacement_with_same_length_and_mtime() -> Result<()> {
        use std::os::unix::fs::MetadataExt;

        let dir = tempfile::tempdir()?;
        let path = dir.path().join("result");
        let (output, staged) = staged_output(&path)?;
        let original = path.metadata()?;
        let replacement = dir.path().join("replacement");
        fs::write(&replacement, b"external")?;
        File::open(&replacement)?.set_modified(original.modified()?)?;
        fs::rename(&replacement, &path)?;
        let current = path.metadata()?;
        assert_ne!(original.ino(), current.ino());
        assert_eq!(original.len(), current.len());
        assert_eq!(original.modified()?, current.modified()?);
        assert_destination_changed(output, &path);
        assert_eq!(fs::read(&path)?, b"external");
        assert!(!staged.try_exists()?);
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn finish_preserves_new_dangling_link() -> Result<()> {
        use std::os::unix::fs::symlink;

        let dir = tempfile::tempdir()?;
        let path = dir.path().join("result");
        let output = Output::new(&path)?;
        symlink("missing", &path)?;
        assert_destination_changed(output, &path);
        assert_eq!(fs::read_link(path)?, Path::new("missing"));
        assert_eq!(fs::read_dir(dir.path())?.count(), 1);
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn finish_compares_the_link_itself() -> Result<()> {
        use std::os::unix::fs::symlink;

        let dir = tempfile::tempdir()?;
        let link = dir.path().join("result");
        let target = dir.path().join("target");
        fs::write(&target, b"previous")?;
        symlink("target", &link)?;
        let mut output = Output::new(&link)?;
        output.write_all(b"first")?;
        let replacement = dir.path().join("replacement");
        symlink("target", &replacement)?;
        fs::rename(&replacement, &link)?;
        assert_destination_changed(output, &link);
        assert_eq!(fs::read_link(&link)?, Path::new("target"));
        assert_eq!(fs::read(&target)?, b"previous");
        assert_eq!(fs::read_dir(dir.path())?.count(), 2);

        // Changing only the regular target leaves the link safe to replace.
        atomic(&link, |out| {
            out.write_all(b"second")?;
            fs::write(&target, b"edited")?;
            Ok(())
        })?;
        assert!(!link.is_symlink());
        assert_eq!(fs::read(link)?, b"second");
        assert_eq!(fs::read(target)?, b"edited");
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

    #[cfg(unix)]
    fn stage_with_alias(
        path: &Path,
        alias: &Path,
        peer: Option<&Path>,
    ) -> Result<(Output, PathBuf)> {
        if let Some(peer) = peer {
            fs::create_dir(path.parent().unwrap())?;
            fs::write(path, b"previous")?;
            fs::hard_link(path, peer)?;
        }
        let mut output = Output::new(path)?;
        output.write_all(b"current")?;
        output.flush()?;
        let staged = staging_path(path)?;
        fs::hard_link(&staged, alias)?;
        Ok((output, staged))
    }

    #[cfg(unix)]
    #[test]
    fn finish_rejects_extra_hard_link_to_staged_file() -> Result<()> {
        use std::os::unix::fs::MetadataExt;

        for name in ["result", "result.gz"] {
            for existing in [false, true] {
                for edit in [false, true] {
                    let dir = tempfile::tempdir()?;
                    let path = dir.path().join("out").join(name);
                    let peer = dir.path().join("peer");
                    let alias = dir.path().join("alias");
                    let (output, staged) =
                        stage_with_alias(&path, &alias, existing.then_some(&peer))?;
                    let original = staged.metadata()?;
                    let mut prefix = fs::read(&staged)?;
                    if edit {
                        prefix[0] ^= 1;
                        File::options()
                            .write(true)
                            .open(&alias)?
                            .write_all(&prefix[..1])?;
                    }
                    assert_eq!(staged.metadata()?.len(), original.len());

                    let err = output.finish().unwrap_err().to_string();
                    assert!(
                        err.contains("hard link") && err.contains(&path.display().to_string()),
                        "{err}"
                    );
                    assert!(!staged.try_exists()?);
                    assert_eq!(alias.metadata()?.ino(), original.ino());
                    // Dropping the gzip encoder may append a trailer.
                    assert!(fs::read(&alias)?.starts_with(&prefix));
                    if existing {
                        assert_eq!(fs::read(&path)?, b"previous");
                        assert_eq!(path.metadata()?.ino(), peer.metadata()?.ino());
                    } else {
                        assert!(!path.try_exists()?);
                    }
                }
            }
        }
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn finish_replaces_hard_linked_destination_after_stage_alias_is_removed() -> Result<()> {
        use std::io::Read;

        for name in ["result", "result.gz"] {
            let dir = tempfile::tempdir()?;
            let path = dir.path().join("out").join(name);
            let peer = dir.path().join("peer");
            let alias = dir.path().join("alias");
            let (output, staged) = stage_with_alias(&path, &alias, Some(&peer))?;
            fs::remove_file(&alias)?;
            output.finish()?;

            let mut contents = String::new();
            crate::open_text(&path)?.read_to_string(&mut contents)?;
            assert_eq!(contents, "current");
            assert_eq!(fs::read(peer)?, b"previous");
            assert!(!staged.try_exists()?);
        }
        Ok(())
    }

    fn check_staged_size_change(change: impl Fn(&Path) -> io::Result<()>) -> Result<()> {
        for name in ["result", "result.gz"] {
            for buffered in [false, true] {
                let dir = tempfile::tempdir()?;
                let path = dir.path().join(name);
                let (mut output, staged) = staged_output(&path)?;
                assert!(staged.metadata()?.len() > 1);
                change(&staged)?;
                if buffered {
                    output.write_all(b"tail")?;
                }
                assert_rejected(output, &path)?;
                assert!(!staged.try_exists()?);
            }
        }
        Ok(())
    }

    #[test]
    fn finish_rejects_truncated_staging_file() -> Result<()> {
        check_staged_size_change(|path| File::options().write(true).open(path)?.set_len(1))
    }

    #[test]
    fn finish_rejects_extended_staging_file() -> Result<()> {
        check_staged_size_change(|path| {
            File::options()
                .append(true)
                .open(path)?
                .write_all(&[b'x'; 2000])
        })
    }

    fn check_continued_writes(change: impl Fn(&Path) -> io::Result<()>) -> Result<()> {
        // Enough varied bytes to reach the file even through the gzip encoder.
        let stream: Vec<_> = (0..65536_u32).flat_map(u32::to_le_bytes).collect();
        for name in ["result", "result.gz"] {
            for existing in [false, true] {
                for flush in [true, false] {
                    let dir = tempfile::tempdir()?;
                    let path = dir.path().join(name);
                    if existing {
                        fs::write(&path, b"previous")?;
                    }
                    let mut output = Output::new(&path)?;
                    output.write_all(b"current")?;
                    output.flush()?;
                    let staged = staging_path(&path)?;
                    assert!(staged.metadata()?.len() > 1);
                    change(&staged)?;
                    let changed = staged.metadata()?.len();
                    if flush {
                        output.write_all(b"tail")?;
                        output.flush()?;
                    } else {
                        output.write_all(&stream)?;
                    }
                    assert!(staged.metadata()?.len() > changed);
                    assert_staging_error(output, &path);
                    if existing {
                        assert_eq!(fs::read(&path)?, b"previous");
                    } else {
                        assert!(!path.try_exists()?);
                    }
                    assert!(!staged.try_exists()?);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn finish_rejects_truncation_after_continued_writes() -> Result<()> {
        check_continued_writes(|path| File::options().write(true).open(path)?.set_len(1))
    }

    #[test]
    fn finish_rejects_one_byte_append_after_continued_writes() -> Result<()> {
        check_continued_writes(|path| File::options().append(true).open(path)?.write_all(b"x"))
    }

    #[test]
    fn finish_publishes_repeated_writes_and_flushes() -> Result<()> {
        use std::io::Read;

        for name in ["result", "result.gz"] {
            for existing in [false, true] {
                let dir = tempfile::tempdir()?;
                let path = dir.path().join(name);
                if existing {
                    fs::write(&path, b"previous")?;
                }
                let mut output = Output::new(&path)?;
                for chunk in [b"first".as_slice(), b"second", b"third"] {
                    output.write_all(chunk)?;
                    output.flush()?;
                }
                output.write_all(b"tail")?;
                output.finish()?;
                let mut contents = Vec::new();
                crate::open_text(&path)?.read_to_end(&mut contents)?;
                assert_eq!(contents, b"firstsecondthirdtail");
                assert_eq!(fs::read_dir(dir.path())?.count(), 1);
            }
        }
        Ok(())
    }

    #[test]
    fn finish_rejects_append_before_first_flush() -> Result<()> {
        for name in ["result", "result.gz"] {
            for buffered in [false, true] {
                let dir = tempfile::tempdir()?;
                let path = dir.path().join(name);
                let mut output = Output::new(&path)?;
                if buffered {
                    output.write_all(b"tail")?;
                }
                // Draining the buffer or writing the gzip header can hide this append.
                let staged = staging_path(&path)?;
                File::options()
                    .append(true)
                    .open(&staged)?
                    .write_all(b"x")?;
                assert_staging_error(output, &path);
                assert!(!path.try_exists()?);
                assert!(!staged.try_exists()?);
            }
        }
        Ok(())
    }

    #[test]
    fn finish_publishes_empty_and_buffered_outputs() -> Result<()> {
        use std::io::Read;

        for name in ["result", "result.gz"] {
            for (prefix, tail) in [("", ""), ("current", "tail")] {
                let dir = tempfile::tempdir()?;
                let path = dir.path().join(name);
                let mut output = Output::new(&path)?;
                if !prefix.is_empty() {
                    output.write_all(prefix.as_bytes())?;
                    output.flush()?;
                }
                output.write_all(tail.as_bytes())?;
                output.finish()?;
                let mut contents = String::new();
                crate::open_text(&path)?.read_to_string(&mut contents)?;
                assert_eq!(contents, format!("{prefix}{tail}"));
                assert_eq!(fs::read_dir(dir.path())?.count(), 1);
            }
        }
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
        let mut temp = StagedFile::new_in(dir.path())?;
        temp.file = File::open(temp.path.as_ref().unwrap())?;
        let encoder = GzEncoder::new(temp, Compression::fast());
        let output = Output {
            path: path.clone(),
            initial_entry: destination_entry(&path)?,
            stream: Stream::Gzip(Box::new(BufWriter::new(encoder))),
        };
        assert!(output.finish().is_err());
        assert_eq!(fs::read(path)?, b"previous");
        assert_eq!(fs::read_dir(dir.path())?.count(), 1);
        Ok(())
    }
}
