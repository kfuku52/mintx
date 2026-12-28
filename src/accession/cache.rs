//! A run lock and the destinations it protects, from cache lookup to publication.
use std::{
    fs::{self, File, OpenOptions},
    io::{self, Write},
    path::{Path, PathBuf},
};

use anyhow::{ensure, Context, Result};

use super::{ddbj, http, regular_size, taxonomy, Archive, Offer, ReadSource};

fn private_dir(dir: &Path) -> Result<(PathBuf, fs::Metadata)> {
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
    Ok((dir.to_owned(), private_metadata(dir)?))
}

// An offline hit can skip opening a provider. The outputs already passed
// preflight against its run directory. Reserve the absent parent as a file
// to detect outputs that would create it, even through aliases or "..".
pub(super) fn prepare_output_parent(dir: &Path, outputs: &[(&str, PathBuf)]) -> Result<()> {
    if dir.try_exists()? {
        return Ok(());
    }
    for (label, path) in outputs {
        let files = [
            ("cache provider", Some(dir)),
            (*label, Some(path.as_path())),
        ];
        if let Err(e) = mintx_io::paths::validate_paths(&[], &files, None) {
            if e.is::<io::Error>() {
                return Err(e);
            }
            // Create it with the cache permissions before the output writer
            // can use its ordinary directory defaults. Never chmod old paths.
            private_dir(dir)?;
            break;
        }
    }
    Ok(())
}

fn private_metadata(dir: &Path) -> Result<fs::Metadata> {
    let meta = dir
        .symlink_metadata()
        .with_context(|| format!("failed to inspect cache directory {}", dir.display()))?;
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
    Ok(meta)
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

pub(super) struct Cache {
    pub source: ReadSource,
    pub dir: PathBuf,
    directories: Vec<(PathBuf, fs::Metadata)>,
    lock: File,
    marker: PathBuf,
    destinations: Vec<(PathBuf, Option<fs::Metadata>)>,
}

// One entry per file in the current offer. Completed files stay under the
// same metadata watch from verification through probing and installation.
pub(super) enum Progress {
    Partial(u64),
    DdbjPrefix(http::Checkpoint),
    Verified(u64),
    DdbjMate(ddbj::Mate),
}

impl Progress {
    pub fn bytes(&self) -> u64 {
        match self {
            Self::Partial(n) | Self::Verified(n) => *n,
            Self::DdbjPrefix(saved) => saved.offset,
            Self::DdbjMate(mate) => mate.len,
        }
    }

    pub fn reconcile(&mut self, sample: &http::Sample) {
        if let Self::DdbjPrefix(saved) = self {
            if saved.total != sample.total || saved.tag != sample.tag {
                // A ranking hint must never change or remove a checkpoint.
                *self = Self::Partial(0);
            }
        }
    }
}

fn ddbj_partial(dir: &Path, name: &str) -> PathBuf {
    dir.join(format!(".{name}.part"))
}

impl Cache {
    pub fn open(root: &Path, source: ReadSource, run: &str, extension: &str) -> Result<Self> {
        let dir = source.dir(root, run);
        let mut directories = Vec::new();
        if source != ReadSource::Sra {
            directories.push(private_dir(dir.parent().unwrap())?);
        }
        directories.push(private_dir(&dir)?);
        let lock = lock_run(&dir, run)?;
        let (marker, suffix) = match source {
            ReadSource::Ena => (dir.join("filereport.json"), "fastq.gz"),
            ReadSource::Ddbj => (dir.join(ddbj::MARKER), "fastq.bz2"),
            ReadSource::Sra => (dir.join(format!("{run}.{extension}.verified")), extension),
            ReadSource::Auto => unreachable!(),
        };
        let mates: &[&str] = match source {
            ReadSource::Sra => &[""],
            _ => &["", "_1", "_2"],
        };
        let mut paths = vec![marker.clone()];
        if source == ReadSource::Ddbj {
            paths.push(dir.join(ddbj::PROGRESS));
        }
        for mate in mates {
            let name = format!("{run}{mate}.{suffix}");
            paths.push(dir.join(&name));
            // DDBJ partial names are known even if the lookup fails. Include
            // them in the same preflight and mutation checks as the payloads.
            if source == ReadSource::Ddbj {
                let partial = ddbj_partial(&dir, &name);
                paths.push(partial.with_extension("part.resume"));
                paths.push(partial);
            }
        }
        // The open lock can survive changes to its permissions or ownership.
        let mut destinations = vec![(dir.join(".lock"), Some(lock.metadata()?))];
        for path in paths {
            let before = http::regular_metadata(&path)?;
            destinations.push((path, before));
        }
        Ok(Self {
            source,
            dir,
            directories,
            lock,
            marker,
            destinations,
        })
    }

    pub fn recheck(&self) -> Result<()> {
        // A moved directory can still expose the original lock and files.
        // Check each private component from the provider down, without
        // recreating missing directories or comparing mutable timestamps.
        for (path, opened) in &self.directories {
            let current = private_metadata(path)?;
            #[cfg(unix)]
            {
                use std::os::unix::fs::MetadataExt;
                ensure!(
                    opened.dev() == current.dev()
                        && opened.ino() == current.ino()
                        && opened.mode() == current.mode()
                        && opened.uid() == current.uid()
                        && opened.gid() == current.gid(),
                    "cache directory changed: {}",
                    path.display()
                );
            }
            #[cfg(not(unix))]
            ensure!(
                opened.created().ok() == current.created().ok(),
                "cache directory changed: {}",
                path.display()
            );
        }
        verify_run_lock(&self.lock, &self.dir.join(".lock"))?;
        // Detect unsafe entries even when another destination has changed.
        let current = self
            .destinations
            .iter()
            .map(|(path, _)| http::regular_metadata(path))
            .collect::<Result<Vec<_>>>()?;
        for ((path, expected), now) in self.destinations.iter().zip(&current) {
            http::check_unchanged(path, expected.as_ref(), now.as_ref())?;
        }
        Ok(())
    }

    fn destination(&mut self, path: &Path) -> &mut Option<fs::Metadata> {
        self.destinations
            .iter_mut()
            .find(|(p, _)| p == path)
            .map(|(_, snapshot)| snapshot)
            .expect("untracked cache destination")
    }

    pub fn watch_taxonomy(&mut self) -> Result<()> {
        let path = self.dir.join(taxonomy::FILE);
        let before = http::regular_metadata(&path)?;
        self.destinations.push((path, before));
        Ok(())
    }

    pub fn publish(&mut self, path: &Path, bytes: &[u8]) -> Result<()> {
        self.recheck()?;
        let mut tmp = tempfile::NamedTempFile::new_in(&self.dir)?;
        tmp.write_all(bytes)?;
        self.recheck()?;
        let before = self.destination(path);
        let installed = if before.is_some() {
            tmp.persist(path)?
        } else {
            tmp.persist_noclobber(path)?
        };
        *before = Some(installed.metadata()?);
        Ok(())
    }

    fn partial(&self, name: &str, archive: &Archive) -> PathBuf {
        match &archive.expected {
            Some((size, md5)) => self.dir.join(format!(".{name}.{size}-{md5}.part")),
            None => ddbj_partial(&self.dir, name),
        }
    }

    // Record all partials before spending time hashing completed files.
    pub fn track_progress(&mut self, offer: &Offer) -> Result<Vec<Progress>> {
        let mut progress = Vec::new();
        for (name, archive) in &offer.files {
            let path = self.partial(name, archive);
            let checkpoint = path.with_extension("part.resume");
            let partial = http::regular_metadata(&path)?;
            let len = partial.as_ref().map_or(0, fs::Metadata::len);
            let state = match &archive.expected {
                Some((size, _)) => {
                    let saved = http::regular_metadata(&checkpoint)?;
                    // A complete partial goes straight to MD5 verification.
                    // Only legacy partials may resume without a checkpoint.
                    let credit = if len == *size || (len < *size && saved.is_none()) {
                        len
                    } else {
                        archive
                            .download(name)
                            .estimated_prefix(&checkpoint, len)?
                            .map_or(0, |p| p.offset)
                    };
                    self.destinations.push((path, partial));
                    self.destinations.push((checkpoint, saved));
                    Progress::Partial(credit)
                }
                // DDBJ names were already known and recorded at open.
                None => archive
                    .download(name)
                    .estimated_prefix(&checkpoint, len)?
                    .map_or(Progress::Partial(0), Progress::DdbjPrefix),
            };
            progress.push(state);
        }
        for ((name, archive), state) in offer.files.iter().zip(&mut progress) {
            if let Some((size, _)) = &archive.expected {
                if archive.matches(&self.dir.join(name))? {
                    *state = Progress::Verified(*size);
                }
            }
        }
        self.recheck()?;
        Ok(progress)
    }

    pub fn install(&mut self, offer: &Offer, quick: bool, progress: &[Progress]) -> Result<()> {
        let mut digests = Vec::new();
        for (i, (name, archive)) in offer.files.iter().enumerate() {
            match &progress[i] {
                Progress::DdbjMate(mate) => {
                    eprintln!("mintx: reusing verified DDBJ mate {name}");
                    digests.push((name, mate.len, mate.sha256.clone()));
                    continue;
                }
                Progress::Verified(_) => continue,
                Progress::Partial(_) | Progress::DdbjPrefix(_) => {}
            }
            let path = self.dir.join(name);
            let partial = self.partial(name, archive);
            let checkpoint = partial.with_extension("part.resume");
            // The downloader now owns and checks this partial and checkpoint.
            // Keep watching every other path, including the other mate.
            self.recheck()?;
            let partial_before = self.destination(&partial).take();
            let checkpoint_before = self.destination(&checkpoint).take();
            self.destinations
                .retain(|(p, _)| p != &partial && p != &checkpoint);
            let guard = http::RunGuard {
                partial: partial_before,
                checkpoint: checkpoint_before,
                recheck: &|| self.recheck(),
            };
            let receipt = archive.download(name).fetch_read(&partial, quick, guard)?;
            // A completed transfer removed its checkpoint. Keep checking
            // that it stays absent during validation and later requests.
            self.destinations.push((checkpoint, None));
            let meta = &receipt.metadata;
            let validation = if let Some((size, _)) = &archive.expected {
                ensure!(meta.len() == *size, "partial size changed during download");
                Ok(())
            } else {
                http::check_unchanged(
                    &partial,
                    Some(meta),
                    http::regular_metadata(&partial)?.as_ref(),
                )?;
                ddbj::validate(&partial, &receipt.sha256)
            };
            self.recheck()?;
            http::check_unchanged(
                &partial,
                Some(meta),
                http::regular_metadata(&partial)?.as_ref(),
            )?;
            validation?;
            fs::rename(&partial, &path)?;
            self.destinations.push((partial, None));
            *self.destination(&path) = Some(receipt.installed(&path)?);
            if self.source == ReadSource::Ddbj {
                if i == 0 && offer.files.len() == 2 {
                    if let Some(tag) = receipt.tag {
                        let saved = (&archive.urls[0], tag, meta.len(), &receipt.sha256);
                        self.publish(&self.dir.join(ddbj::PROGRESS), &serde_json::to_vec(&saved)?)?;
                    }
                }
                digests.push((name, meta.len(), receipt.sha256));
            }
        }
        // Publish the record last, even when all payloads were already in place.
        let marker = self.marker.clone();
        if self.source == ReadSource::Ddbj {
            self.publish(&marker, &serde_json::to_vec(&digests)?)?;
            self.recheck()?;
            let progress = self.dir.join(ddbj::PROGRESS);
            let saved = self.destination(&progress);
            if saved.is_some() {
                fs::remove_file(progress)?;
                *saved = None;
            }
            Ok(())
        } else {
            self.publish(&marker, &offer.record)
        }
    }
}
