use std::fs;
use std::io::ErrorKind;
use std::path::{Component, Path, PathBuf};

use anyhow::{bail, Context, Result};

pub fn append_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut name = path.as_os_str().to_owned();
    name.push(suffix);
    name.into()
}

/// Check the final directory entry itself, including dangling links and
/// paths made reachable by creating a missing parent before a "..".
pub fn require_absent(flag: &str, path: &Path) -> Result<()> {
    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let entry = resolve(parent, None)?.join(path.file_name().context("missing output name")?);
    match entry.symlink_metadata() {
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(()),
        Err(e) => Err(e).with_context(|| format!("failed to inspect {}", path.display())),
        Ok(_) => bail!(
            "default --{flag} path {} already exists. Choose a new prefix or specify --{flag} explicitly to replace it",
            path.display()
        ),
    }
}

/// Inputs may be reused. File outputs must have distinct entries and targets
/// and resolve to regular files if they exist. An optional directory published
/// as a single output must contain none of the other paths.
pub fn validate_paths(
    inputs: &[(&str, Option<&Path>)],
    outputs: &[(&str, Option<&Path>)],
    directory: Option<(&str, &Path)>,
) -> Result<()> {
    let mut seen: Vec<(&str, &Path, PathBuf)> = Vec::new();
    let mut required = Vec::new();
    for &(label, path) in inputs {
        if let Some(path) = path {
            // Inputs include caches created on demand. Creating "x/../db"
            // needs x to be a directory even though it is absent from the target.
            let mut parents = Vec::new();
            let track = path.components().any(|c| c == Component::ParentDir);
            let resolved = resolve(path, track.then_some(&mut parents))?;
            required.extend(parents.into_iter().map(|dir| (label, path, dir)));
            seen.push((label, path, resolved));
        }
    }
    let first_output = seen.len();
    for &(label, path) in outputs {
        let Some(path) = path else { continue };
        let mut parents = Vec::new();
        let resolved = resolve(path, Some(&mut parents))?;
        let name = check_output(label, path, &resolved)?;
        required.extend(parents.into_iter().map(|dir| (label, path, dir)));

        // Publishing replaces the final entry, even when it links elsewhere.
        // Compare both paths with earlier files, never with each other.
        let parent = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let entry = resolve(parent, None)?.join(name);
        let entry = (entry != resolved).then_some(entry);
        let previous = seen.len();
        for candidate in std::iter::once(resolved).chain(entry) {
            for (other_label, other, other_resolved) in &seen[..previous] {
                let same_inode = same_file(&candidate, other_resolved)?;
                if !same_inode && !paths_overlap(&candidate, other_resolved)? {
                    continue;
                }
                let relation = if same_inode
                    || candidate.components().count() == other_resolved.components().count()
                {
                    "aliases"
                } else {
                    "overlaps"
                };
                bail!(
                    "{label} path {} {relation} {other_label} {}",
                    path.display(),
                    other.display()
                );
            }
            seen.push((label, path, candidate));
        }
    }

    // Only a file at or above a required directory conflicts. Files beneath
    // it can share that directory, even when another path leaves it via "..".
    for (label, path, dir) in required {
        let depth = dir.components().count();
        for (file_label, file, resolved) in &seen[first_output..] {
            if resolved.components().count() <= depth && paths_overlap(resolved, &dir)? {
                bail!(
                    "{file_label} path {} overlaps {label} {} ({} must be a directory)",
                    file.display(),
                    path.display(),
                    dir.display()
                );
            }
        }
    }
    if let Some((label, path)) = directory {
        let resolved = resolve(path, None)?;
        for (other_label, other, other_resolved) in seen {
            if paths_overlap(&resolved, &other_resolved)? || same_file(&resolved, &other_resolved)?
            {
                bail!(
                    "{label} path {} overlaps {other_label} {}",
                    path.display(),
                    other.display()
                );
            }
        }
    }
    Ok(())
}

pub(crate) fn check_output<'a>(
    label: &str,
    path: &'a Path,
    target: &Path,
) -> Result<&'a std::ffi::OsStr> {
    // file_name() skips trailing separators and "/.". The original path
    // must end with the filename even when the target doesn't exist yet.
    let raw = path.as_os_str().as_encoded_bytes();
    let name = path
        .file_name()
        .filter(|name| raw.ends_with(name.as_encoded_bytes()))
        .with_context(|| format!("{label} path {} is a directory path", path.display()))?;
    match fs::metadata(target) {
        Ok(meta) if meta.is_file() => Ok(name),
        Ok(meta) if meta.is_dir() => bail!("{label} path {} is a directory", path.display()),
        Ok(_) => bail!("{label} path {} is not a regular file", path.display()),
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(name),
        Err(e) => {
            Err(e).with_context(|| format!("failed to inspect {label} path {}", path.display()))
        }
    }
}

// When requested, retain the required directories that ".." removes from
// the resolved path. Ordinary parents are covered by the final overlap check.
fn resolve(path: &Path, parents: Option<&mut Vec<PathBuf>>) -> Result<PathBuf> {
    resolve_absolute(&std::path::absolute(path)?, 0, parents)
        .with_context(|| format!("failed to resolve {}", path.display()))
}

fn resolve_absolute(
    path: &Path,
    links: usize,
    mut parents: Option<&mut Vec<PathBuf>>,
) -> Result<PathBuf> {
    let mut prefix = path;
    let mut resolved = loop {
        match fs::canonicalize(prefix) {
            Ok(resolved) => break resolved,
            Err(e) if e.kind() == ErrorKind::NotFound => {
                prefix = prefix.parent().context("missing root directory")?;
            }
            Err(e) => return Err(e.into()),
        }
    };

    // Creating a missing directory can make later entries reachable via "..".
    // Check them relative to the resolved prefix, following directory symlinks
    // before moving up, but keep the existing rules for the file itself.
    let mut suffix = path.strip_prefix(prefix)?.components().peekable();
    while let Some(component) = suffix.next() {
        match component {
            Component::ParentDir => {
                if let Some(dirs) = &mut parents {
                    dirs.push(resolved.clone());
                }
                resolved.pop();
            }
            Component::Normal(name) if parents.is_some() && suffix.peek().is_some() => {
                resolved.push(name);
                match fs::symlink_metadata(&resolved) {
                    Err(e) if e.kind() == ErrorKind::NotFound => {}
                    Err(e) => return Err(e.into()),
                    Ok(meta) if meta.is_dir() => {}
                    Ok(meta) if meta.is_symlink() && resolved.is_dir() => {
                        resolved = fs::canonicalize(&resolved)?;
                    }
                    Ok(_) => bail!("{} is not a directory", resolved.display()),
                }
            }
            Component::Normal(name) => {
                if let Ok(target) = fs::read_link(resolved.join(name)) {
                    if links >= 40 {
                        bail!("too many symbolic links");
                    }
                    resolved = resolve_absolute(&resolved.join(target), links + 1, None)?;
                } else {
                    resolved.push(name);
                }
            }
            _ => {}
        }
    }
    Ok(resolved)
}

/// Compare a common prefix using the filesystem's own name lookup. A private
/// probe is needed only for possible case or Unicode aliases of absent names.
fn paths_overlap(left: &Path, right: &Path) -> Result<bool> {
    if left.starts_with(right) || right.starts_with(left) {
        return Ok(true);
    }
    let mut parent = PathBuf::new();
    let mut ambiguous = Vec::new();
    for (a, b) in left.components().zip(right.components()) {
        if a != b {
            let (Component::Normal(a), Component::Normal(b)) = (a, b) else {
                return Ok(false);
            };
            let (x, y) = (a.as_encoded_bytes(), b.as_encoded_bytes());
            if x.is_ascii() && y.is_ascii() && !x.eq_ignore_ascii_case(y) {
                return Ok(false);
            }
            ambiguous.push((parent.clone(), a, b));
        }
        parent.push(a);
    }
    for (parent, a, b) in ambiguous {
        let (first, second) = (parent.join(a), parent.join(b));
        if first.try_exists()? || second.try_exists()? {
            if same_file(&first, &second)?
                || matches!((first.canonicalize(), second.canonicalize()), (Ok(x), Ok(y)) if x == y)
            {
                continue;
            }
            return Ok(false);
        }
        let ancestor = parent
            .ancestors()
            .find(|p| p.is_dir())
            .context("no existing output directory")?;
        let probe = tempfile::tempdir_in(ancestor).with_context(|| {
            format!(
                "failed to check filename equivalence in {}",
                ancestor.display()
            )
        })?;
        fs::File::create_new(probe.path().join(a))?;
        if !probe.path().join(b).try_exists()? {
            return Ok(false);
        }
    }
    Ok(true)
}

fn same_file(left: &Path, right: &Path) -> Result<bool> {
    #[cfg(unix)]
    let result = (|| {
        use std::os::unix::fs::MetadataExt;
        let a = fs::metadata(left)?;
        let b = fs::metadata(right)?;
        Ok::<_, std::io::Error>(a.dev() == b.dev() && a.ino() == b.ino())
    })();
    #[cfg(windows)]
    let result = same_file::is_same_file(left, right);
    #[cfg(not(any(unix, windows)))]
    let result = Ok::<_, std::io::Error>(false);
    match result {
        Ok(same) => Ok(same),
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(false),
        Err(e) => Err(e).with_context(|| {
            format!(
                "failed to compare {} and {}",
                left.display(),
                right.display()
            )
        }),
    }
}
