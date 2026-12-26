use std::fs;
use std::io::ErrorKind;
use std::path::{Component, Path, PathBuf};

use anyhow::{bail, Context, Result};

pub fn append_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut name = path.as_os_str().to_owned();
    name.push(suffix);
    name.into()
}

/// Inputs may be reused. File outputs must have distinct paths and resolve to
/// regular files if they exist. An optional directory published as a single
/// output must contain none of the other paths.
pub fn validate_paths(
    inputs: &[(&str, Option<&Path>)],
    outputs: &[(&str, Option<&Path>)],
    directory: Option<(&str, &Path)>,
) -> Result<()> {
    let mut seen: Vec<(&str, &Path, PathBuf)> = Vec::new();
    for (entries, check) in [(inputs, false), (outputs, true)] {
        for &(label, path) in entries {
            let Some(path) = path else { continue };
            let resolved = resolve(path)?;
            if check {
                check_output(label, path, &resolved)?;
                for (other_label, other, other_resolved) in &seen {
                    let same_inode = same_file(&resolved, other_resolved)?;
                    if same_inode || paths_overlap(&resolved, other_resolved)? {
                        let relation = if resolved.components().count()
                            == other_resolved.components().count()
                            || same_inode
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
                }
            }
            seen.push((label, path, resolved));
        }
    }
    if let Some((label, path)) = directory {
        let resolved = resolve(path)?;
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

pub(crate) fn check_output(label: &str, path: &Path, target: &Path) -> Result<()> {
    // file_name() skips trailing separators and "/.". The original path
    // must end with the filename even when the target doesn't exist yet.
    let raw = path.as_os_str().as_encoded_bytes();
    if !path
        .file_name()
        .is_some_and(|name| raw.ends_with(name.as_encoded_bytes()))
    {
        bail!("{label} path {} is a directory path", path.display());
    }
    match fs::metadata(target) {
        Ok(meta) if meta.is_file() => Ok(()),
        Ok(meta) if meta.is_dir() => bail!("{label} path {} is a directory", path.display()),
        Ok(_) => bail!("{label} path {} is not a regular file", path.display()),
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(()),
        Err(e) => {
            Err(e).with_context(|| format!("failed to inspect {label} path {}", path.display()))
        }
    }
}

fn resolve(path: &Path) -> Result<PathBuf> {
    resolve_absolute(&std::path::absolute(path)?, 0)
        .with_context(|| format!("failed to resolve {}", path.display()))
}

fn resolve_absolute(path: &Path, links: usize) -> Result<PathBuf> {
    match fs::canonicalize(path) {
        Ok(resolved) => return Ok(resolved),
        Err(e) if e.kind() == ErrorKind::NotFound => {}
        Err(e) => return Err(e.into()),
    }
    let parent = path.parent().context("missing root directory")?;
    let mut resolved = resolve_absolute(parent, links)?;
    match path.components().next_back() {
        Some(Component::ParentDir) => {
            resolved.pop();
        }
        Some(Component::Normal(name)) => {
            // Creating a missing parent can make a later symlink reachable
            // through "..". Look it up relative to the resolved parent.
            if let Ok(target) = fs::read_link(resolved.join(name)) {
                if links >= 40 {
                    bail!("too many symbolic links");
                }
                return resolve_absolute(&resolved.join(target), links + 1);
            }
            resolved.push(name);
        }
        _ => {}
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
