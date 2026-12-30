use super::*;
use crate::accession::{CatalogIdentities, CatalogPolicy, ShortDownload};

// A missing component before ".." can hide an existing cache until
// create_dir_all runs. Use the same effective root for inspection, repair,
// acquisition and replay, without creating the discarded directories.
pub(super) fn root(path: &Path, saved: Option<&Value>) -> Result<PathBuf> {
    let mut path = absolute(path)?;
    // Older catalogs pinned the literal path in every provider filename.
    // Preserve that spelling only when the cache is already reachable.
    if saved.is_some_and(|plan| plan["sra_cache"] == json!(path)) && path.try_exists()? {
        return Ok(path);
    }
    if path
        .components()
        .any(|c| c == std::path::Component::ParentDir)
    {
        path = absolute(&crate::walk_directories(&path, |dir| {
            if let Some(meta) = crate::db::entry_metadata(dir)? {
                ensure!(meta.is_dir(), "invalid cache directory {}", dir.display());
            }
            Ok(())
        })?)?;
    }
    // Acquisition can create missing directories but cannot safely
    // repair a dangling link. Do not treat a hidden cache as empty.
    for prefix in path.ancestors() {
        if prefix.try_exists()? {
            ensure!(
                prefix.is_dir(),
                "invalid cache directory {}",
                prefix.display()
            );
            break;
        }
        ensure!(
            crate::db::entry_metadata(prefix)?.is_none(),
            "unresolved cache link {}",
            prefix.display()
        );
    }
    Ok(path)
}

pub(super) fn policy(
    plan: &plan::Plan,
    lib: &plan::Declaration,
    identities: &CatalogIdentities,
) -> CatalogPolicy {
    CatalogPolicy {
        taxid: plan.taxid,
        paired: lib.layout == "PE",
        sample: lib.sample.clone(),
        library: lib.library.clone(),
        identities: identities.clone(),
        ..Default::default()
    }
}

pub(super) fn resolve(
    args: &Args,
    plan: &plan::Plan,
    inputs: &mut Inputs,
    protected: &[PathBuf],
    saved: Option<&Value>,
    vdb_available: bool,
) -> Result<Vec<Library>> {
    let mut libraries = vec![];

    let identities = CatalogIdentities::default();
    let policy = |lib| CatalogPolicy {
        download: args.download,
        vdb_available,
        ..policy(plan, lib, &identities)
    };
    // On refresh, later cache hits constrain earlier repairs too.
    if let Some(root) = args
        .sra_cache
        .as_deref()
        .filter(|_| args.download && saved.is_none())
    {
        for lib in &plan.libraries {
            let policy = policy(lib);
            for r in lib.runs.iter().filter(|r| r.source == "accession") {
                policy.check_existing(root, &r.id)?;
            }
        }
    }
    for (i, lib) in plan.libraries.iter().enumerate() {
        let mut runs = vec![];
        for (j, r) in lib.runs.iter().enumerate() {
            let public = if r.source == "accession" {
                let root = args
                    .sra_cache
                    .as_deref()
                    .context("accessions require --sra-cache")?;
                let pinned = if let Some(previous) = saved {
                    Some(PathBuf::from(
                        previous["resolved"][i]["runs"][j]["left"]
                            .as_str()
                            .context("missing pinned accession")?,
                    ))
                } else {
                    None
                };
                let reads = ShortDownload::workflow(
                    &r.id,
                    plan.taxid,
                    root,
                    pinned.as_deref(),
                    &args.output.join("run.json"),
                    protected,
                    Some(policy(lib)),
                )?;
                reads.catalog_evidence(&r.id, inputs)?;
                for p in std::iter::once(&reads.reads.path).chain(&reads.reads.right) {
                    inputs.add_read(p, &r.id)?;
                }
                Some(reads)
            } else {
                None
            };
            let (left, right) = match &public {
                Some(p) => (p.reads.path.clone(), p.reads.right.clone()),
                None => (r.left.clone().context("missing left")?, r.right.clone()),
            };
            plan::layout(
                &left,
                right.as_deref(),
                r.interleaved,
                &lib.layout,
                lib.trim,
            )?;

            if let Some(p) = public {
                p.recheck()?;
            }
            runs.push(reads::Run {
                id: r.id.clone(),
                left,
                right,
                interleaved: r.interleaved,
            });
        }
        libraries.push(Library {
            sample: lib.sample.clone(),
            tissue: lib.tissue.clone(),
            reads: reads::ShortLibrary {
                library: lib.library.clone(),
                layout: lib.layout.clone(),
                runs,
            },
            trim: lib.trim,
            orientation: lib.orientation.clone(),
            input_bases: lib.input_bases,
            archive_sha256: BTreeMap::new(),
            fastq_sha256: BTreeMap::new(),
        });
    }
    inputs.verify()?;
    Ok(libraries)
}

#[cfg(unix)]
#[test]
fn cache_root_follows_links_before_parent_steps_and_preserves_reachable_pins() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path().canonicalize()?;
    fs::create_dir_all(dir.join("actual/sub"))?;
    std::os::unix::fs::symlink("actual/sub", dir.join("alias"))?;
    let requested = dir.join("missing/../alias/../cache");
    let target = dir.join("actual/cache");
    let old = json!({"sra_cache":requested});
    assert_eq!(root(&requested, Some(&old))?, target);
    std::os::unix::fs::symlink("missing/../actual", dir.join("via"))?;
    let nested = dir.join("via/cache");
    assert!(root(&nested, None).is_err());
    assert!(root(&dir.join("new/../via/cache"), None).is_err());
    assert!(!dir.join("missing").exists());
    assert!(!dir.join("new").exists());
    fs::create_dir(&target)?;
    fs::create_dir(dir.join("missing"))?;
    assert_eq!(root(&nested, None)?, nested);
    assert_eq!(root(&requested, Some(&old))?, requested);
    assert_eq!(root(&requested, None)?, target);
    assert_eq!(
        root(&requested, Some(&json!({"sra_cache":target})))?,
        target
    );
    Ok(())
}
