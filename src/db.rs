//! BUSCO lineage acquisition and content-addressed local imports.
use crate::swissprot::{acquire_cache_lock, resolve_db_root, verify_cache_lock};
use anyhow::{ensure, Context, Result};
use flate2::read::MultiGzDecoder;
use mintx_v3::{
    completeness::{
        check_index_size, check_memory, valid_date, valid_name, Builder, Index, CACHE_BUFFER_BYTES,
        FORMAT,
    },
    MemoryLimit,
};
use sha2::{Digest, Sha256};
use std::{
    fs::{self, File},
    io::{self, BufReader, BufWriter, Read, Write},
    path::{Component, Path, PathBuf},
    time::Duration,
};
use tempfile::NamedTempFile;

const BASE: &str = "https://busco-data.ezlab.org/v5/data";
const TABLES: [&str; 5] = [
    "dataset.cfg",
    "ancestral",
    "ancestral_variants",
    "scores_cutoff",
    "lengths_cutoff",
];

pub struct Resource {
    pub index: Index,
    pub source: String,
}

// Only an absent entry is a miss. A dangling symlink still occupies the path.
pub(crate) fn entry_metadata(path: &Path) -> Result<Option<fs::Metadata>> {
    match path.symlink_metadata() {
        Ok(meta) => Ok(Some(meta)),
        Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(None),
        Err(error) => Err(error).with_context(|| format!("failed to inspect {}", path.display())),
    }
}

pub(crate) fn index_metadata(path: &Path) -> Result<Option<fs::Metadata>> {
    let Some(meta) = entry_metadata(path)? else {
        return Ok(None);
    };
    ensure!(
        meta.is_file(),
        "expected regular index file {}",
        path.display()
    );
    Ok(Some(meta))
}

fn matches_locked_index(locked: &fs::Metadata, current: &fs::Metadata) -> bool {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if locked.dev() != current.dev()
            || locked.ino() != current.ino()
            || locked.ctime() != current.ctime()
            || locked.ctime_nsec() != current.ctime_nsec()
        {
            return false;
        }
    }
    locked.len() == current.len() && locked.modified().ok() == current.modified().ok()
}

pub(crate) fn local_lineage(lineage: &str) -> Result<Option<&Path>> {
    let path = Path::new(lineage);
    let Some(mut meta) = entry_metadata(path)? else {
        ensure!(
            valid_name(lineage),
            "invalid --lineage {lineage}: expected a local lineage directory, tar.gz, or versioned lineage name ending in _odb12 or _odb12.2"
        );
        return Ok(None);
    };
    if meta.is_symlink() {
        meta = path
            .metadata()
            .with_context(|| format!("failed to resolve local lineage {lineage}"))?;
    }
    ensure!(
        meta.is_dir() || meta.is_file(),
        "expected a lineage directory or regular archive file at {lineage}"
    );
    Ok(Some(path))
}

pub fn ensure(
    lineage: &str,
    dir: Option<&Path>,
    offline: bool,
    timeout: Duration,
    poll: Duration,
    memory: MemoryLimit,
) -> Result<Resource> {
    check_memory(memory, "completeness startup")?;
    let local = Path::new(lineage);
    let root = resolve_db_root(dir)?;
    let cache = root.join("completeness").join(FORMAT);
    let locks = root.join("locks");
    let local_hash = local_lineage(lineage)?.map(fingerprint).transpose()?;
    let key = if let Some(hash) = &local_hash {
        format!("local-{hash}")
    } else {
        lineage.to_owned()
    };
    let path = cache.join(format!("{key}.idx"));
    // Atomic replacement lets readers use a valid, even read-only, index
    // without waiting for a lock. Retry under lock on a miss.
    let cached = |meta: Option<&fs::Metadata>, locked: bool| -> Result<Option<Resource>> {
        let Some(meta) = meta else {
            return Ok(None);
        };
        let bytes = meta.len();
        // A budget failure should never trigger a download.
        check_index_size(memory, bytes)?;
        match File::open(&path)
            .map_err(anyhow::Error::from)
            .and_then(|file| read_cache(file, &key, bytes))
        {
            Ok(resource) => {
                check_memory(memory, "loading completeness index")?;
                Ok(Some(resource))
            }
            Err(error) => {
                if locked {
                    eprintln!(
                        "warning: unusable completeness index {}: {error:#}",
                        path.display()
                    );
                }
                Ok(None)
            }
        }
    };
    if let Some(resource) = cached(index_metadata(&path)?.as_ref(), false)? {
        return Ok(resource);
    }
    fs::create_dir_all(&locks)?;
    let lock_path = locks.join(format!("completeness_{key}.lock"));
    let lock = acquire_cache_lock(&lock_path, timeout, poll)?;
    let locked_index = index_metadata(&path)?;
    if let Some(resource) = cached(locked_index.as_ref(), true)? {
        return Ok(resource);
    }
    fs::create_dir_all(&cache)?;
    let (index, source) = if let Some(source) = local_hash {
        let index = if local.is_dir() {
            directory(local, memory, &source)?
        } else {
            archive(local, memory)?
        };
        ensure!(
            fingerprint(local)? == source,
            "lineage changed while indexing"
        );
        (index, source)
    } else {
        ensure!(
            !offline,
            "no valid cached {lineage} index and --no-auto-download-db was set"
        );
        download(lineage, &cache, memory)?
    };
    let mut temp = NamedTempFile::new_in(&cache)?;
    let mut body = Hashed::new(&mut temp, &key);
    {
        let mut writer = BufWriter::with_capacity(CACHE_BUFFER_BYTES, &mut body);
        writer.write_all(source.as_bytes())?;
        index.write(&mut writer)?;
        writer.flush()?;
    }
    check_memory(memory, "serializing completeness index")?;
    let checksum = body.sha.finalize();
    temp.write_all(&checksum)?;
    temp.as_file().sync_all()?;
    // Building can take a long time. Only replace the index that failed the locked read.
    verify_cache_lock(&lock, &lock_path)?;
    let current = index_metadata(&path)?;
    if let Some(locked) = locked_index {
        ensure!(
            current
                .as_ref()
                .is_some_and(|meta| matches_locked_index(&locked, meta)),
            "completeness index changed during build: {}",
            path.display()
        );
        temp.persist(&path)?;
    } else {
        ensure!(
            current.is_none(),
            "completeness index appeared during build: {}",
            path.display()
        );
        temp.persist_noclobber(&path)
            .with_context(|| format!("failed to install completeness index {}", path.display()))?;
    }
    eprintln!(
        "mintx: installed {} {} ({} markers) at {}",
        index.name(),
        index.creation_date(),
        index.marker_count(),
        path.display()
    );
    Ok(Resource { index, source })
}

// Place the digest inside the buffer so SHA-256 sees whole blocks of
// encoded data, including the source fingerprint but excluding the trailer.
struct Hashed<T> {
    inner: T,
    sha: Sha256,
}

impl<T> Hashed<T> {
    fn new(inner: T, key: &str) -> Self {
        Self {
            inner,
            sha: Sha256::new().chain_update(key.as_bytes()),
        }
    }
}

impl<T: Write> Write for Hashed<T> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let n = self.inner.write(bytes)?;
        self.sha.update(&bytes[..n]);
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

impl<T: Read> Read for Hashed<T> {
    fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(bytes)?;
        self.sha.update(&bytes[..n]);
        Ok(n)
    }
}

/// Check the exact bytes used for assessment against the sample plan,
/// including the trailer. The internal checksum alone also accepts another
/// valid index published under the same name.
pub(crate) fn read_planned_cache(
    path: &Path,
    key: &str,
    expected: &str,
    memory: MemoryLimit,
) -> Result<Resource> {
    index_metadata(path)?.context("missing planned index")?;
    let file = File::open(path)?;
    let bytes = file.metadata()?.len();
    check_index_size(memory, bytes)?;
    let mut reader = Hashed::new(file, "");
    let resource = read_cache(&mut reader, key, bytes)?;
    check_memory(memory, "loading completeness index")?;
    ensure!(
        format!("{:x}", reader.sha.finalize()) == expected,
        "lineage index changed"
    );
    Ok(resource)
}

fn read_cache(mut file: impl Read, key: &str, bytes: u64) -> Result<Resource> {
    let split = bytes
        .checked_sub(32)
        .context("truncated completeness index")?;
    let body = Hashed::new((&mut file).take(split), key);
    let mut reader = BufReader::with_capacity(CACHE_BUFFER_BYTES, body);
    let resource = read_body(&mut reader, key, split);
    // Finish hashing even on a structural error so damage still reports
    // a checksum failure first. Never return unverified evidence.
    io::copy(&mut reader, &mut io::sink())?;
    let digest = reader.into_inner().sha.finalize();
    let mut checksum = [0; 32];
    file.read_exact(&mut checksum)?;
    ensure!(
        digest[..] == checksum && file.read(&mut [0])? == 0,
        "completeness index checksum mismatch"
    );
    resource
}

fn read_body(mut data: impl Read, key: &str, bytes: u64) -> Result<Resource> {
    let payload = bytes.checked_sub(64).context("missing source digest")?;
    let mut source = [0; 64];
    data.read_exact(&mut source)?;
    let source = std::str::from_utf8(&source)?.to_string();
    ensure!(
        source.bytes().all(|b| b.is_ascii_hexdigit()),
        "invalid source digest"
    );
    let index = Index::read(data, payload)?;
    ensure!(
        key == index.name() || key == format!("local-{source}"),
        "wrong cached lineage"
    );
    Ok(Resource { index, source })
}

fn version<'a>(data: &'a str, name: &str) -> Result<(&'a str, &'a str)> {
    let mut version = None;
    for line in data.lines() {
        let fields: Vec<_> = line.split_whitespace().collect();
        if fields.first() == Some(&name) && fields.last() == Some(&"lineages") {
            ensure!(
                version.is_none()
                    && fields.len() >= 4
                    && valid_date(fields[1])
                    && fields[2].len() == 32
                    && fields[2].bytes().all(|c| c.is_ascii_hexdigit()),
                "invalid file_versions.tsv entry for {name}"
            );
            version = Some((fields[1], fields[2]));
        }
    }
    version.with_context(|| format!("no lineage {name} in file_versions.tsv"))
}

fn download(name: &str, dir: &Path, memory: MemoryLimit) -> Result<(Index, String)> {
    let versions = crate::http::get(
        &format!("{BASE}/file_versions.tsv"),
        4 << 20,
        Duration::from_secs(60),
    )
    .context("download BUSCO file_versions.tsv")?;
    let data = std::str::from_utf8(&versions)?;
    let (date, expected) = version(data, name)?;
    // The lineage lock covers both the partial archive and index installation.
    let partial = dir.join(format!(".{name}.tar.gz.part"));
    let source = crate::http::Download {
        name,
        urls: &[format!("{BASE}/lineages/{name}.{date}.tar.gz")],
        size: None,
        md5: Some(expected),
    }
    .fetch(&partial)
    .with_context(|| format!("download BUSCO lineage {name}"))?;
    // Only an interrupted transfer should leave a resumable file behind.
    let tar = tempfile::TempPath::try_from_path(partial)?;
    let index = archive(&tar, memory)?;
    ensure!(
        index.name() == name && index.creation_date() == date,
        "lineage metadata disagrees with file_versions.tsv"
    );
    Ok((index, source))
}

pub(crate) fn lineage_files(dir: &Path) -> Result<Vec<PathBuf>> {
    let mut files = Vec::new();
    for table in TABLES {
        if entry_metadata(&dir.join(table))?.is_some() {
            files.push(table.into());
        }
    }
    let hmms = dir.join("hmms");
    ensure!(
        fs::symlink_metadata(&hmms)?.is_dir(),
        "expected hmms directory"
    );
    for entry in fs::read_dir(hmms)? {
        let path = Path::new("hmms").join(entry?.file_name());
        if path.extension().is_some_and(|s| s == "hmm") {
            files.push(path);
        }
    }
    files.sort();
    Ok(files)
}

fn hash_entry(sha: &mut Sha256, file: &Path, len: u64) {
    sha.update(file.as_os_str().as_encoded_bytes());
    sha.update([0]);
    sha.update(len.to_le_bytes());
}

pub(crate) fn fingerprint(path: &Path) -> Result<String> {
    let meta = path
        .metadata()
        .with_context(|| format!("failed to resolve local lineage {}", path.display()))?;
    let mut sha = Sha256::new();
    if meta.is_dir() {
        for file in lineage_files(path)? {
            let full = path.join(&file);
            let meta = fs::symlink_metadata(&full)?;
            ensure!(meta.is_file(), "expected regular file {}", full.display());
            hash_entry(&mut sha, &file, meta.len());
            io::copy(&mut File::open(full)?, &mut sha)?;
        }
    } else {
        ensure!(
            meta.is_file(),
            "expected regular lineage archive {}",
            path.display()
        );
        io::copy(&mut File::open(path)?, &mut sha)?;
    }
    Ok(format!("{:x}", sha.finalize()))
}

pub(crate) fn directory(dir: &Path, memory: MemoryLimit, expected: &str) -> Result<Index> {
    let mut builder = Builder::default();
    // Match fingerprint's framing, hashing exactly what the builder sees.
    let mut sha = Sha256::new();
    for file in lineage_files(dir)? {
        let path = dir.join(&file);
        ensure!(
            path.symlink_metadata()?.is_file(),
            "expected regular file {}",
            path.display()
        );
        let contents = fs::read_to_string(path)?;
        hash_entry(&mut sha, &file, contents.len() as u64);
        sha.update(contents.as_bytes());
        builder.add(file.to_str().context("non-UTF8 lineage path")?, contents)?;
        check_memory(memory, "reading lineage")?;
    }
    ensure!(
        format!("{:x}", sha.finalize()) == expected,
        "lineage changed while indexing"
    );
    builder.build(memory)
}

pub(crate) fn archive(path: &Path, memory: MemoryLimit) -> Result<Index> {
    let reader = MultiGzDecoder::new(BufReader::new(File::open(path)?));
    let mut tar = tar::Archive::new(reader);
    let mut builder = Builder::default();
    let mut root = None;
    for entry in tar.entries()? {
        let mut entry = entry?;
        let kind = entry.header().entry_type();
        ensure!(
            kind.is_dir() || kind.is_file(),
            "unsupported archive entry type"
        );
        let path = entry.path()?;
        ensure!(
            path.components()
                .all(|c| matches!(c, Component::Normal(_) | Component::CurDir))
                && !path.to_string_lossy().contains('\\'),
            "unsafe archive path"
        );
        if kind.is_dir() {
            continue;
        }
        // Read selected entries directly. No archive path is ever used to
        // create a file. Require a single root, or a flat archive.
        let path = path.strip_prefix(".").unwrap_or(&path);
        let file = path
            .file_name()
            .and_then(|f| f.to_str())
            .context("invalid archive filename")?;
        let (base, relative) = if TABLES.contains(&file) {
            (path.parent(), file.to_owned())
        } else if file.ends_with(".hmm")
            && path
                .parent()
                .and_then(Path::file_name)
                .is_some_and(|p| p == "hmms")
        {
            (path.parent().and_then(Path::parent), format!("hmms/{file}"))
        } else {
            continue;
        };
        let base = base.context("invalid lineage root")?;
        ensure!(
            base.components().count() <= 1 && root.get_or_insert_with(|| base.to_owned()) == base,
            "mixed lineage archive roots"
        );
        let limit = if relative.starts_with("hmms/") {
            64 << 20
        } else {
            512 << 20
        };
        ensure!(entry.size() <= limit, "oversized lineage entry {relative}");
        let mut text = String::new();
        entry.read_to_string(&mut text)?;
        builder.add(&relative, text)?;
        check_memory(memory, "reading lineage archive")?;
    }
    // Consume gzip trailer(s) too, so a CRC/truncation error isn't lost
    // when the tar parser stops at the first zero block.
    io::copy(&mut tar.into_inner(), &mut io::sink())?;
    let index = builder.build(memory)?;
    if let Some(name) = root
        .as_deref()
        .and_then(Path::to_str)
        .filter(|s| valid_name(s))
    {
        ensure!(
            name == index.name(),
            "lineage archive root disagrees with dataset.cfg"
        );
    }
    Ok(index)
}
