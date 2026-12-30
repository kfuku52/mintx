//! A run is an immutable plan followed by an ordered prefix of sealed
//! stage directories. Only completed directories are visible to replay.
use anyhow::{ensure, Context, Result};
use same_file::Handle;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, HashMap},
    fs::{self, File},
    io::{Read, Seek, Write},
    path::{Path, PathBuf},
    time::Instant,
};

#[cfg(unix)]
type FileKey = (u64, u64);
#[cfg(windows)]
type FileKey = (u64, [u8; 16]);
#[cfg(not(any(unix, windows)))]
type FileKey = PathBuf;

#[cfg(windows)]
fn windows_identity(file: &File) -> Result<(FileKey, i64)> {
    use std::os::windows::io::AsRawHandle;
    use windows_sys::Win32::Storage::FileSystem::{
        FileBasicInfo, FileIdInfo, GetFileInformationByHandleEx, FILE_BASIC_INFO, FILE_ID_INFO,
    };

    // The full volume/file ID distinguishes hard links from independent
    // copies. ChangeTime also detects edits that restore LastWriteTime.
    let mut id = FILE_ID_INFO::default();
    let mut basic = FILE_BASIC_INFO::default();
    // SAFETY: the open file outlives both calls. Each class is paired
    // with a writable buffer of its corresponding type and size.
    let ok = unsafe {
        GetFileInformationByHandleEx(
            file.as_raw_handle(),
            FileIdInfo,
            (&raw mut id).cast(),
            size_of::<FILE_ID_INFO>() as u32,
        ) != 0
            && GetFileInformationByHandleEx(
                file.as_raw_handle(),
                FileBasicInfo,
                (&raw mut basic).cast(),
                size_of::<FILE_BASIC_INFO>() as u32,
            ) != 0
    };
    if !ok {
        return Err(std::io::Error::last_os_error()).context("query Windows file identity");
    }
    ensure!(id.FileId.Identifier != [0; 16], "missing Windows file ID");
    Ok((
        (id.VolumeSerialNumber, id.FileId.Identifier),
        basic.ChangeTime,
    ))
}

#[cfg(test)]
thread_local! {
    static ZERO_CHANGE_TIME: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

fn identity(path: &Path, m: &fs::Metadata, held: Option<&File>) -> Result<(FileKey, Value)> {
    ensure!(m.is_file(), "expected regular file {}", path.display());
    let mut v = json!({"bytes":m.len(),"mtime":serde_json::to_value(m.modified()?)?});
    #[cfg(unix)]
    let (key, hash) = {
        use std::os::unix::fs::MetadataExt;
        v["identity"] = json!([m.dev(), m.ino(), m.ctime(), m.ctime_nsec()]);
        ((m.dev(), m.ino()), false)
    };
    #[cfg(windows)]
    let (key, hash) = {
        // Query the name independently even when the contents must be read
        // through a specific handle. A replacement must not inherit its lock.
        let (key, changed) = windows_identity(&File::open(path)?)?;
        if let Some(file) = held {
            ensure!(
                windows_identity(file)?.0 == key,
                "committed output changed during sample run: {}",
                path.display()
            );
        }
        #[cfg(test)]
        let changed = if ZERO_CHANGE_TIME.get() { 0 } else { changed };
        v["identity"] = json!([key.0, key.1, changed]);
        (key, changed == 0)
    };
    #[cfg(not(any(unix, windows)))]
    let (key, hash) = (path.canonicalize()?, true);
    #[cfg(all(test, unix))]
    let hash = hash || ZERO_CHANGE_TIME.get();
    if hash {
        // Windows byte-range locks prevent a second handle from reading
        // run.json. Rewind the lock owner for every fallback digest.
        let digest = if let Some(mut file) = held {
            file.rewind()?;
            let mut sha = Sha256::new();
            std::io::copy(&mut file, &mut sha)?;
            format!("{:x}", sha.finalize())
        } else {
            crate::db::fingerprint(path)?
        };
        v["sha256"] = json!(digest);
    }
    Ok((key, v))
}

pub(super) fn utf8(path: &Path) -> Result<&str> {
    path.to_str().context("non-UTF8 sample input path")
}

fn canonical_path_value(path: &Path) -> Result<Value> {
    // json! panics on a path that cannot be represented in JSON.
    serde_json::to_value(path).context("non-UTF8 canonical input path")
}

fn stamp(path: &Path) -> Result<(fs::Metadata, FileKey, Value)> {
    let m = path
        .metadata()
        .with_context(|| format!("inspect {}", path.display()))?;
    let (key, mut v) = identity(path, &m, None)?;
    v["path"] = canonical_path_value(&path.canonicalize()?)?;
    Ok((m, key, v))
}

// An unpacked lineage can contain thousands of HMMs. Keep a single
// digest of the sorted inventory and identities, separate from the digest
// of the actual builder inputs. Recheck it without rereading HMM contents.
fn inventory(dir: &Path, roles: &HashMap<FileKey, Role>) -> Result<String> {
    ensure!(
        dir.symlink_metadata()?.is_dir(),
        "invalid lineage directory"
    );
    let mut sha = Sha256::new();
    serde_json::to_writer(&mut sha, &dir.canonicalize()?)
        .context("non-UTF8 canonical lineage path")?;
    for file in crate::db::lineage_files(dir)? {
        let path = dir.join(&file);
        let (key, id) = identity(&path, &path.symlink_metadata()?, None)?;
        ensure!(
            roles.get(&key) != Some(&Role::Read),
            "repeated input {}",
            path.display()
        );
        serde_json::to_writer(&mut sha, &(file, id)).context("non-UTF8 lineage path")?;
    }
    Ok(format!("{:x}", sha.finalize()))
}

#[derive(Clone, Copy, PartialEq)]
enum Role {
    Read,
    Reference,
}

// Resolve the parent once, before any decoder or transfer runs. Writers use
// the physical path, but a change to the requested route must still abort
// the job. Holding the directory also detects replacement at the same name.
pub(crate) struct Destination {
    requested_parent: PathBuf,
    held: Handle,
    path: PathBuf,
}

impl Destination {
    pub(crate) fn bind(requested: &Path) -> Result<Self> {
        let name = requested.file_name().context("missing output name")?;
        let requested_parent = requested.parent().context("missing output parent")?;
        let parent = requested_parent
            .canonicalize()
            .context("resolve output parent")?;
        super::require_local(&parent)?;
        ensure!(parent.is_dir(), "expected output parent directory");
        let bound = Self {
            requested_parent: requested_parent.to_owned(),
            held: Handle::from_path(&parent)?,
            path: parent.join(name),
        };
        bound.verify()?;
        Ok(bound)
    }

    pub(crate) fn path(&self) -> &Path {
        &self.path
    }

    pub(crate) fn verify(&self) -> Result<()> {
        let parent = self.path.parent().context("missing output parent")?;
        ensure!(
            self.requested_parent.canonicalize()? == parent && same_directory(parent, &self.held)?,
            "output parent changed: {}",
            self.requested_parent.display()
        );
        Ok(())
    }
}

#[derive(Default)]
pub struct Inputs {
    files: BTreeMap<PathBuf, Value>,
    roles: HashMap<FileKey, Role>,
    lineage: Option<(PathBuf, String)>,
    absent: Vec<PathBuf>,
    cache_runs: Vec<(PathBuf, String)>,
    scratch: Option<(PathBuf, PathBuf, Handle)>,
    destination: Option<Destination>,
}
impl Inputs {
    pub(crate) fn bind_output(&mut self, requested: &Path) -> Result<PathBuf> {
        let bound = Destination::bind(requested)?;
        let path = bound.path.clone();
        self.destination = Some(bound);
        Ok(path)
    }

    pub(crate) fn fingerprints(&self) -> Result<BTreeMap<PathBuf, String>> {
        self.files
            .keys()
            .map(|p| Ok((p.clone(), crate::db::fingerprint(p)?)))
            .collect()
    }

    pub fn check_sidecars(
        &self,
        root: &Path,
        outputs: &[(&str, Option<&Path>)],
        resume: bool,
    ) -> Result<()> {
        let mut protected = vec![("sample directory", Some(root))];
        protected.extend(
            self.files
                .keys()
                .chain(&self.absent)
                .chain(self.lineage.iter().map(|(p, _)| p))
                .map(|p| ("sample input", Some(p.as_path()))),
        );
        mintx_io::paths::validate_paths(&protected, outputs, None)?;
        for &(flag, path) in outputs {
            let Some(path) = path else { continue };
            // Do not create directories inside a sealed sample even via ../.
            if let Some(dir) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
                ensure!(
                    dir.is_dir(),
                    "--{flag} needs an existing parent directory for sample"
                );
            }
            if let Some(entry) = crate::db::entry_metadata(path)? {
                ensure!(
                    resume && entry.is_file(),
                    "--{flag} needs a new file or a matching --resume file"
                );
            }
        }
        Ok(())
    }

    pub fn scratch(&mut self, requested: &Path) -> Result<PathBuf> {
        crate::validate_scratch_dir(requested)?;
        let path = requested.canonicalize()?;
        utf8(&path)?;
        let handle = Handle::from_path(&path)?;
        self.scratch = Some((requested.to_owned(), path.clone(), handle));
        Ok(path)
    }

    pub fn add(&mut self, path: &Path) -> Result<()> {
        let (_, key, stamp) = stamp(path)?;
        self.register(path, Role::Reference, key, stamp)
    }

    // A native reference must agree with the saved file before loading it.
    // State::open still compares the entire reconstructed plan under lock.
    pub(crate) fn add_saved_decoder(&mut self, plan: &Value) -> Result<()> {
        let vdb = &plan["vdb"];
        let name = vdb["library_override"]
            .as_str()
            .or_else(|| vdb["library_path"].as_str())
            .context("missing VDB library")?;
        let path = Path::new(name);
        super::require_local(path)?;
        ensure!(path.is_absolute(), "invalid VDB library");
        self.add(path)?;
        ensure!(
            self.files[path] == plan["files"][name]
                && plan["input_sha256"][name] == crate::db::fingerprint(path)?,
            "changed VDB library: {name}"
        );
        self.verify_file(path)
    }

    pub fn add_read(&mut self, path: &Path, run: &str) -> Result<()> {
        let (meta, key, stamp) =
            stamp(path).with_context(|| format!("run {run} input {}", path.display()))?;
        ensure!(
            meta.len() > 0,
            "expected nonempty regular file {}",
            path.display()
        );
        self.register(path, Role::Read, key, stamp)
    }

    // References can be pinned by more than one name (e.g. the VDB
    // loader path). A read file must be exclusive to a single run.
    fn register(&mut self, path: &Path, role: Role, key: FileKey, current: Value) -> Result<()> {
        if let Some(previous) = self.roles.insert(key, role) {
            ensure!(
                previous == Role::Reference && role == Role::Reference,
                "repeated input {}",
                path.display()
            );
        }
        if let Some(old) = self.files.get(path) {
            ensure!(
                old == &current,
                "input changed during planning: {}",
                path.display()
            );
        } else {
            self.files.insert(path.to_owned(), current);
        }
        Ok(())
    }
    pub fn add_lineage(&mut self, path: &Path) -> Result<()> {
        self.lineage = Some((path.to_owned(), inventory(path, &self.roles)?));
        Ok(())
    }
    pub fn absent(&mut self, path: &Path) {
        self.absent.push(path.to_owned());
    }
    pub(crate) fn pin_references(&mut self, snapshot: &Self) -> Result<()> {
        for (root, run) in &snapshot.cache_runs {
            self.cache_run(root, run)?;
        }
        for path in snapshot.files.keys() {
            self.add(path)?;
        }
        self.absent.extend_from_slice(&snapshot.absent);
        snapshot.verify()
    }

    pub(crate) fn cache_run(&mut self, root: &Path, run: &str) -> Result<()> {
        crate::accession::check_cache_dirs(root, run)?;
        self.cache_runs.push((root.to_owned(), run.into()));
        Ok(())
    }
    pub fn verify(&self) -> Result<()> {
        if let Some(bound) = &self.destination {
            bound.verify()?;
        }
        for (root, run) in &self.cache_runs {
            crate::accession::check_cache_dirs(root, run)?;
        }
        if let Some((requested, path, held)) = &self.scratch {
            ensure!(
                requested.canonicalize()? == *path && same_directory(path, held)?,
                "scratch directory changed during sample run: {}",
                requested.display()
            );
        }
        for p in &self.absent {
            ensure!(
                crate::db::entry_metadata(p)?.is_none(),
                "previously absent input appeared: {}",
                p.display()
            );
        }
        if let Some((dir, old)) = &self.lineage {
            ensure!(
                &inventory(dir, &self.roles)? == old,
                "lineage inventory changed during sample run: {}",
                dir.display()
            );
        }
        for p in self.files.keys() {
            self.verify_file(p)?;
        }
        Ok(())
    }

    pub(super) fn verify_file(&self, p: &Path) -> Result<()> {
        ensure!(
            self.files.get(p) == Some(&stamp(p)?.2),
            "input changed during sample run: {}",
            p.display()
        );
        Ok(())
    }
}

// Keep the directory open so its file ID cannot be recycled. Reject even a
// symlink pointing back at the original directory (rename moves the link).
fn same_directory(path: &Path, held: &Handle) -> Result<bool> {
    Ok(path.symlink_metadata()?.is_dir() && Handle::from_path(path)? == *held)
}

struct PendingStage<'a> {
    dir: tempfile::TempDir,
    held: Handle,
    outputs: &'a [String],
}

impl<'a> PendingStage<'a> {
    fn new(root: &Path, outputs: &'a [String]) -> Result<Self> {
        let dir = tempfile::Builder::new()
            .prefix(".in-progress-")
            .disable_cleanup(true)
            .tempdir_in(std::env::current_dir()?.join(root))?;
        let held = Handle::from_path(dir.path())?;
        Ok(Self { dir, held, outputs })
    }

    fn path(&self) -> &Path {
        self.dir.path()
    }

    fn verify(&self) -> Result<()> {
        ensure!(
            same_directory(self.path(), &self.held)?,
            "sample staging directory was replaced"
        );
        Ok(())
    }

    fn check_contents(&self, sealed: bool) -> Result<()> {
        self.verify()?;
        for entry in fs::read_dir(self.path())? {
            let entry = entry?;
            let name = entry.file_name();
            ensure!(
                entry.file_type()?.is_file()
                    && ((sealed && name == "stage.json")
                        || self.outputs.iter().any(|file| name == file.as_str())),
                "unexpected stage output {}",
                entry.path().display()
            );
        }
        Ok(())
    }

    fn publish(self, destination: &Path, committed: &Committed) -> Result<()> {
        let verify = || {
            self.check_contents(true)?;
            committed.verify_at(Some((destination, self.path())))
        };
        verify()?;
        let result = self.rename(destination);
        // Only a sealed stage has a verified inventory. On a failed rename
        // remove just those files, and only while their identities match.
        if result.is_err() && verify().is_ok() {
            for name in self.outputs {
                let _ = fs::remove_file(self.path().join(name));
            }
            let _ = fs::remove_file(self.path().join("stage.json"));
        }
        result
    }

    fn rename(&self, destination: &Path) -> Result<()> {
        ensure!(
            crate::db::entry_metadata(destination)?.is_none(),
            "stage destination occupied"
        );
        self.verify()?;
        // Ordinary rename can silently replace an existing empty directory.
        #[cfg(any(target_os = "linux", target_os = "macos"))]
        {
            use rustix::fs::{renameat_with, RenameFlags, CWD};
            renameat_with(CWD, self.path(), CWD, destination, RenameFlags::NOREPLACE)?;
        }
        #[cfg(not(any(target_os = "linux", target_os = "macos")))]
        fs::rename(self.path(), destination)?;
        ensure!(
            same_directory(destination, &self.held)?,
            "published sample directory was replaced"
        );
        Ok(())
    }
}

impl Drop for PendingStage<'_> {
    fn drop(&mut self) {
        // Never recursively delete by name. Even a planned output name can
        // hold an unrelated file that a stage writer refused to replace.
        if self.verify().is_ok() {
            let _ = fs::remove_dir(self.path());
        }
    }
}

fn regular(path: &Path) -> Result<bool> {
    match path.symlink_metadata() {
        Ok(meta) => {
            ensure!(meta.is_file(), "expected regular output {}", path.display());
            Ok(true)
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(false),
        Err(e) => Err(e.into()),
    }
}

fn publish_json(path: &Path, v: &Value, validate: impl FnOnce() -> Result<()>) -> Result<File> {
    // As with stage directories, a moved temporary file no longer owns its
    // old name. Check the handle even when writing or validation failed.
    let mut tmp = tempfile::Builder::new()
        .disable_cleanup(true)
        .tempfile_in(path.parent().unwrap())?;
    let mut bytes = serde_json::to_vec_pretty(v)?;
    bytes.push(b'\n');
    let ready = (|| {
        tmp.write_all(&bytes)?;
        tmp.as_file().sync_all()?;
        validate()
    })();
    // Read back the writer's handle, without opening a potentially replaced
    // pathname or allocating a second copy of a large multi-run summary.
    if ready.is_ok() {
        tmp.rewind()?;
        let mut buffer = [0; 8192];
        for chunk in bytes.chunks(buffer.len()) {
            let block = &mut buffer[..chunk.len()];
            tmp.read_exact(block)
                .context("temporary JSON contents changed")?;
            ensure!(block == chunk, "temporary JSON contents changed");
        }
    }
    let meta = tmp.path().symlink_metadata()?;
    ensure!(
        meta.is_file()
            && Handle::from_path(tmp.path())? == Handle::from_file(tmp.as_file().try_clone()?)?,
        "temporary JSON file was replaced"
    );
    #[cfg(unix)]
    ensure!(
        std::os::unix::fs::MetadataExt::nlink(&meta) == 1,
        "temporary JSON file has extra links"
    );
    ensure!(
        meta.len() == bytes.len() as u64,
        "temporary JSON contents changed"
    );
    tmp.disable_cleanup(false);
    ready?;
    Ok(tmp.persist_noclobber(path)?)
}

// Reject ambiguous metadata before comparing settings or hashing a Value.
// Visit nested objects too, including records inside arrays. Only the
// diagnostic differs for provider records.
pub(crate) struct CheckedJson<const PROVIDER: bool>(pub Value);

impl<'de, const PROVIDER: bool> serde::Deserialize<'de> for CheckedJson<PROVIDER> {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        struct Fields<const PROVIDER: bool>;
        impl<'de, const PROVIDER: bool> serde::de::Visitor<'de> for Fields<PROVIDER> {
            type Value = CheckedJson<PROVIDER>;
            fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
                f.write_str("unambiguous JSON")
            }
            fn visit_map<M: serde::de::MapAccess<'de>>(
                self,
                mut m: M,
            ) -> Result<CheckedJson<PROVIDER>, M::Error> {
                let mut fields = serde_json::Map::new();
                while let Some(key) = m.next_key::<String>()? {
                    if fields.contains_key(&key) {
                        let record = if PROVIDER { "provider" } else { "JSON" };
                        return Err(serde::de::Error::custom(format!(
                            "duplicate {record} field {key}"
                        )));
                    }
                    fields.insert(key, m.next_value::<CheckedJson<PROVIDER>>()?.0);
                }
                Ok(CheckedJson(Value::Object(fields)))
            }
            fn visit_seq<A: serde::de::SeqAccess<'de>>(
                self,
                mut seq: A,
            ) -> Result<CheckedJson<PROVIDER>, A::Error> {
                let mut values = Vec::new();
                while let Some(CheckedJson(value)) = seq.next_element::<CheckedJson<PROVIDER>>()? {
                    values.push(value);
                }
                Ok(CheckedJson(Value::Array(values)))
            }
            fn visit_bool<E>(self, v: bool) -> Result<CheckedJson<PROVIDER>, E> {
                Ok(CheckedJson(v.into()))
            }
            fn visit_str<E>(self, v: &str) -> Result<CheckedJson<PROVIDER>, E> {
                Ok(CheckedJson(v.into()))
            }
            fn visit_u64<E>(self, v: u64) -> Result<CheckedJson<PROVIDER>, E> {
                Ok(CheckedJson(v.into()))
            }
            fn visit_i64<E>(self, v: i64) -> Result<CheckedJson<PROVIDER>, E> {
                Ok(CheckedJson(v.into()))
            }
            fn visit_f64<E>(self, v: f64) -> Result<CheckedJson<PROVIDER>, E> {
                Ok(CheckedJson(v.into()))
            }
            fn visit_unit<E>(self) -> Result<CheckedJson<PROVIDER>, E> {
                Ok(CheckedJson(Value::Null))
            }
        }
        d.deserialize_any(Fields::<PROVIDER>)
    }
}

pub(crate) fn read_record(reader: impl Read) -> Result<Value> {
    Ok(serde_json::from_reader::<_, CheckedJson<false>>(std::io::BufReader::new(reader))?.0)
}

fn digest(v: &Value) -> Result<String> {
    Ok(format!("{:x}", Sha256::digest(serde_json::to_vec(v)?)))
}

struct Tracked {
    stamp: Value,
    lock: Option<File>,
}

// Read each file once for hashing. Follow its identity across the
// directory rename and until publication, including on checkpoint replay.
#[derive(Default)]
struct Committed {
    strict_inventory: bool,
    files: BTreeMap<PathBuf, Tracked>,
    absent: Vec<PathBuf>,
}

impl Committed {
    fn track(&mut self, source: &Path, destination: &Path) -> Result<u64> {
        let meta = source
            .symlink_metadata()
            .with_context(|| format!("missing stage output {}", source.display()))?;
        self.track_metadata(source, destination, &meta, None)?;
        Ok(meta.len())
    }

    fn track_metadata(
        &mut self,
        source: &Path,
        destination: &Path,
        meta: &fs::Metadata,
        writer: Option<&File>,
    ) -> Result<()> {
        let stamp = identity(source, meta, writer)?.1;
        self.files
            .insert(destination.to_owned(), Tracked { stamp, lock: None });
        Ok(())
    }

    fn files(&mut self, dir: &Path, published: &Path, expected: &[String]) -> Result<Value> {
        let mut out = json!({});
        for name in expected {
            // A stale sibling in the other encoding would make the
            // authoritative catalog or table ambiguous to consumers.
            let other = match name.strip_suffix(".gz") {
                Some(plain) => published.join(plain),
                None => published.join(format!("{name}.gz")),
            };
            self.absent.push(other);
            let path = dir.join(name);
            let bytes = self.track(&path, &published.join(name))?;
            out[name] = json!({"sha256":crate::db::fingerprint(&path)?,"bytes":bytes});
        }
        Ok(out)
    }

    fn verify(&self) -> Result<()> {
        self.verify_at(None)
    }

    // The latest stage's files are tracked by their final names. While
    // preparing its checkpoint check them at the still-private location.
    fn verify_at(&self, pending: Option<(&Path, &Path)>) -> Result<()> {
        let location = |path: &Path| match pending {
            Some((dest, dir)) if path.parent() == Some(dest) => dir.join(path.file_name().unwrap()),
            _ => path.to_owned(),
        };
        if self.strict_inventory {
            for checkpoint in self.files.keys().filter(|p| p.ends_with("stage.json")) {
                let stage = checkpoint.parent().unwrap();
                let actual = location(checkpoint);
                let dir = actual.parent().unwrap();
                ensure!(
                    dir.symlink_metadata()?.is_dir(),
                    "invalid committed stage {}",
                    dir.display()
                );
                for entry in fs::read_dir(dir)? {
                    let entry = entry?;
                    ensure!(
                        entry.file_type()?.is_file()
                            && self.files.contains_key(&stage.join(entry.file_name())),
                        "unexpected file in committed stage {}",
                        stage.display()
                    );
                }
            }
        }
        for name in &self.absent {
            let path = location(name);
            ensure!(
                crate::db::entry_metadata(&path)?.is_none(),
                "unexpected stage output {}",
                path.display()
            );
        }
        for (name, old) in &self.files {
            let path = location(name);
            let meta = path
                .symlink_metadata()
                .with_context(|| format!("missing committed output {}", path.display()))?;
            ensure!(
                path.parent().unwrap().symlink_metadata()?.is_dir()
                    && identity(&path, &meta, old.lock.as_ref())?.1 == old.stamp,
                "committed output changed during sample run: {}",
                path.display()
            );
        }
        Ok(())
    }
}

pub struct State<'a> {
    root: &'a Path,
    inputs: Inputs,
    committed: Committed,
    previous: String,
    plan: Value,
    stages: Value,
    replay_count: usize,
    published: bool,
}

impl<'a> State<'a> {
    pub fn open(
        root: &'a Path,
        resume: bool,
        inputs: Inputs,
        mut plan: Value,
        names: &[&str],
    ) -> Result<Self> {
        inputs.verify()?;
        if plan["mode"] == "coassembly" {
            plan["absent_inputs"] = serde_json::to_value(&inputs.absent)?;
        }
        plan["files"] = serde_json::to_value(&inputs.files).context("non-UTF8 input path")?;
        if let Some((_, hash)) = &inputs.lineage {
            plan["lineage_inventory_sha256"] = json!(hash);
        }
        Self::open_inner(root, resume, inputs, plan, names)
    }

    // Read-only replay. Keep the original plan intact, including stamps
    // for raw files that may have been retired since completion.
    pub(crate) fn completed(root: &'a Path, plan: Value, names: &[&str]) -> Result<Self> {
        let mut state = Self::open_inner(root, true, Inputs::default(), plan, names)?;
        state.committed.strict_inventory = true;
        ensure!(
            state.published && state.replay_count == names.len(),
            "expected completed catalog"
        );
        Ok(state)
    }

    fn open_inner(
        root: &'a Path,
        resume: bool,
        inputs: Inputs,
        plan: Value,
        names: &[&str],
    ) -> Result<Self> {
        let path = root.join("run.json");
        let mut lock = if resume {
            ensure!(
                root.symlink_metadata()?.is_dir() && regular(&path)?,
                "invalid sample directory or missing run.json"
            );
            File::open(&path)?
        } else {
            fs::create_dir(root)
                .context("need a new output directory, use --resume for an existing sample")?;
            publish_json(&path, &plan, || inputs.verify())?
        };
        lock.try_lock().context("sample already in use")?;
        let stamp = identity(&path, &lock.metadata()?, Some(&lock))?.1;
        lock.rewind()?;
        let saved = read_record(&lock)?;
        let mut committed = Committed {
            strict_inventory: matches!(
                plan["mode"].as_str(),
                Some("coassembly" | "catalog-markers")
            ),
            ..Default::default()
        };
        committed.files.insert(
            path,
            Tracked {
                stamp,
                lock: Some(lock),
            },
        );
        committed.verify()?;
        ensure!(
            saved == plan,
            "stale sample: inputs or parameters differ from run.json"
        );
        let mut gap = false;
        let mut replay_count = 0;
        for name in names {
            match root.join(name).symlink_metadata() {
                Ok(m) => {
                    ensure!(!gap && m.is_dir(), "invalid or out-of-order stage {name}");
                    replay_count += 1;
                }
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => gap = true,
                Err(e) => return Err(e.into()),
            }
        }
        let summary = root.join("summary.json");
        let published = regular(&summary)?;
        ensure!(!gap || !published, "missing stage in completed run");
        if published {
            committed.track(&summary, &summary)?;
        }
        Ok(Self {
            root,
            inputs,
            committed,
            previous: digest(&plan)?,
            plan,
            stages: json!({}),
            replay_count,
            published,
        })
    }

    pub fn expect_no_stage(&mut self, name: &str) {
        self.committed.absent.push(self.root.join(name));
    }

    pub fn expect_absent(&mut self, stage: &str, names: &[&str]) {
        let dir = self.root.join(stage);
        for name in names {
            self.committed.absent.push(dir.join(name));
            self.committed.absent.push(dir.join(format!("{name}.gz")));
        }
    }

    pub fn stage(
        &mut self,
        name: &str,
        outputs: &[String],
        run: impl FnOnce(&Path) -> Result<Value>,
    ) -> Result<Value> {
        let path = self.root.join(name);
        self.inputs.verify()?;
        self.committed.verify()?;
        // Only replay the prefix observed under the lock. A disappearing
        // committed stage must never be regenerated during verification.
        let replay = self.replay_count > 0;
        let checkpoint = if replay {
            self.replay_count -= 1;
            let record = path.join("stage.json");
            ensure!(
                path.symlink_metadata()?.is_dir() && regular(&record)?,
                "incomplete stage {name}"
            );
            self.committed.track(&record, &record)?;
            let checkpoint = read_record(File::open(record)?)?;
            let body = &checkpoint["body"];
            ensure!(
                checkpoint["sha256"] == digest(body)?
                    && body["previous"] == self.previous
                    && body["name"] == name
                    && body["outputs"] == self.committed.files(&path, &path, outputs)?,
                "stale or damaged checkpoint for {name}"
            );
            checkpoint
        } else {
            ensure!(
                crate::db::entry_metadata(&path)?.is_none(),
                "stage destination occupied"
            );
            eprintln!("mintx sample: running {name}");
            let start = Instant::now();
            let dir = PendingStage::new(self.root, outputs)?;
            let ((result, manifest), emitted) = mintx_io::output::with_tracked_outputs(
                outputs.iter().map(|file| dir.path().join(file)),
                || {
                    let result = run(dir.path()).with_context(|| format!("sample stage {name}"))?;
                    dir.check_contents(false)?;
                    let manifest = self.committed.files(dir.path(), &path, outputs)?;
                    Ok((result, manifest))
                },
            )?;
            for (file, sha256) in outputs.iter().zip(emitted) {
                ensure!(
                    manifest[file]["sha256"] == sha256,
                    "output content changed before sealing: {file}"
                );
            }
            #[cfg(any(target_os = "linux", target_os = "macos"))]
            let peak = Some(mintx_v3::peak_rss()?);
            #[cfg(not(any(target_os = "linux", target_os = "macos")))]
            let peak: Option<u64> = None;
            let body = json!({"previous":self.previous,"name":name,"outputs":manifest,"result":result,
                "elapsed_us":start.elapsed().as_micros(),"process_peak_rss_bytes":peak});
            let checkpoint = json!({"sha256":digest(&body)?,"body":body});
            let record = dir.path().join("stage.json");
            dir.verify()?;
            let file = publish_json(&record, &checkpoint, || {
                self.inputs.verify()?;
                dir.verify()?;
                self.committed.verify_at(Some((&path, dir.path())))
            })?;
            self.committed.track_metadata(
                &record,
                &path.join("stage.json"),
                &file.metadata()?,
                Some(&file),
            )?;
            dir.publish(&path, &self.committed)?;
            checkpoint
        };
        self.committed.verify()?;
        if replay {
            eprintln!("mintx sample: verified {name}");
        }
        self.previous = checkpoint["sha256"].as_str().unwrap().into();
        let mut body = checkpoint["body"].clone();
        let result = body["result"].take();
        body.as_object_mut().unwrap().remove("result");
        self.stages[name] = body;
        Ok(result)
    }

    pub fn finish(self, summary: Value) -> Result<()> {
        self.finalize(summary).map(drop)
    }

    pub(crate) fn verify(&self) -> Result<()> {
        self.inputs.verify()?;
        self.committed.verify()
    }

    pub(crate) fn cache_run(&mut self, root: &Path, run: &str) -> Result<()> {
        self.inputs.cache_run(root, run)
    }

    pub(super) fn verify_decoder(&self, image: &Path) -> Result<()> {
        if self.plan["mode"] == "coassembly" {
            let dirs = [
                &self.plan["sra_cache"],
                &self.plan["scratch_path"],
                &self.plan["taxonomy"]["selected"]["path"],
            ];
            super::coassembly::check_decoder_lookup(
                image,
                dirs.into_iter()
                    .filter_map(|v| v.as_str().map(Path::new))
                    .chain([self.root]),
                self.inputs.lineage.as_ref().map(|(dir, _)| dir.as_path()),
            )?;
        }
        for (root, run) in &self.inputs.cache_runs {
            crate::accession::preflight_catalog_cache(root, run, Some(image))?;
        }
        self.verify()
    }

    // Only return paths checked and pinned by retained(), including
    // targets still present after the declared symlink was removed.
    pub(super) fn retained_read(&self, name: &str) -> Option<&Path> {
        let files = &self.inputs.files;
        files
            .get_key_value(Path::new(name))
            .or_else(|| {
                let target = self.plan["files"][name]["path"].as_str()?;
                files.get_key_value(Path::new(target))
            })
            .map(|(p, _)| p.as_path())
    }

    // Ordinary samples store file identities for raw reads and byte
    // digests for references. Coassemblies additionally hash every read.
    pub(crate) fn retained(&mut self, raw: &std::collections::HashSet<PathBuf>) -> Result<()> {
        let plan = &self.plan;
        let catalog = plan["mode"] == "coassembly";
        let files = plan["files"]
            .as_object()
            .context("missing catalog inputs")?;
        let mut hashes = plan[if catalog {
            "input_sha256"
        } else {
            "references_sha256"
        }]
        .as_object()
        .context("missing catalog digests")?
        .clone();
        let db = &plan["taxonomy"]["selected"];
        for entry in super::taxonomy::discovery_paths(plan)? {
            if entry.must_be_absent {
                self.inputs.absent(&entry.path);
            }
        }
        if catalog {
            ensure!(files.len() == hashes.len(), "catalog input count mismatch");
            for path in serde_json::from_value::<Vec<PathBuf>>(plan["absent_inputs"].clone())? {
                super::require_local(&path)?;
                ensure!(path.is_absolute(), "invalid absent input");
                self.inputs.absent(&path);
            }
        } else {
            if let Some(dir) = plan["taxdump"].as_str() {
                let dir = Path::new(dir);
                super::require_local(dir)?;
                for name in ["nodes.dmp", "names.dmp", "merged.dmp"] {
                    let path = dir.join(name);
                    if let Some(hash) = plan["taxonomy"]["snapshot_sha256"].get(name) {
                        hashes.insert(utf8(&path)?.to_string(), hash.clone());
                    }
                }
            }
            if !db.is_null() && plan.get("lineage_inventory_sha256").is_none() {
                hashes.insert(
                    db["path"].as_str().context("missing lineage path")?.into(),
                    db["sha256"].clone(),
                );
            }
        }
        ensure!(
            hashes.keys().all(|p| files.contains_key(p)),
            "missing recorded reference"
        );
        for path in raw {
            ensure!(files.contains_key(utf8(path)?), "untracked run input");
        }
        for (name, old) in files {
            let mut p = Path::new(name);
            super::require_local(p)?;
            ensure!(
                !catalog || p.is_absolute(),
                "expected absolute catalog path"
            );
            let hash = hashes.get(name);
            if catalog {
                ensure!(hash.is_some(), "missing input hash");
            }
            // Only reads may be retired. Resolving a missing relative
            // reference by its old canonical path would check its contents
            // in one directory and its absent siblings in another.
            if raw.contains(p) && crate::db::entry_metadata(p)?.is_none() {
                self.inputs.absent(p);
                // Removing a symlink must not hide changes to its target.
                p = Path::new(old["path"].as_str().context("missing canonical input")?);
                super::require_local(p)?;
                ensure!(p.is_absolute(), "invalid canonical input");
                if crate::db::entry_metadata(p)?.is_none() {
                    self.inputs.absent(p);
                    continue;
                }
            }
            self.inputs.add(p)?;
            ensure!(
                self.inputs.files[p] == *old,
                "retained input changed: {name}"
            );
            if let Some(hash) = hash {
                ensure!(
                    *hash == crate::db::fingerprint(p)?,
                    "retained input changed: {name}"
                );
            }
        }
        if !db.is_null() {
            let path = Path::new(db["path"].as_str().context("missing database path")?);
            super::require_local(path)?;
            ensure!(!catalog || path.is_absolute(), "invalid lineage path");
            if let Some(hash) = plan.get("lineage_inventory_sha256") {
                self.inputs.add_lineage(path)?;
                ensure!(
                    self.inputs.lineage.as_ref().is_some_and(|(_, h)| hash == h),
                    "changed lineage inventory"
                );
                ensure!(
                    db["sha256"] == crate::db::fingerprint(path)?,
                    "changed lineage"
                );
            } else {
                ensure!(
                    hashes.get(utf8(path)?) == Some(&db["sha256"]),
                    "changed lineage index"
                );
            }
        }
        self.verify()
    }

    pub(crate) fn finalize(self, mut summary: Value) -> Result<Self> {
        summary["provenance"] = self.plan.clone();
        let stages = self.stages.as_object().unwrap();
        let peak = stages
            .values()
            .filter_map(|s| s["process_peak_rss_bytes"].as_u64())
            .max();
        let elapsed = stages
            .values()
            .filter_map(|s| s["elapsed_us"].as_u64())
            .sum::<u64>();
        summary["resources"] = json!({"stage_total_us":elapsed,"peak_rss_bytes":peak});
        summary["stages"] = self.stages.clone();
        summary["validation"] = json!({"checkpoints_sha256":self.previous,"read_replay":"matched",
            "catalog_map":"matched","quantification_totals":"matched"});
        if self.plan["mode"] == "coassembly" && self.plan["quant"] == false {
            summary["validation"]["read_replay"] = json!("not_requested");
            summary["validation"]["quantification_totals"] = json!("not_requested");
        }
        if self.plan["mode"] == "catalog-markers" {
            summary["validation"] = json!({"checkpoints_sha256":self.previous});
        }
        let path = self.root.join("summary.json");
        let validate = || {
            self.inputs.verify()?;
            self.committed.verify()
        };
        if !self.published {
            publish_json(&path, &summary, validate)?;
        } else {
            validate()?;
            ensure!(
                read_record(File::open(path)?)? == summary,
                "damaged summary"
            );
        }
        Ok(self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn write_output(path: &Path, bytes: &[u8]) -> Result<()> {
        mintx_io::output::atomic(path, |out| Ok(out.write_all(bytes)?))
    }

    #[test]
    fn zero_change_time_hashes_locked_plan_on_creation_and_completed_resume() -> Result<()> {
        // Exercise the same fallback on Unix. On Windows force the native
        // ChangeTime result to zero even on filesystems that provide it.
        ZERO_CHANGE_TIME.set(true);
        let tmp = tempfile::tempdir()?;
        let root = tmp.path().join("out");
        let path = root.join("run.json");
        let open = |resume| {
            State::open(
                &root,
                resume,
                Inputs::default(),
                json!({"mode":"long"}),
                &["assembly"],
            )
        };
        let mut state = open(false)?;
        #[cfg(windows)]
        {
            assert_eq!(state.committed.files[&path].stamp["identity"][2], 0);
            assert!(fs::read(&path).is_err());
        }
        state.stage("assembly", &["full.fa".into()], |dir| {
            write_output(&dir.join("full.fa"), b">tx\nACGT\n")?;
            Ok(json!({}))
        })?;
        state.finish(json!({}))?;
        let digest = crate::db::fingerprint(&path)?;
        let saved = fs::read(root.join("summary.json"))?;
        let mut state = open(true)?;
        assert_eq!(state.committed.files[&path].stamp["sha256"], digest);
        state.stage("assembly", &["full.fa".into()], |_| panic!("must replay"))?;
        state.finish(json!({}))?;
        assert_eq!(fs::read(root.join("summary.json"))?, saved);
        ZERO_CHANGE_TIME.set(false);
        Ok(())
    }

    #[cfg(any(unix, windows))]
    #[test]
    fn locked_plan_replacement_with_identical_bytes_prevents_publication() -> Result<()> {
        ZERO_CHANGE_TIME.set(true);
        let tmp = tempfile::tempdir()?;
        let root = tmp.path().join("out");
        let path = root.join("run.json");
        let open = |resume| {
            State::open(
                &root,
                resume,
                Inputs::default(),
                json!({"mode":"hybrid"}),
                &["assembly"],
            )
        };
        drop(open(false)?);
        let saved = fs::read(&path)?;
        let modified = path.metadata()?.modified()?;
        let mut state = open(true)?;
        state.stage("assembly", &[], |_| Ok(json!({})))?;
        fs::rename(&path, tmp.path().join("held"))?;
        fs::write(&path, &saved)?;
        File::options()
            .write(true)
            .open(&path)?
            .set_modified(modified)?;
        let err = state.finish(json!({})).unwrap_err();
        assert!(
            err.to_string().contains("committed output changed"),
            "{err}"
        );
        assert!(!root.join("summary.json").exists());
        assert_eq!(fs::read(path)?, saved);
        ZERO_CHANGE_TIME.set(false);
        Ok(())
    }

    #[test]
    fn in_place_json_truncation_or_rewrite_during_validation_cannot_publish() -> Result<()> {
        for replacement in [b"".as_slice(), b"[]\n"] {
            let temp = tempfile::tempdir()?;
            let dest = temp.path().join("summary.json");
            let error = publish_json(&dest, &json!({}), || {
                let path = fs::read_dir(temp.path())?.next().unwrap()?.path();
                assert_eq!(fs::read(&path)?, b"{}\n");
                fs::write(path, replacement)?;
                Ok(())
            })
            .unwrap_err();
            assert!(
                error.to_string().contains("JSON contents changed"),
                "{error}"
            );
            assert!(!dest.exists());
        }
        Ok(())
    }

    #[test]
    fn equal_length_edit_of_flushed_graph_prevents_sealing() -> Result<()> {
        for name in ["graph.gfa", "graph.gfa.gz"] {
            let tmp = tempfile::tempdir()?;
            let root = tmp.path().join("out");
            let mut state = State::open(&root, false, Inputs::default(), json!({}), &["assembly"])?;
            let mut stage_path = PathBuf::new();
            let err = state
                .stage("assembly", &[name.into()], |stage| {
                    stage_path = stage.to_owned();
                    let mut out = mintx_io::output::Output::new(&stage.join(name))?;
                    out.write_all(b"S\t1\tACGT\n")?;
                    out.flush()?;
                    let temp = fs::read_dir(stage)?.next().unwrap()?.path();
                    let bytes = fs::read(&temp)?;
                    assert!(!bytes.is_empty());
                    File::options()
                        .write(true)
                        .open(&temp)?
                        .write_all(&[bytes[0] ^ 1])?;
                    assert_eq!(temp.metadata()?.len(), bytes.len() as u64);
                    out.write_all(b"S\t2\tTGCA\n")?;
                    out.finish()?;
                    Ok(json!({}))
                })
                .unwrap_err();
            assert!(
                format!("{err:#}").contains("output content changed"),
                "{err:#}"
            );
            assert!(!stage_path.join("stage.json").exists());
            assert!(!root.join("assembly").exists());
            assert!(!root.join("summary.json").exists());
        }
        Ok(())
    }

    #[test]
    fn finished_output_replaced_before_callback_returns_is_never_adopted_or_removed() -> Result<()>
    {
        for occupied in [false, true] {
            for name in ["graph.gfa", "graph.gfa.gz"] {
                let temp = tempfile::tempdir()?;
                let root = temp.path().join("out");
                let mut state =
                    State::open(&root, false, Inputs::default(), json!({}), &["assembly"])?;
                let dest = root.join("assembly");
                let mut graph = PathBuf::new();
                let err = state
                    .stage("assembly", &[name.into(), "full.fa".into()], |stage| {
                        graph = stage.join(name);
                        write_output(&graph, b"original")?;
                        fs::rename(&graph, temp.path().join("moved"))?;
                        fs::write(&graph, b"external")?;
                        write_output(&stage.join("full.fa"), b">tx\nACGT\n")?;
                        if occupied {
                            fs::create_dir(&dest)?;
                        }
                        Ok(json!({}))
                    })
                    .unwrap_err();
                assert!(err.to_string().contains("finished output changed"), "{err}");
                assert_eq!(fs::read(graph)?, b"external");
                assert_eq!(dest.exists(), occupied);
                if occupied {
                    assert_eq!(fs::read_dir(dest)?.count(), 0);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn moved_json_never_publishes_or_unlinks_a_replacement() -> Result<()> {
        for fail in [false, true] {
            let temp = tempfile::tempdir()?;
            let root = temp.path();
            let dest = root.join("summary.json");
            let mut replacement = PathBuf::new();
            let error = publish_json(&dest, &json!({}), || {
                replacement = fs::read_dir(root)?.next().unwrap()?.path();
                fs::rename(&replacement, root.join("moved"))?;
                fs::write(&replacement, "unrelated")?;
                ensure!(!fail, "validation failed");
                Ok(())
            })
            .unwrap_err();
            assert!(error
                .to_string()
                .contains("temporary JSON file was replaced"));
            assert_eq!(fs::read_to_string(replacement)?, "unrelated");
            assert!(!dest.exists());
        }
        Ok(())
    }

    #[test]
    fn failed_writer_preserves_an_occupied_output_inside_its_stage() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let root = temp.path().join("out");
        let mut state = State::open(&root, false, Inputs::default(), json!({}), &["assembly"])?;
        let mut occupied = PathBuf::new();
        let error = state
            .stage("assembly", &["graph.gfa".into()], |stage| {
                occupied = stage.join("graph.gfa");
                fs::write(&occupied, "unrelated")?;
                mintx_io::output::Output::new(&occupied)?.finish()?;
                Ok(json!({}))
            })
            .unwrap_err();
        assert!(format!("{error:#}").contains("already exists"));
        assert_eq!(fs::read_to_string(occupied)?, "unrelated");
        assert!(!root.join("assembly").exists());
        Ok(())
    }

    #[test]
    fn sealed_stage_rechecks_file_identity_before_rename_and_cleanup() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let destination = temp.path().join("assembly");
        let outputs = ["graph.gfa".to_owned()];
        let stage = PendingStage::new(temp.path(), &outputs)?;
        let mut committed = Committed::default();
        for name in ["graph.gfa", "stage.json"] {
            let path = stage.path().join(name);
            fs::write(&path, "original")?;
            committed.track(&path, &destination.join(name))?;
        }
        let graph = stage.path().join("graph.gfa");
        fs::rename(&graph, temp.path().join("moved"))?;
        fs::write(&graph, "unrelated")?;
        let error = stage.publish(&destination, &committed).unwrap_err();
        assert!(error.to_string().contains("committed output changed"));
        assert_eq!(fs::read_to_string(graph)?, "unrelated");
        assert!(!destination.exists());
        Ok(())
    }

    #[test]
    fn unexpected_staged_sibling_is_preserved_without_committing() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let root = temp.path().join("out");
        let mut state = State::open(&root, false, Inputs::default(), json!({}), &["assembly"])?;
        let mut sibling = PathBuf::new();
        let error = state
            .stage("assembly", &["graph.gfa.gz".into()], |stage| {
                sibling = stage.join("graph.gfa");
                fs::write(&sibling, "unrelated")?;
                fs::write(stage.join("graph.gfa.gz"), "expected")?;
                Ok(json!({}))
            })
            .unwrap_err();
        assert!(error.to_string().contains("unexpected stage output"));
        assert_eq!(fs::read_to_string(sibling)?, "unrelated");
        assert!(!root.join("assembly").exists());
        Ok(())
    }

    #[test]
    fn replaced_staging_directory_is_neither_published_nor_deleted() -> Result<()> {
        for fail in [false, true] {
            let temp = tempfile::tempdir()?;
            let root = temp.path().join("out");
            let mut state = State::open(&root, false, Inputs::default(), json!({}), &["assembly"])?;
            let moved = temp.path().join("moved");
            let mut replacement = PathBuf::new();
            let error = state
                .stage("assembly", &["graph.gfa".into()], |stage| {
                    fs::write(stage.join("graph.gfa"), "original")?;
                    fs::rename(stage, &moved)?;
                    fs::create_dir(stage)?;
                    replacement = stage.to_owned();
                    fs::write(stage.join("graph.gfa"), "unrelated")?;
                    fs::write(stage.join("sentinel"), "preserve")?;
                    ensure!(!fail, "callback failed");
                    Ok(json!({}))
                })
                .unwrap_err();
            let message = if fail {
                "callback failed"
            } else {
                "staging directory was replaced"
            };
            assert!(format!("{error:#}").contains(message), "{error:#}");
            assert_eq!(
                fs::read_to_string(replacement.join("sentinel"))?,
                "preserve"
            );
            assert_eq!(
                fs::read_to_string(replacement.join("graph.gfa"))?,
                "unrelated"
            );
            assert_eq!(fs::read_to_string(moved.join("graph.gfa"))?, "original");
            assert!(!replacement.join("stage.json").exists());
            assert!(!root.join("assembly").exists());
        }
        Ok(())
    }

    #[test]
    fn failure_cleans_only_owned_staging_and_preserves_empty_destination() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let root = temp.path().join("out");
        let mut state = State::open(&root, false, Inputs::default(), json!({}), &["assembly"])?;
        let dest = root.join("assembly");
        let error = state
            .stage("assembly", &["partial".into()], |stage| {
                write_output(&stage.join("partial"), b"owned")?;
                fs::create_dir(&dest)?;
                Ok(json!({}))
            })
            .unwrap_err();
        assert!(error.to_string().contains("destination occupied"));
        assert_eq!(fs::read_dir(dest)?.count(), 0);
        assert_eq!(fs::read_dir(root)?.count(), 2);
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn scratch_retarget_between_stages_stops_before_the_next_spill() -> Result<()> {
        use std::os::unix::fs::symlink;

        for replace_target in [false, true] {
            let temp = tempfile::tempdir()?;
            let root = temp.path().join("out");
            let original = temp.path().join("original");
            let replacement = temp.path().join("replacement");
            let link = temp.path().join("scratch");
            fs::create_dir(&original)?;
            fs::create_dir(&replacement)?;
            symlink(&original, &link)?;
            let mut inputs = Inputs::default();
            let pinned = inputs.scratch(&link)?;
            assert_eq!(pinned, original.canonicalize()?);
            let mut state = State::open(&root, false, inputs, json!({}), &["assembly", "quant"])?;
            state.stage("assembly", &[], |_| {
                let mut spill = tempfile::tempfile_in(&pinned)?;
                spill.write_all(b"assembly scratch")?;
                Ok(json!({}))
            })?;
            if replace_target {
                fs::rename(&original, temp.path().join("moved"))?;
                fs::rename(&replacement, &original)?;
            } else {
                fs::remove_file(&link)?;
                symlink(&replacement, &link)?;
            }
            let err = state
                .stage("quant", &[], |_| panic!("must not start quantification"))
                .unwrap_err();
            assert!(
                err.to_string().contains("scratch directory changed"),
                "{err}"
            );
            assert_eq!(fs::read_dir(&link)?.count(), 0);
            assert!(state.finish(json!({})).is_err());
            assert!(!root.join("summary.json").exists());
        }
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn non_utf8_paths_fail_before_entering_the_input_plan() {
        use std::{ffi::OsString, os::unix::ffi::OsStringExt};

        // Exercise both boundaries without requiring the filesystem to
        // create a name containing invalid bytes (unsupported by APFS).
        let raw = PathBuf::from(OsString::from_vec(b"/reads-\xff.fq".to_vec()));
        assert_eq!(
            utf8(&raw).unwrap_err().to_string(),
            "non-UTF8 sample input path"
        );
        assert_eq!(
            canonical_path_value(&raw).unwrap_err().to_string(),
            "non-UTF8 canonical input path"
        );
        let valid = Path::new("/reads-葉.fq");
        assert_eq!(canonical_path_value(valid).unwrap(), json!("/reads-葉.fq"));
    }

    #[test]
    fn a_stage_lost_during_replay_is_never_rebuilt() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let root = temp.path().join("out");
        let open = |resume| State::open(&root, resume, Inputs::default(), json!({}), &["assembly"]);
        let mut state = open(false)?;
        state.stage("assembly", &[], |_| Ok(json!({})))?;
        state.finish(json!({}))?;
        let mut state = open(true)?;
        fs::rename(root.join("assembly"), temp.path().join("moved"))?;
        assert!(state
            .stage("assembly", &[], |_| panic!("must not run"))
            .is_err());
        assert!(!root.join("assembly").exists());
        Ok(())
    }

    #[test]
    fn unavailable_tables_must_still_be_absent_at_publication() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let root = temp.path().join("out");
        let mut state = State::open(&root, false, Inputs::default(), json!({}), &["markers"])?;
        state.expect_absent("markers", crate::sample::MARKERS);
        state.stage("markers", &[], |_| Ok(json!({"status":"unavailable"})))?;
        let path = root.join("markers/markers.tsv");
        fs::write(&path, "unrelated")?;
        let error = state.finish(json!({})).unwrap_err();
        assert!(error.to_string().contains("unexpected stage output"));
        assert_eq!(fs::read_to_string(path)?, "unrelated");
        assert!(!root.join("summary.json").exists());
        Ok(())
    }

    #[test]
    fn sealed_files_remain_required_during_later_stages_and_publication() -> Result<()> {
        for resume in [false, true] {
            let temp = tempfile::tempdir()?;
            let root = temp.path().join("out");
            let open = |resume| {
                State::open(
                    &root,
                    resume,
                    Inputs::default(),
                    json!({}),
                    &["assembly", "quant"],
                )
            };
            let mut state = open(false)?;
            let graph = root.join("assembly/graph.gfa");
            state.stage("assembly", &["graph.gfa".into()], |stage| {
                write_output(&stage.join("graph.gfa"), b"original")?;
                Ok(json!({}))
            })?;
            if resume {
                drop(state);
                state = open(true)?;
                state.stage("assembly", &["graph.gfa".into()], |_| {
                    panic!("expected replay")
                })?;
                state.stage("quant", &[], |_| Ok(json!({})))?;
                fs::write(&graph, "modified")?;
                let error = state.finish(json!({})).unwrap_err();
                assert!(error.to_string().contains("committed output changed"));
            } else {
                let error = state
                    .stage("quant", &[], |_| {
                        fs::remove_file(&graph)?;
                        Ok(json!({}))
                    })
                    .unwrap_err();
                assert!(error.to_string().contains("missing committed output"));
                assert!(!root.join("quant").exists());
            }
            assert!(!root.join("summary.json").exists());
        }
        Ok(())
    }
}
