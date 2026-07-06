use std::collections::HashSet;
use std::ffi::OsStr;
use std::fs::{copy, create_dir_all, remove_file, rename, symlink_metadata, File, OpenOptions};
use std::io::{BufRead, BufReader, Read, Write};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::thread::sleep;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

use anyhow::{bail, Context, Result};
use clap::{Args, Subcommand, ValueEnum};
use flate2::read::MultiGzDecoder;

pub const DEFAULT_SWISSPROT_RELEASE: &str = "current";
pub const DEFAULT_SWISSPROT_URL: &str =
    "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz";
const SWISSPROT_FASTA_NAME: &str = "uniprot_sprot.fasta.gz";
const SWISSPROT_DB_PREFIX_NAME: &str = "uniprot_sprot";
const DEFAULT_LOCK_TIMEOUT_SECS: u64 = 600;
const DEFAULT_LOCK_POLL_MS: u64 = 500;
const DEFAULT_LOCK_STALE_SECS: u64 = 21_600;

#[derive(Copy, Clone, Debug, Eq, PartialEq, ValueEnum)]
pub enum SwissProtGuideMode {
    /// Do not use Swiss-Prot evidence.
    Off,
    /// Annotate the primary output FASTA with Swiss-Prot/DIAMOND BLASTX hits.
    Annotate,
}

impl SwissProtGuideMode {
    pub fn as_str(self) -> &'static str {
        match self {
            SwissProtGuideMode::Off => "off",
            SwissProtGuideMode::Annotate => "annotate",
        }
    }
}

#[derive(Args, Debug, Clone)]
pub struct DbArgs {
    #[command(subcommand)]
    command: DbCommand,
}

#[derive(Subcommand, Debug, Clone)]
enum DbCommand {
    /// Ensure an optional database is present in the shared MinTx DB cache.
    Ensure(DbEnsureArgs),
}

#[derive(Args, Debug, Clone)]
struct DbEnsureArgs {
    /// Database resource to prepare.
    #[arg(value_enum)]
    resource: DbResource,

    /// Shared MinTx DB directory. Defaults to MINTX_DB_DIR, XDG cache, or ~/.cache/mintx/db.
    #[arg(long)]
    db_dir: Option<PathBuf>,

    /// Swiss-Prot FASTA release label used for cache layout.
    #[arg(long, default_value = DEFAULT_SWISSPROT_RELEASE)]
    swissprot_release: String,

    /// Swiss-Prot FASTA URL. Primarily useful for tests and mirrored deployments.
    #[arg(long, default_value = DEFAULT_SWISSPROT_URL)]
    swissprot_url: String,

    /// Refuse to download a missing database.
    #[arg(long)]
    no_auto_download_db: bool,

    /// Maximum time to wait for another process holding the DB lock.
    #[arg(long, default_value_t = DEFAULT_LOCK_TIMEOUT_SECS)]
    db_lock_timeout_secs: u64,

    /// Poll interval while waiting for a DB lock.
    #[arg(long, default_value_t = DEFAULT_LOCK_POLL_MS)]
    db_lock_poll_ms: u64,

    /// Treat an old lock as stale after this many seconds.
    #[arg(long, default_value_t = DEFAULT_LOCK_STALE_SECS)]
    db_lock_stale_secs: u64,
}

#[derive(Copy, Clone, Debug, Eq, PartialEq, ValueEnum)]
enum DbResource {
    Swissprot,
}

#[derive(Debug, Clone)]
pub struct SwissProtEnsureOptions {
    pub db_dir: Option<PathBuf>,
    pub fasta: Option<PathBuf>,
    pub release: String,
    pub url: String,
    pub auto_download: bool,
    pub lock_timeout: Duration,
    pub lock_poll: Duration,
    pub lock_stale: Duration,
}

impl SwissProtEnsureOptions {
    pub fn from_assemble_args(
        db_dir: Option<&Path>,
        fasta: Option<&Path>,
        release: &str,
        url: &str,
        no_auto_download_db: bool,
        lock_timeout_secs: u64,
        lock_poll_ms: u64,
        lock_stale_secs: u64,
    ) -> Self {
        Self {
            db_dir: db_dir.map(Path::to_path_buf),
            fasta: fasta.map(Path::to_path_buf),
            release: release.to_string(),
            url: url.to_string(),
            auto_download: !no_auto_download_db,
            lock_timeout: Duration::from_secs(lock_timeout_secs),
            lock_poll: Duration::from_millis(lock_poll_ms),
            lock_stale: Duration::from_secs(lock_stale_secs),
        }
    }
}

#[derive(Debug, Clone)]
pub struct SwissProtResource {
    pub db_root: PathBuf,
    pub release: String,
    pub url: String,
    pub fasta_path: PathBuf,
    pub manifest_path: Option<PathBuf>,
    pub lock_path: Option<PathBuf>,
    pub explicit_fasta: bool,
    pub downloaded: bool,
    pub bytes: u64,
    pub lock_wait_ms: u128,
}

#[derive(Debug, Clone)]
pub struct SwissProtAnnotationStats {
    pub mode: SwissProtGuideMode,
    pub resource: SwissProtResource,
    pub diamond_bin: PathBuf,
    pub diamond_db_path: PathBuf,
    pub evidence_path: PathBuf,
    pub diamond_db_created: bool,
    pub hits: usize,
    pub queries_with_hits: usize,
    pub candidate_annotations: Vec<SwissProtQueryAnnotationStats>,
}

#[derive(Debug, Clone)]
pub struct SwissProtQueryAnnotationStats {
    pub label: String,
    pub query_path: PathBuf,
    pub evidence_path: PathBuf,
    pub hits: usize,
    pub queries_with_hits: usize,
}

#[derive(Debug, Clone)]
pub struct SwissProtQuery {
    pub label: String,
    pub fasta_path: PathBuf,
    pub evidence_path: Option<PathBuf>,
}

#[derive(Debug, Clone)]
pub struct SwissProtAnnotationOptions {
    pub ensure: SwissProtEnsureOptions,
    pub diamond_bin: PathBuf,
    pub diamond_threads: usize,
    pub evidence_out: Option<PathBuf>,
    pub candidate_queries: Vec<SwissProtQuery>,
}

pub fn run_db(args: DbArgs) -> Result<()> {
    match args.command {
        DbCommand::Ensure(args) => match args.resource {
            DbResource::Swissprot => {
                let resource = ensure_swissprot(SwissProtEnsureOptions {
                    db_dir: args.db_dir,
                    fasta: None,
                    release: args.swissprot_release,
                    url: args.swissprot_url,
                    auto_download: !args.no_auto_download_db,
                    lock_timeout: Duration::from_secs(args.db_lock_timeout_secs),
                    lock_poll: Duration::from_millis(args.db_lock_poll_ms),
                    lock_stale: Duration::from_secs(args.db_lock_stale_secs),
                })?;
                eprintln!(
                    "mintx: swissprot fasta={} bytes={} downloaded={} wait_ms={}",
                    resource.fasta_path.display(),
                    resource.bytes,
                    resource.downloaded,
                    resource.lock_wait_ms
                );
                Ok(())
            }
        },
    }
}

pub fn ensure_swissprot(options: SwissProtEnsureOptions) -> Result<SwissProtResource> {
    if let Some(fasta) = options.fasta {
        let metadata = fasta
            .metadata()
            .with_context(|| format!("failed to read Swiss-Prot FASTA {}", fasta.display()))?;
        if !metadata.is_file() || metadata.len() == 0 {
            bail!(
                "Swiss-Prot FASTA {} is not a non-empty regular file",
                fasta.display()
            );
        }
        return Ok(SwissProtResource {
            db_root: fasta
                .parent()
                .map(Path::to_path_buf)
                .unwrap_or_else(|| PathBuf::from(".")),
            release: options.release,
            url: options.url,
            fasta_path: fasta,
            manifest_path: None,
            lock_path: None,
            explicit_fasta: true,
            downloaded: false,
            bytes: metadata.len(),
            lock_wait_ms: 0,
        });
    }

    let paths = resolve_swissprot_paths(options.db_dir.as_deref(), &options.release)?;
    create_dir_all(&paths.release_dir)
        .with_context(|| format!("failed to create {}", paths.release_dir.display()))?;
    create_dir_all(&paths.lock_dir)
        .with_context(|| format!("failed to create {}", paths.lock_dir.display()))?;

    if let Some(bytes) = existing_nonempty_file_size(&paths.fasta_path)? {
        return Ok(SwissProtResource {
            db_root: paths.db_root,
            release: options.release,
            url: options.url,
            fasta_path: paths.fasta_path,
            manifest_path: Some(paths.manifest_path),
            lock_path: Some(paths.lock_path),
            explicit_fasta: false,
            downloaded: false,
            bytes,
            lock_wait_ms: 0,
        });
    }

    if !options.auto_download {
        bail!(
            "Swiss-Prot FASTA is missing at {} and automatic DB download is disabled",
            paths.fasta_path.display()
        );
    }

    let lock_start = Instant::now();
    let _lock = ExclusiveLock::acquire(
        &paths.lock_path,
        "Swiss-Prot FASTA download",
        &paths.fasta_path,
        &options.url,
        options.lock_timeout,
        options.lock_poll,
        options.lock_stale,
    )?;
    let lock_wait_ms = lock_start.elapsed().as_millis();

    if let Some(bytes) = existing_nonempty_file_size(&paths.fasta_path)? {
        return Ok(SwissProtResource {
            db_root: paths.db_root,
            release: options.release,
            url: options.url,
            fasta_path: paths.fasta_path,
            manifest_path: Some(paths.manifest_path),
            lock_path: Some(paths.lock_path),
            explicit_fasta: false,
            downloaded: false,
            bytes,
            lock_wait_ms,
        });
    }

    let temp_path = temp_path_for(&paths.fasta_path);
    if temp_path.exists() {
        remove_file(&temp_path)
            .with_context(|| format!("failed to remove stale temp file {}", temp_path.display()))?;
    }
    download_to_path(&options.url, &temp_path).with_context(|| {
        format!(
            "failed to download Swiss-Prot FASTA from {} to {}",
            options.url,
            temp_path.display()
        )
    })?;
    validate_gzip_nonempty(&temp_path)
        .with_context(|| format!("downloaded Swiss-Prot file is not valid gzip FASTA"))?;
    rename(&temp_path, &paths.fasta_path).with_context(|| {
        format!(
            "failed to publish Swiss-Prot FASTA {} to {}",
            temp_path.display(),
            paths.fasta_path.display()
        )
    })?;
    let bytes = paths
        .fasta_path
        .metadata()
        .with_context(|| format!("failed to stat {}", paths.fasta_path.display()))?
        .len();
    write_manifest(
        &paths.manifest_path,
        &options.release,
        &options.url,
        &paths.fasta_path,
        bytes,
    )?;

    Ok(SwissProtResource {
        db_root: paths.db_root,
        release: options.release,
        url: options.url,
        fasta_path: paths.fasta_path,
        manifest_path: Some(paths.manifest_path),
        lock_path: Some(paths.lock_path),
        explicit_fasta: false,
        downloaded: true,
        bytes,
        lock_wait_ms,
    })
}

pub fn annotate_output_with_swissprot(
    query_fasta: &Path,
    mode: SwissProtGuideMode,
    options: SwissProtAnnotationOptions,
) -> Result<Option<SwissProtAnnotationStats>> {
    if mode == SwissProtGuideMode::Off {
        return Ok(None);
    }
    if mode != SwissProtGuideMode::Annotate {
        bail!("Swiss-Prot mode {} is not implemented yet", mode.as_str());
    }
    if !query_fasta.exists() {
        bail!(
            "Swiss-Prot annotate mode requires an existing query FASTA at {}",
            query_fasta.display()
        );
    }

    let lock_timeout = options.ensure.lock_timeout;
    let lock_poll = options.ensure.lock_poll;
    let lock_stale = options.ensure.lock_stale;
    let resource = ensure_swissprot(options.ensure)?;
    let db_build = ensure_diamond_db(
        &resource,
        &options.diamond_bin,
        options.diamond_threads,
        lock_timeout,
        lock_poll,
        lock_stale,
    )?;
    let evidence_path = options
        .evidence_out
        .unwrap_or_else(|| sidecar_path(query_fasta, "swissprot.tsv"));
    let primary = annotate_swissprot_query(
        "primary_output",
        query_fasta,
        &db_build.db_prefix_path,
        evidence_path,
        &options.diamond_bin,
        options.diamond_threads,
    )?;
    let mut candidate_annotations = Vec::new();
    for query in options.candidate_queries {
        if existing_nonempty_file_size(&query.fasta_path)?.is_none() {
            continue;
        }
        let evidence_path = query
            .evidence_path
            .unwrap_or_else(|| sidecar_path(&query.fasta_path, "swissprot.tsv"));
        candidate_annotations.push(annotate_swissprot_query(
            &query.label,
            &query.fasta_path,
            &db_build.db_prefix_path,
            evidence_path,
            &options.diamond_bin,
            options.diamond_threads,
        )?);
    }

    Ok(Some(SwissProtAnnotationStats {
        mode,
        resource,
        diamond_bin: options.diamond_bin,
        diamond_db_path: db_build.db_path,
        evidence_path: primary.evidence_path,
        diamond_db_created: db_build.created,
        hits: primary.hits,
        queries_with_hits: primary.queries_with_hits,
        candidate_annotations,
    }))
}

fn annotate_swissprot_query(
    label: &str,
    query_fasta: &Path,
    db_prefix_path: &Path,
    evidence_path: PathBuf,
    diamond_bin: &Path,
    threads: usize,
) -> Result<SwissProtQueryAnnotationStats> {
    run_diamond_blastx(
        query_fasta,
        db_prefix_path,
        &evidence_path,
        diamond_bin,
        threads,
    )?;
    let (hits, queries_with_hits) = summarize_diamond_outfmt6(&evidence_path)?;
    Ok(SwissProtQueryAnnotationStats {
        label: label.to_string(),
        query_path: query_fasta.to_path_buf(),
        evidence_path,
        hits,
        queries_with_hits,
    })
}

#[derive(Debug, Clone)]
struct SwissProtPaths {
    db_root: PathBuf,
    release_dir: PathBuf,
    lock_dir: PathBuf,
    fasta_path: PathBuf,
    manifest_path: PathBuf,
    lock_path: PathBuf,
}

fn resolve_swissprot_paths(db_dir: Option<&Path>, release: &str) -> Result<SwissProtPaths> {
    let db_root = resolve_db_root(db_dir)?;
    let release = sanitize_path_component(release);
    let release_dir = db_root.join("swissprot").join(&release);
    let lock_dir = db_root.join("locks");
    Ok(SwissProtPaths {
        db_root,
        fasta_path: release_dir.join(SWISSPROT_FASTA_NAME),
        manifest_path: release_dir.join("manifest.tsv"),
        lock_path: lock_dir.join(format!("swissprot_{release}.lock")),
        release_dir,
        lock_dir,
    })
}

fn resolve_db_root(db_dir: Option<&Path>) -> Result<PathBuf> {
    if let Some(path) = db_dir {
        return Ok(path.to_path_buf());
    }
    if let Ok(path) = std::env::var("MINTX_DB_DIR") {
        if !path.is_empty() {
            return Ok(PathBuf::from(path));
        }
    }
    if let Ok(path) = std::env::var("XDG_CACHE_HOME") {
        if !path.is_empty() {
            return Ok(PathBuf::from(path).join("mintx").join("db"));
        }
    }
    if let Ok(path) = std::env::var("HOME") {
        if !path.is_empty() {
            return Ok(PathBuf::from(path).join(".cache").join("mintx").join("db"));
        }
    }
    std::env::current_dir()
        .map(|path| path.join("work").join("mintx-db"))
        .context("failed to resolve fallback MinTx DB directory")
}

fn sanitize_path_component(value: &str) -> String {
    let cleaned = value
        .chars()
        .map(|ch| {
            if ch.is_ascii_alphanumeric() || ch == '_' || ch == '-' || ch == '.' {
                ch
            } else {
                '_'
            }
        })
        .collect::<String>();
    if cleaned.is_empty() {
        DEFAULT_SWISSPROT_RELEASE.to_string()
    } else {
        cleaned
    }
}

fn existing_nonempty_file_size(path: &Path) -> Result<Option<u64>> {
    match path.metadata() {
        Ok(metadata) if metadata.is_file() && metadata.len() > 0 => Ok(Some(metadata.len())),
        Ok(_) => Ok(None),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(None),
        Err(error) => Err(error).with_context(|| format!("failed to stat {}", path.display())),
    }
}

fn temp_path_for(path: &Path) -> PathBuf {
    let pid = std::process::id();
    let now = unix_seconds();
    let file_name = path
        .file_name()
        .and_then(OsStr::to_str)
        .unwrap_or("download.tmp");
    path.with_file_name(format!("{file_name}.part.{pid}.{now}"))
}

fn download_to_path(url: &str, output: &Path) -> Result<()> {
    if let Some(path) = url.strip_prefix("file://") {
        copy(Path::new(path), output).with_context(|| {
            format!(
                "failed to copy local DB file {} to {}",
                path,
                output.display()
            )
        })?;
        return Ok(());
    }
    let local_path = Path::new(url);
    if !url.contains("://") && local_path.exists() {
        copy(local_path, output).with_context(|| {
            format!(
                "failed to copy local DB file {} to {}",
                local_path.display(),
                output.display()
            )
        })?;
        return Ok(());
    }

    if command_available("curl") {
        let status = Command::new("curl")
            .arg("-fL")
            .arg("--retry")
            .arg("3")
            .arg("--connect-timeout")
            .arg("30")
            .arg("-o")
            .arg(output)
            .arg(url)
            .status()
            .context("failed to launch curl")?;
        if status.success() {
            return Ok(());
        }
    }

    if command_available("wget") {
        let status = Command::new("wget")
            .arg("-O")
            .arg(output)
            .arg(url)
            .status()
            .context("failed to launch wget")?;
        if status.success() {
            return Ok(());
        }
    }

    bail!("neither curl nor wget could download {url}");
}

fn validate_gzip_nonempty(path: &Path) -> Result<()> {
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let mut decoder = MultiGzDecoder::new(file);
    let mut buf = [0_u8; 1];
    let read = decoder
        .read(&mut buf)
        .with_context(|| format!("failed to decompress {}", path.display()))?;
    if read == 0 {
        bail!("{} decompresses to an empty stream", path.display());
    }
    Ok(())
}

fn write_manifest(
    path: &Path,
    release: &str,
    url: &str,
    fasta_path: &Path,
    bytes: u64,
) -> Result<()> {
    let mut file =
        File::create(path).with_context(|| format!("failed to create {}", path.display()))?;
    writeln!(file, "resource\tswissprot")?;
    writeln!(file, "release\t{release}")?;
    writeln!(file, "url\t{url}")?;
    writeln!(file, "fasta_path\t{}", fasta_path.display())?;
    writeln!(file, "bytes\t{bytes}")?;
    writeln!(file, "created_unix\t{}", unix_seconds())?;
    Ok(())
}

#[derive(Debug)]
struct DiamondDbBuild {
    db_prefix_path: PathBuf,
    db_path: PathBuf,
    created: bool,
}

fn ensure_diamond_db(
    resource: &SwissProtResource,
    diamond_bin: &Path,
    threads: usize,
    lock_timeout: Duration,
    lock_poll: Duration,
    lock_stale: Duration,
) -> Result<DiamondDbBuild> {
    let release_dir = resource
        .fasta_path
        .parent()
        .map(Path::to_path_buf)
        .unwrap_or_else(|| resource.db_root.join("swissprot").join(&resource.release));
    let prefix_path = release_dir.join(SWISSPROT_DB_PREFIX_NAME);
    let db_path = release_dir.join(format!("{SWISSPROT_DB_PREFIX_NAME}.dmnd"));
    if db_path.exists() && db_path.metadata()?.len() > 0 {
        return Ok(DiamondDbBuild {
            db_prefix_path: prefix_path,
            db_path,
            created: false,
        });
    }

    let lock_dir = resource.db_root.join("locks");
    create_dir_all(&lock_dir)
        .with_context(|| format!("failed to create {}", lock_dir.display()))?;
    let lock_path = lock_dir.join(format!(
        "swissprot_{}_diamond.lock",
        sanitize_path_component(&resource.release)
    ));
    let _lock = ExclusiveLock::acquire(
        &lock_path,
        "Swiss-Prot DIAMOND makedb",
        &db_path,
        &resource.url,
        lock_timeout,
        lock_poll,
        lock_stale,
    )?;
    if db_path.exists() && db_path.metadata()?.len() > 0 {
        return Ok(DiamondDbBuild {
            db_prefix_path: prefix_path,
            db_path,
            created: false,
        });
    }

    let mut command = Command::new(diamond_bin);
    command
        .arg("makedb")
        .arg("--in")
        .arg(&resource.fasta_path)
        .arg("--db")
        .arg(&prefix_path);
    if threads > 0 {
        command.arg("--threads").arg(threads.to_string());
    }
    run_checked_command(command, "diamond makedb")?;
    if !db_path.exists() || db_path.metadata()?.len() == 0 {
        bail!(
            "diamond makedb finished but {} was not created",
            db_path.display()
        );
    }
    Ok(DiamondDbBuild {
        db_prefix_path: prefix_path,
        db_path,
        created: true,
    })
}

fn run_diamond_blastx(
    query_fasta: &Path,
    db_prefix_path: &Path,
    evidence_path: &Path,
    diamond_bin: &Path,
    threads: usize,
) -> Result<()> {
    if let Some(parent) = evidence_path.parent() {
        if !parent.as_os_str().is_empty() {
            create_dir_all(parent)
                .with_context(|| format!("failed to create {}", parent.display()))?;
        }
    }
    let mut command = Command::new(diamond_bin);
    command
        .arg("blastx")
        .arg("--db")
        .arg(db_prefix_path)
        .arg("--query")
        .arg(query_fasta)
        .arg("--out")
        .arg(evidence_path)
        .arg("--outfmt")
        .arg("6")
        .arg("qseqid")
        .arg("sseqid")
        .arg("pident")
        .arg("length")
        .arg("mismatch")
        .arg("gapopen")
        .arg("qstart")
        .arg("qend")
        .arg("sstart")
        .arg("send")
        .arg("evalue")
        .arg("bitscore")
        .arg("qframe")
        .arg("stitle")
        .arg("--max-target-seqs")
        .arg("5")
        .arg("--evalue")
        .arg("1e-5");
    if threads > 0 {
        command.arg("--threads").arg(threads.to_string());
    }
    run_checked_command(command, "diamond blastx")
}

fn run_checked_command(mut command: Command, label: &str) -> Result<()> {
    let output = command
        .output()
        .with_context(|| format!("failed to launch {label}"))?;
    if !output.status.success() {
        let stderr = String::from_utf8_lossy(&output.stderr);
        let stdout = String::from_utf8_lossy(&output.stdout);
        bail!(
            "{label} failed with status {} stdout={} stderr={}",
            output.status,
            stdout.trim(),
            stderr.trim()
        );
    }
    Ok(())
}

fn summarize_diamond_outfmt6(path: &Path) -> Result<(usize, usize)> {
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let reader = BufReader::new(file);
    let mut hits = 0_usize;
    let mut queries = HashSet::new();
    for line in reader.lines() {
        let line = line.with_context(|| format!("failed to read {}", path.display()))?;
        if line.trim().is_empty() {
            continue;
        }
        hits += 1;
        if let Some(query) = line.split('\t').next() {
            queries.insert(query.to_string());
        }
    }
    Ok((hits, queries.len()))
}

fn sidecar_path(path: &Path, suffix: &str) -> PathBuf {
    let file_name = path
        .file_name()
        .and_then(OsStr::to_str)
        .unwrap_or("mintx.out");
    path.with_file_name(format!("{file_name}.{suffix}"))
}

fn command_available(command: &str) -> bool {
    Command::new(command)
        .arg("--version")
        .output()
        .map(|output| output.status.success())
        .unwrap_or(false)
}

#[derive(Debug)]
struct ExclusiveLock {
    path: PathBuf,
}

impl ExclusiveLock {
    fn acquire(
        path: &Path,
        label: &str,
        target: &Path,
        url: &str,
        timeout: Duration,
        poll: Duration,
        stale_after: Duration,
    ) -> Result<Self> {
        let start = Instant::now();
        loop {
            reject_symlink(path)?;
            match OpenOptions::new().write(true).create_new(true).open(path) {
                Ok(mut file) => {
                    write_lock_metadata(&mut file, label, target, url)?;
                    return Ok(Self {
                        path: path.to_path_buf(),
                    });
                }
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {
                    if lock_is_stale(path, stale_after)? {
                        remove_file(path).with_context(|| {
                            format!("failed to remove stale lock {}", path.display())
                        })?;
                        continue;
                    }
                    if start.elapsed() >= timeout {
                        bail!("timed out waiting for {label} lock {}", path.display());
                    }
                    sleep(poll);
                }
                Err(error) => {
                    return Err(error)
                        .with_context(|| format!("failed to create lock {}", path.display()));
                }
            }
        }
    }
}

impl Drop for ExclusiveLock {
    fn drop(&mut self) {
        let _ = remove_file(&self.path);
    }
}

fn reject_symlink(path: &Path) -> Result<()> {
    match symlink_metadata(path) {
        Ok(metadata) if metadata.file_type().is_symlink() => {
            bail!("refusing to use symlink lock path {}", path.display())
        }
        Ok(_) => Ok(()),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(error) => Err(error).with_context(|| format!("failed to stat {}", path.display())),
    }
}

fn write_lock_metadata(file: &mut File, label: &str, target: &Path, url: &str) -> Result<()> {
    writeln!(file, "label\t{label}")?;
    writeln!(file, "pid\t{}", std::process::id())?;
    writeln!(file, "host\t{}", current_host())?;
    writeln!(file, "started_unix\t{}", unix_seconds())?;
    writeln!(file, "target\t{}", target.display())?;
    writeln!(file, "url\t{url}")?;
    Ok(())
}

fn lock_is_stale(path: &Path, stale_after: Duration) -> Result<bool> {
    let metadata = symlink_metadata(path)
        .with_context(|| format!("failed to inspect lock {}", path.display()))?;
    if metadata.file_type().is_symlink() {
        bail!("refusing to inspect symlink lock path {}", path.display());
    }
    if metadata
        .modified()
        .ok()
        .and_then(|modified| modified.elapsed().ok())
        .is_some_and(|age| age >= stale_after)
    {
        return Ok(true);
    }

    let lock = read_lock_metadata(path).unwrap_or_default();
    let same_host = lock
        .host
        .as_deref()
        .is_some_and(|host| host == current_host());
    if same_host {
        if let Some(pid) = lock.pid {
            if pid != std::process::id() && !process_alive(pid) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

#[derive(Default)]
struct LockMetadata {
    pid: Option<u32>,
    host: Option<String>,
}

fn read_lock_metadata(path: &Path) -> Result<LockMetadata> {
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let reader = BufReader::new(file);
    let mut metadata = LockMetadata::default();
    for line in reader.lines() {
        let line = line.with_context(|| format!("failed to read {}", path.display()))?;
        let Some((key, value)) = line.split_once('\t') else {
            continue;
        };
        match key {
            "pid" => metadata.pid = value.parse().ok(),
            "host" => metadata.host = Some(value.to_string()),
            _ => {}
        }
    }
    Ok(metadata)
}

fn process_alive(pid: u32) -> bool {
    Command::new("kill")
        .arg("-0")
        .arg(pid.to_string())
        .status()
        .map(|status| status.success())
        .unwrap_or(true)
}

fn current_host() -> String {
    if let Ok(host) = std::env::var("HOSTNAME") {
        if !host.is_empty() {
            return host;
        }
    }
    Command::new("hostname")
        .output()
        .ok()
        .and_then(|output| String::from_utf8(output.stdout).ok())
        .map(|host| host.trim().to_string())
        .filter(|host| !host.is_empty())
        .unwrap_or_else(|| "unknown".to_string())
}

fn unix_seconds() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|duration| duration.as_secs())
        .unwrap_or(0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::Compression;

    fn unique_temp_dir(label: &str) -> PathBuf {
        let path = std::env::temp_dir().join(format!(
            "mintx_{label}_{}_{}",
            std::process::id(),
            unix_seconds()
        ));
        create_dir_all(&path).unwrap();
        path
    }

    fn write_gzip(path: &Path, body: &[u8]) {
        let file = File::create(path).unwrap();
        let mut encoder = GzEncoder::new(file, Compression::default());
        encoder.write_all(body).unwrap();
        encoder.finish().unwrap();
    }

    #[test]
    fn swissprot_paths_are_release_scoped() {
        let root = PathBuf::from("/tmp/mintx-db-test");
        let paths = resolve_swissprot_paths(Some(&root), "2026/02").unwrap();
        assert_eq!(
            paths.fasta_path,
            root.join("swissprot")
                .join("2026_02")
                .join(SWISSPROT_FASTA_NAME)
        );
        assert_eq!(
            paths.lock_path,
            root.join("locks").join("swissprot_2026_02.lock")
        );
    }

    #[test]
    fn ensure_swissprot_copies_file_url_and_reuses_cache() {
        let temp = unique_temp_dir("swissprot_ensure");
        let source = temp.join("source.fa.gz");
        write_gzip(&source, b">sp|P1|TEST\nMADEUP\n");
        let db_dir = temp.join("db");
        let url = format!("file://{}", source.display());

        let first = ensure_swissprot(SwissProtEnsureOptions {
            db_dir: Some(db_dir.clone()),
            fasta: None,
            release: "test".to_string(),
            url: url.clone(),
            auto_download: true,
            lock_timeout: Duration::from_secs(2),
            lock_poll: Duration::from_millis(10),
            lock_stale: Duration::from_secs(60),
        })
        .unwrap();
        assert!(first.downloaded);
        assert!(first.fasta_path.exists());
        assert!(first.manifest_path.as_ref().unwrap().exists());

        remove_file(&source).unwrap();
        let second = ensure_swissprot(SwissProtEnsureOptions {
            db_dir: Some(db_dir),
            fasta: None,
            release: "test".to_string(),
            url,
            auto_download: true,
            lock_timeout: Duration::from_secs(2),
            lock_poll: Duration::from_millis(10),
            lock_stale: Duration::from_secs(60),
        })
        .unwrap();
        assert!(!second.downloaded);
        assert_eq!(first.fasta_path, second.fasta_path);
        std::fs::remove_dir_all(temp).ok();
    }

    #[test]
    fn explicit_swissprot_fasta_does_not_download() {
        let temp = unique_temp_dir("swissprot_explicit");
        let source = temp.join("explicit.fa.gz");
        write_gzip(&source, b">sp|P1|TEST\nMADEUP\n");
        let resource = ensure_swissprot(SwissProtEnsureOptions {
            db_dir: Some(temp.join("db")),
            fasta: Some(source.clone()),
            release: "test".to_string(),
            url: "file:///missing".to_string(),
            auto_download: false,
            lock_timeout: Duration::from_secs(1),
            lock_poll: Duration::from_millis(1),
            lock_stale: Duration::from_secs(60),
        })
        .unwrap();
        assert!(resource.explicit_fasta);
        assert_eq!(resource.fasta_path, source);
        std::fs::remove_dir_all(temp).ok();
    }

    #[test]
    fn sidecar_path_appends_suffix_to_file_name() {
        assert_eq!(
            sidecar_path(Path::new("/tmp/out.fa"), "swissprot.tsv"),
            PathBuf::from("/tmp/out.fa.swissprot.tsv")
        );
    }
}
