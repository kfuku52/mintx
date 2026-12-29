use std::collections::{HashMap, HashSet};
use std::fs::{copy, create_dir_all, rename, symlink_metadata, File, Metadata, OpenOptions};
use std::hash::{BuildHasherDefault, Hasher};
use std::io::{BufRead, BufReader, Read, Write};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::thread::sleep;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

use crate::http::{self, regular_metadata as cache_metadata};
use anyhow::{bail, ensure, Context, Result};
use clap::{Args, Subcommand, ValueEnum};
use flate2::read::MultiGzDecoder;
use mintx_v3::genetic_code::GeneticCode;

mod native;
mod translated;

pub const DEFAULT_SWISSPROT_RELEASE: &str = "current";
pub const DEFAULT_SWISSPROT_URL: &str =
    "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz";
const SWISSPROT_FASTA_NAME: &str = "uniprot_sprot.fasta.gz";
const SWISSPROT_DB_PREFIX_NAME: &str = "uniprot_sprot";
pub(crate) const DEFAULT_LOCK_TIMEOUT_SECS: u64 = 600;
pub(crate) const DEFAULT_LOCK_POLL_MS: u64 = 500;
const DEFAULT_LOCK_STALE_SECS: u64 = 21_600;
pub const DEFAULT_TOP_HIT_MIN_BITSCORE_MARGIN: f64 = 5.0;

type U64FastBuildHasher = BuildHasherDefault<U64FastHasher>;
type U64HashMap<V> = HashMap<u64, V, U64FastBuildHasher>;
type U64HashSet = HashSet<u64, U64FastBuildHasher>;

#[derive(Debug, Default)]
struct U64FastHasher {
    hash: u64,
}

impl Hasher for U64FastHasher {
    #[inline(always)]
    fn finish(&self) -> u64 {
        self.hash
    }

    #[inline(always)]
    fn write(&mut self, bytes: &[u8]) {
        let mut hash = 0xcbf29ce484222325_u64;
        for byte in bytes {
            hash ^= u64::from(*byte);
            hash = hash.wrapping_mul(0x100000001b3);
        }
        self.hash = hash;
    }

    #[inline(always)]
    fn write_u64(&mut self, value: u64) {
        self.hash = mix_u64_for_hash(value);
    }

    #[inline(always)]
    fn write_u32(&mut self, value: u32) {
        self.hash = mix_u64_for_hash(u64::from(value));
    }
}

#[inline(always)]
fn mix_u64_for_hash(mut value: u64) -> u64 {
    value ^= value >> 30;
    value = value.wrapping_mul(0xbf58476d1ce4e5b9);
    value ^= value >> 27;
    value = value.wrapping_mul(0x94d049bb133111eb);
    value ^ (value >> 31)
}

#[derive(Copy, Clone, Debug, Eq, PartialEq, ValueEnum)]
pub enum SwissProtGuideMode {
    /// Do not use Swiss-Prot evidence.
    Off,
    /// Annotate the primary output FASTA with Swiss-Prot/DIAMOND BLASTX hits.
    Annotate,
    /// Annotate with an internal translated k-mer sketch instead of DIAMOND.
    Sketch,
    /// Search Swiss-Prot in process with six-frame translation and gapped alignment.
    Native,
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

    /// Versioned BUSCO lineage name, local directory or tar.gz for completeness.
    #[arg(long, required_if_eq("resource", "completeness"))]
    lineage: Option<String>,

    /// Cooperative RSS budget for the completeness index, e.g. 2G.
    #[arg(long, value_name = "SIZE")]
    max_memory: Option<mintx_v3::MemoryLimit>,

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

    /// Poll interval in milliseconds while waiting for a DB lock. Zero uses 1 ms.
    #[arg(long, default_value_t = DEFAULT_LOCK_POLL_MS)]
    db_lock_poll_ms: u64,

    /// Compatibility option. Kernel locks are released when their owner exits.
    #[arg(long, hide = true, default_value_t = DEFAULT_LOCK_STALE_SECS)]
    db_lock_stale_secs: u64,

    /// Also build or reuse the DIAMOND database used by Swiss-Prot BLASTX annotation.
    #[arg(long)]
    diamond_db: bool,

    /// DIAMOND executable used when --diamond-db is enabled.
    #[arg(long, default_value = "diamond")]
    diamond_bin: PathBuf,

    /// DIAMOND threads used when --diamond-db is enabled.
    #[arg(long, default_value_t = 1)]
    diamond_threads: usize,
}

#[derive(Copy, Clone, Debug, Eq, PartialEq, ValueEnum)]
enum DbResource {
    Completeness,
    Swissprot,
}

#[derive(Args, Debug, Clone)]
pub struct SwissProtArgs {
    #[command(subcommand)]
    command: SwissProtCommand,
}

#[derive(Subcommand, Debug, Clone)]
enum SwissProtCommand {
    /// Annotate a query FASTA and optional candidate FASTAs with Swiss-Prot hits.
    Annotate(SwissProtAnnotateArgs),
}

#[derive(Args, Debug, Clone)]
struct SwissProtAnnotateArgs {
    /// Primary query FASTA. Active modes require a regular file or a symlink to one.
    #[arg(long)]
    query: PathBuf,

    /// Swiss-Prot evidence mode. The default uses DIAMOND BLASTX.
    #[arg(long, value_enum, default_value_t = SwissProtGuideMode::Annotate)]
    mode: SwissProtGuideMode,

    /// NCBI genetic code for translating all query FASTAs (1-6, 9-16, 21-33).
    #[arg(long, default_value = "1", value_name = "ID")]
    genetic_code: GeneticCode,

    /// Swiss-Prot hits for the primary query (DIAMOND outfmt6 TSV[.gz]).
    #[arg(long)]
    evidence_out: Option<PathBuf>,

    /// Bind new TSV[.gz] hits to the query and code in a .json sidecar for workflow annotate.
    #[arg(long, requires = "evidence_out")]
    bind_query: bool,

    /// Candidate FASTA to annotate as LABEL=PATH. May be repeated.
    #[arg(long = "candidate-fasta")]
    candidate_fastas: Vec<String>,

    /// Summary of Swiss-Prot evidence for candidate FASTA records (TSV[.gz]).
    #[arg(long)]
    candidate_summary: Option<PathBuf>,

    /// Shared MinTx DB directory. Defaults to MINTX_DB_DIR, XDG cache, or ~/.cache/mintx/db.
    #[arg(long)]
    db_dir: Option<PathBuf>,

    /// Explicit Swiss-Prot FASTA(.gz), bypassing cache download.
    #[arg(long)]
    swissprot_fasta: Option<PathBuf>,

    /// Swiss-Prot FASTA release label used for cache layout.
    #[arg(long, default_value = DEFAULT_SWISSPROT_RELEASE)]
    swissprot_release: String,

    /// Swiss-Prot FASTA URL. Primarily useful for tests and mirrored deployments.
    #[arg(long, default_value = DEFAULT_SWISSPROT_URL)]
    swissprot_url: String,

    /// Refuse to download a missing Swiss-Prot database file.
    #[arg(long)]
    no_auto_download_db: bool,

    /// DIAMOND executable used for BLASTX annotation.
    #[arg(long, default_value = "diamond")]
    diamond_bin: PathBuf,

    /// Thread budget for DIAMOND or native search. Zero selects available parallelism.
    #[arg(long, visible_alias = "threads", default_value_t = 1)]
    diamond_threads: usize,

    /// Minimum top-hit bitscore margin for an unambiguous hit (finite and non-negative).
    #[arg(
        long,
        default_value_t = DEFAULT_TOP_HIT_MIN_BITSCORE_MARGIN,
        allow_hyphen_values = true,
        value_parser = parse_bitscore_margin
    )]
    top_hit_min_bitscore_margin: f64,

    /// In sketch mode, skip query peptide k-mers whose query fanout is above this limit. Zero disables.
    #[arg(long, default_value_t = 0)]
    sketch_max_query_fanout: usize,

    /// Maximum time to wait for another process holding the DB lock.
    #[arg(long, default_value_t = DEFAULT_LOCK_TIMEOUT_SECS)]
    db_lock_timeout_secs: u64,

    /// Poll interval in milliseconds while waiting for a DB lock. Zero uses 1 ms.
    #[arg(long, default_value_t = DEFAULT_LOCK_POLL_MS)]
    db_lock_poll_ms: u64,

    /// Compatibility option. Kernel locks are released when their owner exits.
    #[arg(long, hide = true, default_value_t = DEFAULT_LOCK_STALE_SECS)]
    db_lock_stale_secs: u64,
}

fn parse_bitscore_margin(value: &str) -> Result<f64> {
    let margin: f64 = value.parse()?;
    ensure!(
        margin.is_finite() && margin >= 0.0,
        "must be finite and non-negative"
    );
    Ok(margin)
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
}

impl SwissProtEnsureOptions {
    pub fn from_annotation_args(
        db_dir: Option<&Path>,
        fasta: Option<&Path>,
        release: &str,
        url: &str,
        no_auto_download_db: bool,
        lock_timeout_secs: u64,
        lock_poll_ms: u64,
    ) -> Self {
        Self {
            db_dir: db_dir.map(Path::to_path_buf),
            fasta: fasta.map(Path::to_path_buf),
            release: release.to_string(),
            url: url.to_string(),
            auto_download: !no_auto_download_db,
            lock_timeout: Duration::from_secs(lock_timeout_secs),
            lock_poll: Duration::from_millis(lock_poll_ms),
        }
    }
}

#[derive(Debug, Clone)]
pub struct SwissProtResource {
    pub db_root: PathBuf,
    pub release: String,
    pub fasta_path: PathBuf,
    pub downloaded: bool,
    pub bytes: u64,
    pub lock_wait_ms: u128,
}

#[derive(Debug, Clone)]
pub struct SwissProtAnnotationStats {
    pub candidates: usize,
    pub candidate_summary: Option<SwissProtCandidateSummaryStats>,
}

#[derive(Debug, Clone, Default)]
pub struct SwissProtGuidanceStats {
    pub records: usize,
    pub records_with_hits: usize,
    pub strong_unique_records: usize,
    pub ambiguous_top_hit_records: usize,
    pub discordant_hsps_records: usize,
    pub no_hit_records: usize,
}

#[derive(Debug, Clone)]
pub struct SwissProtCandidateSummaryStats {
    pub path: PathBuf,
    pub records: usize,
    pub records_with_hits: usize,
    pub strong_unique_records: usize,
    pub ambiguous_records: usize,
    pub discordant_hsps_records: usize,
    pub no_hit_records: usize,
    pub monotonic_records: usize,
}

#[derive(Debug, Clone)]
pub struct SwissProtQuery {
    pub label: String,
    pub fasta_path: PathBuf,
    pub evidence_path: Option<PathBuf>,
}

#[derive(Debug, Clone)]
pub struct SwissProtAnnotationOptions {
    pub genetic_code: GeneticCode,
    pub ensure: SwissProtEnsureOptions,
    pub diamond_bin: PathBuf,
    pub diamond_threads: usize,
    pub evidence_out: Option<PathBuf>,
    pub candidate_queries: Vec<SwissProtQuery>,
    pub candidate_summary_out: Option<PathBuf>,
    pub top_hit_min_bitscore_margin: f64,
    pub sketch_max_query_fanout: usize,
}

impl SwissProtAnnotationOptions {
    /// Check the entire operation before creating any cache files. Include the
    /// files themselves as well as directories to catch hard links and symlinks
    /// leading out of the cache.
    pub(crate) fn validate_paths(
        &self,
        mode: SwissProtGuideMode,
        inputs: &[(&str, Option<&Path>)],
        outputs: &[(&str, Option<&Path>)],
    ) -> Result<()> {
        let mut inputs = inputs.to_vec();
        let mut reserved = Vec::new();
        let mut managed = Vec::new();
        let source = &self.ensure;
        let (root, fasta) = if let Some(path) = &source.fasta {
            (
                path.parent().unwrap_or(Path::new(".")).to_owned(),
                path.clone(),
            )
        } else {
            let paths = resolve_swissprot_paths(source.db_dir.as_deref(), &source.release)?;
            inputs.push(("Swiss-Prot mirror", local_source(&source.url)));
            reserved.extend([
                ("Swiss-Prot release", paths.release_dir),
                ("Swiss-Prot lock", paths.lock_path.with_extension("flock")),
                ("legacy Swiss-Prot lock", paths.lock_path),
            ]);
            managed.extend([
                ("Swiss-Prot download", paths.partial_path.clone()),
                (
                    "Swiss-Prot checkpoint",
                    paths.partial_path.with_extension("part.resume"),
                ),
                ("Swiss-Prot manifest", paths.manifest_path),
                ("Swiss-Prot verification", paths.stamp_path),
            ]);
            (paths.db_root, paths.fasta_path)
        };
        inputs.push(("Swiss-Prot FASTA", Some(&fasta)));
        let cache = source
            .db_dir
            .as_ref()
            .or(source.fasta.is_none().then_some(&root));
        if let Some(cache) = cache {
            reserved.extend([
                ("Swiss-Prot cache", cache.join("swissprot")),
                ("completeness cache", cache.join("completeness")),
                ("DB locks", cache.join("locks")),
            ]);
        }
        if mode == SwissProtGuideMode::Annotate {
            let lock = diamond_lock(&root, &source.release);
            managed.push(("DIAMOND database", diamond_index(&fasta)));
            inputs.push(("diamond-bin", Some(&self.diamond_bin)));
            reserved.extend([
                ("DIAMOND locks", root.join("locks")),
                ("DIAMOND lock", lock.with_extension("flock")),
                ("legacy DIAMOND lock", lock),
            ]);
            if let Some(path) =
                std::env::var_os("PATH").filter(|_| self.diamond_bin.components().count() == 1)
            {
                reserved.extend(
                    std::env::split_paths(&path)
                        .map(|dir| dir.join(&self.diamond_bin))
                        .filter(|bin| bin.is_file())
                        .map(|bin| ("diamond-bin", bin)),
                );
            }
        }
        // Cache installation can itself replace files supplied as reads.
        let cache_files: Vec<_> = managed
            .iter()
            .map(|(label, path)| (*label, Some(path.as_path())))
            .collect();
        mintx_io::paths::validate_paths(&inputs, &cache_files, None)?;
        inputs.extend(cache_files);
        inputs.extend(
            reserved
                .iter()
                .map(|(label, path)| (*label, Some(path.as_path()))),
        );
        mintx_io::paths::validate_paths(&inputs, outputs, None)
    }
}

pub fn run(args: SwissProtArgs) -> Result<()> {
    match args.command {
        SwissProtCommand::Annotate(args) => run_annotate(args),
    }
}

pub fn run_db(args: DbArgs) -> Result<()> {
    match args.command {
        DbCommand::Ensure(args) => match args.resource {
            DbResource::Completeness => {
                ensure!(!args.diamond_db, "--diamond-db is for swissprot");
                let db = crate::db::ensure(
                    args.lineage.as_deref().context("missing --lineage")?,
                    args.db_dir.as_deref(),
                    args.no_auto_download_db,
                    Duration::from_secs(args.db_lock_timeout_secs),
                    Duration::from_millis(args.db_lock_poll_ms),
                    args.max_memory.unwrap_or_default(),
                )?;
                eprintln!(
                    "mintx: completeness {} {} markers={} sha256={}",
                    db.index.name(),
                    db.index.creation_date(),
                    db.index.marker_count(),
                    db.source
                );
                Ok(())
            }
            DbResource::Swissprot => {
                ensure!(args.lineage.is_none(), "--lineage is for completeness");
                ensure!(
                    args.max_memory.is_none(),
                    "--max-memory is for completeness"
                );
                let resource = ensure_swissprot(SwissProtEnsureOptions {
                    db_dir: args.db_dir,
                    fasta: None,
                    release: args.swissprot_release,
                    url: args.swissprot_url,
                    auto_download: !args.no_auto_download_db,
                    lock_timeout: Duration::from_secs(args.db_lock_timeout_secs),
                    lock_poll: Duration::from_millis(args.db_lock_poll_ms),
                })?;
                eprintln!(
                    "mintx: swissprot fasta={} bytes={} downloaded={} wait_ms={}",
                    resource.fasta_path.display(),
                    resource.bytes,
                    resource.downloaded,
                    resource.lock_wait_ms
                );
                if args.diamond_db {
                    let db_build = ensure_diamond_db(
                        &resource,
                        &args.diamond_bin,
                        args.diamond_threads,
                        Duration::from_secs(args.db_lock_timeout_secs),
                        Duration::from_millis(args.db_lock_poll_ms),
                    )?;
                    eprintln!(
                        "mintx: swissprot diamond_db={} created={}",
                        db_build.db_path.display(),
                        db_build.created
                    );
                }
                Ok(())
            }
        },
    }
}

fn run_annotate(args: SwissProtAnnotateArgs) -> Result<()> {
    let stats = annotate_search(
        &args.query,
        args.mode,
        SwissProtAnnotationOptions {
            genetic_code: args.genetic_code,
            ensure: SwissProtEnsureOptions::from_annotation_args(
                args.db_dir.as_deref(),
                args.swissprot_fasta.as_deref(),
                &args.swissprot_release,
                &args.swissprot_url,
                args.no_auto_download_db,
                args.db_lock_timeout_secs,
                args.db_lock_poll_ms,
            ),
            diamond_bin: args.diamond_bin,
            diamond_threads: args.diamond_threads,
            evidence_out: args.evidence_out,
            candidate_queries: candidate_queries_from_specs(&args.candidate_fastas)?,
            candidate_summary_out: args.candidate_summary,
            top_hit_min_bitscore_margin: args.top_hit_min_bitscore_margin,
            sketch_max_query_fanout: args.sketch_max_query_fanout,
        },
        args.bind_query,
    )?;
    if let Some(stats) = stats {
        eprintln!(
            "mintx: swissprot annotate query={} candidates={} summary={}",
            args.query.display(),
            stats.candidates,
            stats
                .candidate_summary
                .as_ref()
                .map(|summary| summary.path.display().to_string())
                .unwrap_or_else(|| "none".to_string())
        );
    }
    Ok(())
}

pub fn candidate_queries_from_specs(specs: &[String]) -> Result<Vec<SwissProtQuery>> {
    let mut queries = Vec::new();
    for spec in specs {
        let Some((label, path)) = spec.split_once('=') else {
            bail!("--candidate-fasta must use LABEL=PATH, got {spec}");
        };
        if label.is_empty() || path.is_empty() {
            bail!("--candidate-fasta must use non-empty LABEL=PATH, got {spec}");
        }
        queries.push(SwissProtQuery {
            label: label.to_string(),
            fasta_path: PathBuf::from(path),
            evidence_path: None,
        });
    }
    Ok(queries)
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
            fasta_path: fasta,
            downloaded: false,
            bytes: metadata.len(),
            lock_wait_ms: 0,
        });
    }

    let paths = resolve_swissprot_paths(options.db_dir.as_deref(), &options.release)?;
    let (bytes, downloaded, lock_wait_ms) = ensure_cached_fasta(&paths, &options)?;
    Ok(SwissProtResource {
        db_root: paths.db_root,
        release: options.release,
        fasta_path: paths.fasta_path,
        downloaded,
        bytes,
        lock_wait_ms,
    })
}

#[derive(PartialEq, Eq)]
struct CacheIdentity {
    bytes: u64,
    modified: SystemTime,
    #[cfg(unix)]
    device: u64,
    #[cfg(unix)]
    inode: u64,
    #[cfg(unix)]
    changed: (i64, i64),
}

fn cache_identity(metadata: &Metadata) -> Result<CacheIdentity> {
    #[cfg(unix)]
    use std::os::unix::fs::MetadataExt;
    Ok(CacheIdentity {
        bytes: metadata.len(),
        modified: metadata.modified()?,
        #[cfg(unix)]
        device: metadata.dev(),
        #[cfg(unix)]
        inode: metadata.ino(),
        #[cfg(unix)]
        changed: (metadata.ctime(), metadata.ctime_nsec()),
    })
}

impl CacheIdentity {
    fn stamp(&self) -> Result<String> {
        // Device is useful for live comparisons but is not part of gzip-verified-v1.
        let modified = self.modified.duration_since(UNIX_EPOCH)?.as_nanos();
        let stamp = format!("{} {modified}", self.bytes);
        #[cfg(unix)]
        let stamp = format!(
            "{stamp} {} {} {}",
            self.inode, self.changed.0, self.changed.1
        );
        Ok(stamp)
    }
}

fn recheck_cache_entry(path: &Path, before: Option<&Metadata>) -> Result<()> {
    let current = cache_metadata(path)?;
    ensure!(
        before.map(cache_identity).transpose()?
            == current.as_ref().map(cache_identity).transpose()?,
        "Swiss-Prot cache file changed during validation: {}",
        path.display()
    );
    Ok(())
}

fn cache_is_read_only(error: &anyhow::Error) -> bool {
    error
        .chain()
        .filter_map(|cause| cause.downcast_ref::<std::io::Error>())
        .any(|e| {
            matches!(
                e.kind(),
                std::io::ErrorKind::PermissionDenied | std::io::ErrorKind::ReadOnlyFilesystem
            )
        })
}

fn stage_verification_stamp(
    paths: &SwissProtPaths,
    metadata: &Metadata,
) -> Result<tempfile::NamedTempFile> {
    let stamp = cache_identity(metadata)?.stamp()?;
    let mut marker = tempfile::NamedTempFile::new_in(&paths.release_dir)?;
    marker.write_all(stamp.as_bytes())?;
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let read_bits = metadata.permissions().mode() & 0o444;
        marker
            .as_file()
            .set_permissions(std::fs::Permissions::from_mode(0o600 | read_bits))?;
    }
    Ok(marker)
}

fn finalize_cached_fasta(
    paths: &SwissProtPaths,
    lock: &File,
    checked: &Metadata,
    previous_stamp: Option<&Metadata>,
) -> Result<()> {
    let marker = stage_verification_stamp(paths, checked);
    // Only stamp I/O is optional on a read-only mirror. Never suppress a
    // failed consistency check, even when staging the stamp failed.
    verify_cache_lock(lock, &paths.lock_path)?;
    recheck_cache_entry(&paths.fasta_path, Some(checked))?;
    recheck_cache_entry(&paths.stamp_path, previous_stamp)?;
    let recorded = marker.and_then(|marker| {
        if previous_stamp.is_some() {
            marker.persist(&paths.stamp_path)?;
        } else {
            marker.persist_noclobber(&paths.stamp_path)?;
        }
        Ok(())
    });
    if let Err(error) = recorded {
        if !cache_is_read_only(&error) {
            return Err(error);
        }
    }
    Ok(())
}

fn ensure_cached_fasta(
    paths: &SwissProtPaths,
    options: &SwissProtEnsureOptions,
) -> Result<(u64, bool, u128)> {
    let stamp_path = &paths.stamp_path;
    let verified_bytes = || -> Result<Option<u64>> {
        let Some(metadata) = cache_metadata(&paths.fasta_path)? else {
            return Ok(None);
        };
        if !matches!(http::regular_size(stamp_path)?, Some(1..=512)) {
            return Ok(None);
        }
        let stamp = cache_identity(&metadata)?.stamp()?;
        Ok(
            (std::fs::read_to_string(stamp_path).ok().as_deref() == Some(&stamp))
                .then_some(metadata.len()),
        )
    };
    if let Some(bytes) = verified_bytes()? {
        return Ok((bytes, false, 0));
    }
    let start = Instant::now();
    let acquire = || -> Result<File> {
        create_dir_all(&paths.release_dir)?;
        create_dir_all(&paths.lock_dir)?;
        acquire_cache_lock(&paths.lock_path, options.lock_timeout, options.lock_poll)
    };
    let lock = match acquire() {
        Ok(lock) => lock,
        Err(error) if cache_is_read_only(&error) && paths.fasta_path.is_file() => {
            // Shared read-only mirrors cannot record the validation stamp.
            let checked = validate_gzip_nonempty(&paths.fasta_path)?;
            recheck_cache_entry(&paths.fasta_path, Some(&checked))?;
            return Ok((checked.len(), false, 0));
        }
        Err(error) => return Err(error),
    };
    let waited = start.elapsed().as_millis();
    if let Some(bytes) = verified_bytes()? {
        return Ok((bytes, false, waited));
    }
    let local = local_source(&options.url);
    let check_writes = |install_reason: Option<&str>| -> Result<()> {
        if let Some(reason) = install_reason {
            check_fasta_install(&paths.fasta_path, reason)?;
        }
        // Revalidating a cached FASTA writes only the stamp.
        if let Some(mirror) = local {
            mintx_io::paths::validate_paths(
                &[("Swiss-Prot mirror", Some(mirror))],
                &[
                    (
                        "Swiss-Prot manifest",
                        install_reason
                            .is_some()
                            .then_some(paths.manifest_path.as_path()),
                    ),
                    ("Swiss-Prot verification", Some(stamp_path)),
                ],
                None,
            )?;
        }
        Ok(())
    };
    let cached = cache_metadata(&paths.fasta_path)?;
    let (reason, previous_stamp) = if let Some(before) = &cached {
        let previous_stamp = cache_metadata(stamp_path)?;
        match validate_gzip_nonempty(&paths.fasta_path) {
            Ok(checked) => {
                check_writes(None)?;
                finalize_cached_fasta(paths, &lock, &checked, previous_stamp.as_ref())?;
                return Ok((checked.len(), false, waited));
            }
            Err(error) => {
                let invalid = format!(
                    "invalid cached Swiss-Prot gzip FASTA {}",
                    paths.fasta_path.display()
                );
                if !options.auto_download {
                    return Err(error).context(invalid);
                }
                // A concurrent edit can also cause a decoding error. Do not
                // mistake a changed cache entry for a file to repair.
                recheck_cache_entry(&paths.fasta_path, Some(before))?;
                recheck_cache_entry(stamp_path, previous_stamp.as_ref())?;
                (format!("{invalid}: {error:#}"), previous_stamp)
            }
        }
    } else {
        let missing = format!(
            "Swiss-Prot FASTA is missing at {}",
            paths.fasta_path.display()
        );
        ensure!(
            options.auto_download,
            "{missing} and automatic DB download is disabled"
        );
        (missing, cache_metadata(stamp_path)?)
    };
    let previous_manifest = cache_metadata(&paths.manifest_path)?;
    check_writes(Some(&reason))?;
    if cached.is_some() {
        eprintln!("mintx: {reason}, downloading again");
    }
    if local.is_none() {
        http::Download {
            name: &options.release,
            urls: std::slice::from_ref(&options.url),
            size: None,
            md5: None,
        }
        .fetch(&paths.partial_path)
        .context("downloading Swiss-Prot FASTA")?;
    }
    let staging = tempfile::tempdir_in(&paths.release_dir)?;
    let staged = staging.path().join(SWISSPROT_FASTA_NAME);
    if let Some(local) = local {
        // Opening a FIFO would block while holding the cache lock.
        let copy_context = || format!("failed to copy local DB file {}", local.display());
        ensure!(
            local.metadata().with_context(copy_context)?.is_file(),
            "local Swiss-Prot mirror {} is not a regular file",
            local.display()
        );
        copy(local, &staged).with_context(copy_context)?;
    } else {
        // A failed format check must not leave a poisoned partial.
        rename(&paths.partial_path, &staged)?;
    }
    let staged_metadata = validate_gzip_nonempty(&staged)
        .context("downloaded Swiss-Prot file is not valid gzip FASTA")?;
    write_manifest(
        &staging.path().join("manifest.tsv"),
        &options.release,
        &options.url,
        &paths.fasta_path,
        staged_metadata.len(),
    )?;
    // A copy, download or gzip validation can take a long time. Recheck
    // the whole installation before publishing even the manifest.
    verify_cache_lock(&lock, &paths.lock_path)?;
    check_writes(Some(&reason))?;
    recheck_cache_entry(&paths.fasta_path, cached.as_ref())?;
    recheck_cache_entry(&paths.manifest_path, previous_manifest.as_ref())?;
    recheck_cache_entry(stamp_path, previous_stamp.as_ref())?;
    rename(staging.path().join("manifest.tsv"), &paths.manifest_path)?;
    rename(&staged, &paths.fasta_path)?;
    let installed =
        cache_metadata(&paths.fasta_path)?.context("missing installed Swiss-Prot FASTA")?;
    stage_verification_stamp(paths, &installed)?.persist(stamp_path)?;
    Ok((installed.len(), true, waited))
}

pub fn annotate_output_with_swissprot(
    query_fasta: &Path,
    mode: SwissProtGuideMode,
    options: SwissProtAnnotationOptions,
) -> Result<Option<SwissProtAnnotationStats>> {
    annotate_search(query_fasta, mode, options, false)
}

fn annotate_search(
    query_fasta: &Path,
    mode: SwissProtGuideMode,
    mut options: SwissProtAnnotationOptions,
    bind_query: bool,
) -> Result<Option<SwissProtAnnotationStats>> {
    ensure!(
        !bind_query
            || matches!(
                mode,
                SwissProtGuideMode::Native | SwissProtGuideMode::Annotate
            ),
        "--bind-query requires native or DIAMOND alignment evidence"
    );
    if mode == SwissProtGuideMode::Off {
        return Ok(None);
    }
    // Evidence validation reopens the query, so reject streams without opening them.
    match query_fasta.metadata() {
        Ok(metadata) => ensure!(
            metadata.is_file(),
            "Swiss-Prot query FASTA {} is not a regular file",
            query_fasta.display()
        ),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => bail!(
            "Swiss-Prot annotate mode requires an existing query FASTA at {}",
            query_fasta.display()
        ),
        Err(error) => {
            return Err(error).with_context(|| {
                format!(
                    "failed to inspect Swiss-Prot query FASTA {}",
                    query_fasta.display()
                )
            })
        }
    }

    let lock_timeout = options.ensure.lock_timeout;
    let lock_poll = options.ensure.lock_poll;
    let evidence_path = options
        .evidence_out
        .take()
        .unwrap_or_else(|| sidecar_path(query_fasta, "swissprot.tsv"));
    let mut inputs = vec![("query FASTA", Some(query_fasta))];
    let mut annotations = vec![AnnotationInput {
        label: "primary_output".to_string(),
        query_fasta: query_fasta.to_path_buf(),
        evidence_path,
    }];
    for candidate in &options.candidate_queries {
        // Even a skipped FASTA is an input that no output may replace.
        let path = candidate.fasta_path.as_path();
        inputs.push(("candidate FASTA", Some(path)));
        if let Some(reason) = candidate_skip_reason(path)? {
            eprintln!(
                "warning: skipping --candidate-fasta {}={} ({reason})",
                candidate.label,
                path.display()
            );
            continue;
        }
        annotations.push(AnnotationInput {
            label: candidate.label.clone(),
            query_fasta: path.to_path_buf(),
            evidence_path: candidate
                .evidence_path
                .clone()
                .unwrap_or_else(|| sidecar_path(path, "swissprot.tsv")),
        });
    }
    let destinations: Vec<_> = annotations
        .iter()
        .map(|input| input.evidence_path.clone())
        .collect();
    let summary_path = options.candidate_summary_out.take().or_else(|| {
        (annotations.len() > 1).then(|| sidecar_path(query_fasta, "swissprot.candidates.tsv"))
    });
    let receipt = bind_query.then(|| mintx_io::paths::append_suffix(&destinations[0], ".json"));
    let mut tracked = crate::sample::state::Inputs::default();
    let mut outputs = vec![
        ("Swiss-Prot evidence", Some(destinations[0].as_path())),
        ("Swiss-Prot evidence manifest", receipt.as_deref()),
        ("candidate summary", summary_path.as_deref()),
    ];
    outputs.extend(
        destinations[1..]
            .iter()
            .map(|path| ("candidate evidence", Some(path.as_path()))),
    );
    let check_new = || -> Result<()> {
        for (_, path) in &outputs {
            if let Some(path) = path {
                mintx_io::paths::require_absent("bind-query", path)?;
            }
        }
        Ok(())
    };
    if bind_query {
        check_new()?;
        tracked.add(query_fasta)?;
    }
    options.validate_paths(mode, &inputs, &outputs)?;
    let resource = ensure_swissprot(options.ensure.clone())?;
    let mut reference = None;
    if bind_query && mode == SwissProtGuideMode::Native {
        tracked.add(&resource.fasta_path)?;
        reference = Some(&resource.fasta_path);
    }
    let diamond;
    // A search can leave a partial TSV or exit successfully without producing
    // a file. Start with absent paths and publish only after parsing the hits.
    let mut staging_dirs = Vec::new();
    for input in &mut annotations {
        let parent = input
            .evidence_path
            .parent()
            .filter(|dir| !dir.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        create_dir_all(parent)?;
        let staging = tempfile::tempdir_in(parent)?;
        input.evidence_path = staging.path().join("evidence.tsv");
        staging_dirs.push(staging);
    }
    if mode == SwissProtGuideMode::Native {
        native::search(
            &annotations,
            &resource.fasta_path,
            options.genetic_code,
            options.diamond_threads,
        )?;
    } else if mode == SwissProtGuideMode::Sketch {
        run_swissprot_sketch_batch(
            &annotations,
            &resource.fasta_path,
            options.sketch_max_query_fanout,
            options.genetic_code,
        )?;
    } else {
        diamond = ensure_diamond_db(
            &resource,
            &options.diamond_bin,
            options.diamond_threads,
            lock_timeout,
            lock_poll,
        )?;
        if bind_query {
            tracked.add(&diamond.db_path)?;
            reference = Some(&diamond.db_path);
        }
        for input in &annotations {
            run_diamond_blastx(
                &input.query_fasta,
                &diamond.db_prefix_path,
                &input.evidence_path,
                &options.diamond_bin,
                options.diamond_threads,
                options.genetic_code,
            )?;
        }
        // DIAMOND may have changed any destination. Check the whole set before
        // publishing even the candidate summary.
        options.validate_paths(mode, &inputs, &outputs)?;
    }

    if bind_query {
        tracked.add(&annotations[0].evidence_path)?;
        tracked.verify()?;
    }
    // Validate the primary evidence even when no candidate summary was requested.
    summarize_query_annotation_guidance(
        query_fasta,
        &annotations[0].evidence_path,
        options.top_hit_min_bitscore_margin,
    )?;
    let candidates = &annotations[1..];
    let publish = |pins: Option<&crate::sample::state::Inputs>| -> Result<_> {
        let summary = summary_path
            .as_deref()
            .map(|path| {
                let final_paths = destinations[1..].iter().map(PathBuf::as_path);
                write_candidate_summary(
                    path,
                    candidates.iter().zip(final_paths),
                    options.top_hit_min_bitscore_margin,
                )
            })
            .transpose()?;
        for (input, path) in annotations.iter().zip(&destinations).rev() {
            publish_evidence(&input.evidence_path, path, pins)
                .with_context(|| format!("publishing Swiss-Prot evidence {}", path.display()))?;
        }
        Ok(summary)
    };
    let candidate_summary = if let Some(sidecar) = &receipt {
        let database = crate::db::fingerprint(reference.context("missing search reference")?)?;
        let catalog = crate::db::fingerprint(query_fasta)?;
        tracked.verify()?;
        check_new()?;
        // The writer hashes stored bytes, including any gzip framing. Keep
        // the files pinned during inventory and publish the binding last.
        let cwd = std::env::current_dir()?;
        let paths = destinations
            .iter()
            .chain(&summary_path)
            .map(|p| cwd.join(p));
        let ((summary, actual), hashes) = mintx_io::output::with_tracked_outputs(paths, || {
            let summary = publish(Some(&tracked))?;
            tracked.add(&destinations[0])?;
            let actual = crate::db::fingerprint(&destinations[0])?;
            tracked.verify()?;
            Ok((summary, actual))
        })?;
        ensure!(actual == hashes[0], "changed Swiss-Prot evidence");
        let binding = serde_json::json!({
            "schema":1, "genetic_code":options.genetic_code.number(),
            "mintx_version":env!("CARGO_PKG_VERSION"),
            "engine":if mode == SwissProtGuideMode::Native {"native"} else {"diamond"},
            "database_sha256":database,
            "top_hit_min_bitscore_margin":options.top_hit_min_bitscore_margin,
            "catalog_sha256":catalog,
            "hits_sha256":actual
        });
        crate::workflow::save(sidecar, &binding)?;
        summary
    } else {
        publish(None)?
    };
    Ok(Some(SwissProtAnnotationStats {
        candidates: candidates.len(),
        candidate_summary,
    }))
}

#[derive(Debug, Clone)]
struct SwissProtPaths {
    db_root: PathBuf,
    release_dir: PathBuf,
    lock_dir: PathBuf,
    fasta_path: PathBuf,
    partial_path: PathBuf,
    manifest_path: PathBuf,
    stamp_path: PathBuf,
    lock_path: PathBuf,
}

fn resolve_swissprot_paths(db_dir: Option<&Path>, release: &str) -> Result<SwissProtPaths> {
    let db_root = resolve_db_root(db_dir)?;
    let release = sanitize_path_component(release);
    if release == "." || release == ".." {
        bail!("Swiss-Prot release must name a cache subdirectory");
    }
    let release_dir = db_root.join("swissprot").join(&release);
    let lock_dir = db_root.join("locks");
    Ok(SwissProtPaths {
        db_root,
        fasta_path: release_dir.join(SWISSPROT_FASTA_NAME),
        partial_path: release_dir.join(format!(".{SWISSPROT_FASTA_NAME}.part")),
        manifest_path: release_dir.join("manifest.tsv"),
        stamp_path: release_dir.join("gzip-verified-v1"),
        lock_path: lock_dir.join(format!("swissprot_{release}.lock")),
        release_dir,
        lock_dir,
    })
}

pub(crate) fn resolve_db_root(db_dir: Option<&Path>) -> Result<PathBuf> {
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

fn candidate_skip_reason(path: &Path) -> Result<Option<&'static str>> {
    match path.metadata() {
        Ok(metadata) if !metadata.is_file() => Ok(Some("not a regular file")),
        Ok(metadata) if metadata.len() == 0 => Ok(Some("empty file")),
        Ok(_) => Ok(None),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(Some("missing file")),
        Err(error) => Err(error).with_context(|| format!("failed to stat {}", path.display())),
    }
}

fn local_source(url: &str) -> Option<&Path> {
    url.strip_prefix("file://")
        .or_else(|| (!url.contains("://")).then_some(url))
        .map(Path::new)
}

fn validate_gzip_nonempty(path: &Path) -> Result<Metadata> {
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    // Bind validation to the opened file before the first read.
    let checked = file.metadata()?;
    let mut decoder = BufReader::new(MultiGzDecoder::new(file));
    let mut header = [0_u8; 1];
    decoder.read_exact(&mut header)?;
    if header[0] != b'>' {
        bail!("missing FASTA header in {}", path.display());
    }
    // A gzip containing only a description is not a usable database.
    decoder.skip_until(b'\n')?;
    loop {
        let bytes = decoder.fill_buf()?;
        ensure!(!bytes.is_empty(), "missing FASTA sequence");
        if let Some(byte) = bytes.iter().find(|b| !b.is_ascii_whitespace()) {
            ensure!(*byte != b'>', "empty first FASTA sequence");
            break;
        }
        let len = bytes.len();
        decoder.consume(len);
    }
    // Consume all gzip members so decompression checks their trailers before publication.
    std::io::copy(&mut decoder, &mut std::io::sink())?;
    Ok(checked)
}

fn manifest_url(url: &str) -> String {
    let Some((scheme, rest)) = url
        .split_once("://")
        .filter(|(scheme, _)| scheme.eq_ignore_ascii_case("https"))
    else {
        // Local paths and file:// mirrors can have literal '?' and '#' in their names.
        return url.to_owned();
    };
    let base = rest.split_once(['?', '#']).map_or(rest, |(base, _)| base);
    // Only an '@' in the authority separates userinfo from the host.
    let (authority, path) = base.split_at(base.find('/').unwrap_or(base.len()));
    let host_port = authority
        .rsplit_once('@')
        .map_or(authority, |(_, host)| host);
    format!("{scheme}://{host_port}{path}")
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
    writeln!(file, "release\t{}", sanitize_tsv(release))?;
    writeln!(file, "url\t{}", sanitize_tsv(&manifest_url(url)))?;
    writeln!(
        file,
        "fasta_path\t{}",
        sanitize_tsv(&fasta_path.to_string_lossy())
    )?;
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

fn diamond_index(fasta: &Path) -> PathBuf {
    fasta.with_file_name(format!("{SWISSPROT_DB_PREFIX_NAME}.dmnd"))
}

// Check even without --diamond-db because a later search could reuse the index.
fn check_fasta_install(fasta: &Path, reason: &str) -> Result<()> {
    let index = diamond_index(fasta);
    let conflict = || format!("{reason}. Use --db-dir with a fresh cache directory");
    if diamond_index_ready(&index).with_context(conflict)? {
        bail!(
            "{} to avoid pairing a new FASTA with DIAMOND index {}",
            conflict(),
            index.display()
        );
    }
    Ok(())
}

// Only a missing entry or a plain empty file is safe to replace.
fn diamond_index_ready(path: &Path) -> Result<bool> {
    let entry = match symlink_metadata(path) {
        Ok(entry) => entry,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(false),
        Err(error) => {
            return Err(error).with_context(|| format!("failed to stat {}", path.display()))
        }
    };
    if entry.is_symlink() {
        let target = path
            .metadata()
            .with_context(|| format!("failed to resolve DIAMOND index link {}", path.display()))?;
        ensure!(
            target.is_file() && target.len() > 0,
            "DIAMOND index link {} must point to a non-empty regular file",
            path.display()
        );
        return Ok(true);
    }
    ensure!(
        entry.is_file(),
        "DIAMOND index {} is not a regular file",
        path.display()
    );
    Ok(entry.len() > 0)
}

fn diamond_lock(root: &Path, release: &str) -> PathBuf {
    root.join("locks").join(format!(
        "swissprot_{}_diamond.lock",
        sanitize_path_component(release)
    ))
}

fn ensure_diamond_db(
    resource: &SwissProtResource,
    diamond_bin: &Path,
    threads: usize,
    lock_timeout: Duration,
    lock_poll: Duration,
) -> Result<DiamondDbBuild> {
    let release_dir = resource
        .fasta_path
        .parent()
        .map(Path::to_path_buf)
        .unwrap_or_else(|| resource.db_root.join("swissprot").join(&resource.release));
    let mut db = DiamondDbBuild {
        db_prefix_path: release_dir.join(SWISSPROT_DB_PREFIX_NAME),
        db_path: diamond_index(&resource.fasta_path),
        created: false,
    };
    if diamond_index_ready(&db.db_path)? {
        return Ok(db);
    }

    let lock_dir = resource.db_root.join("locks");
    create_dir_all(&lock_dir)
        .with_context(|| format!("failed to create {}", lock_dir.display()))?;
    let lock_path = diamond_lock(&resource.db_root, &resource.release);
    let lock = acquire_cache_lock(&lock_path, lock_timeout, lock_poll)?;
    if diamond_index_ready(&db.db_path)? {
        return Ok(db);
    }

    let staging = tempfile::tempdir_in(&release_dir)?;
    let staged = staging.path().join(SWISSPROT_DB_PREFIX_NAME);
    let mut command = Command::new(diamond_bin);
    command
        .arg("makedb")
        .arg("--in")
        .arg(&resource.fasta_path)
        .arg("--db")
        .arg(&staged);
    if threads > 0 {
        command.arg("--threads").arg(threads.to_string());
    }
    run_checked_command(command, "diamond makedb")?;
    let built = staged.with_extension("dmnd");
    let output = symlink_metadata(&built).with_context(|| {
        format!(
            "failed to inspect diamond makedb output {}",
            built.display()
        )
    })?;
    ensure!(
        output.is_file() && output.len() > 0,
        "diamond makedb did not produce a non-empty regular file at {}",
        built.display()
    );
    // The destination or lock path may have changed while makedb was running.
    if !diamond_index_ready(&db.db_path)? {
        verify_cache_lock(&lock, &lock_path)?;
        rename(built, &db.db_path)?;
        db.created = true;
    }
    Ok(db)
}

fn run_diamond_blastx(
    query_fasta: &Path,
    db_prefix_path: &Path,
    evidence_path: &Path,
    diamond_bin: &Path,
    threads: usize,
    code: GeneticCode,
) -> Result<()> {
    if let Some(parent) = evidence_path.parent() {
        if !parent.as_os_str().is_empty() {
            create_dir_all(parent)
                .with_context(|| format!("failed to create {}", parent.display()))?;
        }
    }
    let search = |mode: &str, query: &Path, output: &Path| {
        let mut command = Command::new(diamond_bin);
        command
            .arg(mode)
            .arg("--db")
            .arg(db_prefix_path)
            .arg("--query")
            .arg(query)
            .arg("--out")
            .arg(output)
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
        command
    };
    let mut command = search("blastx", query_fasta, evidence_path);
    if code != GeneticCode::Standard {
        command
            .arg("--query-gencode")
            .arg(code.number().to_string());
    }
    let output = command
        .output()
        .context("failed to launch diamond blastx")?;
    if !output.status.success()
        && code != GeneticCode::Standard
        && String::from_utf8_lossy(&output.stderr).lines().any(|line| {
            line.trim()
                .eq_ignore_ascii_case("Error: Invalid genetic code id.")
        })
    {
        eprintln!(
            "mintx: DIAMOND blastx rejected genetic code {}. Using six-frame translation and blastp with per-frame statistics.",
            code.number()
        );
        translated::search(query_fasta, evidence_path, code, |query, out| {
            run_checked_command(search("blastp", query, out), "diamond blastp")
        })
    } else {
        check_command_output(output, "diamond blastx")
    }
}

const SWISSPROT_SKETCH_K: usize = 5;
const SWISSPROT_SKETCH_MAX_TARGETS: usize = 5;

#[derive(Debug, Clone)]
struct FastaRecord {
    id: String,
    title: String,
    seq: Vec<u8>,
}

#[derive(Debug, Clone)]
struct SketchHit {
    subject_id: String,
    subject_title: String,
    score: usize,
    query_len: usize,
    subject_len: usize,
    frame: i8,
}

#[derive(Debug, Clone)]
struct QuerySketch {
    id: String,
    len: usize,
    best_frame: i8,
    output_idx: usize,
}

#[derive(Debug, Clone)]
struct AnnotationInput {
    label: String,
    query_fasta: PathBuf,
    evidence_path: PathBuf,
}

#[derive(Debug, Clone, Default)]
struct SketchAnnotationRunStats {
    hits: usize,
    queries_with_hits: usize,
    proteins_scanned: usize,
    query_posting_kmers: usize,
    query_posting_edges: usize,
    query_posting_capacity: usize,
    query_posting_max_fanout: usize,
    query_posting_fanout1_kmers: usize,
    query_posting_fanout2_kmers: usize,
    query_posting_fanout3_4_kmers: usize,
    query_posting_fanout5_8_kmers: usize,
    query_posting_fanout9_16_kmers: usize,
    query_posting_fanout17_plus_kmers: usize,
    matching_kmer_events: usize,
    unique_matching_kmers: usize,
    max_unique_matching_kmers_per_protein: usize,
    query_score_update_events: usize,
    query_score_update_fanout1_events: usize,
    query_score_update_fanout2_events: usize,
    query_score_update_fanout3_4_events: usize,
    query_score_update_fanout5_8_events: usize,
    query_score_update_fanout9_16_events: usize,
    query_score_update_fanout17_plus_events: usize,
    skipped_high_fanout_kmers: usize,
    skipped_high_fanout_score_updates: usize,
    pruned_high_fanout_posting_kmers: usize,
    pruned_high_fanout_posting_edges: usize,
    max_touched_queries_per_protein: usize,
    query_count_ms: u128,
    posting_alloc_ms: u128,
    query_fill_ms: u128,
    protein_scan_ms: u128,
}

#[cfg(test)]
fn run_swissprot_sketch(
    query_fasta: &Path,
    swissprot_fasta: &Path,
    evidence_path: &Path,
    code: GeneticCode,
) -> Result<()> {
    let input = AnnotationInput {
        label: "query".to_string(),
        query_fasta: query_fasta.to_path_buf(),
        evidence_path: evidence_path.to_path_buf(),
    };
    run_swissprot_sketch_batch(&[input], swissprot_fasta, 0, code)?;
    Ok(())
}

fn run_swissprot_sketch_batch(
    inputs: &[AnnotationInput],
    swissprot_fasta: &Path,
    max_query_fanout: usize,
    code: GeneticCode,
) -> Result<Vec<SketchAnnotationRunStats>> {
    for input in inputs {
        if let Some(parent) = input.evidence_path.parent() {
            if !parent.as_os_str().is_empty() {
                create_dir_all(parent)
                    .with_context(|| format!("failed to create {}", parent.display()))?;
            }
        }
    }
    let mut queries = Vec::<QuerySketch>::new();
    let mut query_posting_counts = U64HashMap::<u32>::default();
    let query_count_start = Instant::now();
    for (output_idx, input) in inputs.iter().enumerate() {
        append_query_sketch_counts(
            &input.query_fasta,
            code,
            output_idx,
            &mut queries,
            &mut query_posting_counts,
        )?;
    }
    let query_count_ms = query_count_start.elapsed().as_millis();
    let posting_alloc_start = Instant::now();
    let (mut query_postings, mut query_posting_edges, pruned_posting_stats) =
        allocate_query_postings(query_posting_counts, max_query_fanout);
    let posting_alloc_ms = posting_alloc_start.elapsed().as_millis();
    let query_fill_start = Instant::now();
    let mut filled_queries = 0_usize;
    for input in inputs {
        fill_query_sketch_postings(
            &input.query_fasta,
            code,
            &mut filled_queries,
            &mut query_postings,
            &mut query_posting_edges,
        )?;
    }
    ensure!(
        filled_queries == queries.len(),
        "Swiss-Prot sketch query posting fill mismatch: filled {} queries but counted {}",
        filled_queries,
        queries.len()
    );
    finalize_query_postings(&mut query_postings);
    let posting_stats = summarize_query_postings(&query_postings, &query_posting_edges);
    let query_fill_ms = query_fill_start.elapsed().as_millis();
    if query_postings.is_empty() {
        return write_empty_swissprot_sketch_outputs(
            inputs,
            posting_stats,
            pruned_posting_stats,
            query_count_ms,
            posting_alloc_ms,
            query_fill_ms,
        );
    }
    let mut query_hits = vec![Vec::<SketchHit>::new(); queries.len()];
    let mut seen_matching_kmers = ProteinKmerDeduper::default();
    let mut query_scores = vec![0_u32; queries.len()];
    let mut touched_queries = Vec::<usize>::new();
    let mut proteins_scanned = 0_usize;
    let mut matching_kmer_events = 0_usize;
    let mut unique_matching_kmers = 0_usize;
    let mut max_unique_matching_kmers_per_protein = 0_usize;
    let mut query_score_update_fanouts = QueryScoreUpdateFanoutCounters::default();
    let skipped_high_fanout_kmers = 0_usize;
    let skipped_high_fanout_score_updates = 0_usize;
    let mut max_touched_queries_per_protein = 0_usize;
    let protein_scan_start = Instant::now();
    for_each_fasta_record(swissprot_fasta, |protein| {
        seen_matching_kmers.clear();
        touched_queries.clear();
        if protein.seq.len() < SWISSPROT_SKETCH_K {
            return Ok(());
        }
        proteins_scanned += 1;
        for_each_peptide_kmer(&protein.seq, |kmer| {
            if let Some(query_ids) = query_postings.get(&kmer) {
                matching_kmer_events += 1;
                if !seen_matching_kmers.insert(kmer) {
                    return;
                }
                query_ids.add_to_scores(
                    &query_posting_edges,
                    &mut query_scores,
                    &mut touched_queries,
                    &mut query_score_update_fanouts,
                );
            }
        });
        unique_matching_kmers += seen_matching_kmers.len();
        max_unique_matching_kmers_per_protein =
            max_unique_matching_kmers_per_protein.max(seen_matching_kmers.len());
        max_touched_queries_per_protein =
            max_touched_queries_per_protein.max(touched_queries.len());
        for query_idx in &touched_queries {
            let score = query_scores[*query_idx] as usize;
            query_scores[*query_idx] = 0;
            if !should_keep_sketch_hit(&query_hits[*query_idx], score, &protein.id) {
                continue;
            }
            let query = &queries[*query_idx];
            insert_sketch_hit(
                &mut query_hits[*query_idx],
                SketchHit {
                    subject_id: protein.id.clone(),
                    subject_title: protein.title.clone(),
                    score,
                    query_len: query.len,
                    subject_len: protein.seq.len(),
                    frame: query.best_frame,
                },
            );
        }
        Ok(())
    })?;
    let protein_scan_ms = protein_scan_start.elapsed().as_millis();
    let mut writers = inputs
        .iter()
        .map(|input| {
            File::create(&input.evidence_path)
                .with_context(|| format!("failed to create {}", input.evidence_path.display()))
        })
        .collect::<Result<Vec<_>>>()?;
    let mut run_stats = vec![SketchAnnotationRunStats::default(); inputs.len()];
    for stats in &mut run_stats {
        stats.proteins_scanned = proteins_scanned;
        stats.query_posting_kmers = posting_stats.kmers;
        stats.query_posting_edges = posting_stats.edges;
        stats.query_posting_capacity = posting_stats.capacity;
        stats.query_posting_max_fanout = posting_stats.max_fanout;
        stats.query_posting_fanout1_kmers = posting_stats.fanout1_kmers;
        stats.query_posting_fanout2_kmers = posting_stats.fanout2_kmers;
        stats.query_posting_fanout3_4_kmers = posting_stats.fanout3_4_kmers;
        stats.query_posting_fanout5_8_kmers = posting_stats.fanout5_8_kmers;
        stats.query_posting_fanout9_16_kmers = posting_stats.fanout9_16_kmers;
        stats.query_posting_fanout17_plus_kmers = posting_stats.fanout17_plus_kmers;
        stats.matching_kmer_events = matching_kmer_events;
        stats.unique_matching_kmers = unique_matching_kmers;
        stats.max_unique_matching_kmers_per_protein = max_unique_matching_kmers_per_protein;
        stats.query_score_update_events = query_score_update_fanouts.total_events();
        stats.query_score_update_fanout1_events = query_score_update_fanouts.fanout1_events;
        stats.query_score_update_fanout2_events = query_score_update_fanouts.fanout2_events;
        stats.query_score_update_fanout3_4_events = query_score_update_fanouts.fanout3_4_events;
        stats.query_score_update_fanout5_8_events = query_score_update_fanouts.fanout5_8_events;
        stats.query_score_update_fanout9_16_events = query_score_update_fanouts.fanout9_16_events;
        stats.query_score_update_fanout17_plus_events =
            query_score_update_fanouts.fanout17_plus_events;
        stats.skipped_high_fanout_kmers = skipped_high_fanout_kmers;
        stats.skipped_high_fanout_score_updates = skipped_high_fanout_score_updates;
        stats.pruned_high_fanout_posting_kmers = pruned_posting_stats.kmers;
        stats.pruned_high_fanout_posting_edges = pruned_posting_stats.edges;
        stats.max_touched_queries_per_protein = max_touched_queries_per_protein;
        stats.query_count_ms = query_count_ms;
        stats.posting_alloc_ms = posting_alloc_ms;
        stats.query_fill_ms = query_fill_ms;
        stats.protein_scan_ms = protein_scan_ms;
    }
    for (query, hits) in queries.iter().zip(query_hits.iter_mut()) {
        hits.sort_by(|left, right| {
            right
                .score
                .cmp(&left.score)
                .then_with(|| left.subject_id.cmp(&right.subject_id))
        });
        hits.truncate(SWISSPROT_SKETCH_MAX_TARGETS);
        if !hits.is_empty() {
            run_stats[query.output_idx].queries_with_hits += 1;
        }
        for hit in hits {
            let aligned_nt = hit.query_len.min(hit.score.saturating_mul(3).max(1));
            writeln!(
                writers[query.output_idx],
                "{}\t{}\t100.0\t{}\t0\t0\t1\t{}\t1\t{}\t1e-5\t{}\t{}\t{}",
                query.id,
                hit.subject_id,
                hit.score,
                aligned_nt,
                hit.subject_len.min(hit.score.max(1)),
                hit.score,
                hit.frame,
                sanitize_tsv_text(&hit.subject_title)
            )?;
            run_stats[query.output_idx].hits += 1;
        }
    }
    Ok(run_stats)
}

fn write_empty_swissprot_sketch_outputs(
    inputs: &[AnnotationInput],
    posting_stats: QueryPostingStats,
    pruned_posting_stats: PrunedQueryPostingStats,
    query_count_ms: u128,
    posting_alloc_ms: u128,
    query_fill_ms: u128,
) -> Result<Vec<SketchAnnotationRunStats>> {
    for input in inputs {
        File::create(&input.evidence_path)
            .with_context(|| format!("failed to create {}", input.evidence_path.display()))?;
    }
    let mut run_stats = vec![SketchAnnotationRunStats::default(); inputs.len()];
    for stats in &mut run_stats {
        stats.query_posting_kmers = posting_stats.kmers;
        stats.query_posting_edges = posting_stats.edges;
        stats.query_posting_capacity = posting_stats.capacity;
        stats.query_posting_max_fanout = posting_stats.max_fanout;
        stats.query_posting_fanout1_kmers = posting_stats.fanout1_kmers;
        stats.query_posting_fanout2_kmers = posting_stats.fanout2_kmers;
        stats.query_posting_fanout3_4_kmers = posting_stats.fanout3_4_kmers;
        stats.query_posting_fanout5_8_kmers = posting_stats.fanout5_8_kmers;
        stats.query_posting_fanout9_16_kmers = posting_stats.fanout9_16_kmers;
        stats.query_posting_fanout17_plus_kmers = posting_stats.fanout17_plus_kmers;
        stats.pruned_high_fanout_posting_kmers = pruned_posting_stats.kmers;
        stats.pruned_high_fanout_posting_edges = pruned_posting_stats.edges;
        stats.query_count_ms = query_count_ms;
        stats.posting_alloc_ms = posting_alloc_ms;
        stats.query_fill_ms = query_fill_ms;
    }
    Ok(run_stats)
}

fn append_query_sketch_counts(
    query_fasta: &Path,
    code: GeneticCode,
    output_idx: usize,
    sketches: &mut Vec<QuerySketch>,
    query_posting_counts: &mut U64HashMap<u32>,
) -> Result<()> {
    let mut query_kmers = U64HashSet::default();
    for_each_fasta_record(query_fasta, |query| {
        reset_query_kmer_scratch(&mut query_kmers, query.seq.len());
        let best_frame = add_translated_query_kmers(&query.seq, code, &mut query_kmers);
        if query_kmers.is_empty() {
            return Ok(());
        }
        let query_idx = sketches.len();
        if query_idx > u32::MAX as usize {
            bail!(
                "Swiss-Prot sketch has too many query records for compact postings: {}",
                query_idx + 1
            );
        }
        for kmer in &query_kmers {
            let count = query_posting_counts.entry(*kmer).or_insert(0);
            *count = count
                .checked_add(1)
                .context("Swiss-Prot sketch query posting count overflow")?;
        }
        sketches.push(QuerySketch {
            id: query.id,
            len: query.seq.len(),
            best_frame,
            output_idx,
        });
        Ok(())
    })
}

fn allocate_query_postings(
    query_posting_counts: U64HashMap<u32>,
    max_query_fanout: usize,
) -> (
    U64HashMap<QueryPostingList>,
    Vec<u32>,
    PrunedQueryPostingStats,
) {
    let mut pruned = PrunedQueryPostingStats::default();
    let edge_count = query_posting_counts
        .values()
        .filter(|count| {
            let fanout = **count as usize;
            fanout > 2 && (max_query_fanout == 0 || fanout <= max_query_fanout)
        })
        .map(|count| *count as usize)
        .sum();
    let edges = vec![0_u32; edge_count];
    let mut edge_offset = 0_usize;
    let retained_count = query_posting_counts
        .values()
        .filter(|count| max_query_fanout == 0 || **count as usize <= max_query_fanout)
        .count();
    let mut query_postings = U64HashMap::<QueryPostingList>::with_capacity_and_hasher(
        retained_count,
        U64FastBuildHasher::default(),
    );
    for (kmer, count) in query_posting_counts {
        if max_query_fanout > 0 && count as usize > max_query_fanout {
            pruned.kmers += 1;
            pruned.edges += count as usize;
            continue;
        }
        let posting = if count > 2 {
            let offset = edge_offset;
            edge_offset += count as usize;
            QueryPostingList::pack_many_build(offset, count as usize)
        } else {
            QueryPostingList::default()
        };
        query_postings.insert(kmer, posting);
    }
    debug_assert_eq!(edge_offset, edges.len());
    (query_postings, edges, pruned)
}

fn fill_query_sketch_postings(
    query_fasta: &Path,
    code: GeneticCode,
    next_query_idx: &mut usize,
    query_postings: &mut U64HashMap<QueryPostingList>,
    query_posting_edges: &mut [u32],
) -> Result<()> {
    let mut query_kmers = U64HashSet::default();
    for_each_fasta_record(query_fasta, |query| {
        reset_query_kmer_scratch(&mut query_kmers, query.seq.len());
        add_translated_query_kmers(&query.seq, code, &mut query_kmers);
        if query_kmers.is_empty() {
            return Ok(());
        }
        let query_idx = *next_query_idx;
        ensure!(
            query_idx <= u32::MAX as usize,
            "Swiss-Prot sketch has too many query records for compact postings: {}",
            query_idx + 1
        );
        for kmer in &query_kmers {
            if let Some(posting) = query_postings.get_mut(kmer) {
                posting.push_counted(query_idx as u32, query_posting_edges)?;
            }
        }
        *next_query_idx += 1;
        Ok(())
    })
}

fn finalize_query_postings(query_postings: &mut U64HashMap<QueryPostingList>) {
    for posting in query_postings.values_mut() {
        posting.finalize_counted();
    }
}

fn reset_query_kmer_scratch(kmers: &mut U64HashSet, nt_len: usize) {
    kmers.clear();
    let codons_per_strand = nt_len / 3;
    let per_strand_kmers = codons_per_strand.saturating_sub(SWISSPROT_SKETCH_K - 1);
    let expected = per_strand_kmers.saturating_mul(2).min(16_384);
    if kmers.capacity() < expected {
        kmers.reserve(expected - kmers.capacity());
    }
}

const QUERY_POSTING_TAG_MASK: u128 = 0b11;
const QUERY_POSTING_TAG_EMPTY: u128 = 0;
const QUERY_POSTING_TAG_ONE: u128 = 1;
const QUERY_POSTING_TAG_TWO: u128 = 2;
const QUERY_POSTING_TAG_MANY: u128 = 3;
const QUERY_POSTING_SHIFT_A: u32 = 2;
const QUERY_POSTING_SHIFT_B: u32 = 34;
const QUERY_POSTING_SHIFT_LEN: u32 = 66;
const QUERY_POSTING_U32_MASK: u128 = u32::MAX as u128;

#[derive(Debug, Clone, Copy, Default)]
struct QueryPostingList {
    packed: u128,
}

impl QueryPostingList {
    fn push_counted(&mut self, query_idx: u32, edges: &mut [u32]) -> Result<()> {
        match self.tag() {
            QUERY_POSTING_TAG_EMPTY => {
                self.packed = Self::pack_one(query_idx);
            }
            QUERY_POSTING_TAG_ONE => {
                self.packed = Self::pack_two(self.first(), query_idx);
            }
            QUERY_POSTING_TAG_TWO => {
                bail!("Swiss-Prot query posting received more records than counted");
            }
            QUERY_POSTING_TAG_MANY => {
                let filled = self.many_filled();
                ensure!(
                    filled < self.many_len(edges),
                    "Swiss-Prot query posting received more records than counted"
                );
                edges[self.many_offset() + filled] = query_idx;
                self.set_many_filled(filled + 1);
            }
            _ => unreachable!(),
        }
        Ok(())
    }

    fn len(&self, edges: &[u32]) -> usize {
        match self.tag() {
            QUERY_POSTING_TAG_EMPTY => 0,
            QUERY_POSTING_TAG_ONE => 1,
            QUERY_POSTING_TAG_TWO => 2,
            QUERY_POSTING_TAG_MANY => self.many_len(edges),
            _ => unreachable!(),
        }
    }

    fn capacity(&self, edges: &[u32]) -> usize {
        match self.tag() {
            QUERY_POSTING_TAG_EMPTY => 0,
            QUERY_POSTING_TAG_ONE => 1,
            QUERY_POSTING_TAG_TWO => 2,
            QUERY_POSTING_TAG_MANY => self.many_len(edges),
            _ => unreachable!(),
        }
    }

    #[inline(always)]
    fn add_to_scores(
        &self,
        edges: &[u32],
        query_scores: &mut [u32],
        touched_queries: &mut Vec<usize>,
        fanouts: &mut QueryScoreUpdateFanoutCounters,
    ) {
        match self.tag() {
            QUERY_POSTING_TAG_EMPTY => {}
            QUERY_POSTING_TAG_ONE => {
                add_query_score(self.first() as usize, query_scores, touched_queries);
                fanouts.fanout1_events += 1;
            }
            QUERY_POSTING_TAG_TWO => {
                add_query_score(self.first() as usize, query_scores, touched_queries);
                add_query_score(self.second() as usize, query_scores, touched_queries);
                fanouts.fanout2_events += 2;
            }
            QUERY_POSTING_TAG_MANY => {
                let offset = self.many_offset();
                let len = self.many_len(edges);
                for query_idx in &edges[offset..offset + len] {
                    add_query_score(*query_idx as usize, query_scores, touched_queries);
                }
                fanouts.add_many_len(len);
            }
            _ => unreachable!(),
        }
    }

    #[inline(always)]
    fn tag(&self) -> u128 {
        self.packed & QUERY_POSTING_TAG_MASK
    }

    #[inline(always)]
    fn first(&self) -> u32 {
        ((self.packed >> QUERY_POSTING_SHIFT_A) & QUERY_POSTING_U32_MASK) as u32
    }

    #[inline(always)]
    fn second(&self) -> u32 {
        ((self.packed >> QUERY_POSTING_SHIFT_B) & QUERY_POSTING_U32_MASK) as u32
    }

    #[inline(always)]
    fn many_offset(&self) -> usize {
        ((self.packed >> QUERY_POSTING_SHIFT_A) & QUERY_POSTING_U32_MASK) as usize
    }

    #[inline(always)]
    fn many_len(&self, _edges: &[u32]) -> usize {
        ((self.packed >> QUERY_POSTING_SHIFT_B) & QUERY_POSTING_U32_MASK) as usize
    }

    fn many_filled(&self) -> usize {
        (self.packed >> QUERY_POSTING_SHIFT_LEN) as usize
    }

    fn set_many_filled(&mut self, filled: usize) {
        let cleared = self.packed & ((1_u128 << QUERY_POSTING_SHIFT_LEN) - 1);
        self.packed = cleared | ((filled as u128) << QUERY_POSTING_SHIFT_LEN);
    }

    fn finalize_counted(&mut self) {
        if self.tag() != QUERY_POSTING_TAG_MANY {
            return;
        }
        debug_assert_eq!(self.many_filled(), self.many_len(&[]));
        self.set_many_filled(0);
    }

    fn pack_one(query_idx: u32) -> u128 {
        QUERY_POSTING_TAG_ONE | ((query_idx as u128) << QUERY_POSTING_SHIFT_A)
    }

    fn pack_two(first: u32, second: u32) -> u128 {
        QUERY_POSTING_TAG_TWO
            | ((first as u128) << QUERY_POSTING_SHIFT_A)
            | ((second as u128) << QUERY_POSTING_SHIFT_B)
    }

    fn pack_many_build(offset: usize, len: usize) -> Self {
        debug_assert!(offset <= u32::MAX as usize);
        debug_assert!(len <= u32::MAX as usize);
        let packed = QUERY_POSTING_TAG_MANY
            | ((offset as u128) << QUERY_POSTING_SHIFT_A)
            | ((len as u128) << QUERY_POSTING_SHIFT_B);
        Self { packed }
    }
}

#[derive(Debug, Default, Clone, Copy)]
struct QueryScoreUpdateFanoutCounters {
    fanout1_events: usize,
    fanout2_events: usize,
    fanout3_4_events: usize,
    fanout5_8_events: usize,
    fanout9_16_events: usize,
    fanout17_plus_events: usize,
}

impl QueryScoreUpdateFanoutCounters {
    #[inline(always)]
    fn add_many_len(&mut self, len: usize) {
        match len {
            0 | 1 => self.fanout1_events += len,
            2 => self.fanout2_events += len,
            3..=4 => self.fanout3_4_events += len,
            5..=8 => self.fanout5_8_events += len,
            9..=16 => self.fanout9_16_events += len,
            _ => self.fanout17_plus_events += len,
        }
    }

    fn total_events(&self) -> usize {
        self.fanout1_events
            + self.fanout2_events
            + self.fanout3_4_events
            + self.fanout5_8_events
            + self.fanout9_16_events
            + self.fanout17_plus_events
    }
}

#[inline(always)]
fn add_query_score(query_idx: usize, query_scores: &mut [u32], touched_queries: &mut Vec<usize>) {
    let score = &mut query_scores[query_idx];
    if *score == 0 {
        touched_queries.push(query_idx);
    }
    *score += 1;
}

const PROTEIN_KMER_DEDUPER_SMALL_LIMIT: usize = 64;

#[derive(Debug)]
struct ProteinKmerDeduper {
    small: [u64; PROTEIN_KMER_DEDUPER_SMALL_LIMIT],
    small_len: usize,
    large: U64HashSet,
}

impl Default for ProteinKmerDeduper {
    fn default() -> Self {
        Self {
            small: [0; PROTEIN_KMER_DEDUPER_SMALL_LIMIT],
            small_len: 0,
            large: U64HashSet::default(),
        }
    }
}

impl ProteinKmerDeduper {
    #[inline(always)]
    fn clear(&mut self) {
        self.small_len = 0;
        self.large.clear();
    }

    #[inline(always)]
    fn insert(&mut self, kmer: u64) -> bool {
        if self.large.is_empty() && self.small_len < PROTEIN_KMER_DEDUPER_SMALL_LIMIT {
            if self.small[..self.small_len].contains(&kmer) {
                return false;
            }
            self.small[self.small_len] = kmer;
            self.small_len += 1;
            return true;
        }
        if self.large.is_empty() {
            self.large
                .extend(self.small[..self.small_len].iter().copied());
        }
        self.large.insert(kmer)
    }

    #[inline(always)]
    fn len(&self) -> usize {
        if self.large.is_empty() {
            self.small_len
        } else {
            self.large.len()
        }
    }
}

#[derive(Debug, Clone, Copy, Default)]
struct PrunedQueryPostingStats {
    kmers: usize,
    edges: usize,
}

#[derive(Debug, Clone, Copy, Default)]
struct QueryPostingStats {
    kmers: usize,
    edges: usize,
    capacity: usize,
    max_fanout: usize,
    fanout1_kmers: usize,
    fanout2_kmers: usize,
    fanout3_4_kmers: usize,
    fanout5_8_kmers: usize,
    fanout9_16_kmers: usize,
    fanout17_plus_kmers: usize,
}

fn summarize_query_postings(
    query_postings: &U64HashMap<QueryPostingList>,
    edges: &[u32],
) -> QueryPostingStats {
    let mut stats = QueryPostingStats {
        kmers: query_postings.len(),
        ..QueryPostingStats::default()
    };
    for query_ids in query_postings.values() {
        let fanout = query_ids.len(edges);
        stats.edges += fanout;
        stats.capacity += query_ids.capacity(edges);
        stats.max_fanout = stats.max_fanout.max(fanout);
        match fanout {
            0 => {}
            1 => stats.fanout1_kmers += 1,
            2 => stats.fanout2_kmers += 1,
            3..=4 => stats.fanout3_4_kmers += 1,
            5..=8 => stats.fanout5_8_kmers += 1,
            9..=16 => stats.fanout9_16_kmers += 1,
            _ => stats.fanout17_plus_kmers += 1,
        }
    }
    stats
}

fn insert_sketch_hit(hits: &mut Vec<SketchHit>, hit: SketchHit) {
    if hits.len() < SWISSPROT_SKETCH_MAX_TARGETS {
        hits.push(hit);
        return;
    }
    let mut worst_idx = 0;
    for idx in 1..hits.len() {
        if sketch_hit_better(&hits[worst_idx], &hits[idx]) {
            worst_idx = idx;
        }
    }
    if sketch_hit_better(&hit, &hits[worst_idx]) {
        hits[worst_idx] = hit;
    }
}

fn should_keep_sketch_hit(hits: &[SketchHit], score: usize, subject_id: &str) -> bool {
    if hits.len() < SWISSPROT_SKETCH_MAX_TARGETS {
        return true;
    }
    hits.iter().any(|hit| {
        score > hit.score || (score == hit.score && subject_id < hit.subject_id.as_str())
    })
}

fn sketch_hit_better(left: &SketchHit, right: &SketchHit) -> bool {
    left.score > right.score || (left.score == right.score && left.subject_id < right.subject_id)
}

fn for_each_fasta_record<F>(path: &Path, mut callback: F) -> Result<()>
where
    F: FnMut(FastaRecord) -> Result<()>,
{
    let reader = mintx_io::open_text(path)?;
    let mut current_id = String::new();
    let mut current_title = String::new();
    let mut current_seq = Vec::<u8>::new();
    for line in reader.lines() {
        let line = line.with_context(|| format!("failed to read {}", path.display()))?;
        if let Some(header) = line.strip_prefix('>') {
            if !current_id.is_empty() {
                callback(FastaRecord {
                    id: current_id,
                    title: current_title,
                    seq: current_seq,
                })?;
                current_seq = Vec::new();
            }
            current_title = header.to_string();
            current_id = header
                .split_whitespace()
                .next()
                .unwrap_or(header)
                .to_string();
        } else {
            current_seq.extend(
                line.trim()
                    .as_bytes()
                    .iter()
                    .map(|base| base.to_ascii_uppercase()),
            );
        }
    }
    if !current_id.is_empty() {
        callback(FastaRecord {
            id: current_id,
            title: current_title,
            seq: current_seq,
        })?;
    }
    Ok(())
}

const FRAMES: [i8; 6] = [1, 2, 3, -1, -2, -3];

fn translated_frame(
    seq: &[u8],
    code: GeneticCode,
    frame: i8,
) -> impl Iterator<Item = Option<u8>> + '_ {
    let offset = usize::from(frame.unsigned_abs()) - 1;
    let len = seq.len().saturating_sub(offset) / 3;
    (0..len).map(move |i| {
        let pos = offset + 3 * i;
        if frame > 0 {
            code.translate(&seq[pos..pos + 3])
        } else {
            let end = seq.len() - pos;
            let codon = [seq[end - 1], seq[end - 2], seq[end - 3]].map(mintx_kmer::complement_base);
            code.translate(&codon)
        }
    })
}

fn add_translated_query_kmers(seq: &[u8], code: GeneticCode, kmers: &mut U64HashSet) -> i8 {
    let mut best_frame = 1_i8;
    let mut best_frame_len = 0_usize;
    for frame in FRAMES {
        let len = add_frame_kmers(translated_frame(seq, code, frame), kmers);
        if len > best_frame_len {
            best_frame = frame;
            best_frame_len = len;
        }
    }
    best_frame
}

fn add_frame_kmers(frame: impl Iterator<Item = Option<u8>>, kmers: &mut U64HashSet) -> usize {
    let mut translated = 0;
    let mut run = 0;
    let mut rolling = 0_u64;
    let mask = peptide_kmer_mask(SWISSPROT_SKETCH_K);
    for residue in frame {
        // Total translated length ranks frames. A peptide k-mer must fit
        // within one uninterrupted run of amino acids.
        let Some(aa) = residue.filter(|&aa| aa != b'*') else {
            run = 0;
            rolling = 0;
            continue;
        };
        translated += 1;
        run += 1;
        rolling = ((rolling << 8) | u64::from(aa)) & mask;
        if run >= SWISSPROT_SKETCH_K {
            kmers.insert(rolling);
        }
    }
    translated
}

fn peptide_kmer_mask(k: usize) -> u64 {
    if k >= 8 {
        u64::MAX
    } else {
        (1_u64 << (8 * k)) - 1
    }
}

fn for_each_peptide_kmer<F>(seq: &[u8], mut callback: F)
where
    F: FnMut(u64),
{
    if seq.len() < SWISSPROT_SKETCH_K {
        return;
    }
    let mut valid_run = 0_usize;
    let mut rolling = 0_u64;
    let mask = peptide_kmer_mask(SWISSPROT_SKETCH_K);
    for aa in seq {
        let aa = aa.to_ascii_uppercase();
        if !aa.is_ascii_alphabetic() {
            valid_run = 0;
            rolling = 0;
            continue;
        }
        valid_run += 1;
        rolling = ((rolling << 8) | u64::from(aa)) & mask;
        if valid_run >= SWISSPROT_SKETCH_K {
            callback(rolling);
        }
    }
}

fn sanitize_tsv_text(value: &str) -> String {
    value.replace(['\t', '\n', '\r'], " ")
}

fn run_checked_command(mut command: Command, label: &str) -> Result<()> {
    let output = command
        .output()
        .with_context(|| format!("failed to launch {label}"))?;
    check_command_output(output, label)
}

fn check_command_output(output: std::process::Output, label: &str) -> Result<()> {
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

fn summarize_query_annotation_guidance(
    query_fasta: &Path,
    evidence_path: &Path,
    top_hit_min_bitscore_margin: f64,
) -> Result<SwissProtGuidanceStats> {
    let lengths = fasta_query_lengths(query_fasta)?;
    let hits = read_diamond_hits(evidence_path)?;
    let mut stats = SwissProtGuidanceStats::default();
    for (query_id, query_len) in lengths {
        let summary = summarize_query_hits(
            query_len,
            hits.get(&query_id).map(Vec::as_slice).unwrap_or(&[]),
            top_hit_min_bitscore_margin,
        );
        stats.records += 1;
        if summary.hits > 0 {
            stats.records_with_hits += 1;
        }
        match summary.protein_guidance_class {
            "strong_unique" => stats.strong_unique_records += 1,
            "ambiguous_top_hit" => stats.ambiguous_top_hit_records += 1,
            "discordant_hsps" => stats.discordant_hsps_records += 1,
            "no_hit" => stats.no_hit_records += 1,
            _ => {}
        }
    }
    Ok(stats)
}

fn write_candidate_summary<'a>(
    path: &Path,
    annotations: impl IntoIterator<Item = (&'a AnnotationInput, &'a Path)>,
    top_hit_min_bitscore_margin: f64,
) -> Result<SwissProtCandidateSummaryStats> {
    let mut writer = mintx_io::output::Output::new(path)?;
    writeln!(
        writer,
        "label\tquery_id\tquery_len\tevidence_path\thits\taccessions\ttop_accession\ttop_subject\ttop_bitscore\tsecond_bitscore\ttop_bitscore_margin\ttop_hit_ambiguous\ttop_hsps\ttop_query_span_nt\ttop_query_cover_fraction\ttop_subject_span_aa\ttop_subject_start\ttop_subject_end\ttop_subject_monotonic\ttop_frame\ttop_frame_consistent\tprotein_guidance_class"
    )?;
    let mut stats = SwissProtCandidateSummaryStats {
        path: path.to_path_buf(),
        records: 0,
        records_with_hits: 0,
        strong_unique_records: 0,
        ambiguous_records: 0,
        discordant_hsps_records: 0,
        no_hit_records: 0,
        monotonic_records: 0,
    };
    for (annotation, final_path) in annotations {
        let lengths = fasta_query_lengths(&annotation.query_fasta)?;
        let hits = read_diamond_hits(&annotation.evidence_path)?;
        let displayed_path = sanitize_tsv(&final_path.to_string_lossy());
        for (query_id, query_len) in lengths {
            let summary = summarize_query_hits(
                query_len,
                hits.get(&query_id).map(Vec::as_slice).unwrap_or(&[]),
                top_hit_min_bitscore_margin,
            );
            stats.records += 1;
            if summary.hits > 0 {
                stats.records_with_hits += 1;
            }
            if summary.top_hit_ambiguous {
                stats.ambiguous_records += 1;
            }
            if summary.top_subject_monotonic {
                stats.monotonic_records += 1;
            }
            match summary.protein_guidance_class {
                "strong_unique" => stats.strong_unique_records += 1,
                "ambiguous_top_hit" => {}
                "discordant_hsps" => stats.discordant_hsps_records += 1,
                "no_hit" => stats.no_hit_records += 1,
                _ => {}
            }
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                sanitize_tsv(&annotation.label),
                sanitize_tsv(&query_id),
                query_len,
                displayed_path,
                summary.hits,
                sanitize_tsv(&summary.accessions.join(",")),
                sanitize_tsv(&summary.top_accession),
                sanitize_tsv(&summary.top_subject),
                summary.top_bitscore,
                summary.second_bitscore,
                summary.top_bitscore_margin,
                summary.top_hit_ambiguous,
                summary.top_hsps,
                summary.top_query_span_nt,
                summary.top_query_cover_fraction,
                summary.top_subject_span_aa,
                summary.top_subject_start,
                summary.top_subject_end,
                summary.top_subject_monotonic,
                summary.top_frame,
                summary.top_frame_consistent,
                summary.protein_guidance_class
            )?;
        }
    }
    writer.finish()?;
    Ok(stats)
}

#[derive(Debug, Clone)]
pub(crate) struct DiamondHit {
    pub(crate) qseqid: String,
    pub(crate) sseqid: String,
    pub(crate) pident: f64,
    pub(crate) length: usize,
    pub(crate) qstart: usize,
    pub(crate) qend: usize,
    pub(crate) sstart: usize,
    pub(crate) send: usize,
    pub(crate) bitscore: f64,
    pub(crate) qframe: i32,
}

#[derive(Debug)]
pub(crate) struct QueryHitSummary {
    pub(crate) hits: usize,
    accessions: Vec<String>,
    pub(crate) top_accession: String,
    top_subject: String,
    pub(crate) top_bitscore: f64,
    second_bitscore: f64,
    pub(crate) top_bitscore_margin: f64,
    top_hit_ambiguous: bool,
    top_hsps: usize,
    top_query_span_nt: usize,
    pub(crate) top_query_cover_fraction: f64,
    top_subject_span_aa: usize,
    top_subject_start: usize,
    top_subject_end: usize,
    top_subject_monotonic: bool,
    top_frame: i32,
    top_frame_consistent: bool,
    pub(crate) protein_guidance_class: &'static str,
}

fn fasta_query_lengths(path: &Path) -> Result<Vec<(String, usize)>> {
    let reader = mintx_io::open_text(path)?;
    let mut records = Vec::new();
    let mut current_id: Option<String> = None;
    let mut current_len = 0_usize;
    for line in reader.lines() {
        let line = line.with_context(|| format!("failed to read {}", path.display()))?;
        if let Some(rest) = line.strip_prefix('>') {
            if let Some(id) = current_id.replace(
                rest.split_whitespace()
                    .next()
                    .unwrap_or("record")
                    .to_string(),
            ) {
                records.push((id, current_len));
                current_len = 0;
            }
        } else {
            current_len = current_len.saturating_add(line.trim().len());
        }
    }
    if let Some(id) = current_id {
        records.push((id, current_len));
    }
    Ok(records)
}

fn diamond_line_context(path: &Path, line_idx: usize) -> String {
    format!(
        "failed to parse DIAMOND outfmt6 line {} from {}",
        line_idx + 1,
        path.display()
    )
}

fn publish_evidence(
    staged: &Path,
    destination: &Path,
    pins: Option<&crate::sample::state::Inputs>,
) -> Result<()> {
    // Search and validation always use plain TSV. Compress only the finished hits.
    if pins.is_none() && !mintx_io::is_gzip(destination) {
        rename(staged, destination)?;
        return Ok(());
    }
    let mut evidence = open_staged_evidence(staged)?;
    mintx_io::output::atomic(destination, |out| {
        std::io::copy(&mut evidence, out)?;
        if let Some(inputs) = pins {
            inputs.verify()?;
        }
        Ok(())
    })
}

fn open_staged_evidence(path: &Path) -> Result<File> {
    let context = || format!("failed to open {}", path.display());
    ensure!(
        symlink_metadata(path).with_context(context)?.is_file(),
        "staged evidence {} is not a regular file",
        path.display()
    );
    File::open(path).with_context(context)
}

fn read_diamond_hits(path: &Path) -> Result<HashMap<String, Vec<DiamondHit>>> {
    let reader = BufReader::new(open_staged_evidence(path)?);
    let mut hits: HashMap<String, Vec<DiamondHit>> = HashMap::new();
    for (line_idx, line) in reader.lines().enumerate() {
        let line = line.with_context(|| format!("failed to read {}", path.display()))?;
        if line.trim().is_empty() {
            continue;
        }
        let hit = parse_diamond_hit(&line).with_context(|| diamond_line_context(path, line_idx))?;
        hits.entry(hit.qseqid.clone()).or_default().push(hit);
    }
    Ok(hits)
}

fn parse_diamond_scores(fields: &[&str]) -> Result<(f64, f64)> {
    if fields.len() < 13 {
        bail!("expected at least 13 DIAMOND columns, saw {}", fields.len());
    }
    let pident: f64 = fields[2].parse().context("invalid pident")?;
    ensure!(
        (0.0..=100.0).contains(&pident),
        "invalid pident: expected a finite percentage from 0 to 100"
    );
    let bitscore: f64 = fields[11].parse().context("invalid bitscore")?;
    ensure!(
        bitscore.is_finite(),
        "invalid bitscore: expected a finite number"
    );
    Ok((pident, bitscore))
}

pub(crate) fn parse_diamond_hit(line: &str) -> Result<DiamondHit> {
    let fields: Vec<_> = line.splitn(14, '\t').collect();
    let (pident, bitscore) = parse_diamond_scores(&fields)?;
    Ok(DiamondHit {
        qseqid: fields[0].to_string(),
        sseqid: fields[1].to_string(),
        pident,
        length: fields[3].parse().context("invalid alignment length")?,
        qstart: fields[6].parse().context("invalid qstart")?,
        qend: fields[7].parse().context("invalid qend")?,
        sstart: fields[8].parse().context("invalid sstart")?,
        send: fields[9].parse().context("invalid send")?,
        bitscore,
        qframe: fields[12].parse().context("invalid qframe")?,
    })
}

pub(crate) fn summarize_query_hits(
    query_len: usize,
    hits: &[DiamondHit],
    top_hit_min_bitscore_margin: f64,
) -> QueryHitSummary {
    if hits.is_empty() {
        return QueryHitSummary {
            hits: 0,
            accessions: Vec::new(),
            top_accession: String::new(),
            top_subject: String::new(),
            top_bitscore: 0.0,
            second_bitscore: 0.0,
            top_bitscore_margin: 0.0,
            top_hit_ambiguous: false,
            top_hsps: 0,
            top_query_span_nt: 0,
            top_query_cover_fraction: 0.0,
            top_subject_span_aa: 0,
            top_subject_start: 0,
            top_subject_end: 0,
            top_subject_monotonic: false,
            top_frame: 0,
            top_frame_consistent: false,
            protein_guidance_class: "no_hit",
        };
    }

    let mut by_accession: HashMap<String, Vec<&DiamondHit>> = HashMap::new();
    for hit in hits {
        by_accession
            .entry(swissprot_accession(&hit.sseqid))
            .or_default()
            .push(hit);
    }
    let mut accession_scores = by_accession
        .iter()
        .map(|(accession, accession_hits)| {
            let best = accession_hits
                .iter()
                .map(|hit| hit.bitscore)
                .fold(f64::NEG_INFINITY, f64::max);
            (accession.clone(), best)
        })
        .collect::<Vec<_>>();
    accession_scores.sort_by(|left, right| {
        right
            .1
            .partial_cmp(&left.1)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| left.0.cmp(&right.0))
    });
    let top_accession = accession_scores
        .first()
        .map(|(accession, _)| accession.clone())
        .unwrap_or_default();
    let top_bitscore = accession_scores
        .first()
        .map(|(_, score)| *score)
        .unwrap_or(0.0);
    let second_bitscore = accession_scores
        .get(1)
        .map(|(_, score)| *score)
        .unwrap_or(0.0);
    let top_bitscore_margin = (top_bitscore - second_bitscore).max(0.0);
    let top_hit_ambiguous =
        accession_scores.len() > 1 && top_bitscore_margin < top_hit_min_bitscore_margin;
    let mut accessions = accession_scores
        .iter()
        .map(|(accession, _)| accession.clone())
        .collect::<Vec<_>>();
    accessions.sort();

    let top_hits = by_accession
        .get(&top_accession)
        .map(Vec::as_slice)
        .unwrap_or(&[]);
    let top_subject = top_hits
        .iter()
        .max_by(|left, right| {
            left.bitscore
                .partial_cmp(&right.bitscore)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| {
                    left.pident
                        .partial_cmp(&right.pident)
                        .unwrap_or(std::cmp::Ordering::Equal)
                })
                .then_with(|| left.length.cmp(&right.length))
        })
        .map(|hit| hit.sseqid.clone())
        .unwrap_or_default();
    let (top_query_span_nt, top_query_cover_fraction) =
        query_span_and_coverage(top_hits, query_len);
    let (top_subject_start, top_subject_end, top_subject_span_aa) = subject_span(top_hits);
    let top_subject_monotonic = subject_coords_monotonic(top_hits);
    let top_frame = top_hits.first().map(|hit| hit.qframe).unwrap_or(0);
    let top_frame_consistent =
        !top_hits.is_empty() && top_hits.iter().all(|hit| hit.qframe == top_frame);
    let protein_guidance_class = if top_hit_ambiguous {
        "ambiguous_top_hit"
    } else if top_subject_monotonic && top_frame_consistent {
        "strong_unique"
    } else {
        "discordant_hsps"
    };

    QueryHitSummary {
        hits: hits.len(),
        accessions,
        top_accession,
        top_subject,
        top_bitscore,
        second_bitscore,
        top_bitscore_margin,
        top_hit_ambiguous,
        top_hsps: top_hits.len(),
        top_query_span_nt,
        top_query_cover_fraction,
        top_subject_span_aa,
        top_subject_start,
        top_subject_end,
        top_subject_monotonic,
        top_frame,
        top_frame_consistent,
        protein_guidance_class,
    }
}

pub(crate) fn swissprot_accession(subject: &str) -> String {
    let parts = subject.split('|').collect::<Vec<_>>();
    if parts.len() >= 2 {
        parts[1].to_string()
    } else {
        subject.to_string()
    }
}

fn query_span_and_coverage(hits: &[&DiamondHit], query_len: usize) -> (usize, f64) {
    if hits.is_empty() || query_len == 0 {
        return (0, 0.0);
    }
    let mut intervals = hits
        .iter()
        .map(|hit| {
            let start = hit.qstart.min(hit.qend);
            let end = hit.qstart.max(hit.qend);
            (start, end)
        })
        .collect::<Vec<_>>();
    intervals.sort_unstable();
    let mut covered = 0_usize;
    let mut current: Option<(usize, usize)> = None;
    for (start, end) in intervals {
        let Some((cur_start, cur_end)) = current else {
            current = Some((start, end));
            continue;
        };
        if start <= cur_end.saturating_add(1) {
            current = Some((cur_start, cur_end.max(end)));
        } else {
            covered = covered.saturating_add(cur_end.saturating_sub(cur_start).saturating_add(1));
            current = Some((start, end));
        }
    }
    if let Some((start, end)) = current {
        covered = covered.saturating_add(end.saturating_sub(start).saturating_add(1));
    }
    (covered, covered as f64 / query_len as f64)
}

fn subject_span(hits: &[&DiamondHit]) -> (usize, usize, usize) {
    if hits.is_empty() {
        return (0, 0, 0);
    }
    let start = hits
        .iter()
        .map(|hit| hit.sstart.min(hit.send))
        .min()
        .unwrap_or(0);
    let end = hits
        .iter()
        .map(|hit| hit.sstart.max(hit.send))
        .max()
        .unwrap_or(0);
    (start, end, end.saturating_sub(start).saturating_add(1))
}

fn subject_coords_monotonic(hits: &[&DiamondHit]) -> bool {
    let Some(first) = hits.first() else {
        return false;
    };
    // Compare protein intervals in translation order. A negative query
    // frame traverses the nucleotide sequence from high to low.
    let mut ordered = hits.to_vec();
    ordered.sort_unstable_by_key(|h| (h.qstart, h.qend));
    if first.qframe < 0 {
        ordered.reverse();
    }
    ordered.windows(2).all(|pair| {
        let (a, b) = (pair[0], pair[1]);
        a.sseqid == b.sseqid
            && a.sstart <= b.sstart
            && a.send <= b.send
            && (a.qstart == b.qstart) == (a.sstart == b.sstart)
            && (a.qend == b.qend) == (a.send == b.send)
    })
}

fn sanitize_tsv(value: &str) -> String {
    value.replace(['\t', '\n', '\r'], " ")
}

fn sidecar_path(path: &Path, suffix: &str) -> PathBuf {
    mintx_io::paths::append_suffix(path, &format!(".{suffix}"))
}

fn cache_lock_poll_delay(poll: Duration, remaining: Duration) -> Duration {
    let interval = if poll.is_zero() {
        Duration::from_millis(1)
    } else {
        poll
    };
    interval.min(remaining)
}

/// Keep the file inode stable. Closing the handle (including on process exit)
/// releases its kernel lock; removing its pathname could admit a second writer.
pub(crate) fn acquire_cache_lock(
    old_path: &Path,
    timeout: Duration,
    poll: Duration,
) -> Result<File> {
    acquire_cache_lock_with(old_path, timeout, poll, sleep)
}

fn acquire_cache_lock_with(
    old_path: &Path,
    timeout: Duration,
    poll: Duration,
    mut wait: impl FnMut(Duration),
) -> Result<File> {
    let path = old_path.with_extension("flock");
    // Keep the lock-specific symlink diagnostic before the general cache file check.
    reject_symlink(&path)?;
    http::regular_size(&path)?;
    let file = OpenOptions::new()
        .read(true)
        .write(true)
        .create(true)
        .truncate(false)
        .open(&path)
        .with_context(|| format!("failed to open cache lock {}", path.display()))?;
    let start = Instant::now();
    loop {
        match file.try_lock() {
            Ok(()) => {
                verify_cache_lock(&file, old_path)?;
                return Ok(file);
            }
            Err(std::fs::TryLockError::WouldBlock) => {
                let remaining = timeout.saturating_sub(start.elapsed());
                let delay = cache_lock_poll_delay(poll, remaining);
                if delay.is_zero() {
                    bail!("timed out waiting for cache lock {}", path.display())
                }
                wait(delay);
            }
            Err(std::fs::TryLockError::Error(error)) => {
                return Err(error).context("failed to lock shared cache")
            }
        }
    }
}

// The kernel locks the open file. Its directory entry can change even while locked.
pub(crate) fn verify_cache_lock(file: &File, old_path: &Path) -> Result<()> {
    reject_symlink(old_path)?;
    ensure!(
        !old_path.try_exists()?,
        "legacy cache lock exists at {}; finish older MinTx jobs before migrating the cache",
        old_path.display()
    );
    let path = old_path.with_extension("flock");
    let locked = file
        .metadata()
        .with_context(|| format!("failed to inspect acquired cache lock {}", path.display()))?;
    let current = symlink_metadata(&path)
        .with_context(|| format!("failed to recheck cache lock {}", path.display()))?;
    ensure!(
        !current.is_symlink(),
        "refusing to use symlink lock path {}",
        path.display()
    );
    ensure!(
        locked.is_file() && current.is_file(),
        "not a regular cache lock: {}",
        path.display()
    );
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        ensure!(
            locked.dev() == current.dev() && locked.ino() == current.ino(),
            "cache lock replaced: {}",
            path.display()
        );
        ensure!(
            locked.nlink() == 1 && current.nlink() == 1,
            "linked cache lock: {}",
            path.display()
        );
    }
    Ok(())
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
    fn downloaded_database_requires_an_intact_gzip_trailer() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reference.gz");
        write_gzip(&path, b">entry\n");
        assert!(validate_gzip_nonempty(&path).is_err());
        write_gzip(&path, b">entry\nMADEUP\n");
        validate_gzip_nonempty(&path).unwrap();
        let mut contents = std::fs::read(&path).unwrap();
        contents.pop();
        std::fs::write(&path, contents).unwrap();
        assert!(validate_gzip_nonempty(&path).is_err());
    }

    fn assert_stamp_refresh_rejected(
        reason: &str,
        change: impl FnOnce(&SwissProtPaths) -> Result<()>,
    ) -> Result<()> {
        let dir = tempfile::tempdir()?;
        let paths = resolve_swissprot_paths(Some(dir.path()), "test")?;
        create_dir_all(&paths.release_dir)?;
        create_dir_all(&paths.lock_dir)?;
        write_gzip(&paths.fasta_path, b">placeholder\nX\n");
        std::fs::write(&paths.manifest_path, b"keep manifest")?;
        std::fs::write(&paths.stamp_path, b"old stamp")?;
        let lock = acquire_cache_lock(&paths.lock_path, Duration::ZERO, Duration::ZERO)?;
        let previous = cache_metadata(&paths.stamp_path)?;
        let checked = validate_gzip_nonempty(&paths.fasta_path)?;
        change(&paths)?;

        // Compare all entries after the mutation, including any saved originals.
        let snapshot = || -> Result<_> {
            let mut entries = std::collections::BTreeMap::new();
            for parent in [&paths.release_dir, &paths.lock_dir] {
                for entry in std::fs::read_dir(parent)? {
                    let path = entry?.path();
                    let link = path
                        .is_symlink()
                        .then(|| std::fs::read_link(&path))
                        .transpose()?;
                    let bytes = std::fs::read(&path)?;
                    entries.insert(path, (link, bytes));
                }
            }
            Ok(entries)
        };
        let expected = snapshot()?;
        let error = finalize_cached_fasta(&paths, &lock, &checked, previous.as_ref()).unwrap_err();
        assert!(error.to_string().contains(reason), "{error:#}");
        assert_eq!(snapshot()?, expected);
        Ok(())
    }

    #[test]
    fn stamp_refresh_rejects_changed_cache_entries() -> Result<()> {
        assert_stamp_refresh_rejected(SWISSPROT_FASTA_NAME, |paths| {
            let mut file = OpenOptions::new().write(true).open(&paths.fasta_path)?;
            file.write_all(b"bad")?;
            file.set_modified(UNIX_EPOCH)?;
            Ok(())
        })?;
        assert_stamp_refresh_rejected(SWISSPROT_FASTA_NAME, |paths| {
            let original = paths.fasta_path.metadata()?;
            let replacement = paths.release_dir.join("replacement");
            let mut bad = File::create(&replacement)?;
            bad.write_all(b"bad")?;
            bad.set_len(original.len())?;
            #[cfg(unix)]
            bad.set_modified(original.modified()?)?;
            #[cfg(not(unix))]
            bad.set_modified(UNIX_EPOCH)?;
            drop(bad);
            rename(replacement, &paths.fasta_path)?;
            #[cfg(unix)]
            assert_eq!(
                paths.fasta_path.metadata()?.modified()?,
                original.modified()?
            );
            Ok(())
        })?;
        assert_stamp_refresh_rejected("gzip-verified-v1", |paths| {
            std::fs::remove_file(&paths.stamp_path)?;
            Ok(())
        })?;
        assert_stamp_refresh_rejected("gzip-verified-v1", |paths| {
            std::fs::write(&paths.stamp_path, b"other writer")?;
            Ok(())
        })
    }

    #[cfg(unix)]
    #[test]
    fn stamp_refresh_rejects_linked_files_and_lock() -> Result<()> {
        for name in [
            SWISSPROT_FASTA_NAME,
            "gzip-verified-v1",
            "swissprot_test.flock",
        ] {
            let entry = |paths: &SwissProtPaths| {
                if name.ends_with(".flock") {
                    paths.lock_path.with_extension("flock")
                } else {
                    paths.release_dir.join(name)
                }
            };
            assert_stamp_refresh_rejected(name, |paths| {
                let path = entry(paths);
                let saved = path.with_extension("saved");
                rename(&path, &saved)?;
                std::os::unix::fs::symlink(saved, path)?;
                Ok(())
            })?;
            assert_stamp_refresh_rejected(name, |paths| {
                let path = entry(paths);
                std::fs::hard_link(&path, path.with_extension("alias"))?;
                Ok(())
            })?;
        }
        Ok(())
    }

    #[test]
    fn stamp_refresh_rechecks_held_and_legacy_locks() -> Result<()> {
        assert_stamp_refresh_rejected("legacy cache lock", |paths| {
            std::fs::write(&paths.lock_path, b"legacy")?;
            Ok(())
        })?;
        assert_stamp_refresh_rejected("swissprot_test.flock", |paths| {
            std::fs::remove_file(paths.lock_path.with_extension("flock"))?;
            Ok(())
        })?;
        #[cfg(unix)]
        assert_stamp_refresh_rejected("cache lock replaced", |paths| {
            let path = paths.lock_path.with_extension("flock");
            rename(&path, paths.lock_dir.join("held"))?;
            std::fs::write(path, b"replacement")?;
            Ok(())
        })?;
        Ok(())
    }

    #[test]
    fn manifest_omits_only_private_https_components() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("manifest.tsv");
        let public = "https://mirror.invalid:8443/db@2026/proteins%3F%23.fa.gz";
        let local = "data@home/proteins?release#1.fa.gz";
        let file = "file:///data@home/proteins?release#1.fa.gz";
        for (source, expected) in [
            (public, public),
            (local, local),
            (file, file),
            ("https://reader@mirror.invalid", "https://mirror.invalid"),
            (
                "https://mirror.invalid?signature=fake/dir@host",
                "https://mirror.invalid",
            ),
            (
                "https://mirror.invalid/db#private?key=fake",
                "https://mirror.invalid/db",
            ),
            (
                "HTTPS://reader@team:p%40ss@[2001:db8::1]:8443/a@b#private",
                "HTTPS://[2001:db8::1]:8443/a@b",
            ),
        ] {
            write_manifest(&path, "test", source, Path::new("db.fa.gz"), 42).unwrap();
            let manifest = std::fs::read_to_string(&path).unwrap();
            let (fields, created) = manifest.split_once("created_unix\t").unwrap();
            assert_eq!(
                fields,
                format!(
                    "resource\tswissprot\nrelease\ttest\nurl\t{expected}\nfasta_path\tdb.fa.gz\nbytes\t42\n"
                )
            );
            assert!(created.trim_end().parse::<u64>().is_ok());
        }
    }

    #[test]
    fn manifest_keeps_each_value_in_one_tsv_field() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("manifest.tsv");
        write_manifest(
            &path,
            "test\trelease",
            "file://local\nmirror?1#2",
            Path::new("db\rfile.gz"),
            42,
        )
        .unwrap();
        let manifest = std::fs::read_to_string(path).unwrap();
        assert!(manifest.starts_with(
            "resource\tswissprot\nrelease\ttest release\nurl\tfile://local mirror?1#2\n\
             fasta_path\tdb file.gz\nbytes\t42\ncreated_unix\t"
        ));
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
        })
        .unwrap();
        assert!(first.downloaded);
        assert!(first.fasta_path.exists());
        assert!(first.fasta_path.with_file_name("manifest.tsv").exists());

        std::fs::remove_file(&source).unwrap();
        let second = ensure_swissprot(SwissProtEnsureOptions {
            db_dir: Some(db_dir),
            fasta: None,
            release: "test".to_string(),
            url,
            auto_download: true,
            lock_timeout: Duration::from_secs(2),
            lock_poll: Duration::from_millis(10),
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
        })
        .unwrap();
        assert!(!resource.downloaded);
        assert!(!temp.join("db").exists());
        assert_eq!(resource.fasta_path, source);
        std::fs::remove_dir_all(temp).ok();
    }

    #[test]
    fn ensure_diamond_db_reuses_existing_index_without_diamond() {
        let temp = unique_temp_dir("swissprot_diamond_reuse");
        let source = temp.join("source.fa.gz");
        write_gzip(&source, b">sp|P1|TEST\nMADEUP\n");
        let db_dir = temp.join("db");
        let resource = ensure_swissprot(SwissProtEnsureOptions {
            db_dir: Some(db_dir),
            fasta: None,
            release: "test".to_string(),
            url: format!("file://{}", source.display()),
            auto_download: true,
            lock_timeout: Duration::from_secs(2),
            lock_poll: Duration::from_millis(10),
        })
        .unwrap();
        let release_dir = resource.fasta_path.parent().unwrap();
        let dmnd_path = release_dir.join(format!("{SWISSPROT_DB_PREFIX_NAME}.dmnd"));
        File::create(&dmnd_path)
            .unwrap()
            .write_all(b"existing index")
            .unwrap();

        let build = ensure_diamond_db(
            &resource,
            Path::new("/definitely/missing/diamond"),
            1,
            Duration::from_secs(1),
            Duration::from_millis(1),
        )
        .unwrap();

        assert_eq!(build.db_path, dmnd_path);
        assert!(!build.created);
        std::fs::remove_dir_all(temp).ok();
    }

    #[test]
    fn cache_lock_poll_delay_preserves_nonzero_intervals_and_caps_at_remaining_time() {
        let zero = Duration::ZERO;
        let short = Duration::from_micros(500);
        let long = Duration::from_millis(10);
        assert_eq!(cache_lock_poll_delay(zero, long), Duration::from_millis(1));
        assert_eq!(cache_lock_poll_delay(zero, short), short);
        assert_eq!(cache_lock_poll_delay(zero, zero), zero);
        assert_eq!(cache_lock_poll_delay(short, long), short);
        assert_eq!(cache_lock_poll_delay(long, short), short);
    }

    #[test]
    fn cache_lock_releases_on_close_and_respects_legacy_owner() {
        let tmp = tempfile::tempdir().unwrap();
        let path = tmp.path().join("resource.lock");
        let acquire = || acquire_cache_lock(&path, Duration::ZERO, Duration::ZERO);
        let held = acquire().unwrap();
        assert!(acquire().unwrap_err().to_string().contains("timed out"));
        drop(held);
        drop(acquire().unwrap());
        File::create(&path).unwrap();
        assert!(acquire()
            .unwrap_err()
            .to_string()
            .contains("legacy cache lock"));
        assert!(path.exists());
    }

    #[cfg(unix)]
    #[test]
    fn cache_lock_rejects_symlink_paths() {
        let dir = tempfile::tempdir().unwrap();
        let legacy = dir.path().join("resource.lock");
        let target = dir.path().join("existing");
        File::create(&target).unwrap();
        for path in [&legacy, &legacy.with_extension("flock")] {
            std::os::unix::fs::symlink(&target, path).unwrap();
            let err = acquire_cache_lock(&legacy, Duration::ZERO, Duration::ZERO).unwrap_err();
            assert!(err.to_string().contains("symlink"));
            std::fs::remove_file(path).unwrap();
            let _ = std::fs::remove_file(legacy.with_extension("flock"));
        }
    }

    #[test]
    fn cache_lock_rejects_a_directory() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let legacy = dir.path().join("resource.lock");
        let path = legacy.with_extension("flock");
        std::fs::create_dir(&path)?;
        let err = acquire_cache_lock(&legacy, Duration::ZERO, Duration::ZERO).unwrap_err();
        assert_eq!(
            err.to_string(),
            format!("not a regular cache file: {}", path.display())
        );
        assert!(path.is_dir());
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn cache_lock_rejects_hard_links() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let legacy = dir.path().join("resource.lock");
        let path = legacy.with_extension("flock");
        let target = dir.path().join("unrelated");
        std::fs::write(&target, b"keep")?;
        std::fs::hard_link(&target, &path)?;
        let acquire = || acquire_cache_lock(&legacy, Duration::ZERO, Duration::ZERO);
        let err = acquire().unwrap_err();
        assert_eq!(
            err.to_string(),
            format!("linked cache file: {}", path.display())
        );
        std::fs::remove_file(&path)?;
        drop(acquire()?);
        assert_eq!(std::fs::read(target)?, b"keep");
        Ok(())
    }

    #[cfg(unix)]
    fn assert_cache_lock_wait_fails(path: &Path, reason: &str, change: impl FnOnce()) {
        let legacy = path.with_extension("lock");
        let owner = acquire_cache_lock(&legacy, Duration::ZERO, Duration::ZERO).unwrap();
        let mut pending = Some((owner, change));
        let err = acquire_cache_lock_with(&legacy, Duration::MAX, Duration::ZERO, |_| {
            // The waiter has opened the file and received WouldBlock.
            let (owner, change) = pending.take().expect("unexpected second wait");
            change();
            drop(owner);
        })
        .unwrap_err();
        assert!(pending.is_none(), "expected contention");
        let message = err.to_string();
        assert!(message.contains(reason), "{message}");
        assert!(message.contains(&path.display().to_string()), "{message}");
    }

    #[cfg(unix)]
    #[test]
    fn cache_lock_rejects_independently_locked_replacement_after_wait() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("resource.flock");
        let previous = dir.path().join("previous");
        let next = dir.path().join("next");
        let mut replacement = File::create_new(&next)?;
        replacement.write_all(b"keep")?;
        replacement.try_lock()?;
        assert_cache_lock_wait_fails(&path, "replaced", || {
            rename(&path, &previous).unwrap();
            rename(&next, &path).unwrap();
        });
        assert_eq!(std::fs::read(&path)?, b"keep");
        File::open(previous)?.try_lock()?;
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn cache_lock_rejects_unlink_after_wait() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("resource.flock");
        assert_cache_lock_wait_fails(&path, "cache lock", || {
            std::fs::remove_file(&path).unwrap();
        });
        assert!(!path.try_exists()?);
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn cache_lock_rejects_symlink_to_original_after_wait() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("resource.flock");
        let previous = dir.path().join("previous");
        assert_cache_lock_wait_fails(&path, "symlink", || {
            rename(&path, &previous).unwrap();
            std::os::unix::fs::symlink(&previous, &path).unwrap();
        });
        assert_eq!(std::fs::read_link(path)?, previous);
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn cache_lock_rejects_hard_link_after_wait() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("resource.flock");
        let alias = dir.path().join("alias");
        assert_cache_lock_wait_fails(&path, "linked", || {
            std::fs::hard_link(&path, &alias).unwrap();
        });
        assert!(path.is_file() && alias.is_file());
        Ok(())
    }

    #[test]
    fn sidecar_path_appends_suffix_to_file_name() {
        assert_eq!(
            sidecar_path(Path::new("/tmp/out.fa"), "swissprot.tsv"),
            PathBuf::from("/tmp/out.fa.swissprot.tsv")
        );
    }

    #[test]
    fn candidate_queries_from_specs_requires_label_and_path() {
        let specs = vec!["read_terminal=/tmp/readterm.fa".to_string()];
        let queries = candidate_queries_from_specs(&specs).unwrap();
        assert_eq!(queries.len(), 1);
        assert_eq!(queries[0].label, "read_terminal");
        assert_eq!(queries[0].fasta_path, PathBuf::from("/tmp/readterm.fa"));
        assert!(candidate_queries_from_specs(&["missing_equals".to_string()]).is_err());
        assert!(candidate_queries_from_specs(&["label=".to_string()]).is_err());
    }

    #[test]
    fn translated_sketch_uses_internal_codons_and_never_crosses_stops_or_ambiguity() {
        let mut kmers = U64HashSet::default();
        for triple in ["TGA", "NNN"] {
            let seq = format!("ATGGCT{triple}GCTGCTGCT");
            let frame = translated_frame(seq.as_bytes(), GeneticCode::Standard, 1);
            assert_eq!(add_frame_kmers(frame, &mut kmers), 5);
            assert!(kmers.is_empty());
        }
        for (code, peptide) in [
            (GeneticCode::VertebrateMitochondrial, b"MAWAA"),
            (GeneticCode::Euplotid, b"MACAA"),
            (GeneticCode::Sr1, b"MAGAA"),
            (GeneticCode::Condylostoma, b"MAWAA"),
        ] {
            for seq in [b"ATGGCTTGAGCTGCT", b"AGCAGCTCAAGCCAT"] {
                kmers.clear();
                add_translated_query_kmers(seq, code, &mut kmers);
                assert!(kmers.contains(&encode_test_peptide_kmer(peptide)));
            }
        }
    }

    #[test]
    fn swissprot_sketch_writes_diamond_like_hits_without_diamond() {
        let temp = unique_temp_dir("swissprot_sketch");
        let query = temp.join("query.fa");
        let db = temp.join("sprot.fa.gz");
        let out = temp.join("sketch.tsv");
        std::fs::write(&query, b">q1\nATGGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCT\n").unwrap();
        write_gzip(
            &db,
            b">sp|P1|MATCH Protein one\nMAAAAAAAAAAAAA\n>sp|P2|MISS Protein two\nMKKKKKKKKKKKK\n",
        );

        run_swissprot_sketch(&query, &db, &out, GeneticCode::Standard).unwrap();

        let body = std::fs::read_to_string(&out).unwrap();
        assert!(body.contains("q1\tsp|P1|MATCH"));
        assert!(!body.contains("sp|P2|MISS"));
        assert_eq!(read_diamond_hits(&out).unwrap()["q1"][0].pident, 100.0);
        std::fs::remove_dir_all(temp).ok();
    }

    #[test]
    fn swissprot_sketch_batch_writes_multiple_outputs_with_one_call() {
        let temp = unique_temp_dir("swissprot_sketch_batch");
        let query_a = temp.join("query_a.fa");
        let query_b = temp.join("query_b.fa");
        let db = temp.join("sprot.fa.gz");
        let out_a = temp.join("query_a.tsv");
        let out_b = temp.join("query_b.tsv");
        std::fs::write(
            &query_a,
            b">qa\nATGGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCTGCT\n",
        )
        .unwrap();
        std::fs::write(
            &query_b,
            b">qb\nATGAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n",
        )
        .unwrap();
        write_gzip(
            &db,
            b">sp|P1|ALA Protein one\nMAAAAAAAAAAAAA\n>sp|P2|LYS Protein two\nMKKKKKKKKKKKK\n",
        );

        let stats = run_swissprot_sketch_batch(
            &[
                AnnotationInput {
                    label: "a".to_string(),
                    query_fasta: query_a,
                    evidence_path: out_a.clone(),
                },
                AnnotationInput {
                    label: "b".to_string(),
                    query_fasta: query_b,
                    evidence_path: out_b.clone(),
                },
            ],
            &db,
            0,
            GeneticCode::Standard,
        )
        .unwrap();

        let body_a = std::fs::read_to_string(&out_a).unwrap();
        let body_b = std::fs::read_to_string(&out_b).unwrap();
        assert!(body_a.contains("qa\tsp|P1|ALA"));
        assert!(body_b.contains("qb\tsp|P2|LYS"));
        assert_eq!(stats.len(), 2);
        assert_eq!(stats[0].queries_with_hits, 1);
        assert_eq!(stats[1].queries_with_hits, 1);
        std::fs::remove_dir_all(temp).ok();
    }

    #[test]
    fn swissprot_sketch_prunes_high_fanout_query_postings_before_scan() {
        let temp = unique_temp_dir("swissprot_sketch_prune_fanout");
        let query = temp.join("query.fa");
        let db = temp.join("sprot.fa.gz");
        let out = temp.join("sketch.tsv");
        std::fs::write(
            &query,
            b">q1\nATGGCTGCTGCTGCTGCTGCTGCT\n>q2\nATGGCTGCTGCTGCTGCTGCTGCT\n>q3\nATGGCTGCTGCTGCTGCTGCTGCT\n",
        )
        .unwrap();
        write_gzip(&db, b">sp|P1|MATCH Protein one\nMAAAAAAAA\n");

        let stats = run_swissprot_sketch_batch(
            &[AnnotationInput {
                label: "query".to_string(),
                query_fasta: query,
                evidence_path: out.clone(),
            }],
            &db,
            2,
            GeneticCode::Standard,
        )
        .unwrap();

        assert!(std::fs::read_to_string(&out).unwrap().is_empty());
        assert!(stats[0].pruned_high_fanout_posting_kmers > 0);
        assert!(stats[0].pruned_high_fanout_posting_edges > 0);
        assert_eq!(stats[0].skipped_high_fanout_kmers, 0);
        assert_eq!(stats[0].skipped_high_fanout_score_updates, 0);
        assert_eq!(stats[0].proteins_scanned, 0);
        assert_eq!(stats[0].protein_scan_ms, 0);
        std::fs::remove_dir_all(temp).ok();
    }

    #[test]
    fn peptide_kmer_rolling_scan_resets_on_invalid_residues() {
        let mut kmers = Vec::new();
        for_each_peptide_kmer(b"ABCDE-FGHIJ", |kmer| kmers.push(kmer));
        assert_eq!(
            kmers,
            vec![
                encode_test_peptide_kmer(b"ABCDE"),
                encode_test_peptide_kmer(b"FGHIJ")
            ]
        );
    }

    #[test]
    fn protein_kmer_deduper_keeps_small_and_large_uniques() {
        let mut deduper = ProteinKmerDeduper::default();
        assert!(deduper.insert(7));
        assert!(!deduper.insert(7));
        for kmer in 8..80 {
            assert!(deduper.insert(kmer));
        }
        assert!(!deduper.insert(42));
        assert_eq!(deduper.len(), 73);
        deduper.clear();
        assert_eq!(deduper.len(), 0);
        assert!(deduper.insert(42));
    }

    fn encode_test_peptide_kmer(kmer: &[u8]) -> u64 {
        let mut encoded = 0_u64;
        for aa in kmer {
            encoded = (encoded << 8) | u64::from(aa.to_ascii_uppercase());
        }
        encoded
    }

    #[test]
    fn diamond_ranking_fields_reject_nonfinite_scores_and_invalid_percentages() {
        let parse = |identity: &str, score: &str| {
            parse_diamond_hit(&format!(
                "q\tp\t{identity}\t20\t0\t0\t60\t1\t1\t20\t1e-20\t{score}\t-1"
            ))
        };
        for value in ["NaN", "inf", "-inf", "1e999", "invalid"] {
            let err = parse("50", value).unwrap_err();
            assert!(err.to_string().contains("bitscore"), "{value}: {err}");
            let err = parse(value, "50").unwrap_err();
            assert!(err.to_string().contains("pident"), "{value}: {err}");
        }
        for value in ["-0.01", "100.01"] {
            let err = parse(value, "50").unwrap_err();
            assert!(err.to_string().contains("pident"), "{value}: {err}");
        }

        let low = parse("0", "-2.5e1").unwrap();
        assert_eq!((low.pident, low.bitscore), (0.0, -25.0));
        let high = parse("100", "0").unwrap();
        assert_eq!((high.pident, high.bitscore), (100.0, 0.0));
    }

    #[test]
    fn candidate_summary_classifies_unique_ambiguous_and_no_hit_records() {
        let temp = unique_temp_dir("swissprot_candidate_summary");
        let query_path = temp.join("candidates.fa");
        let evidence_path = temp.join("candidates.swissprot.tsv");
        let summary_path = temp.join("summary.tsv");
        {
            let mut file = File::create(&query_path).unwrap();
            writeln!(file, ">q1").unwrap();
            writeln!(file, "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA").unwrap();
            writeln!(file, ">q2").unwrap();
            writeln!(
                file,
                "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC"
            )
            .unwrap();
            writeln!(file, ">q3").unwrap();
            writeln!(file, "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG").unwrap();
        }
        {
            let mut file = File::create(&evidence_path).unwrap();
            writeln!(
                file,
                "q1\tsp|P11111|TOP\t99.0\t10\t0\t0\t1\t30\t1\t10\t1e-20\t60.0\t1"
            )
            .unwrap();
            writeln!(
                file,
                "q1\tsp|P11111|TOP\t98.0\t10\t0\t0\t31\t60\t11\t20\t1e-18\t55.0\t1"
            )
            .unwrap();
            writeln!(
                file,
                "q1\tsp|P22222|OTHER\t97.0\t10\t0\t0\t1\t30\t1\t10\t1e-10\t40.0\t1"
            )
            .unwrap();
            writeln!(
                file,
                "q2\tsp|P33333|A\t96.0\t10\t0\t0\t1\t30\t1\t10\t1e-12\t50.0\t1"
            )
            .unwrap();
            writeln!(
                file,
                "q2\tsp|P44444|B\t96.0\t10\t0\t0\t1\t30\t1\t10\t1e-12\t48.0\t1"
            )
            .unwrap();
        }
        let annotation = AnnotationInput {
            label: "manual".to_string(),
            query_fasta: query_path.clone(),
            evidence_path: evidence_path.clone(),
        };

        let guidance = summarize_query_annotation_guidance(
            &query_path,
            &evidence_path,
            DEFAULT_TOP_HIT_MIN_BITSCORE_MARGIN,
        )
        .unwrap();
        assert_eq!(guidance.records, 3);
        assert_eq!(guidance.records_with_hits, 2);
        assert_eq!(guidance.strong_unique_records, 1);
        assert_eq!(guidance.ambiguous_top_hit_records, 1);
        assert_eq!(guidance.discordant_hsps_records, 0);
        assert_eq!(guidance.no_hit_records, 1);

        let stats = write_candidate_summary(
            &summary_path,
            [(&annotation, evidence_path.as_path())],
            DEFAULT_TOP_HIT_MIN_BITSCORE_MARGIN,
        )
        .unwrap();
        assert_eq!(stats.records, 3);
        assert_eq!(stats.records_with_hits, 2);
        assert_eq!(stats.strong_unique_records, 1);
        assert_eq!(stats.ambiguous_records, 1);
        assert_eq!(stats.discordant_hsps_records, 0);
        assert_eq!(stats.no_hit_records, 1);
        assert_eq!(stats.monotonic_records, 2);

        let summary = std::fs::read_to_string(&summary_path).unwrap();
        assert!(summary.contains("\tq1\t90\t"));
        assert!(summary.contains("\tP11111\tsp|P11111|TOP\t60.000000\t40.000000\t20.000000\tfalse\t2\t60\t0.666667\t20\t1\t20\ttrue\t1\ttrue\tstrong_unique"));
        assert!(summary.contains("\tq2\t60\t"));
        assert!(summary.contains("\tP33333\tsp|P33333|A\t50.000000\t48.000000\t2.000000\ttrue\t1\t30\t0.500000\t10\t1\t10\ttrue\t1\ttrue\tambiguous_top_hit"));
        assert!(summary.contains("\tq3\t50\t"));
        assert!(summary.contains("\tno_hit"));
        std::fs::remove_dir_all(temp).ok();
    }
}
