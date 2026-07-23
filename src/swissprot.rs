use std::collections::{HashMap, HashSet};
use std::ffi::OsStr;
use std::fs::{copy, create_dir_all, remove_file, rename, symlink_metadata, File, OpenOptions};
use std::hash::{BuildHasherDefault, Hasher};
use std::io::{BufRead, BufReader, Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::thread::sleep;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

use anyhow::{bail, ensure, Context, Result};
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
}

impl SwissProtGuideMode {
    pub fn as_str(self) -> &'static str {
        match self {
            SwissProtGuideMode::Off => "off",
            SwissProtGuideMode::Annotate => "annotate",
            SwissProtGuideMode::Sketch => "sketch",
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
    Swissprot,
}

#[derive(Args, Debug, Clone)]
pub struct SwissProtArgs {
    #[command(subcommand)]
    command: SwissProtCommand,
}

#[derive(Subcommand, Debug, Clone)]
enum SwissProtCommand {
    /// Annotate a query FASTA and optional candidate FASTAs with Swiss-Prot/DIAMOND hits.
    Annotate(SwissProtAnnotateArgs),
}

#[derive(Args, Debug, Clone)]
struct SwissProtAnnotateArgs {
    /// Primary query FASTA used to build the primary Swiss-Prot evidence sidecar.
    #[arg(long)]
    query: PathBuf,

    /// Swiss-Prot evidence mode. annotate uses DIAMOND; sketch uses MinTx's internal translated sketch.
    #[arg(long, value_enum, default_value_t = SwissProtGuideMode::Annotate)]
    mode: SwissProtGuideMode,

    /// Optional DIAMOND outfmt6 TSV path for the primary query.
    #[arg(long)]
    evidence_out: Option<PathBuf>,

    /// Candidate FASTA to annotate as LABEL=PATH. May be repeated.
    #[arg(long = "candidate-fasta")]
    candidate_fastas: Vec<String>,

    /// Optional compact TSV summarizing Swiss-Prot evidence for candidate FASTA records.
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

    /// DIAMOND threads used for BLASTX annotation.
    #[arg(long, default_value_t = 1)]
    diamond_threads: usize,

    /// Minimum top-hit bitscore margin used to mark candidate hits as unambiguous.
    #[arg(long, default_value_t = DEFAULT_TOP_HIT_MIN_BITSCORE_MARGIN)]
    top_hit_min_bitscore_margin: f64,

    /// In sketch mode, skip query peptide k-mers whose query fanout is above this limit. Zero disables.
    #[arg(long, default_value_t = 0)]
    sketch_max_query_fanout: usize,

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
    pub sketch_proteins_scanned: usize,
    pub sketch_query_posting_kmers: usize,
    pub sketch_query_posting_edges: usize,
    pub sketch_query_posting_capacity: usize,
    pub sketch_query_posting_max_fanout: usize,
    pub sketch_query_posting_fanout1_kmers: usize,
    pub sketch_query_posting_fanout2_kmers: usize,
    pub sketch_query_posting_fanout3_4_kmers: usize,
    pub sketch_query_posting_fanout5_8_kmers: usize,
    pub sketch_query_posting_fanout9_16_kmers: usize,
    pub sketch_query_posting_fanout17_plus_kmers: usize,
    pub sketch_matching_kmer_events: usize,
    pub sketch_unique_matching_kmers: usize,
    pub sketch_max_unique_matching_kmers_per_protein: usize,
    pub sketch_query_score_update_events: usize,
    pub sketch_query_score_update_fanout1_events: usize,
    pub sketch_query_score_update_fanout2_events: usize,
    pub sketch_query_score_update_fanout3_4_events: usize,
    pub sketch_query_score_update_fanout5_8_events: usize,
    pub sketch_query_score_update_fanout9_16_events: usize,
    pub sketch_query_score_update_fanout17_plus_events: usize,
    pub sketch_skipped_high_fanout_kmers: usize,
    pub sketch_skipped_high_fanout_score_updates: usize,
    pub sketch_pruned_high_fanout_posting_kmers: usize,
    pub sketch_pruned_high_fanout_posting_edges: usize,
    pub sketch_max_touched_queries_per_protein: usize,
    pub sketch_query_count_ms: u128,
    pub sketch_posting_alloc_ms: u128,
    pub sketch_query_fill_ms: u128,
    pub sketch_protein_scan_ms: u128,
    pub primary_guidance: SwissProtGuidanceStats,
    pub candidate_annotations: Vec<SwissProtQueryAnnotationStats>,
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
    pub candidate_summary_out: Option<PathBuf>,
    pub top_hit_min_bitscore_margin: f64,
    pub sketch_max_query_fanout: usize,
}

pub fn run(args: SwissProtArgs) -> Result<()> {
    match args.command {
        SwissProtCommand::Annotate(args) => run_annotate(args),
    }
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
                if args.diamond_db {
                    let db_build = ensure_diamond_db(
                        &resource,
                        &args.diamond_bin,
                        args.diamond_threads,
                        Duration::from_secs(args.db_lock_timeout_secs),
                        Duration::from_millis(args.db_lock_poll_ms),
                        Duration::from_secs(args.db_lock_stale_secs),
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
    let stats = annotate_output_with_swissprot(
        &args.query,
        args.mode,
        SwissProtAnnotationOptions {
            ensure: SwissProtEnsureOptions::from_assemble_args(
                args.db_dir.as_deref(),
                args.swissprot_fasta.as_deref(),
                &args.swissprot_release,
                &args.swissprot_url,
                args.no_auto_download_db,
                args.db_lock_timeout_secs,
                args.db_lock_poll_ms,
                args.db_lock_stale_secs,
            ),
            diamond_bin: args.diamond_bin,
            diamond_threads: args.diamond_threads,
            evidence_out: args.evidence_out,
            candidate_queries: candidate_queries_from_specs(&args.candidate_fastas)?,
            candidate_summary_out: args.candidate_summary,
            top_hit_min_bitscore_margin: args.top_hit_min_bitscore_margin,
            sketch_max_query_fanout: args.sketch_max_query_fanout,
        },
    )?;
    if let Some(stats) = stats {
        eprintln!(
            "mintx: swissprot annotate query={} candidates={} summary={}",
            args.query.display(),
            stats.candidate_annotations.len(),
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
    if !matches!(
        mode,
        SwissProtGuideMode::Annotate | SwissProtGuideMode::Sketch
    ) {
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
    let db_build = if mode == SwissProtGuideMode::Annotate {
        Some(ensure_diamond_db(
            &resource,
            &options.diamond_bin,
            options.diamond_threads,
            lock_timeout,
            lock_poll,
            lock_stale,
        )?)
    } else {
        None
    };
    let evidence_path = options
        .evidence_out
        .unwrap_or_else(|| sidecar_path(query_fasta, "swissprot.tsv"));
    if mode == SwissProtGuideMode::Sketch {
        let mut sketch_inputs = vec![SketchAnnotationInput {
            label: "primary_output".to_string(),
            query_fasta: query_fasta.to_path_buf(),
            evidence_path,
        }];
        for query in options.candidate_queries {
            if existing_nonempty_file_size(&query.fasta_path)?.is_none() {
                continue;
            }
            let evidence_path = query
                .evidence_path
                .unwrap_or_else(|| sidecar_path(&query.fasta_path, "swissprot.tsv"));
            sketch_inputs.push(SketchAnnotationInput {
                label: query.label,
                query_fasta: query.fasta_path,
                evidence_path,
            });
        }
        let sketch_stats = run_swissprot_sketch_batch(
            &sketch_inputs,
            &resource.fasta_path,
            options.sketch_max_query_fanout,
        )?;
        let primary = SwissProtQueryAnnotationStats {
            label: sketch_inputs[0].label.clone(),
            query_path: sketch_inputs[0].query_fasta.clone(),
            evidence_path: sketch_inputs[0].evidence_path.clone(),
            hits: sketch_stats[0].hits,
            queries_with_hits: sketch_stats[0].queries_with_hits,
        };
        let primary_guidance = summarize_query_annotation_guidance(
            query_fasta,
            &primary.evidence_path,
            options.top_hit_min_bitscore_margin,
        )?;
        let candidate_annotations = sketch_inputs
            .iter()
            .zip(sketch_stats.iter())
            .skip(1)
            .map(|(input, stats)| SwissProtQueryAnnotationStats {
                label: input.label.clone(),
                query_path: input.query_fasta.clone(),
                evidence_path: input.evidence_path.clone(),
                hits: stats.hits,
                queries_with_hits: stats.queries_with_hits,
            })
            .collect::<Vec<_>>();
        let candidate_summary =
            if !candidate_annotations.is_empty() || options.candidate_summary_out.is_some() {
                let summary_path = options
                    .candidate_summary_out
                    .unwrap_or_else(|| sidecar_path(query_fasta, "swissprot.candidates.tsv"));
                Some(write_candidate_summary(
                    &summary_path,
                    &candidate_annotations,
                    options.top_hit_min_bitscore_margin,
                )?)
            } else {
                None
            };

        return Ok(Some(SwissProtAnnotationStats {
            mode,
            resource,
            diamond_bin: options.diamond_bin,
            diamond_db_path: PathBuf::new(),
            evidence_path: primary.evidence_path,
            diamond_db_created: false,
            hits: primary.hits,
            queries_with_hits: primary.queries_with_hits,
            sketch_proteins_scanned: sketch_stats[0].proteins_scanned,
            sketch_query_posting_kmers: sketch_stats[0].query_posting_kmers,
            sketch_query_posting_edges: sketch_stats[0].query_posting_edges,
            sketch_query_posting_capacity: sketch_stats[0].query_posting_capacity,
            sketch_query_posting_max_fanout: sketch_stats[0].query_posting_max_fanout,
            sketch_query_posting_fanout1_kmers: sketch_stats[0].query_posting_fanout1_kmers,
            sketch_query_posting_fanout2_kmers: sketch_stats[0].query_posting_fanout2_kmers,
            sketch_query_posting_fanout3_4_kmers: sketch_stats[0].query_posting_fanout3_4_kmers,
            sketch_query_posting_fanout5_8_kmers: sketch_stats[0].query_posting_fanout5_8_kmers,
            sketch_query_posting_fanout9_16_kmers: sketch_stats[0].query_posting_fanout9_16_kmers,
            sketch_query_posting_fanout17_plus_kmers: sketch_stats[0]
                .query_posting_fanout17_plus_kmers,
            sketch_matching_kmer_events: sketch_stats[0].matching_kmer_events,
            sketch_unique_matching_kmers: sketch_stats[0].unique_matching_kmers,
            sketch_max_unique_matching_kmers_per_protein: sketch_stats[0]
                .max_unique_matching_kmers_per_protein,
            sketch_query_score_update_events: sketch_stats[0].query_score_update_events,
            sketch_query_score_update_fanout1_events: sketch_stats[0]
                .query_score_update_fanout1_events,
            sketch_query_score_update_fanout2_events: sketch_stats[0]
                .query_score_update_fanout2_events,
            sketch_query_score_update_fanout3_4_events: sketch_stats[0]
                .query_score_update_fanout3_4_events,
            sketch_query_score_update_fanout5_8_events: sketch_stats[0]
                .query_score_update_fanout5_8_events,
            sketch_query_score_update_fanout9_16_events: sketch_stats[0]
                .query_score_update_fanout9_16_events,
            sketch_query_score_update_fanout17_plus_events: sketch_stats[0]
                .query_score_update_fanout17_plus_events,
            sketch_skipped_high_fanout_kmers: sketch_stats[0].skipped_high_fanout_kmers,
            sketch_skipped_high_fanout_score_updates: sketch_stats[0]
                .skipped_high_fanout_score_updates,
            sketch_pruned_high_fanout_posting_kmers: sketch_stats[0]
                .pruned_high_fanout_posting_kmers,
            sketch_pruned_high_fanout_posting_edges: sketch_stats[0]
                .pruned_high_fanout_posting_edges,
            sketch_max_touched_queries_per_protein: sketch_stats[0].max_touched_queries_per_protein,
            sketch_query_count_ms: sketch_stats[0].query_count_ms,
            sketch_posting_alloc_ms: sketch_stats[0].posting_alloc_ms,
            sketch_query_fill_ms: sketch_stats[0].query_fill_ms,
            sketch_protein_scan_ms: sketch_stats[0].protein_scan_ms,
            primary_guidance,
            candidate_annotations,
            candidate_summary,
        }));
    }
    let primary = annotate_swissprot_query_with_mode(
        mode,
        "primary_output",
        query_fasta,
        &resource,
        db_build.as_ref(),
        evidence_path,
        &options.diamond_bin,
        options.diamond_threads,
    )?;
    let primary_guidance = summarize_query_annotation_guidance(
        query_fasta,
        &primary.evidence_path,
        options.top_hit_min_bitscore_margin,
    )?;
    let mut candidate_annotations = Vec::new();
    for query in options.candidate_queries {
        if existing_nonempty_file_size(&query.fasta_path)?.is_none() {
            continue;
        }
        let evidence_path = query
            .evidence_path
            .unwrap_or_else(|| sidecar_path(&query.fasta_path, "swissprot.tsv"));
        candidate_annotations.push(annotate_swissprot_query_with_mode(
            mode,
            &query.label,
            &query.fasta_path,
            &resource,
            db_build.as_ref(),
            evidence_path,
            &options.diamond_bin,
            options.diamond_threads,
        )?);
    }
    let candidate_summary =
        if !candidate_annotations.is_empty() || options.candidate_summary_out.is_some() {
            let summary_path = options
                .candidate_summary_out
                .unwrap_or_else(|| sidecar_path(query_fasta, "swissprot.candidates.tsv"));
            Some(write_candidate_summary(
                &summary_path,
                &candidate_annotations,
                options.top_hit_min_bitscore_margin,
            )?)
        } else {
            None
        };

    Ok(Some(SwissProtAnnotationStats {
        mode,
        resource,
        diamond_bin: options.diamond_bin,
        diamond_db_path: db_build
            .as_ref()
            .map(|build| build.db_path.clone())
            .unwrap_or_default(),
        evidence_path: primary.evidence_path,
        diamond_db_created: db_build
            .as_ref()
            .map(|build| build.created)
            .unwrap_or(false),
        hits: primary.hits,
        queries_with_hits: primary.queries_with_hits,
        sketch_proteins_scanned: 0,
        sketch_query_posting_kmers: 0,
        sketch_query_posting_edges: 0,
        sketch_query_posting_capacity: 0,
        sketch_query_posting_max_fanout: 0,
        sketch_query_posting_fanout1_kmers: 0,
        sketch_query_posting_fanout2_kmers: 0,
        sketch_query_posting_fanout3_4_kmers: 0,
        sketch_query_posting_fanout5_8_kmers: 0,
        sketch_query_posting_fanout9_16_kmers: 0,
        sketch_query_posting_fanout17_plus_kmers: 0,
        sketch_matching_kmer_events: 0,
        sketch_unique_matching_kmers: 0,
        sketch_max_unique_matching_kmers_per_protein: 0,
        sketch_query_score_update_events: 0,
        sketch_query_score_update_fanout1_events: 0,
        sketch_query_score_update_fanout2_events: 0,
        sketch_query_score_update_fanout3_4_events: 0,
        sketch_query_score_update_fanout5_8_events: 0,
        sketch_query_score_update_fanout9_16_events: 0,
        sketch_query_score_update_fanout17_plus_events: 0,
        sketch_skipped_high_fanout_kmers: 0,
        sketch_skipped_high_fanout_score_updates: 0,
        sketch_pruned_high_fanout_posting_kmers: 0,
        sketch_pruned_high_fanout_posting_edges: 0,
        sketch_max_touched_queries_per_protein: 0,
        sketch_query_count_ms: 0,
        sketch_posting_alloc_ms: 0,
        sketch_query_fill_ms: 0,
        sketch_protein_scan_ms: 0,
        primary_guidance,
        candidate_annotations,
        candidate_summary,
    }))
}

fn annotate_swissprot_query_with_mode(
    mode: SwissProtGuideMode,
    label: &str,
    query_fasta: &Path,
    resource: &SwissProtResource,
    db_build: Option<&DiamondDbBuild>,
    evidence_path: PathBuf,
    diamond_bin: &Path,
    threads: usize,
) -> Result<SwissProtQueryAnnotationStats> {
    match mode {
        SwissProtGuideMode::Annotate => {
            let db_build = db_build.context("DIAMOND annotation requires a DIAMOND DB")?;
            run_diamond_blastx(
                query_fasta,
                &db_build.db_prefix_path,
                &evidence_path,
                diamond_bin,
                threads,
            )?;
        }
        SwissProtGuideMode::Sketch => {
            run_swissprot_sketch(query_fasta, &resource.fasta_path, &evidence_path)?;
        }
        SwissProtGuideMode::Off => bail!("Swiss-Prot off mode does not annotate queries"),
    }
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
struct SketchAnnotationInput {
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

fn run_swissprot_sketch(
    query_fasta: &Path,
    swissprot_fasta: &Path,
    evidence_path: &Path,
) -> Result<()> {
    let input = SketchAnnotationInput {
        label: "query".to_string(),
        query_fasta: query_fasta.to_path_buf(),
        evidence_path: evidence_path.to_path_buf(),
    };
    run_swissprot_sketch_batch(&[input], swissprot_fasta, 0)?;
    Ok(())
}

fn run_swissprot_sketch_batch(
    inputs: &[SketchAnnotationInput],
    swissprot_fasta: &Path,
    max_query_fanout: usize,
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
    inputs: &[SketchAnnotationInput],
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
    output_idx: usize,
    sketches: &mut Vec<QuerySketch>,
    query_posting_counts: &mut U64HashMap<u32>,
) -> Result<()> {
    let mut query_kmers = U64HashSet::default();
    for_each_fasta_record(query_fasta, |query| {
        reset_query_kmer_scratch(&mut query_kmers, query.seq.len());
        let best_frame = add_translated_query_kmers(&query.seq, &mut query_kmers);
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
    next_query_idx: &mut usize,
    query_postings: &mut U64HashMap<QueryPostingList>,
    query_posting_edges: &mut [u32],
) -> Result<()> {
    let mut query_kmers = U64HashSet::default();
    for_each_fasta_record(query_fasta, |query| {
        reset_query_kmer_scratch(&mut query_kmers, query.seq.len());
        add_translated_query_kmers(&query.seq, &mut query_kmers);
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
    let reader = fasta_reader(path)?;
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

fn fasta_reader(path: &Path) -> Result<Box<dyn BufRead>> {
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    if path.extension().and_then(OsStr::to_str) == Some("gz") {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(file))))
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

fn add_translated_query_kmers(seq: &[u8], kmers: &mut U64HashSet) -> i8 {
    let mut best_frame = 1_i8;
    let mut best_frame_len = 0_usize;
    for offset in 0..3 {
        let frame_len = add_frame_kmers(seq, offset, kmers);
        let frame = (offset + 1) as i8;
        if frame_len > best_frame_len {
            best_frame = frame;
            best_frame_len = frame_len;
        }
    }
    for offset in 0..3 {
        let frame_len = add_revcomp_frame_kmers(seq, offset, kmers);
        let frame = -((offset + 1) as i8);
        if frame_len > best_frame_len {
            best_frame = frame;
            best_frame_len = frame_len;
        }
    }
    best_frame
}

fn add_frame_kmers(seq: &[u8], offset: usize, kmers: &mut U64HashSet) -> usize {
    let mut pos = offset;
    let mut translated = 0_usize;
    let mut rolling = 0_u64;
    let mask = peptide_kmer_mask(SWISSPROT_SKETCH_K);
    while pos + 3 <= seq.len() {
        if let Some(aa) = translate_codon(&seq[pos..pos + 3]) {
            if aa != b'*' {
                translated += 1;
                rolling = ((rolling << 8) | u64::from(aa)) & mask;
                if translated >= SWISSPROT_SKETCH_K {
                    kmers.insert(rolling);
                }
            }
        }
        pos += 3;
    }
    translated
}

fn add_revcomp_frame_kmers(seq: &[u8], offset: usize, kmers: &mut U64HashSet) -> usize {
    let mut pos = offset;
    let mut translated = 0_usize;
    let mut rolling = 0_u64;
    let mask = peptide_kmer_mask(SWISSPROT_SKETCH_K);
    while pos + 3 <= seq.len() {
        let right = seq.len() - 1 - pos;
        let codon = [
            complement_dna_base(seq[right]),
            complement_dna_base(seq[right - 1]),
            complement_dna_base(seq[right - 2]),
        ];
        if let Some(aa) = translate_codon(&codon) {
            if aa != b'*' {
                translated += 1;
                rolling = ((rolling << 8) | u64::from(aa)) & mask;
                if translated >= SWISSPROT_SKETCH_K {
                    kmers.insert(rolling);
                }
            }
        }
        pos += 3;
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

fn complement_dna_base(base: u8) -> u8 {
    match base.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' | b'U' => b'A',
        _ => b'N',
    }
}

fn translate_codon(codon: &[u8]) -> Option<u8> {
    let mut key = [0_u8; 3];
    for (idx, base) in codon.iter().enumerate() {
        key[idx] = match base.to_ascii_uppercase() {
            b'U' => b'T',
            b'A' | b'C' | b'G' | b'T' => base.to_ascii_uppercase(),
            _ => return None,
        };
    }
    Some(match &key {
        b"TTT" | b"TTC" => b'F',
        b"TTA" | b"TTG" | b"CTT" | b"CTC" | b"CTA" | b"CTG" => b'L',
        b"ATT" | b"ATC" | b"ATA" => b'I',
        b"ATG" => b'M',
        b"GTT" | b"GTC" | b"GTA" | b"GTG" => b'V',
        b"TCT" | b"TCC" | b"TCA" | b"TCG" | b"AGT" | b"AGC" => b'S',
        b"CCT" | b"CCC" | b"CCA" | b"CCG" => b'P',
        b"ACT" | b"ACC" | b"ACA" | b"ACG" => b'T',
        b"GCT" | b"GCC" | b"GCA" | b"GCG" => b'A',
        b"TAT" | b"TAC" => b'Y',
        b"TAA" | b"TAG" | b"TGA" => b'*',
        b"CAT" | b"CAC" => b'H',
        b"CAA" | b"CAG" => b'Q',
        b"AAT" | b"AAC" => b'N',
        b"AAA" | b"AAG" => b'K',
        b"GAT" | b"GAC" => b'D',
        b"GAA" | b"GAG" => b'E',
        b"TGT" | b"TGC" => b'C',
        b"TGG" => b'W',
        b"CGT" | b"CGC" | b"CGA" | b"CGG" | b"AGA" | b"AGG" => b'R',
        b"GGT" | b"GGC" | b"GGA" | b"GGG" => b'G',
        _ => return None,
    })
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

fn write_candidate_summary(
    path: &Path,
    annotations: &[SwissProtQueryAnnotationStats],
    top_hit_min_bitscore_margin: f64,
) -> Result<SwissProtCandidateSummaryStats> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            create_dir_all(parent)
                .with_context(|| format!("failed to create {}", parent.display()))?;
        }
    }
    let file =
        File::create(path).with_context(|| format!("failed to create {}", path.display()))?;
    let mut writer = std::io::BufWriter::new(file);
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
    for annotation in annotations {
        let lengths = fasta_query_lengths(&annotation.query_path)?;
        let hits = read_diamond_hits(&annotation.evidence_path)?;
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
                annotation.evidence_path.display(),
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
    Ok(stats)
}

#[derive(Debug, Clone)]
struct DiamondHit {
    qseqid: String,
    sseqid: String,
    pident: f64,
    length: usize,
    qstart: usize,
    qend: usize,
    sstart: usize,
    send: usize,
    bitscore: f64,
    qframe: i32,
}

#[derive(Debug)]
struct QueryHitSummary {
    hits: usize,
    accessions: Vec<String>,
    top_accession: String,
    top_subject: String,
    top_bitscore: f64,
    second_bitscore: f64,
    top_bitscore_margin: f64,
    top_hit_ambiguous: bool,
    top_hsps: usize,
    top_query_span_nt: usize,
    top_query_cover_fraction: f64,
    top_subject_span_aa: usize,
    top_subject_start: usize,
    top_subject_end: usize,
    top_subject_monotonic: bool,
    top_frame: i32,
    top_frame_consistent: bool,
    protein_guidance_class: &'static str,
}

fn fasta_query_lengths(path: &Path) -> Result<Vec<(String, usize)>> {
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let reader = BufReader::new(file);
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

fn read_diamond_hits(path: &Path) -> Result<HashMap<String, Vec<DiamondHit>>> {
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let reader = BufReader::new(file);
    let mut hits: HashMap<String, Vec<DiamondHit>> = HashMap::new();
    for (line_idx, line) in reader.lines().enumerate() {
        let line = line.with_context(|| format!("failed to read {}", path.display()))?;
        if line.trim().is_empty() {
            continue;
        }
        let hit = parse_diamond_hit(&line).with_context(|| {
            format!(
                "failed to parse DIAMOND outfmt6 line {} from {}",
                line_idx + 1,
                path.display()
            )
        })?;
        hits.entry(hit.qseqid.clone()).or_default().push(hit);
    }
    Ok(hits)
}

fn parse_diamond_hit(line: &str) -> Result<DiamondHit> {
    let fields = line.split('\t').collect::<Vec<_>>();
    if fields.len() < 13 {
        bail!("expected at least 13 DIAMOND columns, saw {}", fields.len());
    }
    Ok(DiamondHit {
        qseqid: fields[0].to_string(),
        sseqid: fields[1].to_string(),
        pident: fields[2].parse().context("invalid pident")?,
        length: fields[3].parse().context("invalid alignment length")?,
        qstart: fields[6].parse().context("invalid qstart")?,
        qend: fields[7].parse().context("invalid qend")?,
        sstart: fields[8].parse().context("invalid sstart")?,
        send: fields[9].parse().context("invalid send")?,
        bitscore: fields[11].parse().context("invalid bitscore")?,
        qframe: fields[12].parse().context("invalid qframe")?,
    })
}

fn summarize_query_hits(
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

fn swissprot_accession(subject: &str) -> String {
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
    if hits.len() <= 1 {
        return !hits.is_empty();
    }
    let mut mids = hits
        .iter()
        .map(|hit| {
            let q_mid = (hit.qstart.min(hit.qend) + hit.qstart.max(hit.qend)) as f64 / 2.0;
            let subject_mid = (hit.sstart.min(hit.send) + hit.sstart.max(hit.send)) as f64 / 2.0;
            (q_mid, subject_mid)
        })
        .collect::<Vec<_>>();
    mids.sort_by(|left, right| {
        left.0
            .partial_cmp(&right.0)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let nondecreasing = mids
        .windows(2)
        .all(|pair| pair[0].1 <= pair[1].1 + f64::EPSILON);
    let nonincreasing = mids
        .windows(2)
        .all(|pair| pair[0].1 + f64::EPSILON >= pair[1].1);
    nondecreasing || nonincreasing
}

fn sanitize_tsv(value: &str) -> String {
    value.replace(['\t', '\n', '\r'], " ")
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
                        remove_stale_lock(path)?;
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

fn remove_stale_lock(path: &Path) -> Result<()> {
    match remove_file(path) {
        Ok(()) => Ok(()),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(error) => {
            Err(error).with_context(|| format!("failed to remove stale lock {}", path.display()))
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
    // `kill` accepts signed PIDs, where 0 and negative values have special
    // process-group semantics. Lock metadata must only contain an ordinary,
    // positive process ID.
    if pid == 0 || pid > i32::MAX as u32 {
        return false;
    }
    Command::new("kill")
        .arg("-0")
        .arg(pid.to_string())
        .stdout(Stdio::null())
        .stderr(Stdio::null())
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
            lock_stale: Duration::from_secs(60),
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
            Duration::from_secs(60),
        )
        .unwrap();

        assert_eq!(build.db_path, dmnd_path);
        assert!(!build.created);
        std::fs::remove_dir_all(temp).ok();
    }

    #[test]
    fn stale_lock_removal_is_safe_when_another_process_wins_race() {
        let temp = unique_temp_dir("swissprot_stale_lock_remove");
        let lock_path = temp.join("locks").join("swissprot_test.lock");
        create_dir_all(lock_path.parent().unwrap()).unwrap();
        File::create(&lock_path).unwrap();

        remove_stale_lock(&lock_path).unwrap();
        remove_stale_lock(&lock_path).unwrap();

        assert!(!lock_path.exists());
        std::fs::remove_dir_all(temp).ok();
    }

    #[test]
    fn exclusive_lock_recovers_dead_same_host_pid_lock() {
        let temp = unique_temp_dir("swissprot_dead_pid_lock");
        let lock_path = temp.join("locks").join("swissprot_test.lock");
        create_dir_all(lock_path.parent().unwrap()).unwrap();
        {
            let mut file = File::create(&lock_path).unwrap();
            writeln!(file, "label\told Swiss-Prot download").unwrap();
            writeln!(file, "pid\t{}", u32::MAX).unwrap();
            writeln!(file, "host\t{}", current_host()).unwrap();
            writeln!(file, "started_unix\t{}", unix_seconds()).unwrap();
            writeln!(file, "target\t{}", temp.join("target.fa.gz").display()).unwrap();
            writeln!(file, "url\tfile:///old").unwrap();
        }

        let lock = ExclusiveLock::acquire(
            &lock_path,
            "Swiss-Prot FASTA download",
            &temp.join("target.fa.gz"),
            "file:///new",
            Duration::from_secs(1),
            Duration::from_millis(1),
            Duration::from_secs(60),
        )
        .unwrap();

        let metadata = read_lock_metadata(&lock_path).unwrap();
        assert_eq!(metadata.pid, Some(std::process::id()));
        drop(lock);
        assert!(!lock_path.exists());
        std::fs::remove_dir_all(temp).ok();
    }

    #[test]
    fn process_alive_rejects_special_pid_values() {
        assert!(!process_alive(0));
        assert!(!process_alive(u32::MAX));
    }

    #[cfg(unix)]
    #[test]
    fn exclusive_lock_rejects_symlink_lock_path() {
        let temp = unique_temp_dir("swissprot_symlink_lock");
        let lock_path = temp.join("locks").join("swissprot_test.lock");
        let target_path = temp.join("locks").join("real.lock");
        create_dir_all(lock_path.parent().unwrap()).unwrap();
        File::create(&target_path).unwrap();
        std::os::unix::fs::symlink(&target_path, &lock_path).unwrap();

        let error = ExclusiveLock::acquire(
            &lock_path,
            "Swiss-Prot FASTA download",
            &temp.join("target.fa.gz"),
            "file:///new",
            Duration::from_secs(1),
            Duration::from_millis(1),
            Duration::from_secs(60),
        )
        .unwrap_err();

        assert!(error.to_string().contains("symlink lock path"));
        std::fs::remove_dir_all(temp).ok();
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

        run_swissprot_sketch(&query, &db, &out).unwrap();

        let body = std::fs::read_to_string(&out).unwrap();
        assert!(body.contains("q1\tsp|P1|MATCH"));
        assert!(!body.contains("sp|P2|MISS"));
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
                SketchAnnotationInput {
                    label: "a".to_string(),
                    query_fasta: query_a,
                    evidence_path: out_a.clone(),
                },
                SketchAnnotationInput {
                    label: "b".to_string(),
                    query_fasta: query_b,
                    evidence_path: out_b.clone(),
                },
            ],
            &db,
            0,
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
            &[SketchAnnotationInput {
                label: "query".to_string(),
                query_fasta: query,
                evidence_path: out.clone(),
            }],
            &db,
            2,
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
        let annotation = SwissProtQueryAnnotationStats {
            label: "manual".to_string(),
            query_path: query_path.clone(),
            evidence_path: evidence_path.clone(),
            hits: 5,
            queries_with_hits: 2,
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
            &[annotation],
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
