use std::num::NonZeroU64;
use std::path::{Path, PathBuf};

use crate::accession::{ReadPlan, Resolved};
use crate::completeness::{Database, Settings};
use crate::swissprot::{
    self, SwissProtAnnotationOptions, SwissProtEnsureOptions, SwissProtGuideMode,
};
use anyhow::{bail, ensure, Result};
use clap::Args;
use mintx_io::reads;
use mintx_v3::completeness::Assessment;
use mintx_v3::representatives::{GeneticCode, Grouping, OrfStarts};
use mintx_v3::{
    Config, Correction, FragmentStorage, HighDepth, Organism, ReadLimit, RepresentativeOutput,
};

#[derive(Clone, Copy, Debug, clap::ValueEnum)]
enum Selection {
    Standard,
    MarkerAware,
    Phase,
}

#[derive(Clone, Copy, Debug, clap::ValueEnum)]
enum LongSetting {
    Auto,
    On,
    Off,
}

impl LongSetting {
    fn resolve(self, default: bool) -> bool {
        match self {
            Self::Auto => default,
            Self::On => true,
            Self::Off => false,
        }
    }
}

#[derive(Clone, Copy, Debug, clap::ValueEnum)]
enum AnnotationMode {
    /// Search in process using six-frame translation and gapped alignment.
    Native,
    /// Run DIAMOND BLASTX (requires the diamond executable).
    Diamond,
}

#[derive(Clone, Copy, Debug)]
struct LimitOverride(Option<NonZeroU64>);

impl std::str::FromStr for LimitOverride {
    type Err = &'static str;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "unlimited" => Ok(Self(None)),
            _ => s
                .parse()
                .map(|n| Self(Some(n)))
                .map_err(|_| "expected a positive integer or unlimited"),
        }
    }
}

fn pass_limit(
    common: Option<ReadLimit>,
    reads: Option<LimitOverride>,
    bases: Option<LimitOverride>,
) -> Option<ReadLimit> {
    match (reads, bases) {
        (Some(limit), _) => limit.0.map(|n| ReadLimit::Reads(n.get())),
        (_, Some(limit)) => limit.0.map(|n| ReadLimit::Bases(n.get())),
        (None, None) => common,
    }
}

#[derive(Args, Debug)]
#[command(
    after_help = "With -o sample.fa, short and hybrid runs also write sample.representatives.fa,\n\
                  sample.representative-map.tsv, sample.quant.tsv, sample.representative-quant.tsv,\n\
                  sample.component-confidence.tsv and sample.report.tsv. Long-only runs write a report\n\
                  and sample.long-evidence.tsv. Hybrid runs also write long evidence.\n\
                  Use .fa.gz for gzip sidecars. Explicit paths override individual defaults.\n\
                  Choose a fresh prefix. Inferred output paths must be unused.\n\n\
                  Assembly and quantification both use the common short-read limit by default.\n\
                  Choose one override per pass to change units, set a new limit or remove it.\n\
                  Quantification options require an enabled transcript or group estimate.\n\
                  Integrated quantification buffers non-seekable FASTX in scratch for replay.\n\
                  Annotation runs after assembly and does not affect transcript selection.\n\
                  Result paths ending in .gz are gzip-compressed."
)]
pub struct AssembleArgs {
    #[command(flatten)]
    download: crate::accession::ShortDownload,

    /// One library (FASTA/Q[.gz], BAM, .sra, .sralite, SRR/ERR/DRR) or left reads. Use - for FASTX stdin.
    #[arg(
        short = '1',
        visible_short_alias = 'i',
        visible_alias = "input",
        long,
        required_unless_present = "long",
        help_heading = "Reads and assembly"
    )]
    left: Option<PathBuf>,

    /// Consecutive R1/R2 records in one FASTA/Q input.
    #[arg(
        long,
        requires = "left",
        conflicts_with = "right",
        help_heading = "Reads and assembly"
    )]
    interleaved: bool,

    /// Long RNA inserts (FASTA/Q, BAM, SRA or run accession). With -1, resolve paths. Alone, build consensus.
    #[arg(long, value_name = "FILE", help_heading = "Long reads")]
    long: Option<PathBuf>,

    /// Long-read seed and indel tolerance preset (default auto).
    #[arg(
        long,
        requires = "long",
        value_name = "auto|pacbio|ont-cdna|ont-drna",
        help_heading = "Long reads"
    )]
    long_platform: Option<mintx_v3::long::Platform>,

    /// Allow clipped votes in standalone consensus. Auto enables this for pacbio.
    #[arg(
        long,
        requires = "long",
        conflicts_with = "left",
        num_args = 0..=1,
        default_missing_value = "on",
        default_value = "auto",
        help_heading = "Long reads"
    )]
    long_overlap: LongSetting,

    /// Trim terminal poly(A) and reverse-complement poly(T) in standalone consensus. Auto enables this for pacbio.
    #[arg(
        long,
        requires = "long",
        conflicts_with = "left",
        num_args = 0..=1,
        default_missing_value = "on",
        default_value = "auto",
        help_heading = "Long reads"
    )]
    long_trim_polya: LongSetting,

    /// Prefer longer standalone templates in bounded batches. Auto enables this for pacbio.
    #[arg(
        long,
        requires = "long",
        conflicts_with = "left",
        num_args = 0..=1,
        default_missing_value = "on",
        default_value = "auto",
        help_heading = "Long reads"
    )]
    long_sort: LongSetting,

    /// Polish standalone ont-drna drafts in up to two extra passes. Auto enables this for regular files.
    #[arg(
        long,
        requires = "long",
        conflicts_with = "left",
        num_args = 0..=1,
        default_missing_value = "on",
        default_value = "auto",
        help_heading = "Long reads"
    )]
    long_polish: LongSetting,

    /// Report long-read evidence without adding new paths.
    #[arg(long, requires_all = ["long","left"], help_heading = "Long reads")]
    long_map_only: bool,

    /// Long-read support per transcript, or cluster sizes in long-only mode.
    #[arg(
        long,
        requires = "long",
        value_name = "TSV",
        help_heading = "Long reads"
    )]
    long_evidence: Option<PathBuf>,

    /// Also write a hybrid FASTA excluding unsupported combinations of well-supported alternatives.
    #[arg(long, requires_all=["long","left"],conflicts_with="long_map_only",value_name="FASTA",help_heading="Long reads")]
    long_resolved: Option<PathBuf>,

    /// Also append nonredundant long-read consensuses to a separate hybrid FASTA.
    #[arg(long, requires_all=["long","left"],conflicts_with="long_map_only",value_name="FASTA",help_heading="Long reads")]
    long_combined: Option<PathBuf>,

    /// Right paired-end input. Mate IDs are always checked.
    #[arg(
        short = '2',
        long,
        help_heading = "Reads and assembly",
        requires = "left"
    )]
    right: Option<PathBuf>,

    #[command(flatten, next_help_heading = "Reads and assembly")]
    prefix: crate::ReadLimitArgs,

    /// Set a read count or remove the limit for assembly only.
    #[arg(
        long,
        requires = "left",
        conflicts_with = "assembly_max_bases",
        value_name = "N|unlimited",
        help_heading = "Reads and assembly"
    )]
    assembly_max_reads: Option<LimitOverride>,

    /// Set a base budget or remove the limit for assembly only.
    #[arg(
        long,
        requires = "left",
        value_name = "N|unlimited",
        help_heading = "Reads and assembly"
    )]
    assembly_max_bases: Option<LimitOverride>,

    /// Set a read count or remove the limit for --quant-out and/or --representative-quant.
    #[arg(
        long,
        requires = "left",
        conflicts_with = "quant_max_bases",
        value_name = "N|unlimited",
        help_heading = "Reads and assembly"
    )]
    quant_max_reads: Option<LimitOverride>,

    /// Set a base budget or remove the limit for --quant-out and/or --representative-quant.
    #[arg(
        long,
        requires = "left",
        value_name = "N|unlimited",
        help_heading = "Reads and assembly"
    )]
    quant_max_bases: Option<LimitOverride>,

    /// Output transcript FASTA.
    #[arg(short = 'o', long, help_heading = "Reads and assembly")]
    output: PathBuf,

    /// Write only -o and explicitly requested results (previous behavior).
    #[arg(long, help_heading = "Default outputs")]
    no_default_outputs: bool,

    /// Skip the second short-read pass and both abundance tables.
    #[arg(long, requires = "left", help_heading = "Default outputs",
        conflicts_with_all = ["quant_out", "representative_quant", "quant_max_reads", "quant_max_bases",
            "seq_bias", "gc_bias", "no_bias", "quality_aware", "bootstraps", "bootstrap_out", "bootstrap_seed"])]
    no_quant: bool,

    /// Skip representative FASTA, membership map and group estimates. Keep transcript quantification.
    #[arg(long, requires = "left", help_heading = "Default outputs",
        conflicts_with_all = ["representatives", "representative_map", "representative_quant",
            "supported_catalog", "representative_grouping", "representative_selection"])]
    no_representatives: bool,

    /// Skip the per-transcript confidence table.
    #[arg(
        long,
        requires = "left",
        conflicts_with = "component_confidence",
        help_heading = "Default outputs"
    )]
    no_component_confidence: bool,

    /// Skip the assembly report.
    #[arg(long, conflicts_with = "report", help_heading = "Default outputs")]
    no_report: bool,

    /// Skip the long-read evidence table.
    #[arg(
        long,
        requires = "long",
        conflicts_with = "long_evidence",
        help_heading = "Default outputs"
    )]
    no_long_evidence: bool,

    /// K-mer length. Use 0 for automatic selection or an odd k from 15 to 31.
    #[arg(short, long, default_value_t = 0, requires = "left")]
    k: usize,

    /// Minimum output sequence length in bases.
    #[arg(short = 'l', long, default_value_t = mintx_v3::DEFAULT_MIN_LEN)]
    min_len: usize,

    /// Total thread budget across assembly stages (default 4).
    #[arg(short, long)]
    threads: Option<usize>,

    /// Process RSS budget (e.g. 8G or 512MiB). Short-read assembly can spill to scratch.
    #[arg(long, value_name = "SIZE", help_heading = "Temporary storage")]
    max_memory: Option<mintx_v3::MemoryLimit>,

    /// Trim 3-prime FASTQ ends below mean Q20 over four bases, keeping at least 15 bases (experimental).
    #[arg(long, requires = "left")]
    trim_quality: bool,

    /// Correct substitutions before graph construction (default auto).
    #[arg(long, value_name = "auto|on|off", requires = "left")]
    correction: Option<Correction>,

    /// Disable paired fragment and redundancy checks, branch retries and length-first prokaryotic ranking.
    #[arg(long, requires = "left")]
    keep_short_fragments: bool,

    /// Filter short single-end walks or apply extra paired checks below depth two. Eukaryotes only. May lose short transcripts.
    #[arg(long, requires = "left")]
    prune_shallow_fragments: bool,

    /// Extend stalled eukaryotic paths before branch selection (experimental, off by default).
    #[arg(long, requires = "left")]
    extend_orfs: bool,

    /// Append fragment-supported ORF alternatives (default for eukaryotic short reads without --long).
    #[arg(long, requires = "left")]
    orf_branches: bool,

    /// Disable ORF branch selection without changing --extend-orfs.
    #[arg(long, requires = "left", conflicts_with = "orf_branches")]
    no_orf_branches: bool,

    /// Assembly model (default eukaryote).
    #[arg(long, value_name = "eukaryote|prokaryote", requires = "left")]
    organism: Option<Organism>,

    /// High-depth filtering (default auto, requires strong local support).
    #[arg(long, value_name = "auto|on|off", requires = "left")]
    high_depth: Option<HighDepth>,

    /// Fragment storage (default auto, spill to disk at 32 MiB of encoded runs).
    #[arg(
        long,
        value_name = "auto|memory|disk",
        help_heading = "Temporary storage"
    )]
    #[arg(requires = "left")]
    fragment_storage: Option<FragmentStorage>,

    /// Existing directory for temporary graph, read and quantification files.
    #[arg(
        long,
        value_name = "DIR",
        help_heading = "Temporary storage",
        requires = "left"
    )]
    scratch_dir: Option<PathBuf>,

    /// One full transcript per inferred isoform group (default for short and hybrid reads).
    #[arg(
        long,
        value_name = "FASTA",
        help_heading = "Representative transcripts"
    )]
    #[arg(requires = "left")]
    representatives: Option<PathBuf>,

    /// Also write representatives plus alternatives with distinct graph support.
    /// Keeps full transcript IDs. Does not change grouping or quantification.
    #[arg(
        long,
        requires = "left",
        value_name = "FASTA",
        help_heading = "Representative transcripts"
    )]
    supported_catalog: Option<PathBuf>,

    /// Write group membership and ORF lengths for all transcripts.
    #[arg(
        long,
        requires = "left",
        value_name = "TSV",
        help_heading = "Representative transcripts"
    )]
    representative_map: Option<PathBuf>,

    /// Sum full-catalog fragment counts and TPM per representative.
    #[arg(
        long,
        requires = "left",
        value_name = "TSV",
        help_heading = "Representative transcripts"
    )]
    representative_quant: Option<PathBuf>,

    /// Group by shared span (default standard). Requires enabled representatives.
    /// With distinct, keep supported paths with complete ORFs separate if both
    /// have substantial unique sequence or shared segments differ in order.
    #[arg(
        long,
        requires = "left",
        value_name = "standard|distinct",
        help_heading = "Representative transcripts"
    )]
    representative_grouping: Option<Grouping>,

    /// Keep standard choices, recover complete markers (marker-aware requires --lineage),
    /// or use existing fragment links (phase, experimental, standard grouping and eukaryotic short reads only).
    #[arg(long, requires = "left", help_heading = "Representative transcripts")]
    representative_selection: Option<Selection>,

    /// Versioned BUSCO lineage name, local directory or tar.gz. Requires --completeness-out.
    #[arg(
        long,
        requires = "completeness_out",
        value_name = "NAME_OR_PATH",
        help_heading = "Completeness"
    )]
    lineage: Option<String>,

    /// Assess the full catalog. Add the subset with explicit --representatives or marker-aware selection.
    #[arg(
        long,
        requires = "lineage",
        value_name = "TSV",
        help_heading = "Completeness"
    )]
    completeness_out: Option<PathBuf>,

    /// Per-marker evidence TSV[.gz].
    #[arg(long, requires = "completeness_out", help_heading = "Completeness")]
    marker_out: Option<PathBuf>,

    /// Swiss-Prot hits (TSV[.gz]) for the full assembly, or the final subset with explicit --representatives.
    #[arg(long, value_name = "PATH", help_heading = "Swiss-Prot annotation")]
    annotation_out: Option<PathBuf>,

    /// Search with the assembly genetic code and -t thread budget.
    #[arg(
        long,
        requires = "annotation_out",
        value_name = "native|diamond",
        default_value = "diamond",
        help_heading = "Swiss-Prot annotation"
    )]
    annotation_mode: AnnotationMode,

    /// Local Swiss-Prot FASTA[.gz] in place of the shared download.
    #[arg(
        long,
        requires = "annotation_out",
        value_name = "PATH",
        help_heading = "Swiss-Prot annotation"
    )]
    swissprot_fasta: Option<PathBuf>,

    /// DIAMOND executable for --annotation-mode diamond (default diamond on PATH).
    #[arg(
        long,
        requires = "annotation_out",
        value_name = "PATH",
        help_heading = "Swiss-Prot annotation"
    )]
    diamond_bin: Option<PathBuf>,

    #[command(
        flatten,
        next_help_heading = "Databases for --lineage or --annotation-out"
    )]
    database: Database,

    /// Override the NCBI code for ORFs, completeness and annotation (1-6, 9-16, 21-33, default public run's nuclear code or 1).
    #[arg(long, value_name = "ID", help_heading = "ORF settings")]
    genetic_code: Option<GeneticCode>,

    /// ORF starts (default atg for code 1, table for other codes).
    #[arg(
        long,
        requires = "left",
        value_name = "atg|table",
        help_heading = "ORF settings"
    )]
    orf_starts: Option<OrfStarts>,

    /// Estimate fragment counts and TPM for the final FASTA in a second pass over the short reads.
    #[arg(
        long,
        value_name = "TSV",
        requires = "left",
        help_heading = "Quantification"
    )]
    quant_out: Option<PathBuf>,

    #[command(flatten, next_help_heading = "Quantification")]
    quant: crate::QuantArgs,

    /// Key/value report.
    #[arg(long, help_heading = "Diagnostics")]
    report: Option<PathBuf>,

    /// Assembly graph in GFA1 format.
    #[arg(long, help_heading = "Diagnostics", requires = "left")]
    gfa: Option<PathBuf>,

    /// Per-transcript confidence metrics (TSV).
    #[arg(long, help_heading = "Diagnostics", requires = "left")]
    component_confidence: Option<PathBuf>,

    /// Stream rejected candidate sequences with filter reasons.
    #[arg(
        long,
        value_name = "FASTA",
        help_heading = "Diagnostics",
        requires = "left"
    )]
    filtered: Option<PathBuf>,

    #[command(flatten)]
    profile: crate::profile::ProfileArgs,
    #[command(flatten)]
    phase: crate::phase::PhaseArgs,
}

impl AssembleArgs {
    // Only the CLI supplies defaults. Keep the resolved paths in the same
    // fields used by explicit requests for validation and publication.
    fn resolve_outputs(&mut self) -> Vec<(&'static str, PathBuf)> {
        let mut implicit = Vec::new();
        if self.no_default_outputs {
            return implicit;
        }
        let gzip = mintx_io::is_gzip(&self.output);
        let mut prefix = self.output.clone();
        if gzip {
            prefix.set_extension("");
        }
        if prefix.extension().is_some_and(|ext| {
            ["fa", "fasta", "fna", "fas"]
                .iter()
                .any(|e| ext.eq_ignore_ascii_case(e))
        }) {
            prefix.set_extension("");
        }
        let mut default = |slot: &mut Option<PathBuf>, flag, suffix| {
            if slot.is_none() {
                let mut path = mintx_io::paths::append_suffix(&prefix, suffix);
                if gzip {
                    path.as_mut_os_string().push(".gz");
                }
                implicit.push((flag, path.clone()));
                *slot = Some(path);
            }
        };
        if !self.no_report {
            default(&mut self.report, "report", ".report.tsv");
        }
        if self.long.is_some() && !self.no_long_evidence {
            default(
                &mut self.long_evidence,
                "long-evidence",
                ".long-evidence.tsv",
            );
        }
        if self.left.is_some() {
            if !self.no_component_confidence {
                default(
                    &mut self.component_confidence,
                    "component-confidence",
                    ".component-confidence.tsv",
                );
            }
            if !self.no_representatives {
                default(
                    &mut self.representatives,
                    "representatives",
                    ".representatives.fa",
                );
                default(
                    &mut self.representative_map,
                    "representative-map",
                    ".representative-map.tsv",
                );
            }
            if !self.no_quant {
                default(&mut self.quant_out, "quant-out", ".quant.tsv");
                if !self.no_representatives {
                    default(
                        &mut self.representative_quant,
                        "representative-quant",
                        ".representative-quant.tsv",
                    );
                }
            }
        }
        implicit
    }

    fn annotation(
        &self,
        genetic_code: GeneticCode,
        threads: usize,
    ) -> Option<(SwissProtGuideMode, SwissProtAnnotationOptions)> {
        let out = self.annotation_out.as_ref()?;
        let mode = match self.annotation_mode {
            AnnotationMode::Native => SwissProtGuideMode::Native,
            AnnotationMode::Diamond => SwissProtGuideMode::Annotate,
        };
        let options = SwissProtAnnotationOptions {
            genetic_code,
            ensure: SwissProtEnsureOptions::from_annotation_args(
                self.database.db_dir.as_deref(),
                self.swissprot_fasta.as_deref(),
                swissprot::DEFAULT_SWISSPROT_RELEASE,
                swissprot::DEFAULT_SWISSPROT_URL,
                self.database.no_auto_download_db,
                swissprot::DEFAULT_LOCK_TIMEOUT_SECS,
                swissprot::DEFAULT_LOCK_POLL_MS,
            ),
            diamond_bin: self.diamond_bin.clone().unwrap_or_else(|| "diamond".into()),
            diamond_threads: threads,
            evidence_out: Some(out.clone()),
            candidate_queries: Vec::new(),
            candidate_summary_out: None,
            top_hit_min_bitscore_margin: swissprot::DEFAULT_TOP_HIT_MIN_BITSCORE_MARGIN,
            sketch_max_query_fanout: 0,
        };
        Some((mode, options))
    }
}

fn local_reads(plan: &ReadPlan) -> Option<&Resolved> {
    match plan {
        ReadPlan::Local(reads) => Some(reads),
        ReadPlan::Public(..) => None,
    }
}

fn check_read_path(flag: &str, path: &Path) -> Result<()> {
    if path != Path::new("-") {
        crate::validate_catalog_input(flag, path)?;
    }
    Ok(())
}

pub fn run(mut args: AssembleArgs) -> Result<()> {
    args.profile.check(args.left.is_some())?;
    args.phase.check(
        args.left.is_some(),
        args.long.is_some(),
        args.max_memory.unwrap_or_default(),
    )?;
    // Automatic sidecars must not change which catalogs the user asked to analyze.
    let explicit_representatives = args.representatives.clone();
    let implicit = args.resolve_outputs();
    // These dependencies can be satisfied by inferred paths. Preserve
    // clap's usage-error exit status when a required output is disabled.
    if args.representatives.is_none() {
        for (flag, used) in [
            ("supported-catalog", args.supported_catalog.is_some()),
            ("representative-map", args.representative_map.is_some()),
            ("representative-quant", args.representative_quant.is_some()),
            (
                "representative-grouping",
                args.representative_grouping.is_some(),
            ),
            (
                "representative-selection",
                args.representative_selection.is_some(),
            ),
        ] {
            if used {
                clap::Error::raw(
                    clap::error::ErrorKind::MissingRequiredArgument,
                    format!("--{flag} requires --representatives\n"),
                )
                .exit();
            }
        }
    }
    let quantifying = args.quant_out.is_some() || args.representative_quant.is_some();
    if !quantifying && (args.quant_max_reads.is_some() || args.quant_max_bases.is_some()) {
        clap::Error::raw(
            clap::error::ErrorKind::MissingRequiredArgument,
            "quantification options require --quant-out or --representative-quant\n",
        )
        .exit();
    }
    let annotating = args.annotation_out.is_some();
    ensure!(
        annotating
            || args.lineage.is_some()
            || (args.database.db_dir.is_none() && !args.database.no_auto_download_db),
        "--db-dir and --no-auto-download-db require --lineage or --annotation-out"
    );
    ensure!(
        args.diamond_bin.is_none() || matches!(args.annotation_mode, AnnotationMode::Diamond),
        "--diamond-bin requires --annotation-mode diamond"
    );
    if let Some(path) = &args.annotation_out {
        ensure!(
            path != Path::new("-"),
            "--annotation-out requires a file path"
        );
    }
    let features = args.quant.features(quantifying);
    ensure!(
        quantifying || !(features.enabled() || args.quant.no_bias),
        "quantification options require --quant-out or --representative-quant"
    );
    ensure!(
        args.quant.bootstrap_out.as_deref() != Some(Path::new("-")),
        "--bootstrap-out requires a file path"
    );
    let organism = args.organism.unwrap_or_default();
    let orf_branches = args.orf_branches
        || (!args.no_orf_branches && organism.default_orf_branches(args.long.is_some()));
    // Terminal trimming still runs with branching off. Only the original
    // requests for translation should activate run metadata during inference.
    let infer_orfs = orf_branches || args.extend_orfs;
    let infer_run_code =
        infer_orfs || explicit_representatives.is_some() || args.lineage.is_some() || annotating;
    let uses_orfs = infer_orfs || args.representatives.is_some();
    let uses_code = infer_run_code || args.representatives.is_some();
    ensure!(
        uses_code || args.genetic_code.is_none(),
        "--genetic-code requires ORF scoring, --representatives, --lineage or --annotation-out"
    );
    ensure!(
        uses_orfs || args.orf_starts.is_none(),
        "--orf-starts requires --representatives, --extend-orfs or --orf-branches"
    );
    let aware = matches!(args.representative_selection, Some(Selection::MarkerAware));
    let phase = matches!(args.representative_selection, Some(Selection::Phase));
    let grouping = args.representative_grouping.unwrap_or_default();
    if phase {
        grouping.validate_phase(
            organism,
            args.long.is_some(),
            args.representatives.is_some(),
        )?;
    }
    ensure!(
        !aware || args.lineage.is_some(),
        "--representative-selection marker-aware requires --lineage"
    );
    let memory = args.max_memory.unwrap_or_default();
    let threads = args.threads.unwrap_or(mintx_v3::DEFAULT_THREADS);
    if args.left.is_some() {
        ensure!(threads > 0, "v3 thread count must be positive");
        organism.validate_inference(
            args.prune_shallow_fragments,
            args.keep_short_fragments,
            args.extend_orfs,
            orf_branches,
        )?;
        Config::validate_lengths(args.k, args.min_len)?;
        if let Some(dir) = &args.scratch_dir {
            ensure!(
                args.fragment_storage != Some(FragmentStorage::Memory),
                "--scratch-dir is incompatible with --fragment-storage memory (got {})",
                dir.display()
            );
            crate::validate_scratch_dir(dir)?;
        }
    } else {
        ensure!(
            !matches!(args.long_polish, LongSetting::On)
                || args.long_platform == Some(mintx_v3::long::Platform::OntDrna),
            "--long-polish requires --long-platform ont-drna"
        );
        ensure!(
            args.min_len > 0 && threads > 0,
            "minimum length and thread count must be positive"
        );
    }
    // Reads may be accessions. Check outputs alone before resolving either library.
    let outputs = [
        ("output", Some(args.output.as_path())),
        ("representatives", args.representatives.as_deref()),
        ("supported-catalog", args.supported_catalog.as_deref()),
        ("representative-map", args.representative_map.as_deref()),
        ("representative-quant", args.representative_quant.as_deref()),
        ("quant-out", args.quant_out.as_deref()),
        ("bootstrap-out", args.quant.bootstrap_out.as_deref()),
        ("long-evidence", args.long_evidence.as_deref()),
        ("long-resolved", args.long_resolved.as_deref()),
        ("long-combined", args.long_combined.as_deref()),
        ("report", args.report.as_deref()),
        ("gfa", args.gfa.as_deref()),
        ("component-confidence", args.component_confidence.as_deref()),
        ("filtered", args.filtered.as_deref()),
        ("completeness-out", args.completeness_out.as_deref()),
        ("marker-out", args.marker_out.as_deref()),
        ("annotation-out", args.annotation_out.as_deref()),
        ("profile-out", args.profile.profile_out.as_deref()),
        ("phased-out", args.phase.phased_out.as_deref()),
    ];
    mintx_io::paths::validate_paths(&[], &outputs, None)?;
    let download = &args.download.common;
    let long = args
        .long
        .clone()
        .map(|path| download.plan_long(path, &outputs))
        .transpose()?;
    let short = args
        .left
        .clone()
        .map(|left| {
            args.download.plan(
                left,
                args.right.clone(),
                args.interleaved,
                args.trim_quality,
                &outputs,
            )
        })
        .transpose()?;
    let public =
        matches!(short, Some(ReadPlan::Public(..))) || matches!(long, Some(ReadPlan::Public(..)));
    let local_short = short.as_ref().and_then(local_reads);
    let local_long = long.as_ref().and_then(local_reads);
    if public {
        // Check local layout and replay requirements before fetching the other library.
        // Only FASTX short reads can be buffered for a second pass.
        if let Some(long) = local_long {
            check_read_path("--long", &long.path)?;
            ensure!(
                args.long_combined.is_none()
                    || (long.path != Path::new("-") && long.path.is_file()),
                "--long-combined needs a regular file for a second long-read pass"
            );
        }
        if let Some(short) = local_short {
            reads::validate_trim_quality(&short.path, args.trim_quality)?;
            reads::validate_layout(&short.path, short.right.as_deref(), args.interleaved)?;
            if let Some(right) = &short.right {
                check_read_path("-1", &short.path)?;
                check_read_path("-2", right)?;
            } else {
                check_read_path("-i", &short.path)?;
            }
            ensure!(
                !quantifying || !reads::is_archive(&short.path) || short.path.is_file(),
                "quantification needs a regular BAM or SRA file for a second pass"
            );
        }
    }
    let completeness = args
        .lineage
        .as_deref()
        .zip(args.completeness_out.as_deref())
        .map(|(lineage, output)| {
            args.database
                .paths(lineage, output, args.marker_out.as_deref())
        })
        .transpose()?;
    // Run metadata can override the default, but never an explicit code.
    let configured_code = args.genetic_code.unwrap_or_default();
    let mut annotation = args.annotation(configured_code, threads);
    let validate_outputs = |short: Option<&Resolved>, long: Option<&Resolved>| {
        if let Some(run) =
            short.filter(|_| args.profile.profile_out.is_some() || args.phase.phased_out.is_some())
        {
            crate::profile::Run {
                left: &run.path,
                right: run.right.as_deref(),
                interleaved: args.interleaved,
            }
            .validate(if args.phase.phased_out.is_some() {
                "phased-out"
            } else {
                "profile-out"
            })?;
        }
        let mut inputs = Vec::new();
        for (label, requested, resolved) in [
            ("left", args.left.as_deref(), short),
            ("long", args.long.as_deref(), long),
        ] {
            if let (Some(path), Some(run)) = (requested, resolved) {
                inputs.push((label, Some(run.path.as_path())));
                inputs.push(("right", run.right.as_deref()));
                if let Some(cache) = crate::run_cache(path, run) {
                    inputs.push(("run cache", Some(cache)));
                }
            }
        }
        if let Some(paths) = &completeness {
            inputs.extend(paths.inputs());
        }
        if let Some((mode, options)) = &annotation {
            options.validate_paths(*mode, &inputs, &outputs)
        } else {
            mintx_io::paths::validate_paths(&inputs, &outputs, None)
        }
    };
    validate_outputs(local_short, local_long)?;
    for (flag, path) in &implicit {
        mintx_io::paths::require_absent(flag, path)?;
    }
    let long = long.map(|plan| plan.resolve(download)).transpose()?;
    let short = short.map(|plan| plan.resolve(download)).transpose()?;
    let short_code = short.as_ref().and_then(|r| r.genetic_code);
    let long_code = long.as_ref().and_then(|r| r.genetic_code);
    let run_code = match (short_code, long_code) {
        _ if args.genetic_code.is_some() || !uses_code => None,
        (Some(short), Some(long)) if short != long => {
            bail!(
                "conflicting genetic codes for short ({}) and long ({}) runs, specify --genetic-code",
                short.number(),
                long.number()
            )
        }
        (short, long) => short.or(long),
    };
    // A transfer can change path aliases and reveal the actual read files.
    if public {
        validate_outputs(short.as_ref(), long.as_ref())?;
    }
    let genetic_code = run_code.unwrap_or(configured_code);
    let plan = completeness.map(|paths| {
        paths.plan(Settings {
            code: genetic_code,
            threads,
            memory,
            aware,
            include_representatives: explicit_representatives.is_some() || aware,
        })
    });
    if let (Some(code), Some((_, options))) = (run_code, &mut annotation) {
        options.genetic_code = code;
    }
    let annotate = |query: &Path| -> Result<()> {
        if let Some((mode, options)) = annotation {
            swissprot::annotate_output_with_swissprot(query, mode, options)?;
            eprintln!("mintx: Swiss-Prot annotation of {}", query.display());
        }
        Ok(())
    };
    // Publication is synchronous on this thread for all assembly modes.
    let protected = implicit.into_iter().map(|(_, path)| path);
    let reads = long.map(|input| mintx_v3::long::LongReads {
        path: input.path,
        platform: args.long_platform.unwrap_or_default(),
        evidence: args.long_evidence,
        resolved: args.long_resolved,
        combined: args.long_combined,
        map_only: args.long_map_only,
    });
    if reads
        .as_ref()
        .is_some_and(|r| r.platform == mintx_v3::long::Platform::Auto)
    {
        eprintln!("mintx long: auto uses a conservative preset. Specify --long-platform for known chemistry.");
    }
    let Some(short) = short else {
        let reads = reads
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("provide -1 or --long"))?;
        eprintln!(
            "mintx long: experimental consensus of coextensive inserts. Singletons are excluded."
        );
        let mut options = mintx_v3::long::ConsensusOptions::for_input(reads);
        if matches!(args.long_polish, LongSetting::Auto)
            && reads.platform == mintx_v3::long::Platform::OntDrna
            && !options.polish
        {
            eprintln!("mintx long: skipping automatic polishing because the input is not a re-readable regular file.");
        }
        options.polish = args.long_polish.resolve(options.polish);
        options.sort = args.long_sort.resolve(options.sort);
        options.ends.overlap = args.long_overlap.resolve(options.ends.overlap);
        options.ends.trim_polya = args.long_trim_polya.resolve(options.ends.trim_polya);
        let stats = mintx_io::output::with_new_outputs(protected, || {
            mintx_v3::long::assemble_with_assessment(
                reads,
                mintx_v3::long::ConsensusOutput {
                    fasta: &args.output,
                    report: args.report.as_deref(),
                    assessment: plan.as_ref().map(|p| p as &dyn Assessment),
                },
                args.min_len,
                threads,
                memory,
                options,
            )
        })?;
        eprintln!(
            "mintx long: {} consensus transcripts ({} bases) supported by {} of {} reads",
            stats.output_records, stats.output_bases, stats.supported_reads, stats.input_records
        );
        return annotate(&args.output);
    };
    let representatives = args.representatives.map(|fasta| RepresentativeOutput {
        fasta,
        map: args.representative_map,
    });
    let defaults = Config::new(short.path, args.output);
    let config = Config {
        right: short.right,
        report: args.report,
        confidence: args.component_confidence,
        quant_out: args.quant_out,
        representative_quant: args.representative_quant,
        gfa: args.gfa,
        k: args.k,
        min_len: args.min_len,
        threads,
        trim_quality: args.trim_quality,
        correction: args.correction.unwrap_or(defaults.correction),
        keep_short_fragments: args.keep_short_fragments,
        prune_shallow_fragments: args.prune_shallow_fragments,
        representatives,
        filtered: args.filtered,
        fragment_storage: args.fragment_storage.unwrap_or(defaults.fragment_storage),
        scratch_dir: args.scratch_dir,
        organism,
        genetic_code: if infer_run_code {
            genetic_code
        } else {
            configured_code
        },
        high_depth: args.high_depth.unwrap_or(defaults.high_depth),
        orf_starts: args.orf_starts,
        ..defaults
    };
    let common = args.prefix.limit();
    let assembly_limit = pass_limit(common, args.assembly_max_reads, args.assembly_max_bases);
    let stats = mintx_io::output::with_new_outputs(protected, || {
        mintx_v3::assemble_with_representative_policy(
            &config,
            mintx_v3::AssemblyOptions {
                memory,
                long: reads.as_ref(),
                interleaved: args.interleaved,
                extend_orfs: args.extend_orfs,
                orf_branches,
            },
            assembly_limit,
            pass_limit(common, args.quant_max_reads, args.quant_max_bases),
            features,
            plan.as_ref().map(|p| p as &dyn Assessment),
            args.supported_catalog.as_deref(),
            mintx_v3::representatives::Policy {
                grouping,
                code: genetic_code,
                phase,
            },
        )
    })?;
    eprintln!(
        "mintx v3: k={}  {} transcripts ({} bases)",
        stats.k, stats.output_records, stats.output_bases
    );
    if let Some(count) = stats.representative_records {
        eprintln!("mintx v3: {count} representatives");
    }
    if let Some(count) = stats.supported_records {
        eprintln!("mintx v3: {count} supported catalog records");
    }
    if let Some(q) = &stats.quantification {
        crate::report_quant(q);
    }
    if args.profile.profile_out.is_some() || args.phase.phased_out.is_some() {
        let run = crate::profile::Run {
            left: &config.left,
            right: config.right.as_deref(),
            interleaved: args.interleaved,
        };
        let sidecars = args.profile.prepare(
            &[run],
            crate::profile::Study {
                fasta: &config.output,
                code: genetic_code,
                starts: args
                    .orf_starts
                    .unwrap_or_else(|| genetic_code.default_starts()),
                memory,
                assembly_limit,
                paired: (!reads::is_archive(run.left))
                    .then_some(run.right.is_some() || run.interleaved),
                sample_products: None,
            },
            args.phase.phased_out.as_deref(),
            threads,
        )?;
        for file in sidecars {
            file.publish()?;
        }
    }
    annotate(
        explicit_representatives
            .as_deref()
            .unwrap_or(&config.output),
    )
}
