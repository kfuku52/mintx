use std::num::NonZeroU64;
use std::path::PathBuf;

use crate::completeness::{Database, Selection, Settings};
use anyhow::{bail, ensure, Result};
use clap::Args;
use mintx_v3::completeness::Assessment;
use mintx_v3::representatives::{GeneticCode, OrfStarts};
use mintx_v3::{
    Config, Correction, FragmentStorage, HighDepth, Organism, ReadLimit, RepresentativeOutput,
};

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
#[command(group(clap::ArgGroup::new("quantification").args(["quant_out", "representative_quant"]).multiple(true)))]
#[command(
    after_help = "Assembly and quantification both use the common short-read limit by default.\n\
                  Choose one override per pass to change units, set a new limit or remove it.\n\
                  Quantification options require --quant-out or --representative-quant.\n\
                  Integrated quantification buffers non-seekable FASTX in scratch for replay.\n\
                  Result paths ending in .gz are gzip-compressed."
)]
pub struct AssembleArgs {
    #[command(flatten)]
    download: crate::accession::Download,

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
        requires_all = ["left", "quantification"],
        conflicts_with = "quant_max_bases",
        value_name = "N|unlimited",
        help_heading = "Reads and assembly"
    )]
    quant_max_reads: Option<LimitOverride>,

    /// Set a base budget or remove the limit for --quant-out and/or --representative-quant.
    #[arg(
        long,
        requires_all = ["left", "quantification"],
        value_name = "N|unlimited",
        help_heading = "Reads and assembly"
    )]
    quant_max_bases: Option<LimitOverride>,

    /// Output transcript FASTA.
    #[arg(short = 'o', long, help_heading = "Reads and assembly")]
    output: PathBuf,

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

    /// Retain short paired-read fragments that pass the other filters.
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

    /// Also write one full transcript per inferred isoform group.
    #[arg(
        long,
        value_name = "FASTA",
        help_heading = "Representative transcripts"
    )]
    #[arg(requires = "left")]
    representatives: Option<PathBuf>,

    /// Write group membership and ORF lengths for all transcripts.
    #[arg(
        long,
        requires = "representatives",
        value_name = "TSV",
        help_heading = "Representative transcripts"
    )]
    representative_map: Option<PathBuf>,

    /// Sum full-catalog fragment counts and TPM per representative.
    #[arg(
        long,
        requires = "representatives",
        value_name = "TSV",
        help_heading = "Representative transcripts"
    )]
    representative_quant: Option<PathBuf>,

    /// Keep standard choices or recover complete markers within groups (marker-aware requires --lineage).
    #[arg(
        long,
        requires = "representatives",
        help_heading = "Representative transcripts"
    )]
    representative_selection: Option<Selection>,

    /// Versioned BUSCO lineage name, local directory or tar.gz. Requires --completeness-out.
    #[arg(
        long,
        requires = "completeness_out",
        value_name = "NAME_OR_PATH",
        help_heading = "Completeness"
    )]
    lineage: Option<String>,

    /// Native estimates for the primary catalog and any representatives.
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

    #[command(flatten, next_help_heading = "Completeness")]
    database: Database,

    /// Override the NCBI code for ORFs and completeness (1-6, 9-16, 21-33, default public run's nuclear code or 1).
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
}

pub fn run(args: AssembleArgs) -> Result<()> {
    let quantifying = args.quant_out.is_some() || args.representative_quant.is_some();
    let features = args.quant.features(quantifying);
    ensure!(
        quantifying || !(features.enabled() || args.quant.no_bias),
        "quantification options require --quant-out or --representative-quant"
    );
    let organism = args.organism.unwrap_or_default();
    let orf_branches = args.orf_branches
        || (!args.no_orf_branches && organism.default_orf_branches(args.long.is_some()));
    // An implicit branch pass also consumes translation settings.
    let uses_orfs = orf_branches || args.extend_orfs || args.representatives.is_some();
    let uses_code = uses_orfs || args.lineage.is_some();
    ensure!(
        uses_code || args.genetic_code.is_none(),
        "--genetic-code requires ORF scoring, --representatives or --lineage"
    );
    ensure!(
        uses_orfs || args.orf_starts.is_none(),
        "--orf-starts requires --representatives, --extend-orfs or --orf-branches"
    );
    let aware = args.representative_selection == Some(Selection::MarkerAware);
    ensure!(
        !aware || args.lineage.is_some(),
        "--representative-selection marker-aware requires --lineage"
    );
    let memory = args.max_memory.unwrap_or_default();
    let threads = args.threads.unwrap_or(mintx_v3::DEFAULT_THREADS);
    let plan = |code| {
        args.lineage
            .as_deref()
            .zip(args.completeness_out.as_deref())
            .map(|(lineage, output)| {
                args.database.plan(
                    lineage,
                    output,
                    args.marker_out.as_deref(),
                    Settings {
                        code,
                        threads,
                        memory,
                        aware,
                    },
                )
            })
            .transpose()
    };
    let long = args
        .long
        .map(|path| args.download.resolve_with_code(path))
        .transpose()?;
    let long_code = long.as_ref().and_then(|input| input.genetic_code);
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
    let Some(left) = args.left else {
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
        let plan = plan(args.genetic_code.or(long_code).unwrap_or_default())?;
        let stats = mintx_v3::long::assemble_with_assessment(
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
        )?;
        eprintln!(
            "mintx long: {} consensus transcripts ({} bases) supported by {} of {} reads",
            stats.output_records, stats.output_bases, stats.supported_reads, stats.input_records
        );
        return Ok(());
    };
    let representatives = args.representatives.map(|fasta| RepresentativeOutput {
        fasta,
        map: args.representative_map,
    });
    let short = args.download.resolve_short_with_code(
        left,
        args.right.as_deref(),
        args.interleaved,
        args.trim_quality,
    )?;
    let defaults = Config::new(short.path, args.output);
    let genetic_code = match (args.genetic_code, short.genetic_code, long_code) {
        (Some(code), _, _) => code,
        _ if !uses_code => defaults.genetic_code,
        (_, Some(short), Some(long)) if short != long => {
            bail!(
                "conflicting genetic codes for short ({}) and long ({}) runs, specify --genetic-code",
                short.number(),
                long.number()
            )
        }
        (_, short, long) => short.or(long).unwrap_or(defaults.genetic_code),
    };
    let config = Config {
        right: args.right,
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
        genetic_code,
        high_depth: args.high_depth.unwrap_or(defaults.high_depth),
        orf_starts: args.orf_starts,
        ..defaults
    };
    let common = args.prefix.limit();
    let plan = plan(genetic_code)?;
    let stats = mintx_v3::assemble_with_assessment(
        &config,
        mintx_v3::AssemblyOptions {
            memory,
            long: reads.as_ref(),
            interleaved: args.interleaved,
            extend_orfs: args.extend_orfs,
            orf_branches,
        },
        pass_limit(common, args.assembly_max_reads, args.assembly_max_bases),
        pass_limit(common, args.quant_max_reads, args.quant_max_bases),
        features,
        plan.as_ref().map(|p| p as &dyn Assessment),
    )?;
    eprintln!(
        "mintx v3: k={}  {} transcripts ({} bases)",
        stats.k, stats.output_records, stats.output_bases
    );
    if let Some(count) = stats.representative_records {
        eprintln!("mintx v3: {count} representatives");
    }
    if let Some(q) = &stats.quantification {
        crate::report_quant(q);
    }
    Ok(())
}
