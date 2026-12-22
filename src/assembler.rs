use std::path::PathBuf;

use anyhow::Result;
use clap::Args;
use mintx_v3::representatives::{GeneticCode, OrfStarts};
use mintx_v3::{Config, Correction, FragmentStorage, HighDepth, Organism, RepresentativeOutput};

#[derive(Args, Debug)]
pub struct AssembleArgs {
    /// Left/single-end FASTA or FASTQ input. Gzip is supported with the .gz suffix.
    #[arg(short = '1', long, help_heading = "Reads and assembly")]
    left: PathBuf,

    /// Long RNA reads in FASTA/FASTQ, optionally gzipped.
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

    /// Report long-read evidence without adding new paths.
    #[arg(long, requires = "long", help_heading = "Long reads")]
    long_map_only: bool,

    /// Per-transcript counts of spanning long reads. Separate from quantification.
    #[arg(
        long,
        requires = "long",
        value_name = "TSV",
        help_heading = "Long reads"
    )]
    long_evidence: Option<PathBuf>,

    /// Right paired-end input. Mate IDs are always checked.
    #[arg(short = '2', long, help_heading = "Reads and assembly")]
    right: Option<PathBuf>,

    /// Output transcript FASTA.
    #[arg(short = 'o', long, help_heading = "Reads and assembly")]
    output: PathBuf,

    /// K-mer length. Use 0 for automatic selection or an odd k from 15 to 31.
    #[arg(short, long, default_value_t = 0)]
    k: usize,

    /// Minimum output sequence length in bases.
    #[arg(short = 'l', long, default_value_t = mintx_v3::DEFAULT_MIN_LEN)]
    min_len: usize,

    /// Total thread budget across assembly stages (default 4).
    #[arg(short, long)]
    threads: Option<usize>,

    /// Process peak RSS budget (e.g. 8G or 512MiB). Checked between batches and stages.
    #[arg(long, value_name = "SIZE", help_heading = "Temporary storage")]
    max_memory: Option<mintx_v3::MemoryLimit>,

    /// Trim 3-prime FASTQ ends below mean Q20 over four bases, keeping at least 15 bases (experimental).
    #[arg(long)]
    trim_quality: bool,

    /// Correct substitutions before graph construction (default auto).
    #[arg(long, value_name = "auto|on|off")]
    correction: Option<Correction>,

    /// Retain short paired-read fragments that pass the other filters.
    #[arg(long)]
    keep_short_fragments: bool,

    /// Filter short single-end walks or apply extra paired checks below depth two. Eukaryotes only. May lose short transcripts.
    #[arg(long)]
    prune_shallow_fragments: bool,

    /// Assembly model (default eukaryote).
    #[arg(long, value_name = "eukaryote|prokaryote")]
    organism: Option<Organism>,

    /// High-depth filtering (default auto, requires strong local support).
    #[arg(long, value_name = "auto|on|off")]
    high_depth: Option<HighDepth>,

    /// Fragment storage (default auto, spill to disk at 32 MiB of encoded runs).
    #[arg(
        long,
        value_name = "auto|memory|disk",
        help_heading = "Temporary storage"
    )]
    fragment_storage: Option<FragmentStorage>,

    /// Existing temporary directory. Does not change the storage policy.
    #[arg(long, value_name = "DIR", help_heading = "Temporary storage")]
    scratch_dir: Option<PathBuf>,

    /// Also write one full transcript per inferred isoform group.
    #[arg(
        long,
        value_name = "FASTA",
        help_heading = "Representative transcripts"
    )]
    representatives: Option<PathBuf>,

    /// Write group membership and ORF lengths for all transcripts.
    #[arg(
        long,
        requires = "representatives",
        value_name = "TSV",
        help_heading = "Representative transcripts"
    )]
    representative_map: Option<PathBuf>,

    /// Sum full-catalog counts and TPM per representative (experimental).
    #[arg(
        long,
        requires = "representatives",
        value_name = "TSV",
        help_heading = "Representative transcripts"
    )]
    representative_quant: Option<PathBuf>,

    /// NCBI genetic code for representative ORFs (1-6, 9-16, 21-33, default 1).
    #[arg(
        long,
        requires = "representatives",
        value_name = "ID",
        help_heading = "Representative transcripts"
    )]
    genetic_code: Option<GeneticCode>,

    /// ORF starts (default atg for code 1, table for other codes).
    #[arg(
        long,
        requires = "representatives",
        value_name = "atg|table",
        help_heading = "Representative transcripts"
    )]
    orf_starts: Option<OrfStarts>,

    /// Re-read the library and quantify the final FASTA (experimental).
    #[arg(long, value_name = "TSV")]
    quant_out: Option<PathBuf>,

    /// Key/value report.
    #[arg(long, help_heading = "Diagnostics")]
    report: Option<PathBuf>,

    /// Assembly graph in GFA1 format.
    #[arg(long, help_heading = "Diagnostics")]
    gfa: Option<PathBuf>,

    /// Per-transcript confidence metrics (TSV).
    #[arg(long, help_heading = "Diagnostics")]
    component_confidence: Option<PathBuf>,

    /// Stream rejected candidate sequences with filter reasons.
    #[arg(long, value_name = "FASTA", help_heading = "Diagnostics")]
    filtered: Option<PathBuf>,
}

pub fn run(args: AssembleArgs) -> Result<()> {
    let representatives = args.representatives.map(|fasta| RepresentativeOutput {
        fasta,
        map: args.representative_map,
    });
    let defaults = Config::new(args.left, args.output);
    let config = Config {
        right: args.right,
        report: args.report,
        confidence: args.component_confidence,
        quant_out: args.quant_out,
        representative_quant: args.representative_quant,
        gfa: args.gfa,
        k: args.k,
        min_len: args.min_len,
        threads: args.threads.unwrap_or(defaults.threads),
        trim_quality: args.trim_quality,
        correction: args.correction.unwrap_or(defaults.correction),
        keep_short_fragments: args.keep_short_fragments,
        prune_shallow_fragments: args.prune_shallow_fragments,
        representatives,
        filtered: args.filtered,
        fragment_storage: args.fragment_storage.unwrap_or(defaults.fragment_storage),
        scratch_dir: args.scratch_dir,
        organism: args.organism.unwrap_or(defaults.organism),
        genetic_code: args.genetic_code.unwrap_or(defaults.genetic_code),
        high_depth: args.high_depth.unwrap_or(defaults.high_depth),
        orf_starts: args.orf_starts,
        ..defaults
    };
    let memory = args.max_memory.unwrap_or_default();
    let stats = if let Some(path) = args.long {
        mintx_v3::assemble_hybrid(
            &config,
            memory,
            &mintx_v3::long::LongReads {
                path,
                platform: args.long_platform.unwrap_or_default(),
                evidence: args.long_evidence,
                map_only: args.long_map_only,
            },
        )?
    } else {
        mintx_v3::assemble_with_limit(&config, memory)?
    };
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
