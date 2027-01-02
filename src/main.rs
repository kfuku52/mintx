mod accession;
mod assembler;
mod completeness;
mod db;
mod http;
mod phase;
mod profile;
mod sample;
mod simulate;
mod swissprot;
mod workflow;

use std::num::{NonZeroU64, NonZeroUsize};
use std::path::{Path, PathBuf};

use anyhow::{ensure, Context, Result};
use clap::{Parser, Subcommand};
use mintx_v3::ReadLimit;

#[derive(clap::Args, Debug)]
struct ReadLimitArgs {
    /// Use the first N biological short reads before filtering. N must be positive.
    /// Count 2 per pair and 1 per singleton. Skip technical reads.
    /// Stop before a pair that cannot fit. Omit both limits for all reads.
    #[arg(
        long,
        requires = "left",
        value_name = "N",
        conflicts_with = "max_bases"
    )]
    max_reads: Option<NonZeroU64>,

    /// Alternative to --max-reads. Count up to N bases before trimming or filtering.
    /// N must be positive. Include both mates and skip technical segments.
    /// Include an exact fit and stop at the first fragment that would exceed N.
    #[arg(long, requires = "left", value_name = "N")]
    max_bases: Option<NonZeroU64>,
}

impl ReadLimitArgs {
    fn limit(&self) -> Option<ReadLimit> {
        self.max_reads
            .map(|n| ReadLimit::Reads(n.get()))
            .or_else(|| self.max_bases.map(|n| ReadLimit::Bases(n.get())))
    }
}

#[derive(clap::Args, Debug)]
struct TrimArgs {
    /// Short reads only. Auto clips adapters and terminal polyG, then trims Q20 tails
    /// when scores are usable. It ignores missing and Lite-like scores. On requires
    /// per-base qualities. Both drop the whole fragment if any read is shorter than
    /// 15 bases. Off preserves core mate and barcode handling without these filters.
    #[arg(
        long,
        value_enum,
        default_value = "auto",
        requires = "left",
        conflicts_with = "trim_quality"
    )]
    trim: sample::reads::Trim,

    /// Legacy Q20 tail clipping alone (four-base mean, 15-base floor). Keeps short mates.
    /// Cannot be combined with an explicit --trim value.
    #[arg(long, requires = "left")]
    trim_quality: bool,
}

impl TrimArgs {
    fn quality_flag(&self) -> Option<&'static str> {
        if self.trim_quality {
            Some("--trim-quality")
        } else {
            (self.trim == sample::reads::Trim::On).then_some("--trim on")
        }
    }

    fn mode(&self) -> mintx_v3::Trim {
        use sample::reads::Trim;
        match self.trim {
            Trim::Auto if !self.trim_quality => mintx_v3::Trim::Auto,
            Trim::On => mintx_v3::Trim::On,
            _ => mintx_v3::Trim::Off,
        }
    }
}

#[derive(clap::Args, Debug)]
struct QuantArgs {
    /// Test fragment-end sequence bias alone or with --gc-bias. By default both are tested.
    #[arg(long)]
    seq_bias: bool,
    /// Test whole-fragment GC bias alone or with --seq-bias. Only supported factors are applied.
    #[arg(long)]
    gc_bias: bool,
    /// Disable both bias corrections to reproduce the previous uncorrected fit.
    #[arg(long, conflicts_with_all = ["seq_bias", "gc_bias"])]
    no_bias: bool,
    /// Opt in to Phred weighting of alternative placements, independent of bias correction.
    #[arg(long)]
    quality_aware: bool,
    /// Refit this many fragment bootstrap replicates.
    #[arg(long, requires = "bootstrap_out", value_name = "N")]
    bootstraps: Option<NonZeroUsize>,
    /// Long transcript bootstrap TSV[.gz].
    #[arg(long, requires = "bootstraps", value_name = "PATH")]
    bootstrap_out: Option<PathBuf>,
    /// Reproducible bootstrap seed (default 0).
    #[arg(long, requires = "bootstraps", value_name = "SEED")]
    bootstrap_seed: Option<u64>,
}

impl QuantArgs {
    fn features(&self, quantifying: bool) -> mintx_v3::quant::Features<'_> {
        let auto = quantifying && !(self.no_bias || self.seq_bias || self.gc_bias);
        mintx_v3::quant::Features {
            seq_bias: auto || self.seq_bias,
            gc_bias: auto || self.gc_bias,
            quality_aware: self.quality_aware,
            bootstrap: self.bootstraps.zip(self.bootstrap_out.as_deref()).map(
                |(replicates, out)| mintx_v3::quant::Bootstrap {
                    replicates,
                    out,
                    seed: self.bootstrap_seed.unwrap_or(0),
                },
            ),
        }
    }
}

#[derive(Parser, Debug)]
#[command(name = "mintx")]
#[command(
    author,
    version,
    about = "MinTx (min-tex): low-memory de novo transcriptome assembler"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Discover, run and compare bulk RNA samples. See docs/workflow.md.
    #[command(subcommand)]
    Workflow(workflow::Command),
    /// Run an offline bulk RNA sample (short, experimental long or matched hybrid).
    #[command(
        after_help = r#"Use local files only. Run paths are relative to the manifest. Example long library:
{"sample":"leaf","taxid":3702,"library_type":"bulk-rna",
 "long":{"library":"L","platform":"pacbio","runs":[{"id":"A","path":"inserts.fq.gz"}]}}
For hybrid add a top-level "short" object with library, SE/PE layout and runs.
The original short-only manifest uses those three fields at the top level.
Long inserts must be basecalled, split and adapter-trimmed. Choose pacbio, ont-cdna,
ont-drna or auto (unknown chemistry). See docs/sample.md for examples and outputs."#
    )]
    Sample(Box<sample::Args>),
    /// Estimate conserved marker completeness in transcripts and an optional subset.
    Completeness(completeness::Args),
    /// Assemble short reads, long RNA inserts or matched libraries.
    Assemble(Box<assembler::AssembleArgs>),
    /// Estimate fragment counts and TPM against a fixed transcript FASTA.
    #[command(after_help = "Result paths ending in .gz are gzip-compressed.")]
    Quant {
        /// Transcript FASTA[.gz]. IDs must be unique.
        #[arg(long)]
        transcripts: std::path::PathBuf,
        #[command(flatten)]
        download: accession::ShortDownload,
        /// Consecutive R1/R2 records in one FASTA/Q input.
        #[arg(long, conflicts_with = "right")]
        interleaved: bool,
        /// Single library (FASTA/Q[.gz], BAM, .sra, .sralite, SRR/ERR/DRR) or left reads. Use - for FASTX stdin.
        #[arg(short = '1', long, visible_short_alias = 'i', visible_alias = "input")]
        left: std::path::PathBuf,
        /// Right mate for inward-facing pairs.
        #[arg(short = '2', long)]
        right: Option<std::path::PathBuf>,
        #[command(flatten)]
        prefix: ReadLimitArgs,
        /// Total read processing thread budget.
        #[arg(short,long,default_value_t=mintx_v3::DEFAULT_THREADS)]
        threads: usize,
        /// Existing directory for temporary index files and input buffering.
        #[arg(long, value_name = "DIR")]
        scratch_dir: Option<std::path::PathBuf>,
        /// Process RSS budget, e.g. 8G or 512MiB.
        #[arg(long, value_name = "SIZE")]
        max_memory: Option<mintx_v3::MemoryLimit>,
        #[command(flatten)]
        trimming: TrimArgs,
        #[command(flatten)]
        quant: QuantArgs,
        /// Output abundance TSV.
        #[arg(short, long)]
        output: std::path::PathBuf,
        /// Group membership TSV[.gz] from assemble for this full transcript FASTA.
        #[arg(long, requires = "representative_quant", value_name = "TSV")]
        representative_map: Option<std::path::PathBuf>,
        /// Also write group totals using the supplied membership table.
        #[arg(long, requires = "representative_map", value_name = "TSV")]
        representative_quant: Option<std::path::PathBuf>,
    },
    /// Count nearly full-length long reads against an existing catalog (experimental).
    #[command(group(clap::ArgGroup::new("long_orfs").args(["representatives","coding_rescue"]).multiple(true)))]
    #[command(after_help = "Result paths ending in .gz are gzip-compressed.")]
    LongQuant {
        /// Unique-ID transcript FASTA, including an optional combined catalog.
        #[arg(long)]
        transcripts: std::path::PathBuf,
        #[command(flatten)]
        download: accession::Download,
        /// Long RNA inserts in FASTA/Q, BAM, SRA or a public run accession.
        #[arg(long)]
        long: std::path::PathBuf,
        /// Distance and error preset.
        #[arg(
            long,
            default_value = "auto",
            value_name = "auto|pacbio|ont-cdna|ont-drna"
        )]
        long_platform: mintx_v3::long::Platform,
        /// Long-read counts and CPM for all transcripts.
        #[arg(short, long)]
        output: std::path::PathBuf,
        /// Separate FASTA of transcripts with at least one best match, including ties.
        #[arg(long)]
        supported: Option<std::path::PathBuf>,
        /// Remove unsupported sequences spanned by at least two substantially longer reads.
        #[arg(long)]
        retained: Option<std::path::PathBuf>,
        /// Keep supported transcripts plus retained candidates with a complete ORF of at least 100 aa.
        #[arg(long)]
        coding_rescue: Option<std::path::PathBuf>,
        /// One transcript per sequence group, prioritizing long-read counts.
        #[arg(long)]
        representatives: Option<std::path::PathBuf>,
        /// Membership TSV for every input transcript.
        #[arg(long, requires = "representatives")]
        representative_map: Option<std::path::PathBuf>,
        /// Sum full-catalog long-read counts and CPM by representative.
        #[arg(long, requires = "representatives")]
        representative_quant: Option<std::path::PathBuf>,
        /// NCBI code for ORF scoring (default public run's nuclear code or 1).
        #[arg(long, requires = "long_orfs")]
        genetic_code: Option<mintx_v3::representatives::GeneticCode>,
        /// Start codons for ORF scoring.
        #[arg(long, requires = "long_orfs", value_name = "atg|table")]
        orf_starts: Option<mintx_v3::representatives::OrfStarts>,
        #[arg(short,long,default_value_t=mintx_v3::DEFAULT_THREADS)]
        threads: usize,
        #[arg(long, value_name = "SIZE")]
        max_memory: Option<mintx_v3::MemoryLimit>,
    },
    /// Rank a catalog by estimated fragment count or graph depth (experimental).
    #[command(after_help = "Result paths ending in .gz are gzip-compressed.")]
    Select {
        /// Complete transcript FASTA, optionally gzipped.
        #[arg(long)]
        transcripts: std::path::PathBuf,
        /// Matching Mintx short or long quantification or --component-confidence TSV[.gz].
        #[arg(long, value_name = "TSV")]
        support: std::path::PathBuf,
        /// Separate FASTA in descending support order, with original IDs.
        #[arg(short, long)]
        output: std::path::PathBuf,
        /// Write scores, ranks and selection status for the entire catalog.
        /// With --coding-map, also report eligibility and a reason, including caps.
        /// Protein filtering adds protein_witness, the ID of the earlier survivor
        /// for each redundant protein.
        #[arg(long, value_name = "TSV")]
        ranking: Option<std::path::PathBuf>,
        /// Require a unique or ambiguous read or fragment in the full quantification.
        #[arg(long)]
        require_fragment_support: bool,
        /// Build a compact coding-enriched catalog using assemble --representative-map
        /// and --support from --component-confidence for the same full FASTA.
        /// By default, filter redundant proteins and retain well-covered partial
        /// coding representatives. Match the assembly's --genetic-code and --orf-starts.
        ///
        /// Representatives qualify initially with ORF >=100 aa, length >=500 bases
        /// or depth >=10. Other members need ORF >=100 aa and positive depth.
        /// Both ORF length and depth must reach 2/3 of the representative's values.
        /// ORF lengths must differ or the longer transcript must be at least 105% of the shorter.
        /// Shared graph depth does not establish unique read support.
        #[arg(
            long,
            value_name = "TSV[.gz]",
            conflicts_with = "require_fragment_support"
        )]
        coding_map: Option<PathBuf>,
        /// Explicitly enable protein filtering (the default with --coding-map).
        #[arg(long, requires = "coding_map")]
        protein_filter: bool,
        /// With --coding-map, skip translation and restore the original coding FASTA
        /// and seven-column ranking without protein_witness.
        /// Incompatible with --protein-filter, --fragment-counts, --assembly-report,
        /// --genetic-code, --orf-starts and --recovery.
        #[arg(
            long,
            requires = "coding_map",
            conflicts_with_all = ["protein_filter", "fragment_counts", "genetic_code", "orf_starts"]
        )]
        no_protein_filter: bool,
        /// Optional second pass before ranking. Requires --coding-map with protein filtering.
        /// Both modes recover short representatives with an open frame spanning >=98%
        /// and test for in-frame insertions or deletions (a splice proxy) against the
        /// longest surviving protein in the same group.
        ///
        /// Balanced prunes weak partial representatives. Without --fragment-counts,
        /// balanced requires depth <10 for at least one transcript in the pair.
        /// Sensitive keeps all original survivors and also accepts similar coding
        /// architecture for higher RNA recall at the cost of more duplication.
        #[arg(
            long,
            value_name = "balanced|sensitive",
            requires = "coding_map",
            conflicts_with = "no_protein_filter"
        )]
        recovery: Option<mintx_v3::select::Recovery>,
        /// Inherit the genetic code (including an inferred code) and ORF starts
        /// from the matching v3 assemble --report (plain or .gz).
        /// Requires --coding-map with protein filtering. The path is never inferred.
        /// Omit --genetic-code and --orf-starts.
        #[arg(
            long,
            value_name = "PATH",
            requires = "coding_map",
            conflicts_with_all = ["no_protein_filter", "genetic_code", "orf_starts"]
        )]
        assembly_report: Option<PathBuf>,
        /// NCBI genetic code for --coding-map (default 1).
        #[arg(long, requires = "coding_map")]
        genetic_code: Option<mintx_v3::representatives::GeneticCode>,
        /// ORF starts for --coding-map (default atg for code 1, table otherwise).
        #[arg(long, requires = "coding_map", value_name = "atg|table")]
        orf_starts: Option<mintx_v3::representatives::OrfStarts>,
        /// With --coding-map, use a matching full short-read quantification TSV.
        /// Omit this option to filter without counts. MinTx never infers a file or runs quant here.
        ///
        /// Counts prioritize proteins by ORF length and fragment count. Initially,
        /// additional members need unique support and at least 1/4 of the group count peak.
        /// Recovery requires unique support but ignores the peak. Balanced also
        /// requires unique support on the anchor for in-frame events.
        #[arg(long, requires = "coding_map", value_name = "TSV[.gz]")]
        fragment_counts: Option<PathBuf>,
        /// Stop before the next full transcript would exceed this many bases.
        #[arg(long)]
        max_bases: Option<usize>,
        /// Stop after this many records.
        #[arg(long)]
        max_records: Option<usize>,
    },
    /// Select one full transcript per gene from an existing FASTA and gene map.
    #[command(after_help = "Result paths ending in .gz are gzip-compressed.")]
    Representatives {
        /// Transcript FASTA (optionally gzipped).
        #[arg(short, long)]
        input: std::path::PathBuf,
        /// Headerless TSV: transcript ID, gene ID, optional strand (+ or -). Only mapped IDs compete.
        #[arg(long)]
        gene_map: std::path::PathBuf,
        /// Representative transcript FASTA, retaining input IDs.
        #[arg(short, long)]
        output: std::path::PathBuf,
        /// Require a complete ORF of at least 100 amino acids.
        #[arg(long)]
        coding_only: bool,
        /// NCBI genetic code for representative ORFs (1-6, 9-16, 21-33).
        #[arg(long, default_value = "1", value_name = "ID")]
        genetic_code: mintx_v3::representatives::GeneticCode,
        /// ORF starts (default atg for code 1, table for other codes).
        #[arg(long, value_name = "atg|table")]
        orf_starts: Option<mintx_v3::representatives::OrfStarts>,
    },
    /// Manage optional reference databases.
    Db(swissprot::DbArgs),
    /// Run Swiss-Prot evidence utilities.
    Swissprot(swissprot::SwissProtArgs),
    /// Simulate a small transcriptome and paired-end reads for smoke tests.
    Simulate(simulate::SimulateArgs),
}

fn validate_scratch_dir(dir: &Path) -> Result<()> {
    ensure!(
        dir.is_dir(),
        "invalid scratch directory (--scratch-dir {})",
        dir.display()
    );
    Ok(())
}

fn validate_catalog_input(flag: &str, path: &Path) -> Result<()> {
    // Follow symlinks without opening a stream before the library reads it.
    let metadata = path
        .metadata()
        .with_context(|| format!("failed to inspect {flag} {}", path.display()))?;
    ensure!(
        !metadata.is_dir(),
        "{flag} {} is a directory",
        path.display()
    );
    Ok(())
}

// Accession resolution selects a private cache or prefetch directory. A local
// file keeps its original path and can share its directory with results.
fn run_cache<'a>(requested: &Path, run: &'a accession::Resolved) -> Option<&'a Path> {
    if requested == run.path {
        return None;
    }
    run.path.parent()
}

// Follow existing directory links even after a missing component and "..".
fn walk_directories(path: &Path, leaving: impl Fn(&Path) -> Result<()>) -> Result<PathBuf> {
    use std::path::Component::ParentDir;

    let mut dir = PathBuf::new();
    for component in std::path::absolute(path)?.components() {
        if component == ParentDir {
            leaving(&dir)?;
            dir.pop();
        } else {
            dir.push(component);
            if dir.try_exists()? {
                dir = dir.canonicalize()?;
            }
        }
    }
    Ok(dir)
}

fn validate_cache_outputs(cache: &Path, outputs: &[(&str, Option<&Path>)]) -> Result<()> {
    use mintx_io::paths::validate_paths;
    use std::path::Component::ParentDir;

    // Creating the cache can require a result path as a directory even
    // when ".." removes it. Use the lock as a file beneath the run so
    // the output validator checks all required parents before creation.
    let resolved;
    let cache = if cache.components().any(|c| c == ParentDir) && !cache.try_exists()? {
        let lock = cache.join(".lock");
        let mut files = outputs.to_vec();
        files.push(("run cache", Some(&lock)));
        validate_paths(&[], &files, None)
            .with_context(|| format!("a result path overlaps run cache {}", cache.display()))?;
        resolved = walk_directories(cache, |_| Ok(()))?;
        resolved.as_path()
    } else {
        cache
    };
    // A directory comparison alone misses hard links to files inside it.
    // Include those entries even for a provider we may never open or lock.
    let exists = cache.try_exists()?;
    let mut linked = Vec::new();
    if exists {
        for entry in std::fs::read_dir(cache)? {
            let entry = entry?;
            let meta = entry.metadata()?;
            #[cfg(unix)]
            if std::os::unix::fs::MetadataExt::nlink(&meta) == 1 {
                continue;
            }
            if meta.is_file() {
                linked.push(entry.path());
            }
        }
    }
    let protected = ("run cache", Some(cache));
    let mut inputs = vec![protected];
    inputs.extend(
        linked
            .iter()
            .map(|file| ("run cache", Some(file.as_path()))),
    );
    validate_paths(&inputs, outputs, None)
        .context("keep result paths and their aliases outside the run cache")?;
    // Creating output parents can enter a run cache even when ".." removes
    // it from the final path. Shared ancestors are safe.
    for &(label, path) in outputs {
        let Some(path) = path else { continue };
        if !path.components().any(|c| c == ParentDir) {
            continue;
        }
        let conflict = || {
            format!(
                "{label} path {} overlaps run cache {}",
                path.display(),
                cache.display()
            )
        };
        if !exists {
            // Reserve an absent cache like a file. The output validator
            // checks required parents, including aliases of absent names.
            validate_paths(&[], &[protected, (label, Some(path))], None).with_context(conflict)?;
            continue;
        }
        let cache_dir = cache.canonicalize()?;
        walk_directories(path.parent().unwrap(), |dir| {
            ensure!(!dir.starts_with(&cache_dir), "{}", conflict());
            Ok(())
        })?;
    }
    Ok(())
}

fn validate_run_outputs(
    requested: &Path,
    run: &accession::Resolved,
    outputs: &[(&str, Option<&Path>)],
) -> Result<()> {
    if let Some(cache) = run_cache(requested, run) {
        validate_cache_outputs(cache, outputs)?;
    }
    Ok(())
}

fn main() -> Result<()> {
    match Cli::parse().command {
        Command::Workflow(command) => workflow::run(command),
        Command::Sample(args) => sample::run(*args),
        Command::Completeness(args) => completeness::run(args),
        Command::Assemble(args) => assembler::run(*args),
        Command::Quant { threads: 0, .. } | Command::LongQuant { threads: 0, .. } => {
            anyhow::bail!("thread count must be positive")
        }
        Command::LongQuant {
            download,
            transcripts,
            long,
            long_platform,
            output,
            supported,
            retained,
            coding_rescue,
            representatives,
            representative_map,
            representative_quant,
            genetic_code,
            orf_starts,
            threads,
            max_memory,
        } => {
            validate_catalog_input("--transcripts", &transcripts)?;
            let outputs = [
                ("output", Some(output.as_path())),
                ("supported", supported.as_deref()),
                ("retained", retained.as_deref()),
                ("coding-rescue", coding_rescue.as_deref()),
                ("representatives", representatives.as_deref()),
                ("representative-map", representative_map.as_deref()),
                ("representative-quant", representative_quant.as_deref()),
            ];
            mintx_io::paths::validate_paths(
                &[("transcripts", Some(&transcripts))],
                &outputs,
                None,
            )?;
            let reads = download
                .plan_long(long.clone(), &outputs)?
                .resolve(&download)?;
            validate_run_outputs(&long, &reads, &outputs)?;
            let code = genetic_code.or(reads.genetic_code).unwrap_or_default();
            let stats = mintx_v3::long::quant::quantify(
                &transcripts,
                &reads.path,
                &output,
                mintx_v3::long::quant::Options {
                    platform: long_platform,
                    threads,
                    memory: max_memory.unwrap_or_default(),
                    supported: supported.as_deref(),
                    retained: retained.as_deref(),
                    coding_rescue: coding_rescue.as_deref(),
                    code,
                    starts: orf_starts.unwrap_or_else(|| code.default_starts()),
                    representatives: representatives.as_deref().map(|fasta| {
                        mintx_v3::long::quant::Representatives {
                            fasta,
                            map: representative_map.as_deref(),
                            quant: representative_quant.as_deref(),
                        }
                    }),
                },
            )?;
            eprintln!(
                "mintx long-quant: {} of {} reads assigned, {} tied, {} transcripts supported",
                stats.assigned, stats.reads, stats.ambiguous, stats.supported
            );
            if let Some(n) = stats.representatives {
                eprintln!("mintx long-quant: {n} representatives");
            }
            Ok(())
        }
        Command::Select {
            transcripts,
            support,
            output,
            ranking,
            require_fragment_support,
            coding_map,
            protein_filter,
            no_protein_filter,
            recovery,
            assembly_report,
            genetic_code,
            orf_starts,
            fragment_counts,
            max_bases,
            max_records,
        } => {
            use mintx_v3::select::{select_with_recovery, Filter, ProteinFilter, Translation};
            let protein_filter = protein_filter || (coding_map.is_some() && !no_protein_filter);
            let filter = if let Some(path) = coding_map.as_deref() {
                Filter::Coding(path)
            } else if require_fragment_support {
                Filter::FragmentSupport
            } else {
                Filter::All
            };
            let fragment_counts = fragment_counts.as_deref();
            let translation = protein_filter.then(|| match assembly_report.as_deref() {
                Some(path) => Translation::AssemblyReport {
                    path,
                    fragment_counts,
                },
                None => {
                    let code = genetic_code.unwrap_or_default();
                    Translation::Explicit(ProteinFilter {
                        code,
                        starts: orf_starts.unwrap_or_else(|| code.default_starts()),
                        fragment_counts,
                    })
                }
            });
            let (records, bases) = select_with_recovery(
                &transcripts,
                &support,
                &output,
                ranking.as_deref(),
                (max_bases, max_records),
                filter,
                (translation, recovery),
            )?;
            eprintln!("mintx select: {records} transcripts, {bases} bases");
            Ok(())
        }
        Command::Quant {
            download,
            interleaved,
            scratch_dir,
            max_memory,
            transcripts,
            threads,
            trimming,
            prefix,
            quant,
            left,
            right,
            output,
            representative_map,
            representative_quant,
        } => {
            if let Some(dir) = &scratch_dir {
                validate_scratch_dir(dir)?;
            }
            validate_catalog_input("--transcripts", &transcripts)?;
            if let Some(map) = &representative_map {
                validate_catalog_input("--representative-map", map)?;
            }
            let outputs = [
                ("output", Some(output.as_path())),
                ("bootstrap-out", quant.bootstrap_out.as_deref()),
                ("representative-quant", representative_quant.as_deref()),
            ];
            mintx_io::paths::validate_paths(
                &[
                    ("transcripts", Some(&transcripts)),
                    ("representative-map", representative_map.as_deref()),
                ],
                &outputs,
                None,
            )?;
            let short = download
                .plan(
                    left.clone(),
                    right,
                    interleaved,
                    trimming.quality_flag(),
                    &outputs,
                )?
                .resolve(&download.common)?;
            validate_run_outputs(&left, &short, &outputs)?;
            let stats = mintx_v3::quant::quantify_with_trim(
                &transcripts,
                mintx_v3::Library {
                    interleaved,
                    scratch: scratch_dir.as_deref(),
                    ..mintx_v3::Library::new(&short.path, short.right.as_deref())
                },
                &output,
                mintx_v3::quant::Settings {
                    options: mintx_v3::quant::Options {
                        threads,
                        trim_quality: trimming.trim_quality,
                    },
                    features: quant.features(true),
                    memory: max_memory.unwrap_or_default(),
                    limit: prefix.limit(),
                },
                representative_map
                    .as_deref()
                    .zip(representative_quant.as_deref()),
                trimming.mode(),
            )?;
            report_quant(&stats);
            Ok(())
        }
        Command::Representatives {
            input,
            gene_map,
            output,
            coding_only,
            genetic_code,
            orf_starts,
        } => {
            let stats = mintx_v3::representatives::from_gene_map_with_starts(
                &input,
                &gene_map,
                &output,
                coding_only,
                genetic_code,
                orf_starts.unwrap_or_else(|| genetic_code.default_starts()),
            )?;
            eprintln!(
                "{} representatives from {} mapped transcripts ({} unmapped)",
                stats.selected, stats.mapped, stats.unmapped
            );
            Ok(())
        }
        Command::Db(args) => swissprot::run_db(args),
        Command::Swissprot(args) => swissprot::run(args),
        Command::Simulate(args) => simulate::run(args),
    }
}

fn report_quant(stats: &mintx_v3::quant::QuantStats) {
    eprintln!(
        "mintx quant: {} of {} fragments assigned, {} EM iterations",
        stats.assigned, stats.fragments, stats.iterations
    );
    if !stats.converged {
        eprintln!("warning: EM reached its iteration limit before convergence");
    }
}
