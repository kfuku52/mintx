mod assembler;
mod dna;
mod fastx;
mod highk;
mod simulate;
mod stitch;
mod swissprot;

use anyhow::Result;
use clap::{parser::ValueSource, CommandFactory, FromArgMatches, Parser, Subcommand};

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
    /// Assemble transcript fragments from short reads.
    Assemble(Box<assembler::AssembleArgs>),
    /// Select one full transcript per gene from an existing FASTA and gene map.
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
    /// Build diagnostic high-k unitigs with the wide k-mer backend.
    #[command(hide = true)]
    HighKUnitigs(highk::HighKArgs),
    /// Consolidate component records into pair-supported isoform packs.
    Stitch(stitch::StitchArgs),
}

fn main() -> Result<()> {
    let mut command = Cli::command();
    let mut matches = command.get_matches_mut();
    if let Some(args) = matches.subcommand_matches("assemble") {
        // Check explicit options before converting to AssembleArgs, where
        // a user-supplied legacy setting is indistinguishable from a default.
        if args.get_one("engine") == Some(&assembler::AssemblyEngine::V3) {
            let assemble = command.find_subcommand("assemble").unwrap();
            for arg in assemble.get_arguments() {
                let id = arg.get_id().as_str();
                if args.value_source(id) == Some(ValueSource::CommandLine)
                    && !matches!(
                        id,
                        "engine"
                            | "left"
                            | "right"
                            | "check_pair_ids"
                            | "k"
                            | "min_len"
                            | "v3_threads"
                            | "v3_correction"
                            | "v3_filtered"
                            | "fragment_storage"
                            | "scratch_dir"
                            | "organism"
                            | "genetic_code"
                            | "orf_starts"
                            | "high_depth"
                            | "v3_keep_short_fragments"
                            | "representatives"
                            | "representative_map"
                            | "output"
                            | "report"
                            | "gfa"
                            | "component_confidence"
                    )
                {
                    anyhow::bail!(
                        "--{} is not supported by --engine v3",
                        arg.get_long().unwrap_or(id)
                    );
                }
            }
        }
    }
    let cli = Cli::from_arg_matches_mut(&mut matches).unwrap_or_else(|err| err.exit());
    match cli.command {
        Command::Assemble(args) => assembler::run(*args),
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
        Command::HighKUnitigs(args) => highk::run(args),
        Command::Stitch(args) => stitch::run(args),
    }
}
