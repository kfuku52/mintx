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

// Clap renders help before returning matches. This hint only selects the
// help page. Parsing, validation and execution use the actual clap value.
fn help_engine() -> assembler::AssemblyEngine {
    use assembler::AssemblyEngine::*;
    let mut args = std::env::args_os().skip(2);
    while let Some(arg) = args.next() {
        let value = if arg == "--engine" {
            args.next()
        } else {
            arg.to_str()
                .and_then(|s| s.strip_prefix("--engine="))
                .map(Into::into)
        };
        if let Some(value) = value {
            return match value.to_str() {
                Some("legacy") => Legacy,
                Some("v2") => V2,
                _ => V3,
            };
        }
    }
    V3
}

fn engine_option(engine: assembler::AssemblyEngine, id: &str) -> bool {
    use assembler::AssemblyEngine::*;
    match id {
        "engine"
        | "left"
        | "right"
        | "output"
        | "report"
        | "gfa"
        | "component_confidence"
        | "check_pair_ids" => true,
        "threads"
        | "correction"
        | "filtered"
        | "fragment_storage"
        | "scratch_dir"
        | "organism"
        | "orf_starts"
        | "high_depth"
        | "keep_short_fragments"
        | "representatives"
        | "representative_map" => engine == V3,
        "k" | "min_len" | "genetic_code" => engine != V2,
        "work_dir" | "keep_temps" | "max_bucket_kmers" | "revcomp_left" | "revcomp_right" => {
            engine != V3
        }
        _ if id.starts_with("v2_") => engine == V2,
        _ => engine == Legacy,
    }
}

fn main() -> Result<()> {
    let help = help_engine();
    let mut command = Cli::command().mut_subcommand("assemble", |cmd| {
        cmd.mut_args(|arg| {
            let id = arg.get_id().as_str();
            if !engine_option(help, id) {
                return arg.hide(true);
            }
            use assembler::AssemblyEngine::*;
            match (help, id) {
                (Legacy, "k") => arg
                    .hide_default_value(true)
                    .help("K-mer length (default 25)"),
                (Legacy, "min_len") => arg
                    .hide_default_value(true)
                    .help("Minimum output length (default 200)"),
                (V3, "left" | "right" | "output") => arg.help_heading("Reads and assembly"),
                (V3, "check_pair_ids") => arg.hide(true), // Always checked by v3.
                (V3, "fragment_storage" | "scratch_dir") => arg.help_heading("Temporary storage"),
                (V3, "genetic_code" | "orf_starts" | "representatives" | "representative_map") => {
                    arg.help_heading("Representative transcripts")
                }
                (V3, "report" | "gfa" | "component_confidence" | "filtered") => {
                    arg.help_heading("Diagnostics")
                }
                _ => arg,
            }
        })
    });
    let mut matches = command.get_matches_mut();
    if let Some(args) = matches.subcommand_matches("assemble") {
        // Reject explicit legacy controls even when they equal their defaults.
        if args.get_one("engine") == Some(&assembler::AssemblyEngine::V3) {
            for arg in command.find_subcommand("assemble").unwrap().get_arguments() {
                let id = arg.get_id().as_str();
                if args.value_source(id) == Some(ValueSource::CommandLine)
                    && !engine_option(assembler::AssemblyEngine::V3, id)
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
