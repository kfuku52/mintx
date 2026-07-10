mod assembler;
mod dna;
mod fastx;
mod simulate;
mod stitch;
mod swissprot;

use anyhow::Result;
use clap::{Parser, Subcommand};

#[derive(Parser, Debug)]
#[command(name = "mintx")]
#[command(
    author,
    version,
    about = "MinTx (min-tex): low-memory de novo transcriptome assembly experiments"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Assemble transcript fragments from short reads.
    Assemble(Box<assembler::AssembleArgs>),
    /// Manage optional reference databases.
    Db(swissprot::DbArgs),
    /// Run Swiss-Prot evidence utilities.
    Swissprot(swissprot::SwissProtArgs),
    /// Simulate a small transcriptome and paired-end reads for smoke tests.
    Simulate(simulate::SimulateArgs),
    /// Consolidate component records into pair-supported isoform packs.
    Stitch(stitch::StitchArgs),
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.command {
        Command::Assemble(args) => assembler::run(*args),
        Command::Db(args) => swissprot::run_db(args),
        Command::Swissprot(args) => swissprot::run(args),
        Command::Simulate(args) => simulate::run(args),
        Command::Stitch(args) => stitch::run(args),
    }
}
