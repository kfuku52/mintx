//! Optional workflows over the offline sample contract.
mod annotation;
mod batch;
pub(crate) mod coassemble;
mod io;
mod manifest;
mod metadata;
mod postprocess;
mod products;
mod qc;
mod quant;
mod report;
mod resources;
mod saturation;

use anyhow::{ensure, Context, Result};
use io::*;
pub(crate) use io::{save, write_file};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    fs::{self, File},
    io::{BufRead, Write},
    num::NonZeroUsize,
    path::{Path, PathBuf},
};

#[derive(clap::Subcommand, Debug)]
pub enum Command {
    /// Assemble one joint plant catalog from a frozen bulk RNA plan.
    Coassemble(coassemble::Args),
    /// Rank frozen or public ENA runs. Selection requires --select N.
    Metadata(metadata::Args),
    /// Estimate resources or run one or more samples sequentially.
    Run(Box<batch::Args>),
    /// Validate and repeat one resolved job offline into a new directory.
    Replay {
        /// Per-job replay JSON written by workflow run.
        #[arg(long)]
        manifest: PathBuf,
        #[arg(short, long)]
        output: PathBuf,
    },
    /// Regenerate a batch HTML report, optionally with later annotations.
    Report(report::Args),
    /// Fit short libraries against one shared transcript FASTA.
    Quant(quant::Args),
    /// Assess a completed coassembly with a local MinTx marker database.
    Postprocess(postprocess::Args),
    /// Export representative coding pairs and separate partial predictions.
    Products(products::Args),
    /// Score transcripts and optionally screen against labeled local controls.
    Qc(qc::Args),
    /// Measure nested short-read assembly yield at increasing depths.
    Saturation(saturation::Args),
    /// Interpret saved Swiss-Prot alignments with a local accession map.
    Annotate(annotation::Args),
}

pub fn run(cmd: Command) -> Result<()> {
    match cmd {
        Command::Coassemble(a) => coassemble::run(a),
        Command::Metadata(a) => metadata::run(a),
        Command::Run(a) => batch::run(*a),
        Command::Replay { manifest, output } => manifest::replay(&manifest, &output),
        Command::Report(a) => report::run(a),
        Command::Quant(a) => quant::run(a),
        Command::Postprocess(a) => postprocess::run(a),
        Command::Products(a) => products::run(a),
        Command::Qc(a) => qc::run(a),
        Command::Saturation(a) => saturation::run(a),
        Command::Annotate(a) => annotation::run(a),
    }
}
