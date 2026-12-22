//! Count rejected candidate walks. Stream optional diagnostics to a staged
//! file so memory use does not scale with the number of rejected records.
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{Context, Result};
use tempfile::NamedTempFile;

use crate::output::{fasta_record, temporary};

#[derive(Clone, Copy)]
pub(crate) enum Reason {
    Singleton,
    Length,
    Depth,
    Prefix,
    Incomplete,
    Tail,
    Refinement,
}

const NAMES: [&str; 7] = [
    "singleton",
    "length",
    "depth",
    "prefix",
    "incomplete",
    "weak_tail",
    "refinement",
];

#[derive(Default)]
pub(crate) struct Counts([(usize, usize); NAMES.len()]);

impl Counts {
    pub fn report(&self, out: &mut impl Write, refine: bool) -> Result<()> {
        for (name, (records, bases)) in NAMES.into_iter().zip(self.0) {
            if name == "refinement" && !refine {
                continue;
            }
            writeln!(out, "filtered_{name}_records\t{records}")?;
            writeln!(out, "filtered_{name}_bases\t{bases}")?;
        }
        Ok(())
    }
}

#[derive(Default)]
pub(crate) struct Audit {
    counts: Counts,
    file: Option<BufWriter<NamedTempFile>>,
    error: Option<anyhow::Error>,
}

impl Audit {
    pub fn new(path: Option<&Path>) -> Result<Self> {
        Ok(Self {
            file: path.map(temporary).transpose()?.map(BufWriter::new),
            ..Self::default()
        })
    }

    pub fn record(&mut self, reason: Reason, sequence: &[u8]) {
        let i = reason as usize;
        let (records, bases) = &mut self.counts.0[i];
        *records += 1;
        *bases += sequence.len();
        // Retain callbacks cannot return I/O errors. Keep the first one
        // and fail before publishing any of the assembly outputs.
        if let Some(out) = &mut self.file {
            let name = NAMES[i];
            let id = format_args!("filtered_{name}_{records} reason={name}");
            if let Err(e) = fasta_record(out, id, sequence) {
                self.error = Some(e);
                self.file = None;
            }
        }
    }

    pub fn finish(self, path: Option<&Path>) -> Result<Counts> {
        if let Some(e) = self.error {
            return Err(e.context("writing filtered FASTA"));
        }
        if let (Some(mut file), Some(path)) = (self.file, path) {
            file.flush()?;
            file.into_inner()?
                .persist(path)
                .with_context(|| format!("publishing {}", path.display()))?;
        }
        Ok(self.counts)
    }
}
