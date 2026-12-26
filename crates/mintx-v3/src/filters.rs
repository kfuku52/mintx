//! Count rejected candidate walks. Stream optional diagnostics to a staged
//! file so memory use does not scale with the number of rejected records.
use std::io::Write;
use std::path::Path;

use anyhow::Result;
use mintx_io::output::Output;

use crate::output::fasta_record;

#[derive(Clone, Copy)]
pub(crate) enum Reason {
    Singleton,
    Length,
    Depth,
    Prefix,
    Incomplete,
    Tail,
    Contained,
    WeakVariant,
}

const NAMES: [&str; 8] = [
    "singleton",
    "length",
    "depth",
    "prefix",
    "incomplete",
    "weak_tail",
    "contained",
    "weak_variant",
];

#[derive(Default)]
pub(crate) struct Counts([(usize, usize); NAMES.len()]);

impl Counts {
    pub fn report(&self, out: &mut impl Write) -> Result<()> {
        for (name, (records, bases)) in NAMES.into_iter().zip(self.0) {
            writeln!(out, "filtered_{name}_records\t{records}")?;
            writeln!(out, "filtered_{name}_bases\t{bases}")?;
        }
        Ok(())
    }
}

#[derive(Default)]
pub(crate) struct Audit {
    counts: Counts,
    file: Option<Output>,
    error: Option<anyhow::Error>,
}

impl Audit {
    pub fn new(path: Option<&Path>) -> Result<Self> {
        Ok(Self {
            file: path.map(Output::new).transpose()?,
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

    pub fn finish(self) -> Result<Counts> {
        if let Some(e) = self.error {
            return Err(e.context("writing filtered FASTA"));
        }
        if let Some(file) = self.file {
            file.finish()?;
        }
        Ok(self.counts)
    }
}
