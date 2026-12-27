//! Sum the single full-catalog fit. A read shared between transcripts
//! contributes only its allocated fractions, even across different groups.
use std::collections::HashMap;
use std::io::{BufRead, Write};
use std::path::Path;

use anyhow::{ensure, Context, Result};

use crate::output::atomic;
use crate::representatives::{Choice, MAP_HEADER};

pub(crate) enum Membership<'a> {
    Assembly(&'a [Choice]),
    File(&'a Path),
}

impl Membership<'_> {
    pub(super) fn resolve(self, names: &[String], targets: &[Vec<u8>]) -> Result<Vec<usize>> {
        let path = match self {
            Self::Assembly(choices) => {
                ensure!(
                    choices.len() == names.len()
                        && names.iter().enumerate().all(|(i, name)| {
                            name.strip_prefix("tx")
                                .and_then(|s| s.parse::<usize>().ok())
                                == Some(i + 1)
                        }),
                    "published FASTA no longer matches the assembly"
                );
                return Ok(choices.iter().map(|c| c.representative).collect());
            }
            Self::File(path) => path,
        };
        Self::read_map(path, names.len(), |i| (&names[i], targets[i].len()), None)
    }

    /// Resolve a saved map in FASTA order. Selection collects ORF lengths
    /// for its own checks, including exact translation in protein mode.
    pub(crate) fn read_map<'a>(
        path: &Path,
        count: usize,
        transcript: impl Fn(usize) -> (&'a str, usize),
        mut orfs: Option<&mut [usize]>,
    ) -> Result<Vec<usize>> {
        let mut lines = mintx_io::open_text(path)?.lines();
        ensure!(
            lines.next().transpose()?.as_deref() == Some(MAP_HEADER),
            "expected the --representative-map header"
        );
        let index: HashMap<_, _> = (0..count).map(|i| (transcript(i).0, i)).collect();
        let mut members = vec![usize::MAX; count];
        for line in lines {
            let line = line?;
            let fields: Vec<_> = line.split('\t').collect();
            ensure!(
                fields.len() == 4,
                "expected four representative map columns"
            );
            let lookup = |id: &str| {
                index
                    .get(id)
                    .copied()
                    .with_context(|| format!("unknown ID {id} in representative map"))
            };
            let i = lookup(fields[0])?;
            let (id, length) = transcript(i);
            ensure!(members[i] == usize::MAX, "duplicate map entry for {id}");
            ensure!(
                fields[2].parse::<usize>()? == length,
                "map length mismatch for {id}"
            );
            let orf = fields[3].parse::<usize>();
            if let Some(orfs) = &mut orfs {
                orfs[i] = orf.context("invalid orf_aa in representative map")?;
            } else {
                let orf =
                    orf.with_context(|| format!("invalid orf_aa in representative map for {id}"))?;
                let max = length / 3;
                ensure!(
                    orf <= max,
                    "invalid orf_aa in representative map for {id} ({orf} exceeds {max})"
                );
            }
            members[i] = lookup(fields[1])?;
        }
        for (i, &rep) in members.iter().enumerate() {
            ensure!(
                rep != usize::MAX,
                "missing map entry for {}",
                transcript(i).0
            );
            ensure!(
                members[rep] == rep,
                "representative {} must map to itself",
                transcript(rep).0
            );
        }
        Ok(members)
    }
}

#[derive(Default, Clone)]
struct Group {
    isoforms: usize,
    count: f64,
    tpm: f64,
}

pub(super) fn write(
    out: &Path,
    members: &[usize],
    names: &[String],
    targets: &[Vec<u8>],
    counts: &[f64],
    tpm: impl Fn(usize) -> f64,
) -> Result<()> {
    let mut totals = vec![Group::default(); members.len()];
    for (i, &rep) in members.iter().enumerate() {
        let group = &mut totals[rep];
        group.isoforms += 1;
        group.count += counts[i];
        group.tpm += tpm(i);
    }
    atomic(out, |w| {
        writeln!(
            w,
            "Name\tLength\tIsoforms\tNumReads\tTPM\tRepresentativeTPM\tRepresentativeFraction"
        )?;
        for (i, group) in totals.iter().enumerate() {
            if group.isoforms == 0 {
                continue;
            }
            let own = tpm(i);
            let fraction = if group.tpm > 0.0 {
                own / group.tpm
            } else {
                0.0
            };
            writeln!(
                w,
                "{}\t{}\t{}\t{:.6}\t{:.6}\t{own:.6}\t{fraction:.6}",
                names[i],
                targets[i].len(),
                group.isoforms,
                group.count,
                group.tpm
            )?;
        }
        Ok(())
    })
}
