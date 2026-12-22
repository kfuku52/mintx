//! Sum the single full-catalog fit. A read shared between transcripts
//! contributes only its allocated fractions, even across different groups.
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Write};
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
        let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
        let mut lines = BufReader::new(file).lines();
        ensure!(
            lines.next().transpose()?.as_deref() == Some(MAP_HEADER),
            "expected the --representative-map header"
        );
        let index: HashMap<_, _> = names
            .iter()
            .enumerate()
            .map(|(i, id)| (id.as_str(), i))
            .collect();
        let mut members = vec![usize::MAX; names.len()];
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
            ensure!(
                members[i] == usize::MAX,
                "duplicate map entry for {}",
                names[i]
            );
            ensure!(
                fields[2].parse::<usize>()? == targets[i].len(),
                "map length mismatch for {}",
                names[i]
            );
            fields[3]
                .parse::<usize>()
                .context("invalid orf_aa in representative map")?;
            members[i] = lookup(fields[1])?;
        }
        for (i, &rep) in members.iter().enumerate() {
            ensure!(rep != usize::MAX, "missing map entry for {}", names[i]);
            ensure!(
                members[rep] == rep,
                "representative {} must map to itself",
                names[rep]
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
