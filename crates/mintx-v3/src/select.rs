//! Rank an existing catalog without refitting expression on a subset.
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::path::Path;

use anyhow::{bail, ensure, Context, Result};
use mintx_io::{paths::validate_paths, Reader};

use crate::long::quant::LONG_HEADER;
use crate::output::{atomic, fasta_record, CONFIDENCE_HEADER};
use crate::quant::QUANT_HEADER;

struct Candidate {
    id: String,
    sequence: Vec<u8>,
    support: f64,
    eligible: bool,
}

/// Write the longest prefix satisfying both limits, in descending support order.
/// Ties preserve FASTA order. Returns (records, bases) in the selected FASTA.
pub fn select(
    transcripts: &Path,
    support: &Path,
    output: &Path,
    ranking: Option<&Path>,
    max_bases: Option<usize>,
    max_records: Option<usize>,
) -> Result<(usize, usize)> {
    select_with_support(
        transcripts,
        support,
        output,
        ranking,
        max_bases,
        max_records,
        false,
    )
}

/// Optionally require evidence from at least one compatible fragment. Tied
/// assignments still count, even if the fitted count rounds to zero.
pub fn select_with_support(
    transcripts: &Path,
    support: &Path,
    output: &Path,
    ranking: Option<&Path>,
    max_bases: Option<usize>,
    max_records: Option<usize>,
    require_fragment_support: bool,
) -> Result<(usize, usize)> {
    validate_paths(
        &[
            ("transcripts", Some(transcripts)),
            ("support", Some(support)),
        ],
        &[("output", Some(output)), ("ranking", ranking)],
        None,
    )?;
    let file = File::open(support).with_context(|| format!("opening {}", support.display()))?;
    let mut lines = BufReader::new(file).lines();
    let (metric, columns, column) = match lines.next().transpose()?.as_deref() {
        Some(QUANT_HEADER) => ("NumReads", 7, 4),
        Some(LONG_HEADER) => ("NumReads", 7, 3),
        Some(CONFIDENCE_HEADER) => ("mean_depth", 5, 4),
        _ => bail!("expected a Mintx quantification or --component-confidence header"),
    };
    ensure!(
        !require_fragment_support || metric == "NumReads",
        "--require-fragment-support needs a Mintx quantification table"
    );
    let mut scores = HashMap::new();
    for line in lines {
        let line = line?;
        let fields: Vec<_> = line.split('\t').collect();
        ensure!(
            fields.len() == columns,
            "expected {columns} support columns"
        );
        let id = fields[0];
        let length = fields[1]
            .parse::<usize>()
            .context("invalid support length")?;
        let score = fields[column]
            .parse::<f64>()
            .with_context(|| format!("invalid {metric} for {id}"))?;
        ensure!(
            score.is_finite() && score >= 0.,
            "invalid {metric} for {id}"
        );
        let eligible = if require_fragment_support {
            let unique = fields[column + 1]
                .parse::<u64>()
                .with_context(|| format!("invalid unique count for {id}"))?;
            let ambiguous = fields[column + 2]
                .parse::<u64>()
                .with_context(|| format!("invalid ambiguous count for {id}"))?;
            ensure!(
                unique != 0 || ambiguous != 0 || score == 0.0,
                "nonzero count without fragment evidence for {id}"
            );
            unique != 0 || ambiguous != 0
        } else {
            true
        };
        ensure!(
            scores
                .insert(id.to_owned(), (length, score, eligible))
                .is_none(),
            "duplicate support ID {id}"
        );
    }
    let mut reader = Reader::from_path(transcripts)?;
    let mut candidates = Vec::with_capacity(scores.len());
    while let Some(rec) = reader.next_record()? {
        ensure!(
            !rec.id.is_empty() && !rec.seq.is_empty() && rec.qual.is_none(),
            "expected nonempty transcript FASTA records"
        );
        let (length, score, eligible) = scores
            .remove(&rec.id)
            .with_context(|| format!("duplicate transcript or missing support for {}", rec.id))?;
        ensure!(
            length == rec.seq.len(),
            "support length mismatch for {}",
            rec.id
        );
        candidates.push(Candidate {
            id: rec.id,
            sequence: rec.seq,
            support: score,
            eligible,
        });
    }
    ensure!(
        scores.is_empty(),
        "support contains IDs absent from the FASTA"
    );
    drop(scores);
    candidates.sort_by(|a, b| {
        b.eligible
            .cmp(&a.eligible)
            .then_with(|| b.support.total_cmp(&a.support))
    });
    let mut bases = 0;
    let mut records = 0;
    for tx in candidates.iter().take(max_records.unwrap_or(usize::MAX)) {
        if !tx.eligible || tx.sequence.len() > max_bases.unwrap_or(usize::MAX) - bases {
            break;
        }
        bases += tx.sequence.len();
        records += 1;
    }
    if let Some(path) = ranking {
        atomic(path, |out| {
            let suffix = if require_fragment_support {
                "\teligible"
            } else {
                ""
            };
            writeln!(out, "rank\ttranscript\tlength\t{metric}\tselected{suffix}")?;
            for (i, tx) in candidates.iter().enumerate() {
                write!(
                    out,
                    "{}\t{}\t{}\t{:.6}\t{}",
                    i + 1,
                    tx.id,
                    tx.sequence.len(),
                    tx.support,
                    i < records
                )?;
                if require_fragment_support {
                    write!(out, "\t{}", tx.eligible)?;
                }
                writeln!(out)?;
            }
            Ok(())
        })?;
    }
    atomic(output, |out| {
        for tx in &candidates[..records] {
            fasta_record(out, &tx.id, &tx.sequence)?;
        }
        Ok(())
    })?;
    Ok((records, bases))
}
