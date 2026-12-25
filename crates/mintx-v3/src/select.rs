//! Rank an existing catalog without refitting expression on a subset.
use std::collections::HashMap;
use std::io::{BufRead, Write};
use std::path::Path;

use anyhow::{bail, ensure, Context, Result};
use mintx_io::{paths::validate_paths, Reader};

use crate::long::quant::LONG_HEADER;
use crate::output::{atomic, fasta_record, CONFIDENCE_HEADER};
use crate::quant::{Membership, QUANT_HEADER};
use crate::representatives::{GeneticCode, OrfStarts};

mod protein;
pub use protein::ProteinFilter;

/// Eligibility rule applied before the ranked prefix limits.
pub enum Filter<'a> {
    All,
    FragmentSupport,
    /// Assembly representative map for the full component-confidence table.
    Coding(&'a Path),
}

/// Source of the two translation settings used to build a coding map.
#[derive(Clone, Copy)]
pub enum Translation<'a> {
    Explicit(ProteinFilter<'a>),
    AssemblyReport {
        path: &'a Path,
        fragment_counts: Option<&'a Path>,
    },
}

/// Optional second pass over the original protein-filter survivors.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Recovery {
    Balanced,
    Sensitive,
}

impl std::str::FromStr for Recovery {
    type Err = &'static str;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "balanced" => Ok(Self::Balanced),
            "sensitive" => Ok(Self::Sensitive),
            _ => Err("expected balanced or sensitive"),
        }
    }
}

struct Candidate {
    id: String,
    sequence: Vec<u8>,
    support: f64,
    eligible: bool,
    reason: &'static str,
    witness: Option<Box<str>>,
}

fn report_translation(path: &Path, catalog: &[Candidate]) -> Result<(GeneticCode, OrfStarts)> {
    let mut fields = HashMap::new();
    for (i, line) in mintx_io::open_text(path)?.lines().enumerate() {
        let line = line?;
        let (key, value) = line
            .split_once('\t')
            .with_context(|| format!("expected a tab-separated key and value on line {}", i + 1))?;
        ensure!(
            !key.is_empty() && !key.contains(char::is_whitespace),
            "invalid key on line {}",
            i + 1
        );
        ensure!(
            !value.is_empty() && !value.contains('\t'),
            "expected one tab-separated value for {key} on line {}",
            i + 1
        );
        ensure!(
            fields.insert(key.to_owned(), value.to_owned()).is_none(),
            "duplicate {key}"
        );
    }
    let required = |key: &str| fields.get(key).with_context(|| format!("missing {key}"));
    ensure!(required("engine")? == "v3", "expected engine v3");
    let code = required("genetic_code")?
        .parse()
        .map_err(|e| anyhow::anyhow!("invalid genetic_code: {e}"))?;
    let starts = required("orf_starts")?
        .parse()
        .map_err(|e| anyhow::anyhow!("invalid orf_starts: {e}"))?;
    for (key, actual) in [
        ("output_records", catalog.len()),
        (
            "output_bases",
            catalog.iter().map(|tx| tx.sequence.len()).sum(),
        ),
    ] {
        if let Some(value) = fields.get(key) {
            let expected = value
                .parse::<usize>()
                .ok()
                .filter(|_| value.bytes().all(|b| b.is_ascii_digit()))
                .with_context(|| format!("invalid {key}"))?;
            ensure!(
                expected == actual,
                "{key} mismatch: report {expected}, transcript FASTA {actual}"
            );
        }
    }
    Ok((code, starts))
}

fn sufficient_depth(depth: f64, reference: f64) -> bool {
    if depth >= reference {
        return true;
    }
    let ratio = depth / reference;
    if (ratio - 2.0 / 3.0).abs() > f64::EPSILON {
        return ratio > 2.0 / 3.0;
    }

    // Near the cutoff, rounding can change the decision in either direction.
    // Align the shortest round-trip decimals and compare as integers. Each
    // has at most 17 digits and the scientific exponents differ by at most one.
    fn decimal(value: f64) -> (u128, i32) {
        let text = format!("{value:e}");
        let (mantissa, exponent) = text.split_once('e').unwrap();
        let digits = mantissa.replace('.', "");
        let power = exponent.parse::<i32>().unwrap() + 1 - digits.len() as i32;
        (digits.parse().unwrap(), power)
    }
    let (d, dp) = decimal(depth);
    let (r, rp) = decimal(reference);
    let common = dp.min(rp);
    3 * d * 10u128.pow((dp - common) as u32) >= 2 * r * 10u128.pow((rp - common) as u32)
}

fn apply_coding_map(
    path: &Path,
    candidates: &mut [Candidate],
    protein: Option<ProteinFilter<'_>>,
    recovery: Option<Recovery>,
) -> Result<()> {
    let mut orfs = vec![0; candidates.len()];
    let members = Membership::read_map(
        path,
        candidates.len(),
        |i| (&candidates[i].id, candidates[i].sequence.len()),
        |i, aa| orfs[i] = aa,
    )?;
    for (i, &rep) in members.iter().enumerate() {
        let tx = &candidates[i];
        let length = tx.sequence.len();
        let aa = orfs[i];
        // Protein mode checks the exact length against the translated sequence.
        ensure!(
            protein.is_some() || aa <= length / 3,
            "orf_aa exceeds transcript length for {}",
            tx.id
        );
        let depth = tx.support;
        let reference = &candidates[rep];
        let rep_length = reference.sequence.len();
        let (eligible, reason) = if i == rep {
            if aa >= 100 {
                (true, "representative_orf")
            } else if length >= 500 {
                (true, "representative_length")
            } else if depth >= 10.0 {
                (true, "representative_depth")
            } else {
                (false, "representative_below_thresholds")
            }
        } else if aa < 100 {
            (false, "member_short_orf")
        } else if depth == 0.0 {
            (false, "member_zero_depth")
        } else if !sufficient_depth(depth, reference.support) {
            (false, "member_depth_below_two_thirds")
        } else if 3 * (aa as u128) < 2 * orfs[rep] as u128 {
            (false, "member_orf_below_two_thirds")
        } else if aa != orfs[rep] {
            (true, "member_different_orf")
        } else if 20 * length.max(rep_length) as u128 >= 21 * length.min(rep_length) as u128 {
            (true, "member_length_difference")
        } else {
            (false, "member_same_orf_similar_length")
        };
        candidates[i].eligible = eligible;
        candidates[i].reason = reason;
    }
    if let Some(filter) = protein {
        filter.apply(candidates, &members, &orfs, recovery)?;
    }
    Ok(())
}

fn parse_score(field: &str, metric: &str, id: &str) -> Result<f64> {
    let value = field
        .parse::<f64>()
        .with_context(|| format!("invalid {metric} for {id}"))?;
    ensure!(
        value.is_finite() && value >= 0.,
        "invalid {metric} for {id}"
    );
    Ok(value)
}

fn fragment_evidence(fields: &[&str], reads: f64, id: &str) -> Result<(u64, u64)> {
    let unique = fields[0]
        .parse::<u64>()
        .with_context(|| format!("invalid unique count for {id}"))?;
    let ambiguous = fields[1]
        .parse::<u64>()
        .with_context(|| format!("invalid ambiguous count for {id}"))?;
    ensure!(
        unique != 0 || ambiguous != 0 || reads == 0.0,
        "nonzero count without fragment evidence for {id}"
    );
    Ok((unique, ambiguous))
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
    let filter = if require_fragment_support {
        Filter::FragmentSupport
    } else {
        Filter::All
    };
    select_with_filter(
        transcripts,
        support,
        output,
        ranking,
        max_bases,
        max_records,
        filter,
    )
}

/// Rank all records, putting eligible transcripts first in descending support order.
pub fn select_with_filter(
    transcripts: &Path,
    support: &Path,
    output: &Path,
    ranking: Option<&Path>,
    max_bases: Option<usize>,
    max_records: Option<usize>,
    filter: Filter<'_>,
) -> Result<(usize, usize)> {
    select_with_options(
        transcripts,
        support,
        output,
        ranking,
        (max_bases, max_records),
        filter,
        None,
    )
}

/// Optionally refine coding-map eligibility before applying (base, record) limits.
pub fn select_with_options(
    transcripts: &Path,
    support: &Path,
    output: &Path,
    ranking: Option<&Path>,
    limits: (Option<usize>, Option<usize>),
    filter: Filter<'_>,
    protein: Option<ProteinFilter<'_>>,
) -> Result<(usize, usize)> {
    select_with_translation(
        transcripts,
        support,
        output,
        ranking,
        limits,
        filter,
        protein.map(Translation::Explicit),
    )
}

/// Optionally use the matching assembly report for protein filtering.
pub fn select_with_translation(
    transcripts: &Path,
    support: &Path,
    output: &Path,
    ranking: Option<&Path>,
    limits: (Option<usize>, Option<usize>),
    filter: Filter<'_>,
    translation: Option<Translation<'_>>,
) -> Result<(usize, usize)> {
    select_with_recovery(
        transcripts,
        support,
        output,
        ranking,
        limits,
        filter,
        (translation, None),
    )
}

/// Optionally refine protein-filter eligibility before depth ranking and prefix limits.
pub fn select_with_recovery(
    transcripts: &Path,
    support: &Path,
    output: &Path,
    ranking: Option<&Path>,
    (max_bases, max_records): (Option<usize>, Option<usize>),
    filter: Filter<'_>,
    (translation, recovery): (Option<Translation<'_>>, Option<Recovery>),
) -> Result<(usize, usize)> {
    let (require_fragment_support, coding_map) = match filter {
        Filter::All => (false, None),
        Filter::FragmentSupport => (true, None),
        Filter::Coding(path) => (false, Some(path)),
    };
    ensure!(
        translation.is_none() || coding_map.is_some(),
        "--protein-filter requires --coding-map"
    );
    ensure!(
        recovery.is_none() || translation.is_some(),
        "--recovery requires --coding-map with protein filtering"
    );
    let (report, fragment_counts) = match translation {
        Some(Translation::AssemblyReport {
            path,
            fragment_counts,
        }) => (Some(path), fragment_counts),
        Some(Translation::Explicit(p)) => (None, p.fragment_counts),
        None => (None, None),
    };
    validate_paths(
        &[
            ("transcripts", Some(transcripts)),
            ("support", Some(support)),
            ("coding-map", coding_map),
            ("fragment-counts", fragment_counts),
            ("assembly-report", report),
        ],
        &[("output", Some(output)), ("ranking", ranking)],
        None,
    )?;
    let mut lines = mintx_io::open_text(support)?.lines();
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
    ensure!(
        coding_map.is_none() || metric == "mean_depth",
        "--coding-map needs --support from --component-confidence"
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
        if coding_map.is_some() {
            let segments = fields[2].parse::<usize>().context("invalid segments")?;
            let bridges = fields[3]
                .parse::<usize>()
                .context("invalid fragment_bridges")?;
            ensure!(
                bridges < segments,
                "invalid segment or bridge count for {id}"
            );
        }
        let score = parse_score(fields[column], metric, id)?;
        let eligible = if require_fragment_support {
            let (unique, ambiguous) = fragment_evidence(&fields[column + 1..], score, id)?;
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
            reason: "",
            witness: None,
        });
    }
    ensure!(
        scores.is_empty(),
        "support contains IDs absent from the FASTA"
    );
    drop(scores);
    let protein = match translation {
        Some(Translation::AssemblyReport {
            path,
            fragment_counts,
        }) => {
            let (code, starts) = report_translation(path, &candidates)
                .with_context(|| format!("invalid --assembly-report {}", path.display()))?;
            Some(ProteinFilter {
                code,
                starts,
                fragment_counts,
            })
        }
        Some(Translation::Explicit(p)) => Some(p),
        None => None,
    };
    if let Some(path) = coding_map {
        apply_coding_map(path, &mut candidates, protein, recovery)?;
    }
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
            let suffix = if protein.is_some() {
                "\teligible\treason\tprotein_witness"
            } else if coding_map.is_some() {
                "\teligible\treason"
            } else if require_fragment_support {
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
                if coding_map.is_some() {
                    let reason = if i < records || !tx.eligible {
                        tx.reason
                    } else if max_records == Some(records) {
                        "max_records"
                    } else {
                        "max_bases"
                    };
                    write!(out, "\t{}\t{reason}", tx.eligible)?;
                    if protein.is_some() {
                        write!(out, "\t{}", tx.witness.as_deref().unwrap_or(""))?;
                    }
                } else if require_fragment_support {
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
