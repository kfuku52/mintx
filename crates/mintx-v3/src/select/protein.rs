//! Greedy protein comparisons use only earlier survivors, before depth ranking.
use std::collections::HashMap;
use std::io::BufRead;
use std::path::Path;

use anyhow::{ensure, Context, Result};
use mintx_kmer::reverse_complement_sequence;

use super::{fragment_evidence, parse_score, Candidate, QUANT_HEADER};
use crate::representatives::{protein, GeneticCode, OrfStarts};

/// Translation settings of the saved map and optional full short-read fit.
#[derive(Clone, Copy)]
pub struct ProteinFilter<'a> {
    pub code: GeneticCode,
    pub starts: OrfStarts,
    pub fragment_counts: Option<&'a Path>,
}

#[derive(Clone, Copy, Default)]
struct Counts {
    reads: f64,
    unique: bool,
}

fn read_counts(path: &Path, catalog: &[Candidate]) -> Result<Vec<Counts>> {
    let mut lines = mintx_io::open_text(path)?.lines();
    ensure!(
        lines.next().transpose()?.as_deref() == Some(QUANT_HEADER),
        "--fragment-counts needs a full MinTx short-read quantification"
    );
    let mut index: HashMap<_, _> = catalog
        .iter()
        .enumerate()
        .map(|(i, t)| (t.id.as_str(), i))
        .collect();
    let mut counts = vec![Counts::default(); catalog.len()];
    for line in lines {
        let line = line?;
        let fields: Vec<_> = line.split('\t').collect();
        ensure!(fields.len() == 7, "expected seven fragment-counts columns");
        let id = fields[0];
        let i = index
            .remove(id)
            .with_context(|| format!("duplicate or unknown fragment-counts ID {id}"))?;
        ensure!(
            fields[1].parse::<usize>()? == catalog[i].sequence.len(),
            "fragment-counts length mismatch for {id}"
        );
        ensure!(
            parse_score(fields[2], "EffectiveLength", id)? > 0.,
            "zero EffectiveLength for {id}"
        );
        let tpm = parse_score(fields[3], "TPM", id)?;
        let reads = parse_score(fields[4], "NumReads", id)?;
        let (unique, ambiguous) = fragment_evidence(&fields[5..], reads, id)?;
        ensure!(
            unique as f64 <= reads && (unique != 0 || ambiguous != 0 || tpm == 0.),
            "inconsistent fragment evidence for {id}"
        );
        counts[i] = Counts {
            reads,
            unique: unique != 0,
        };
    }
    ensure!(
        index.is_empty(),
        "missing fragment-counts rows for {} transcripts",
        index.len()
    );
    Ok(counts)
}

fn partial(seq: &[u8], code: GeneticCode) -> bool {
    // A run of n amino acids spans 3n bases, including in a terminal open frame.
    let needed = 100.max((3 * seq.len()).div_ceil(10));
    let open = |strand: &[u8]| {
        (0..3).any(|frame| {
            let mut run = 0;
            strand.windows(3).skip(frame).step_by(3).any(|codon| {
                if matches!(code.translate(codon), None | Some(b'*')) {
                    run = 0;
                } else {
                    run += 1;
                }
                run >= needed
            })
        })
    };
    seq.len() >= 300 && (open(seq) || open(&reverse_complement_sequence(seq)))
}

impl ProteinFilter<'_> {
    pub(super) fn apply(
        self,
        catalog: &mut [Candidate],
        members: &[usize],
        orfs: &[usize],
    ) -> Result<()> {
        let mut proteins = Vec::with_capacity(catalog.len());
        let mut order = Vec::new();
        for (i, tx) in catalog.iter_mut().enumerate() {
            let aa = protein(&tx.sequence, self.code, self.starts);
            ensure!(
                aa.len() == orfs[i],
                "orf_aa mismatch for {}: map {}, translated {} with --genetic-code {} --orf-starts {}",
                tx.id, orfs[i], aa.len(), self.code.number(),
                match self.starts { OrfStarts::Atg => "atg", OrfStarts::Table => "table" }
            );
            if !tx.eligible
                && members[i] == i
                && aa.is_empty()
                && tx.support >= 5.0
                && partial(&tx.sequence, self.code)
            {
                tx.eligible = true;
                tx.reason = "representative_partial_orf";
            }
            if tx.eligible {
                order.push(i);
            }
            proteins.push(aa);
        }

        let counts = match self.fragment_counts {
            Some(path) => read_counts(path, catalog)?,
            None => vec![Counts::default(); catalog.len()],
        };
        // Scale by a common power of two so even the largest finite fitted
        // count cannot overflow, and equal products stay tied.
        let scale = orfs.iter().copied().max().unwrap_or(0).next_power_of_two() as f64;
        let priority = |i: usize| (orfs[i] as f64 / scale).powi(4) * (counts[i].reads + 1.);
        order.sort_by(|&a, &b| {
            let ties = (members[b] == b)
                .cmp(&(members[a] == a))
                .then_with(|| orfs[b].cmp(&orfs[a]))
                .then_with(|| catalog[b].support.total_cmp(&catalog[a].support));
            if self.fragment_counts.is_some() {
                priority(b).total_cmp(&priority(a)).then(ties)
            } else {
                ties
            }
        });

        let mut groups = vec![Group::default(); catalog.len()];
        if self.fragment_counts.is_some() {
            for &i in &order {
                let group = &mut groups[members[i]];
                group.peak = group.peak.max(counts[i].reads);
            }
        }
        let mut exact = HashMap::<&str, usize>::new();
        for i in order {
            let group = &mut groups[members[i]];
            let aa = proteins[i].as_str();
            if self.fragment_counts.is_some() && !group.kept.is_empty() {
                let reason = if !counts[i].unique {
                    Some("member_no_unique_fragments")
                } else if counts[i].reads < group.peak / 4. {
                    Some("member_low_fragment_count")
                } else {
                    None
                };
                if let Some(reason) = reason {
                    catalog[i].eligible = false;
                    catalog[i].reason = reason;
                    continue;
                }
            }
            if !aa.is_empty() {
                let redundant = exact
                    .get(aa)
                    .map(|&j| (j, "protein_identical"))
                    .or_else(|| group.redundant(i, &proteins, &counts));
                if let Some((j, reason)) = redundant {
                    catalog[i].eligible = false;
                    catalog[i].reason = reason;
                    catalog[i].witness = Some(catalog[j].id.as_str().into());
                    continue;
                }
                exact.insert(aa, i);
            }
            group.kept.push(i);
        }
        Ok(())
    }
}

#[derive(Clone, Default)]
struct Group {
    peak: f64,
    kept: Vec<usize>,
    work: usize,
}

impl Group {
    fn redundant(
        &mut self,
        i: usize,
        proteins: &[String],
        counts: &[Counts],
    ) -> Option<(usize, &'static str)> {
        // Charge for substring scans and 64-bit LCS updates. Beyond the
        // group budget keep uncertain pairs, still checking global equality.
        const BUDGET: usize = 16_000_000;
        for &j in &self.kept {
            if self.work >= BUDGET {
                break;
            }
            let (a, b) = (&proteins[i], &proteins[j]);
            let (short, long) = if a.len() <= b.len() { (a, b) } else { (b, a) };
            if short.is_empty() {
                continue;
            }
            self.work += long.len();
            if long.contains(short) {
                return Some((j, "protein_contained"));
            }
            let length = if counts[i].unique && counts[j].unique {
                long.len()
            } else {
                short.len()
            };
            let needed = length - length / 20;
            let work = long.len().saturating_mul(short.len().div_ceil(64));
            if needed <= short.len() && work <= BUDGET.saturating_sub(self.work) {
                self.work += work;
                if lcs_at_least(short.as_bytes(), long.as_bytes(), needed) {
                    return Some((j, "protein_similar"));
                }
            }
        }
        None
    }
}

/// Each set bit marks a column where the LCS length increases. Update a
/// whole row as X & !(X - ((row << 1) | 1)), with X = row | matches.
fn lcs_at_least(short: &[u8], long: &[u8], needed: usize) -> bool {
    let words = short.len().div_ceil(64);
    let mut masks = vec![0u64; 26 * words];
    let offset = |aa: u8| usize::from(aa - b'A') * words;
    for (i, &aa) in short.iter().enumerate() {
        masks[offset(aa) + i / 64] |= 1 << (i % 64);
    }
    let mut row = vec![0u64; words];
    for (i, &aa) in long.iter().enumerate() {
        let mut carry = 1;
        let mut borrow = false;
        let mut length = 0;
        for (word, &mask) in row.iter_mut().zip(&masks[offset(aa)..]) {
            let x = *word | mask;
            let y = (*word << 1) | carry;
            carry = *word >> 63;
            let (diff, next) = x.borrowing_sub(y, borrow);
            borrow = next;
            *word = x & !diff;
            length += word.count_ones() as usize;
        }
        if length >= needed {
            return true;
        }
        if length + (long.len() - i - 1) < needed {
            return false;
        }
    }
    false
}

#[test]
fn bitset_matches_scalar_lcs_across_word_boundaries() {
    let mut seed = 1u32;
    let mut sequence = |n| {
        (0..n)
            .map(|_| {
                seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                b'A' + (seed >> 30) as u8
            })
            .collect::<Vec<_>>()
    };
    for n in [63, 64, 65, 100, 127, 128, 129, 257] {
        let short = sequence(n);
        let long = sequence(n + 30);
        let mut row = vec![0; n + 1];
        for &a in &long {
            let mut diagonal = 0;
            for (i, &b) in short.iter().enumerate() {
                let next = if a == b {
                    diagonal + 1
                } else {
                    row[i].max(row[i + 1])
                };
                diagonal = std::mem::replace(&mut row[i + 1], next);
            }
        }
        assert!(lcs_at_least(&short, &long, row[n]));
        assert!(!lcs_at_least(&short, &long, row[n] + 1));
    }
}
