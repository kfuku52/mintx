//! Check tentative records together, before applying a single substitution.
//! Veto whole records on conflicts, never keep a prefix of a phased path.
use super::solve::{Proposal, Stats};
use crate::profile::{canonical_flanks, FLANK};
use anyhow::{ensure, Result};
use mintx_io::Record;
use mintx_kmer::{bit_mask, complement_base, encode_base, encode_kmer, for_each_canonical_kmer};
use mintx_v3::MemoryLimit;
use std::collections::HashMap;

// The smallest allowed graph k also covers very short primary records
// when the caller explicitly lowers --min-len.
const K: usize = 15;

struct Needle {
    tx: usize,
    proposed: bool,
    pos: usize,
    strand: bool,
}

// Search both catalogs, including reverse complements and exact containment.
// This also covers collisions between independent proposed records, even
// when one of those proposals is subsequently vetoed for another reason.
fn collisions(
    records: &[Record],
    next: &[Option<Vec<u8>>],
    blocked: &mut [bool],
    memory: MemoryLimit,
) -> Result<()> {
    let sequences = || {
        records.iter().enumerate().flat_map(|(tx, r)| {
            std::iter::once((tx, false, r.seq.as_slice()))
                .chain(next[tx].as_deref().map(|s| (tx, true, s)))
        })
    };
    let mut needles: HashMap<u64, Vec<Needle>> = HashMap::new();
    for (tx, proposed, seq) in sequences() {
        // An internal word avoids many shared terminal runs.
        let mut best = None;
        for_each_canonical_kmer(seq, K, |pos, word| {
            let d = (pos * 2 + K).abs_diff(seq.len());
            if best.is_none_or(|(distance, _, _)| d < distance) {
                best = Some((d, pos, word));
            }
        });
        if let Some((_, pos, word)) = best {
            needles.entry(word.bits as u64).or_default().push(Needle {
                tx,
                proposed,
                pos,
                strand: word.forward,
            });
        } else if proposed {
            blocked[tx] = true;
        }
    }
    memory.check("indexing --phased-out sequence containment")?;
    let mut probes = 0usize;
    let mut bases = 0usize;
    for (tx, proposed, seq) in sequences() {
        for_each_canonical_kmer(seq, K, |pos, word| {
            let Some(hits) = needles.get(&(word.bits as u64)) else {
                return;
            };
            for hit in hits {
                probes += 1;
                if probes > 1 << 26 || bases > 1 << 30 {
                    break;
                }
                if hit.tx == tx || !(hit.proposed || proposed) {
                    continue;
                }
                let q = if hit.proposed {
                    next[hit.tx].as_ref().unwrap()
                } else {
                    &records[hit.tx].seq
                };
                let reverse = word.forward != hit.strand;
                let offset = if reverse {
                    q.len() - K - hit.pos
                } else {
                    hit.pos
                };
                let Some(start) = pos.checked_sub(offset) else {
                    continue;
                };
                let Some(region) = seq.get(start..start + q.len()) else {
                    continue;
                };
                bases += q.len();
                let same = if reverse {
                    region
                        .iter()
                        .copied()
                        .eq(q.iter().rev().map(|&b| complement_base(b)))
                } else {
                    q == region
                };
                if same {
                    blocked[tx] |= proposed;
                    blocked[hit.tx] |= hit.proposed;
                }
            }
        });
        ensure!(
            probes <= 1 << 26 && bases <= 1 << 30,
            "--phased-out repetitive catalog exceeds containment check budget"
        );
    }
    Ok(())
}

#[derive(Default)]
struct Column {
    original: u8,
    after: [usize; 4],
    edits: Vec<usize>,
}

impl Column {
    fn conflict(&self) -> bool {
        let mut represented = 0;
        for (i, &count) in self.after.iter().enumerate() {
            if count > 0 {
                represented |= 1 << i;
            }
        }
        self.original.count_ones() > 1
            && (self.original.count_ones() > 2 || represented != self.original)
    }
}

// Preserve both alleles of a polymorphic catalog column, including a rare
// allele present in just one record. Coordinated reciprocal swaps are safe.
// Use the *original* flanks for both votes so adjacent edits cannot move a
// projection into a different group halfway through this check.
fn preserve(
    records: &[Record],
    next: &[Option<Vec<u8>>],
    plans: &[Proposal],
    blocked: &mut [bool],
    memory: MemoryLimit,
) -> Result<()> {
    let mut columns: HashMap<u64, Column> = HashMap::new();
    for (r, plan) in records.iter().zip(plans) {
        for &(p, _) in &plan.edits {
            let left = encode_kmer(&r.seq[p - FLANK..p]).unwrap();
            let right = encode_kmer(&r.seq[p + 1..=p + FLANK]).unwrap();
            let (key, _) = canonical_flanks(left << (2 * FLANK) | right).unwrap();
            columns.entry(key).or_default();
        }
    }
    memory.check("indexing --phased-out catalog columns")?;
    let mut changes = vec![Vec::new(); records.len()];
    for (tx, r) in records.iter().enumerate() {
        for_each_canonical_kmer(&r.seq, 2 * FLANK + 1, |start, word| {
            let flanks =
                word.bits >> (2 * (FLANK + 1)) << (2 * FLANK) | (word.bits & bit_mask(FLANK));
            let Some((key, flip)) = canonical_flanks(flanks) else {
                return;
            };
            let Some(column) = columns.get_mut(&key) else {
                return;
            };
            let p = start + FLANK;
            let orient =
                |b| (encode_base(b).unwrap() ^ if word.forward == flip { 3 } else { 0 }) as usize;
            let old = orient(r.seq[p]);
            let new = if blocked[tx] {
                old
            } else {
                next[tx].as_ref().map_or(old, |seq| orient(seq[p]))
            };
            column.original |= 1 << old;
            column.after[new] += 1;
            if old != new {
                column.edits.push(tx);
                changes[tx].push((key, old, new));
            }
        });
    }
    // Reverting a record can remove the only remaining witness on a
    // different column. Each record is reverted at most once.
    let mut queue: Vec<_> = columns
        .iter()
        .filter_map(|(&key, c)| c.conflict().then_some(key))
        .collect();
    memory.check("protecting --phased-out catalog alleles")?;
    queue.sort_unstable();
    while let Some(key) = queue.pop() {
        let affected = std::mem::take(&mut columns.get_mut(&key).unwrap().edits);
        for tx in affected {
            if blocked[tx] {
                continue;
            }
            blocked[tx] = true;
            for &(key, old, new) in &changes[tx] {
                let c = columns.get_mut(&key).unwrap();
                c.after[new] -= 1;
                c.after[old] += 1;
                if c.conflict() {
                    queue.push(key);
                }
            }
        }
    }
    Ok(())
}

pub(super) fn apply(
    records: &mut [Record],
    plans: Vec<Proposal>,
    stats: &mut Stats,
    memory: MemoryLimit,
) -> Result<(usize, usize, usize)> {
    let mut changed = 0;
    let mut bases = 0;
    let mut vetoes = 0;
    if plans.iter().all(|p| p.edits.is_empty()) {
        return Ok((0, 0, 0));
    }
    let mut blocked = vec![false; records.len()];
    let next: Vec<_> = records
        .iter()
        .zip(&plans)
        .map(|(r, p)| {
            if p.edits.is_empty() {
                return None;
            }
            let mut seq = r.seq.clone();
            for &(pos, base) in &p.edits {
                seq[pos] = base;
            }
            Some(seq)
        })
        .collect();
    memory.check("checking --phased-out proposals")?;
    collisions(records, &next, &mut blocked, memory)?;
    preserve(records, &next, &plans, &mut blocked, memory)?;
    for (tx, seq) in next.into_iter().enumerate() {
        if let Some(seq) = seq {
            if blocked[tx] {
                vetoes += 1;
            } else {
                records[tx].seq = seq;
                changed += 1;
                bases += plans[tx].edits.len();
                stats.repaired += plans[tx].repaired;
            }
        }
    }
    Ok((changed, bases, vetoes))
}
