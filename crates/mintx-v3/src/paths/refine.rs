//! Reuse oriented segment observations from the vote pass. These are
//! conditional on surviving graph edges, not alignments to the final FASTA.
mod dense;
use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

use anyhow::Result;

use super::{Handle, Transcript};
use crate::abundance::{Classes, Estimate};
use crate::filters::{Audit, Reason};
use crate::output::atomic;

pub(super) struct Observations {
    single: Vec<u64>,
    paths: HashMap<Vec<Handle>, u64>,
}

impl Observations {
    pub fn new(segments: usize) -> Self {
        Self {
            single: vec![0; segments],
            paths: HashMap::new(),
        }
    }

    pub fn observe(&mut self, path: &[Handle]) {
        match path {
            [] => (),
            [one] => self.single[one.index()] += 1,
            _ => {
                if let Some(n) = self.paths.get_mut(path) {
                    *n += 1;
                } else {
                    self.paths.insert(path.to_vec(), 1);
                }
            }
        }
    }

    fn estimate(self, txs: &[Transcript], k: usize) -> Estimate {
        let mut posting = vec![Vec::new(); self.single.len()];
        for (i, t) in txs.iter().enumerate() {
            for (pos, h) in t.path.iter().enumerate() {
                posting[h.index()].push((i, pos));
            }
        }
        let mut classes = Classes::new(txs.len());
        let mut compatible = Vec::new();
        for (ids, n) in posting.iter().zip(self.single) {
            if n != 0 && !ids.is_empty() {
                compatible.clear();
                compatible.extend(ids.iter().map(|&(i, _)| i));
                compatible.dedup();
                classes.add(&compatible, n);
            }
        }
        let mut dense = dense::Dense::new(txs.len(), &posting);
        for (path, n) in self.paths {
            // Search outwards from the least frequent segment, in the
            // orientation fixed by this specific occurrence. Repeated
            // segments can offer several starts but never several votes.
            let at = (0..path.len())
                .min_by_key(|&j| posting[path[j].index()].len())
                .unwrap();
            compatible.clear();
            if posting[path[at].index()].len() >= 32 {
                dense.assign(txs, &posting, &path, &mut compatible);
            } else {
                for &(i, pos) in &posting[path[at].index()] {
                    if compatible.last() != Some(&i) && anchored(&txs[i].path, pos, &path, at) {
                        compatible.push(i);
                    }
                }
            }
            classes.add(&compatible, n);
        }
        // A graph observation needs at least one transition. The number of
        // possible transition starts is a proxy, independent of insert models.
        let spans: Vec<_> = txs
            .iter()
            .map(|t| t.sequence.len().saturating_sub(k).max(1) as f64)
            .collect();
        classes.fit(&spans)
    }
}

fn anchored(tx: &[Handle], pos: usize, path: &[Handle], at: usize) -> bool {
    let (left, right) = tx.split_at(pos);
    let mut before = left.iter().rev();
    let mut after = right[1..].iter();
    if tx[pos] == path[at] {
        path[..at].iter().rev().all(|h| before.any(|v| v == h))
            && path[at + 1..].iter().all(|h| after.any(|v| v == h))
    } else {
        path[..at]
            .iter()
            .rev()
            .all(|h| after.any(|v| *v == h.rev()))
            && path[at + 1..].iter().all(|h| before.any(|v| *v == h.rev()))
    }
}

fn eligible(t: &Transcript) -> bool {
    t.sequence.len() < 300 && t.bridges == 0
}

pub(super) fn refine(
    observations: Observations,
    txs: &mut Vec<Transcript>,
    k: usize,
    audit: &mut Audit,
    apply: bool,
    report: Option<&Path>,
) -> Result<()> {
    let est = observations.estimate(txs, k);
    let reject =
        |i: usize, t: &Transcript| !est.unresolved[i] && eligible(t) && est.counts[i] < 2.0 - 1e-6;
    if !est.converged {
        eprintln!("mintx: graph EM did not converge, retaining affected candidates");
    }
    if let Some(path) = report {
        atomic(path, |w| {
            writeln!(
                w,
                "candidate\ttranscript\tlength\tunique\tambiguous\testimated\tdecision"
            )?;
            let mut out = 0;
            for (i, t) in txs.iter().enumerate() {
                let drop = reject(i, t);
                let id = if drop && apply {
                    String::from(".")
                } else {
                    out += 1;
                    format!("tx{out}")
                };
                let decision = if est.unresolved[i] {
                    "unresolved"
                } else if drop {
                    "weak_short"
                } else {
                    "keep"
                };
                writeln!(
                    w,
                    "tx{}\t{}\t{}\t{}\t{}\t{:.6}\t{}",
                    i + 1,
                    id,
                    t.sequence.len(),
                    est.unique[i],
                    est.ambiguous[i],
                    est.counts[i],
                    decision
                )?;
            }
            Ok(())
        })?;
    }
    if apply {
        let mut i = 0;
        txs.retain(|t| {
            let drop = reject(i, t);
            i += 1;
            if drop {
                audit.record(Reason::Refinement, &t.sequence);
            }
            !drop
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn candidate(path: Vec<Handle>, n: usize) -> Transcript {
        Transcript {
            path,
            sequence: vec![b'A'; n],
            mass: 1,
            bridges: 0,
        }
    }

    #[test]
    fn both_orientations_require_one_ordered_walk_and_cast_one_vote() {
        let [a, b, c] = [0, 1, 2].map(Handle::new);
        let txs = [candidate(vec![a, b, c], 300), candidate(vec![a, c, b], 300)];
        let mut reads = Observations::new(3);
        reads.observe(&[a, b, c]);
        reads.observe(&[c.rev(), b.rev(), a.rev()]);
        reads.observe(&[a, c]);
        reads.observe(&[a, b.rev()]);
        reads.observe(&[b]);
        reads.observe(&[]);
        let est = reads.estimate(&txs, 25);
        assert_eq!(est.unique, [2, 0]);
        assert_eq!(est.ambiguous, [2, 2]);
        assert!((est.counts.iter().sum::<f64>() - 4.).abs() < 1e-7);
    }

    #[test]
    fn audit_preserves_shared_only_groups_bridges_and_length_boundary() {
        let tmp = tempfile::tempdir().unwrap();
        let file = tmp.path().join("audit.tsv");
        let [a, b, c, d, e] = [0, 1, 2, 3, 4].map(Handle::new);
        for apply in [false, true] {
            let mut txs = vec![
                candidate(vec![a], 299),
                candidate(vec![b], 300),
                candidate(vec![c], 250),
                candidate(vec![d], 170),
                candidate(vec![e], 250),
                candidate(vec![e.rev()], 250),
            ];
            txs[2].bridges = 1;
            let mut reads = Observations::new(5);
            reads.observe(&[a]);
            reads.observe(&[d]);
            reads.observe(&[d.rev()]);
            reads.observe(&[e]);
            refine(
                reads,
                &mut txs,
                25,
                &mut Audit::default(),
                apply,
                Some(&file),
            )
            .unwrap();
            assert_eq!(txs.len(), if apply { 5 } else { 6 });
            let report = std::fs::read_to_string(&file).unwrap();
            let fields: Vec<_> = report
                .lines()
                .skip(1)
                .map(|line| line.split('\t').collect::<Vec<_>>())
                .collect();
            assert_eq!(fields[0][1], if apply { "." } else { "tx1" });
            assert_eq!(fields[0][6], "weak_short");
            assert_eq!(fields[1][1], if apply { "tx1" } else { "tx2" });
            assert!(fields[1..4].iter().all(|f| f[6] == "keep"));
            assert!(fields[4..].iter().all(|f| f[6] == "unresolved"));
        }
    }
}

#[cfg(test)]
mod dense_tests {
    use super::*;

    // Include a loop, visits in opposite orientations, gaps and more than
    // one bitset word. Compare to the direct full-order definition.
    #[test]
    fn dense_and_sparse_match_the_same_fragments_in_both_orientations() {
        let [a, b, c, d] = [0, 1, 2, 3].map(Handle::new);
        let templates = [
            vec![a, b, c],
            vec![a, d, b, c],
            vec![c.rev(), b.rev(), a.rev()],
            vec![a, c, b],
            vec![a, b.rev(), c],
            vec![b, c, a, b],
            vec![b, c, a, b.rev()],
            vec![a, b, c, b],
            vec![d, c, a],
            vec![a, b],
            vec![a, d, b.rev(), c],
            vec![a.rev(), c, d],
        ];
        for n in [12, 191] {
            let txs: Vec<_> = templates
                .iter()
                .cycle()
                .take(n)
                .map(|path| Transcript {
                    sequence: vec![b'A'; 300],
                    mass: 1,
                    bridges: 0,
                    path: path.clone(),
                })
                .collect();
            let mut obs = Observations::new(4);
            let mut expected = vec![0u64; n];
            for path in [
                vec![a, b, c],
                vec![b.rev(), a.rev()],
                vec![a, d, c],
                vec![a, c, d],
                vec![a, b.rev(), c],
                vec![c.rev(), a.rev()],
            ] {
                obs.observe(&path);
                for (i, tx) in txs.iter().enumerate() {
                    let mut forward = tx.path.iter();
                    let mut reverse = tx.path.iter().rev();
                    if path.iter().all(|h| forward.any(|v| v == h))
                        || path.iter().all(|h| reverse.any(|v| v.rev() == *h))
                    {
                        expected[i] += 1;
                    }
                }
            }
            let est = obs.estimate(&txs, 25);
            for (i, count) in expected.iter().enumerate() {
                assert_eq!(est.unique[i] + est.ambiguous[i], *count);
            }
        }
    }
}
