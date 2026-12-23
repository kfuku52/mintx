//! Use a complete ORF as additional evidence at a stalled merge or
//! when choosing an alternative at a fragment-supported fork.
use std::cmp::Reverse;
use std::collections::HashSet;

use super::{key, Extender, Handle, Transcript, MAX_BRANCHES};
use crate::representatives::{orf_aa, translated_span};
use crate::Config;

struct Branch {
    aa: usize,
    terminal: bool,
    junction: (Handle, Handle),
    transcript: Transcript,
}

pub(super) fn complete_aa(seq: &[u8], config: &Config) -> usize {
    let code = config.genetic_code;
    let starts = config.orf_starts.unwrap_or_else(|| code.default_starts());
    orf_aa(seq, code, starts)
}

/// Both paths spell the same sequence up to the fork. Count whole codons
/// from the fixed end, which can be the stop side of a reverse-strand ORF.
fn shared_frame(a: &[u8], b: &[u8], shared: usize, left: bool, config: &Config) -> bool {
    let code = config.genetic_code;
    let starts = config.orf_starts.unwrap_or_else(|| code.default_starts());
    let anchor = |seq: &[u8]| {
        let (reverse, span) = translated_span(seq, code, starts)?;
        let offset = if left {
            seq.len() - span.end
        } else {
            span.start
        };
        Some(((reverse, offset), span.len() / 3))
    };
    let (Some((first, aa_a)), Some((second, aa_b))) = (anchor(a), anchor(b)) else {
        return false;
    };
    if first != second {
        return false;
    }
    // The common translation must cover 90% of each ORF and two thirds
    // of each transcript. Count neither a partial codon nor the stop.
    let (_, offset) = first;
    let common = (shared.saturating_sub(offset) / 3).min(aa_a).min(aa_b);
    10 * common >= 9 * aa_a.max(aa_b) && 3 * (3 * common) >= 2 * a.len().max(b.len())
}

impl Extender<'_> {
    pub(super) fn extend_orfs(&mut self, paths: &mut [Transcript], config: &Config) -> usize {
        // Freeze the occupied ends before testing any path, so that output
        // order cannot change which junctions are eligible for rescue.
        let mut used = vec![[false; 2]; self.graph.segments.len()];
        for tx in paths.iter() {
            for pair in tx.path.windows(2) {
                for h in [pair[0], pair[1].rev()] {
                    used[h.index()][h.strand()] = true;
                }
            }
        }
        let mut count = 0;
        for tx in paths {
            let right = self.coding_extension(tx, false, &used, config);
            let left = self.coding_extension(tx, true, &used, config);
            // Two separate ORFs need not describe the same transcript.
            if let (Some(extended), None) | (None, Some(extended)) = (right, left) {
                *tx = extended;
                count += 1;
            }
        }
        count
    }

    fn coding_extension(
        &mut self,
        tx: &Transcript,
        left: bool,
        used: &[[bool; 2]],
        config: &Config,
    ) -> Option<Transcript> {
        let g = self.graph;
        let at = if left {
            tx.path[0].rev()
        } else {
            *tx.path.last()?
        };
        if used[at.index()][at.strand()] || g.segment(at).repeated_starts_only() {
            return None;
        }
        let v = g.end(at);
        let &[next] = g.outgoing(v) else { return None };
        // Fragment links can count the same pileup that the graph
        // discounted on the incoming arm. Require a vote beyond it.
        let votes = self.support.get(at, next);
        if !(2..=MAX_BRANCHES).contains(&g.outgoing(v.rev()).len())
            || votes < 2
            || votes <= g.discounted_starts(at.rev())
        {
            return None;
        }

        // A short arm has no bases between its endpoint k-mers. If
        // every link could come from the local edge observations,
        // require additional links from the segment before the arm.
        if g.span(at) <= g.k && votes <= g.support(at.rev()) {
            let previous = if left {
                tx.path.get(1)?.rev()
            } else {
                *tx.path.iter().rev().nth(1)?
            };
            if self.support.get(previous, next) <= votes {
                return None;
            }
        }

        let (aa, candidate) = self.follow_coding_arm(&tx.path, left, next, config)?;
        (aa > complete_aa(&tx.sequence, config)).then_some(candidate)
    }

    /// Revisit a fork in an existing path. Only consider a new transition
    /// when both it and the original choice have fragment support. Keep
    /// the original isoform, including its UTRs, regardless of the outcome.
    pub(super) fn add_orf_branches(&mut self, paths: &mut Vec<Transcript>, config: &Config) {
        let mut used = HashSet::new();
        for tx in paths.iter() {
            used.extend(tx.path.windows(2).map(|w| key(w[0], w[1])));
        }
        // Score against a fixed catalog. Newly selected paths cannot
        // produce further combinations in the same pass.
        let mut winners = Vec::new();
        for tx in paths.iter() {
            if let Some(candidate) = self.best_branch(tx, &used, config) {
                winners.push(candidate);
            }
        }
        // Different seeds can expose the same junction in either strand.
        // Preserve the order and junctions of all longer-ORF winners.
        winners.sort_by_key(|branch| (branch.terminal, Reverse(branch.aa)));
        for branch in winners {
            if !used.contains(&branch.junction) {
                let tx = branch.transcript;
                used.extend(tx.path.windows(2).map(|w| key(w[0], w[1])));
                paths.push(tx);
            }
        }
    }

    fn best_branch(
        &mut self,
        tx: &Transcript,
        used: &HashSet<(Handle, Handle)>,
        config: &Config,
    ) -> Option<Branch> {
        let g = self.graph;
        let path = &tx.path;
        if path.len() < 2 || path.windows(2).any(|w| self.bridges.next(w[0]).is_some()) {
            return None;
        }
        let mut winner = None;
        let mut source = None;
        let mut best = 0;
        let mut terminal = None;
        let mut ambiguous_end = false;
        for (i, pair) in path.windows(2).enumerate() {
            for left in [false, true] {
                let (prefix, at, original) = if left {
                    (&path[i + 1..], pair[1].rev(), pair[0].rev())
                } else {
                    (&path[..=i], pair[0], pair[1])
                };
                let v = g.end(at);
                let choices = g.outgoing(v);
                // At a simultaneous merge and fork, a longer ORF cannot
                // establish which entrance belongs with the new exit.
                // As for paired flanks, require sequence beyond the two
                // endpoint k-mers on both sides of the proposed junction.
                // Links can span a gap between mates, so check the local
                // edge counts too. These discount weak repeated starts.
                if !(2..=MAX_BRANCHES).contains(&choices.len())
                    || g.outgoing(v.rev()).len() != 1
                    || g.span(at) <= g.k
                    || g.support(at.rev()) < 2
                    || g.segment(at).repeated_starts_only()
                    || self.support.get(at, original) < 2
                {
                    continue;
                }
                for &next in choices {
                    let junction = key(at, next);
                    if used.contains(&junction)
                        || g.span(next) <= g.k
                        || g.support(next) < 2
                        || g.segment(next).repeated_starts_only()
                        || self.support.get(at, next) < 2
                    {
                        continue;
                    }
                    let Some((aa, candidate)) = self.follow_coding_arm(prefix, left, next, config)
                    else {
                        continue;
                    };
                    let original_aa =
                        *source.get_or_insert_with(|| complete_aa(&tx.sequence, config));
                    if aa > original_aa {
                        if aa > best {
                            best = aa;
                            winner = Some(Branch {
                                aa,
                                terminal: false,
                                junction,
                                transcript: candidate,
                            });
                        } else if aa == best {
                            // No tie breaking by graph construction order.
                            winner = None;
                        }
                    } else if best == 0
                        && !ambiguous_end
                        && self.terminal_pair(original, next)
                        && shared_frame(
                            &tx.sequence,
                            &candidate.sequence,
                            candidate.sequence.len() - g.span(next),
                            left,
                            config,
                        )
                    {
                        ambiguous_end = terminal.is_some();
                        terminal = Some(Branch {
                            aa,
                            terminal: true,
                            junction,
                            transcript: candidate,
                        });
                    }
                }
            }
        }
        // Never rescue a tie or a rejected longer-ORF winner via a tip.
        if best == 0 {
            return if ambiguous_end { None } else { terminal };
        }
        // A short ORF can win by chance on a long alternative tail.
        // Require its translated bases to cover at least two thirds of
        // the candidate. Do not break ties or promote a runner-up.
        winner.filter(|branch| {
            let coding_bases = 3 * branch.aa;
            coding_bases >= 2 * (branch.transcript.sequence.len() - coding_bases)
        })
    }

    /// A single terminal segment on either arm avoids another merge or
    /// fork. Reject small length differences and evidence of onward reads.
    fn terminal_pair(&self, original: Handle, next: Handle) -> bool {
        let g = self.graph;
        let tip = |h| {
            let end = g.end(h);
            g.outgoing(end).is_empty() && g.outgoing(end.rev()) == [h.rev()]
        };
        g.span(original) > g.k
            && g.span(original).abs_diff(g.span(next)) >= g.k
            && g.support(original) >= 2
            && !g.segment(original).repeated_starts_only()
            && self.support.segments[next.index()].onward[next.strand()] == 0
            && tip(original)
            && tip(next)
    }

    fn follow_coding_arm(
        &mut self,
        prefix: &[Handle],
        left: bool,
        next: Handle,
        config: &Config,
    ) -> Option<(usize, Transcript)> {
        let g = self.graph;
        if prefix.iter().any(|h| h.index() == next.index()) {
            return None;
        }
        self.path.clear();
        self.path.extend_from_slice(prefix);
        if left {
            self.reverse_path();
        }
        self.path.push(next);
        for h in &self.path {
            self.on_path[h.index()] = true;
        }
        self.extend(next);
        for h in &self.path {
            self.on_path[h.index()] = false;
        }
        // Avoid compounding two uncertain joins. A bridge can have much
        // less than k bases of overlap, even on the original side.
        if self
            .path
            .windows(2)
            .any(|w| self.bridges.next(w[0]).is_some())
            || !self.witnessed()
        {
            return None;
        }
        if left {
            self.reverse_path();
        }
        let (sequence, mass, bridges) = self.spell();
        if sequence.len() < config.min_len || !self.supported((sequence.len() - g.k) as u64, mass) {
            return None;
        }
        // Include the shared k-mer on both sides. The prefix is already
        // part of the source transcript, whose longest ORF the caller
        // requires the candidate to beat.
        let unique: usize = prefix.iter().map(|&h| g.span(h)).sum();
        let extra = if left {
            &sequence[..sequence.len() - unique]
        } else {
            &sequence[unique..]
        };
        let complete = complete_aa(&sequence, config);
        (complete > 0 && complete > complete_aa(extra, config)).then(|| {
            (
                complete,
                Transcript {
                    sequence,
                    path: self.path.clone(),
                    mass,
                    bridges,
                },
            )
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use mintx_kmer::reverse_complement_sequence;

    #[test]
    fn coding_frame_counts_only_shared_complete_codons_in_both_orientations() {
        let config = Config::new("in", "out");
        let mut gene = b"ATG".to_vec();
        gene.extend(b"GCT".repeat(199));
        gene.extend(b"TAA");
        gene.resize(811, b'C');
        for left in [false, true] {
            let orient = |n| {
                if left {
                    reverse_complement_sequence(&gene[..n])
                } else {
                    gene[..n].to_vec()
                }
            };
            let a = orient(810);
            let b = orient(750);
            // 180 of 200 residues, covering 540 of 810 nucleotides.
            assert!(shared_frame(&a, &b, 540, left, &config));
            assert!(!shared_frame(&a, &b, 539, left, &config));
            assert!(!shared_frame(&orient(811), &b, 540, left, &config));
            // From the other end the first 210 bases are UTR and stop.
            assert!(shared_frame(&a, &a, 750, !left, &config));
            assert!(!shared_frame(&a, &a, 749, !left, &config));
        }
    }
}
