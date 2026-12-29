//! A bounded prefix of the primary FASTA. These anchors never decide
//! which raw sites or haplotypes are callable.
use super::{
    metrics::{percentile, Metrics, Support},
    Study, Subsample,
};
use anyhow::{Context, Result};
use mintx_io::{reads::Fragment, Reader};
use mintx_kmer::for_each_canonical_kmer;
use mintx_v3::representatives::complete_orf;
use serde::Serialize;
use serde_json::{json, Value};
use std::collections::HashMap;

const K: usize = 25;
const MAX_TRANSCRIPTS: usize = 4096;
const MAX_BASES: usize = 1_000_000;
const MAX_ANCHORS: usize = 1 << 17;

#[derive(Clone, Copy, Eq, Ord, PartialEq, PartialOrd)]
struct Anchor {
    target: u32,
    pos: u32,
    forward: bool,
}

#[derive(Default)]
struct Target {
    len: usize,
    orf_reverse: Option<bool>,
    unique: usize,
    hits: usize,
    end_anchors: [usize; 2],
    end_hits: [usize; 2],
    end_fragments: usize,
    directions: [usize; 2],
}

impl Target {
    fn quarter(&self, pos: u32) -> Option<usize> {
        let center = pos as usize + K / 2;
        if center < self.len / 4 {
            Some(0)
        } else if center >= self.len - self.len / 4 {
            Some(1)
        } else {
            None
        }
    }
}

#[derive(Serialize, Default)]
struct Evidence {
    transcripts: usize,
    bases: usize,
    limit_reached: bool,
    genetic_code: u8,
    oriented_transcripts: usize,
    valid_positions: usize,
    retained_positions: usize,
    hash_bits: u32,
    within_transcript_repeats: usize,
    shared_between_transcripts: usize,
    unique_positions: usize,
    ordered_pairs: usize,
    gap_pairs: usize,
    coherent_fragments: usize,
    conflicting_fragments: usize,
    strand_targets: usize,
    strand_votes: usize,
    sense_votes: usize,
    end_fragments: usize,
}

#[derive(Default)]
pub(super) struct Catalog {
    targets: Vec<Target>,
    unique: HashMap<u64, Anchor>,
    matches: Vec<Anchor>,
    evidence: Evidence,
}

impl Catalog {
    pub fn load(study: &Study<'_>) -> Result<Self> {
        let mut index = Self::default();
        let e = &mut index.evidence;
        e.genetic_code = study.code.number();
        let mut positions = Subsample::new(MAX_ANCHORS);
        let mut input = Reader::from_path(study.fasta)?;
        while e.transcripts < MAX_TRANSCRIPTS && e.bases < MAX_BASES {
            let Some(r) = input.next_record()? else { break };
            if r.seq.len() > MAX_BASES - e.bases {
                e.limit_reached = true;
                break;
            }
            let orf_reverse = complete_orf(&r.seq, study.code, study.starts)
                .filter(|o| !o.strand_tie && !matches!(study.code.number(), 27 | 28 | 31))
                .map(|o| o.reverse);
            e.oriented_transcripts += usize::from(orf_reverse.is_some());
            index.targets.push(Target {
                len: r.seq.len(),
                orf_reverse,
                ..Default::default()
            });
            for_each_canonical_kmer(&r.seq, K, |pos, word| {
                e.valid_positions += 1;
                positions.push(
                    word.bits as u64,
                    Anchor {
                        target: e.transcripts as u32,
                        pos: pos as u32,
                        forward: word.forward,
                    },
                );
            });
            e.transcripts += 1;
            e.bases += r.seq.len();
            if e.transcripts % 128 == 0 {
                study.memory.check("indexing profile catalog")?;
            }
        }
        e.limit_reached |= e.transcripts == MAX_TRANSCRIPTS || e.bases == MAX_BASES;
        e.retained_positions = positions.entries.len();
        e.hash_bits = positions.bits;
        index.index_positions(positions.entries);
        study.memory.check("finishing profile catalog")?;
        Ok(index)
    }

    fn index_positions(&mut self, mut entries: Vec<(u64, Anchor)>) {
        entries.sort_unstable();
        let e = &mut self.evidence;
        let mut links = Vec::new();
        for group in entries.chunk_by(|a, b| a.0 == b.0) {
            if let &[(key, a)] = group {
                self.unique.insert(key, a);
                let t = &mut self.targets[a.target as usize];
                t.unique += 1;
                if let Some(end) = t.quarter(a.pos) {
                    t.end_anchors[end] += 1;
                }
                continue;
            }
            for same in group.chunk_by(|a, b| a.1.target == b.1.target) {
                if same.len() > 1 {
                    e.within_transcript_repeats += same.len();
                }
            }
            if group[0].1.target != group[group.len() - 1].1.target {
                e.shared_between_transcripts += group.len();
                // Exactly one occurrence in each of two records. This also
                // bounds the work for high-copy repeats and large families.
                if let &[(_, a), (_, b)] = group {
                    let reverse = a.forward != b.forward;
                    let y = if reverse {
                        (self.targets[b.target as usize].len - K) as u32 - b.pos
                    } else {
                        b.pos
                    };
                    links.push(((a.target, b.target), a.pos, y, reverse));
                }
            }
        }
        e.unique_positions = self.unique.len();
        links.sort_unstable();
        for pair in links.chunk_by(|a, b| a.0 == b.0) {
            let first = pair[0];
            let last = pair[pair.len() - 1];
            if !pair.windows(2).all(|w| w[0].3 == w[1].3 && w[0].2 < w[1].2) {
                continue;
            }
            let dx = last.1 - first.1;
            let dy = last.2 - first.2;
            if dx.min(dy) >= K as u32 {
                e.ordered_pairs += 1;
                e.gap_pairs += usize::from(dx.abs_diff(dy) >= 20);
            }
        }
    }

    pub fn observe(&mut self, fragment: &Fragment, known_end: bool) {
        if self.unique.is_empty() {
            return;
        }
        self.matches.clear();
        for (mate, read) in std::iter::once(&fragment.left)
            .chain(&fragment.right)
            .enumerate()
        {
            for_each_canonical_kmer(&read.seq, K, |_, word| {
                let key = word.bits as u64;
                if self.evidence.hash_bits > 0 && super::priority(key) < self.evidence.hash_bits {
                    return;
                }
                if let Some(&a) = self.unique.get(&key) {
                    // Convert even an R2-only match into R1 orientation.
                    self.matches.push(Anchor {
                        forward: (word.forward == a.forward) ^ (mate == 1),
                        ..a
                    });
                }
            });
        }
        let Some(&first) = self.matches.first() else {
            return;
        };
        if self
            .matches
            .iter()
            .any(|a| a.target != first.target || a.forward != first.forward)
        {
            self.evidence.conflicting_fragments += 1;
            return;
        }
        self.matches.sort_unstable_by_key(|a| a.pos);
        self.matches.dedup_by_key(|a| a.pos);
        if self.matches.len() < 2 {
            return;
        }
        self.evidence.coherent_fragments += 1;
        let t = &mut self.targets[first.target as usize];
        t.hits += self.matches.len();
        let mut end_hit = false;
        for a in &self.matches {
            if let Some(end) = t.quarter(a.pos) {
                t.end_hits[end] += 1;
                end_hit = true;
            }
        }
        t.end_fragments += usize::from(end_hit);
        if known_end {
            t.directions[usize::from(!first.forward)] += 1;
        }
    }

    pub fn summarize(mut self, metrics: &mut Metrics, products: Option<&Value>) -> Result<Value> {
        let e = &mut self.evidence;
        let positions = Support {
            scope: "primary_catalog_prefix",
            n: e.retained_positions,
            unit: "sampled_25mer_positions",
            empty: "no_catalog_anchors",
        };
        metrics.insert(
            "repeat_position_fraction",
            positions.fraction(e.within_transcript_repeats),
        );
        metrics.insert(
            "paralog_homeolog_shared_fraction",
            positions.fraction(e.shared_between_transcripts),
        );
        let pairs = Support {
            n: e.ordered_pairs,
            unit: "ordered_anchor_pairs_of_transcripts",
            empty: "no_assessable_transcript_pairs",
            ..positions
        };
        metrics.insert(
            "alternative_splicing_gap_fraction",
            pairs.fraction(e.gap_pairs),
        );

        let mut depth = Vec::new();
        let (mut oriented_ends, mut share, mut skew, mut directional) = (0, 0., 0., 0);
        for t in self.targets {
            if t.unique >= 8 && t.hits > 0 {
                depth.push(t.hits as f64 / t.unique as f64);
            }
            let votes = t.directions.iter().sum::<usize>();
            if votes >= 10 {
                skew += t.directions[0].abs_diff(t.directions[1]) as f64 / votes as f64;
                directional += 1;
            }
            let Some(reverse) = t.orf_reverse else {
                continue;
            };
            e.strand_targets += usize::from(votes > 0);
            e.strand_votes += votes;
            e.sense_votes += t.directions[usize::from(reverse)];
            if t.end_fragments >= 8 && t.end_anchors.iter().all(|&n| n >= 4) {
                let ends = [0, 1].map(|i| t.end_hits[i] as f64 / t.end_anchors[i] as f64);
                share += ends[usize::from(!reverse)] / (ends[0] + ends[1]);
                oriented_ends += 1;
                e.end_fragments += t.end_fragments;
            }
        }
        let targets = Support {
            scope: "raw_fragments_on_primary_catalog_prefix",
            n: depth.len(),
            unit: "positive_depth_transcripts",
            empty: "no_covered_unique_transcripts",
        };
        depth.sort_unstable_by(f64::total_cmp);
        let (lower, upper) = (percentile(&depth, 10), percentile(&depth, 90));
        metrics.insert(
            "expression_depth_p10",
            targets.estimate(lower, "fragments_per_anchor"),
        );
        metrics.insert(
            "expression_depth_p90",
            targets.estimate(upper, "fragments_per_anchor"),
        );
        metrics.insert(
            "expression_dynamic_range",
            if depth.len() >= 2 {
                targets.estimate(upper / lower, "fold_p90_over_p10")
            } else {
                targets.missing("fold_p90_over_p10", "need_two_positive_depth_transcripts")
            },
        );
        let ends = Support {
            n: oriented_ends,
            unit: "oriented_transcripts_with_end_coverage",
            empty: "insufficient_oriented_end_coverage",
            ..targets
        };
        metrics.insert("degradation_3prime_share", ends.mean(share, "fraction"));
        let strand = Support {
            n: e.strand_votes,
            unit: "fragments_on_oriented_transcripts",
            empty: "no_oriented_fragment_votes",
            ..targets
        };
        metrics.insert(
            "strandedness_sense_fraction",
            strand.fraction(e.sense_votes),
        );
        let orientation = Support {
            n: directional,
            unit: "transcripts_with_ten_direction_votes",
            empty: "insufficient_direction_votes",
            ..targets
        };
        metrics.insert("strand_absolute_skew", orientation.mean(skew, "fraction"));

        let mut controls = None;
        if let Some(p) = products {
            let screen = &p["contamination"];
            let transcripts = Support {
                scope: "sample_products_full_catalog",
                unit: "screened_transcripts",
                n: p["transcripts"]
                    .as_u64()
                    .context("missing sample product total")? as usize,
                empty: "no_screened_transcripts",
            };
            let flagged = screen["flagged"]
                .as_u64()
                .context("missing sample screen")?;
            controls = screen["control_21mers"].as_u64();
            metrics.insert(
                "sample_screen_flagged_fraction",
                transcripts.fraction(flagged as usize),
            );
        }
        Ok(json!({
            "max_transcripts": MAX_TRANSCRIPTS, "max_bases": MAX_BASES,
            "max_positions": MAX_ANCHORS, "anchor_bases": K,
            "sample_control_21mers": controls, "counts": e,
        }))
    }
}
