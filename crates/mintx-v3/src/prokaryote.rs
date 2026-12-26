//! Experimental removal of overlapping bacterial walks. A shared graph
//! segment only locates a comparison. Check every base from both ends.
use super::{Extender, Handle, Placement, Reason, Transcript};
use crate::representatives::GeneticCode;
use mintx_kmer::{complement_base, reverse_complement_sequence};
use std::collections::HashMap;

const OVERLAP: usize = 600;
const PLACEMENTS: usize = 64;

// Any uninterrupted coding interval crossing both boundaries would have
// to translate the whole overlap. Check all frames, including the opposite
// strand, without requiring a start, a minimum ORF length or a winning ORF.
fn stops_in_all_frames(overlap: &[u8]) -> bool {
    let mut stops = 0u8;
    for (i, codon) in overlap.windows(3).enumerate() {
        let reverse = [
            complement_base(codon[2]),
            complement_base(codon[1]),
            complement_base(codon[0]),
        ];
        for (bit, triplet) in [(i % 3, codon), (3 + i % 3, reverse.as_slice())] {
            if GeneticCode::Bacterial.translate(triplet) == Some(b'*') {
                stops |= 1 << bit;
            }
        }
        if stops == 63 {
            return true;
        }
    }
    false
}

#[derive(Clone, Copy)]
struct Match {
    id: usize,
    length: usize,
    extends: bool,
}

// Read into the query from either end. The suffix query is already reverse
// complemented. Positions use spelled offsets, including bridge overlaps.
fn prefix(query: &[u8], anchor: Handle, hit: Placement, seq: &[u8], segment_len: usize) -> Match {
    let (length, extends) = if anchor == hit.segment {
        let aligned = &seq[hit.offset..];
        let n = query
            .iter()
            .zip(aligned)
            .take_while(|(a, b)| a == b)
            .count();
        (n, hit.offset > 0)
    } else {
        let end = hit.offset + segment_len;
        let n = query
            .iter()
            .zip(seq[..end].iter().rev())
            .take_while(|(a, b)| **a == complement_base(**b))
            .count();
        (n, end < seq.len())
    };
    Match {
        id: hit.id,
        length,
        extends,
    }
}

fn witnesses(seq: &[u8], left: &[Match], right: &[Match]) -> Option<(Reason, usize, usize)> {
    for m in left.iter().chain(right) {
        if m.length == seq.len() {
            return Some((Reason::Contained, m.id, m.id));
        }
    }
    // For each left match only the longest compatible right match matters.
    // A shorter intersection cannot restore a missing stop.
    for a in left {
        let b = right
            .iter()
            .filter(|b| a.id != b.id && (a.extends || b.extends))
            .max_by_key(|b| b.length);
        if let Some(b) = b {
            let start = seq.len() - b.length;
            if start + OVERLAP <= a.length && stops_in_all_frames(&seq[start..a.length]) {
                return Some((Reason::Incomplete, a.id, b.id));
            }
        }
    }
    None
}

impl Extender<'_> {
    pub(super) fn overlapping_units(
        &self,
        paths: &[Transcript],
        original: usize,
        rejected: &mut [Option<Reason>],
        pinned: &mut [bool],
    ) {
        let mut index = HashMap::<usize, Vec<Placement>>::new();
        let mut order = Vec::new();
        for (id, tx) in paths[..original].iter().enumerate() {
            if rejected[id].is_some()
                || pinned[id]
                || tx.sequence.len() <= OVERLAP
                || tx.path.len() < 2
            {
                continue;
            }
            for &h in [tx.path.first().unwrap(), tx.path.last().unwrap()] {
                index.entry(h.index()).or_default();
            }
            order.push(id);
        }
        for (id, tx) in paths.iter().enumerate() {
            if rejected[id].is_some() {
                continue;
            }
            for (segment, offset) in self.positions(tx) {
                if let Some(hits) = index.get_mut(&segment.index()) {
                    if hits.len() < PLACEMENTS {
                        hits.push(Placement {
                            id,
                            segment,
                            offset,
                        });
                    }
                }
            }
        }
        // Shorter walks can witness either end. Pin the actual witnesses
        // before the next decision, including those of the whole-walk pass.
        order.sort_unstable_by_key(|&id| (paths[id].sequence.len(), id));
        for id in order {
            if pinned[id] {
                continue;
            }
            let tx = &paths[id];
            let matches = |query: &[u8], anchor: Handle| {
                let len = self.graph.segment(anchor).len();
                index[&anchor.index()]
                    .iter()
                    .filter(|hit| hit.id != id && rejected[hit.id].is_none())
                    .map(|&hit| prefix(query, anchor, hit, &paths[hit.id].sequence, len))
                    .filter(|m| m.length >= OVERLAP)
                    .collect::<Vec<_>>()
            };
            let left = matches(&tx.sequence, tx.path[0]);
            let right = matches(
                &reverse_complement_sequence(&tx.sequence),
                tx.path.last().unwrap().rev(),
            );
            if let Some((reason, a, b)) = witnesses(&tx.sequence, &left, &right) {
                rejected[id] = Some(reason);
                pinned[a] = true;
                pinned[b] = true;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn end(id: usize, length: usize, extends: bool) -> Match {
        Match {
            id,
            length,
            extends,
        }
    }

    fn overlap() -> Vec<u8> {
        // TAA on all three frames, then TAA on all three reverse frames.
        b"TAAGTAAGTAATTACTTACTTA"
            .iter()
            .copied()
            .chain(std::iter::repeat(b'C'))
            .take(OVERLAP)
            .collect()
    }

    #[test]
    fn checks_every_base_from_either_orientation() {
        let anchor = Handle::new(0);
        let query = b"ACGGCTTTG";
        let seq = b"CCAACGGCTTTA";
        let hit = Placement {
            id: 2,
            segment: anchor,
            offset: 3,
        };
        let m = prefix(query, anchor, hit, seq, 4);
        assert_eq!((m.length, m.extends), (8, true));
        let rev = Placement {
            id: 2,
            segment: anchor.rev(),
            offset: seq.len() - 3 - 4,
        };
        let m = prefix(query, anchor, rev, &reverse_complement_sequence(seq), 4);
        assert_eq!((m.length, m.extends), (8, true));
        let m = prefix(query, anchor, Placement { offset: 0, ..hit }, query, 4);
        assert_eq!((m.length, m.extends), (9, false));
    }

    #[test]
    fn protects_a_coding_region_crossing_the_overlap_in_any_frame() {
        let all = overlap();
        assert!(stops_in_all_frames(&all));
        for i in [0, 4, 8, 11, 15, 19] {
            let mut missing = all.clone();
            missing[i..i + 3].fill(b'C');
            assert!(!stops_in_all_frames(&missing));
            assert!(!stops_in_all_frames(&reverse_complement_sequence(&missing)));
        }
    }

    #[test]
    fn separate_extensions_must_preserve_the_entire_coding_context() {
        let mut seq = [
            b"ATG".to_vec(),
            b"GCT".repeat(49),
            overlap(),
            b"GCT".repeat(50),
        ]
        .concat();
        let left = [end(1, 750, true)];
        let right = [end(2, 750, false)];
        assert!(matches!(
            witnesses(&seq, &left, &right),
            Some((Reason::Incomplete, 1, 2))
        ));
        assert!(witnesses(&seq, &left, &[end(2, 749, true)]).is_none());
        assert!(witnesses(&seq, &left, &[end(1, 750, true)]).is_none());
        assert!(witnesses(&seq, &[end(1, 750, false)], &right).is_none());
        seq[150..750].fill(b'G');
        assert!(witnesses(&seq, &left, &right).is_none());
        assert!(matches!(
            witnesses(&seq, &[], &[end(3, 900, false)]),
            Some((Reason::Contained, 3, 3))
        ));
    }

    #[test]
    fn uses_only_retained_witnesses_and_never_removes_a_rescue() {
        use crate::compact::Compact;
        use crate::filters::Audit;
        use crate::graph::Builder;
        use crate::paths::{bridges::Bridges, Support};

        let mut state = 901u64;
        let mut dna = |len| {
            (0..len)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    b"ACGT"[(state >> 62) as usize]
                })
                .collect::<Vec<_>>()
        };
        let left = dna(450);
        let common = dna(1500);
        let right = dna(400);
        let mut builder = Builder::new(25);
        for read in [
            [dna(250), left.clone(), common.clone(), right.clone()].concat(),
            [dna(250), left, common.clone(), dna(350)].concat(),
            [dna(450), common, right].concat(),
        ] {
            builder.add_read(&read).unwrap();
            builder.fragments.finish_fragment();
        }
        let (graph, fragments) = builder.finish();
        let (g, _, _) = Compact::build(graph, fragments.tails);
        let n = g.segments.len();
        let incoming = |h: Handle| g.outgoing(g.end(h.rev()));
        let mid = (0..n).map(Handle::new).max_by_key(|&h| g.span(h)).unwrap();
        let mid = [mid, mid.rev()]
            .into_iter()
            .find(|&h| incoming(h).iter().any(|a| incoming(a.rev()).len() == 2))
            .unwrap();
        let a = incoming(mid)
            .iter()
            .map(|h| h.rev())
            .find(|&h| incoming(h).len() == 2)
            .unwrap();
        let prior = incoming(a)[0].rev();
        let other = incoming(mid)
            .iter()
            .map(|h| h.rev())
            .find(|&h| h != a)
            .unwrap();
        let [b, c] = *g.outgoing(g.end(mid)) else {
            panic!()
        };
        let mut audit = Audit::default();
        let mut walker = Extender {
            graph: &g,
            audit: &mut audit,
            support: Support::default(),
            bridges: Bridges::default(),
            on_path: vec![false; n],
            path: Vec::new(),
        };
        let mut make = |path: &[Handle]| {
            walker.path = path.to_vec();
            let (sequence, mass, bridges) = walker.spell();
            Transcript {
                sequence,
                mass,
                bridges,
                path: path.to_vec(),
            }
        };
        let paths = [
            make(&[a, mid, b]),
            make(&[c.rev(), mid.rev(), a.rev(), prior.rev()]),
            make(&[other, mid, b]),
        ];
        let mut pinned = [false; 3];
        let mut rejected = [None; 3];
        walker.overlapping_units(&paths, 1, &mut rejected, &mut pinned);
        assert!(matches!(rejected, [Some(Reason::Incomplete), None, None]));
        assert_eq!(pinned, [false, true, true]);
        for (original, protected, gone) in [
            (0, false, None),
            (1, true, None),
            (1, false, Some(Reason::WeakVariant)),
        ] {
            let mut rejected = [None, gone, None];
            walker.overlapping_units(
                &paths,
                original,
                &mut rejected,
                &mut [protected, false, false],
            );
            assert!(rejected[0].is_none());
        }
    }
}
