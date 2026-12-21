//! Optional selection of full-length output records, independent of path inference.

use std::borrow::Cow;
use std::cmp::Reverse;
use std::collections::HashMap;

use mintx_kmer::reverse_complement_sequence;

use crate::{compact::Compact, graph::Handle, paths::Transcript};

mod mapped;
pub use mapped::{from_gene_map, from_gene_map_with_code, MappedStats};

/// Nuclear stop codons for representative ranking. Starts remain ATG.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum GeneticCode {
    #[default]
    Standard,
    Ciliate,
}

impl std::str::FromStr for GeneticCode {
    type Err = &'static str;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "1" => Ok(Self::Standard),
            "6" => Ok(Self::Ciliate),
            _ => Err("expected genetic code 1 or 6"),
        }
    }
}

impl GeneticCode {
    pub fn number(self) -> u8 {
        match self {
            Self::Standard => 1,
            Self::Ciliate => 6,
        }
    }

    fn stop(self, codon: &[u8]) -> bool {
        codon == b"TGA" || (self == Self::Standard && matches!(codon, b"TAA" | b"TAG"))
    }
}

const MIN_AA: usize = 100;
const MIN_NT: usize = (MIN_AA + 1) * 3;

/// Include the stop codon. Ties prefer the earliest start in this orientation.
fn longest(seq: &[u8], code: GeneticCode) -> &[u8] {
    let mut best = 0..0;
    for frame in 0..3 {
        let mut start = None;
        for i in (frame..seq.len().saturating_sub(2)).step_by(3) {
            match &seq[i..i + 3] {
                b"ATG" if start.is_none() => start = Some(i),
                codon if code.stop(codon) => {
                    if let Some(begin) = start.take() {
                        let candidate = begin..i + 3;
                        if candidate.len() >= MIN_NT
                            && (candidate.len(), Reverse(begin)) > (best.len(), Reverse(best.start))
                        {
                            best = candidate;
                        }
                    }
                }
                codon if !codon.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')) => {
                    start = None;
                }
                _ => {}
            }
        }
    }
    &seq[best]
}

#[derive(Clone, Copy, PartialEq)]
enum Strand {
    Forward,
    Reverse,
    Both,
}

fn cds(seq: &[u8], strand: Strand, code: GeneticCode) -> Cow<'_, [u8]> {
    if seq.len() < MIN_NT {
        return Cow::Borrowed(&[]);
    }
    let forward = if strand == Strand::Reverse {
        &[]
    } else {
        longest(seq, code)
    };
    if strand != Strand::Forward {
        let rc = reverse_complement_sequence(seq);
        let reverse = longest(&rc, code);
        if reverse.len() > forward.len() {
            return Cow::Owned(reverse.to_vec());
        }
    }
    Cow::Borrowed(forward)
}

pub(crate) struct Choice {
    pub representative: usize,
    pub orf_aa: usize,
}

pub(crate) fn select(g: &Compact, tx: &[Transcript], code: GeneticCode) -> Vec<Choice> {
    group(tx, g.k, code, |id| g.span(id))
}

// A segment shared by many paths is weak evidence for one locus. Excluding
// these also bounds the work of looking up candidates at repeat hubs.
const MAX_PATHS: usize = 64;

fn group(
    tx: &[Transcript],
    k: usize,
    code: GeneticCode,
    span: impl Fn(Handle) -> usize,
) -> Vec<Choice> {
    let mut choices: Vec<_> = tx
        .iter()
        .enumerate()
        .map(|(i, t)| Choice {
            representative: i,
            orf_aa: (cds(&t.sequence, Strand::Both, code).len() / 3).saturating_sub(1),
        })
        .collect();
    let length = |i: usize| tx[i].sequence.len() - k;
    let mut order: Vec<_> = (0..tx.len()).collect();
    // Compare ratios by cross multiplication to keep ties reproducible.
    order.sort_by(|&a, &b| {
        let aa = choices[a].orf_aa;
        let longer = length(b).cmp(&length(a));
        let deeper =
            (tx[b].mass as u128 * length(a) as u128).cmp(&(tx[a].mass as u128 * length(b) as u128));
        choices[b].orf_aa.cmp(&aa).then(if aa == 0 {
            longer.then(deeper)
        } else {
            deeper.then(longer)
        })
    });

    let mut paths = HashMap::<usize, usize>::new();
    let mut segments = Vec::new();
    let distinct = |i: usize, segments: &mut Vec<Handle>| {
        segments.clear();
        segments.extend_from_slice(&tx[i].path);
        segments.sort_unstable();
        segments.dedup_by_key(|id| id.index());
    };
    for &i in &order {
        distinct(i, &mut segments);
        for id in &segments {
            *paths.entry(id.index()).or_default() += 1;
        }
    }

    // Only representatives enter this index. Never merge two groups via
    // a third transcript that overlaps each at a different end.
    let mut index = HashMap::<usize, Vec<(usize, usize)>>::new();
    let mut shared = HashMap::<(usize, usize), usize>::new();
    for (rank, &i) in order.iter().enumerate() {
        distinct(i, &mut segments);
        segments.retain(|id| paths[&id.index()] <= MAX_PATHS);
        shared.clear();
        for &id in &segments {
            if let Some(hits) = index.get(&id.index()) {
                for &(other, strand) in hits {
                    *shared.entry((other, strand ^ id.strand())).or_default() += span(id);
                }
            }
        }
        let best = shared
            .iter()
            .filter_map(|(&(other, _), &n)| {
                let (a, b) = (length(i), length(order[other]));
                (n >= a.min(b).div_ceil(2) && n >= a.max(b).div_ceil(4))
                    .then_some((n, Reverse(other)))
            })
            .max();
        if let Some((_, Reverse(other))) = best {
            choices[i].representative = order[other];
        } else {
            for id in &segments {
                index
                    .entry(id.index())
                    .or_default()
                    .push((rank, id.strand()));
            }
        }
    }
    choices
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ciliate_code_reads_through_both_glutamine_codons_on_either_strand() {
        let seq = [b"ATGTAATAG".to_vec(), b"GCT".repeat(97), b"TGA".to_vec()].concat();
        let rc = reverse_complement_sequence(&seq);
        for s in [&seq, &rc] {
            assert!(cds(s, Strand::Both, GeneticCode::Standard).is_empty());
            assert_eq!(cds(s, Strand::Both, GeneticCode::Ciliate).as_ref(), seq);
        }
        let mut tx = tx(&[0, 1]);
        tx.sequence = seq;
        assert_eq!(
            group(&[tx], 25, GeneticCode::Ciliate, |_| 100)[0].orf_aa,
            100
        );
    }

    fn coding(aa: usize) -> Vec<u8> {
        [b"ATG".to_vec(), b"GCT".repeat(aa - 1), b"TAG".to_vec()].concat()
    }

    #[test]
    fn complete_orfs_use_both_orientations_and_do_not_span_ambiguity() {
        let gene = coding(100);
        for offset in 0..3 {
            let seq = [vec![b'C'; offset], gene.clone(), b"GG".to_vec()].concat();
            let rc = reverse_complement_sequence(&seq);
            assert_eq!(
                cds(&seq, Strand::Both, GeneticCode::Standard).as_ref(),
                gene
            );
            assert_eq!(cds(&rc, Strand::Both, GeneticCode::Standard).as_ref(), gene);
            assert_eq!(
                cds(&rc, Strand::Reverse, GeneticCode::Standard).as_ref(),
                gene
            );
            assert!(cds(&rc, Strand::Forward, GeneticCode::Standard).is_empty());
        }
        assert!(longest(&coding(99), GeneticCode::Standard).is_empty());
        assert!(longest(&gene[..gene.len() - 1], GeneticCode::Standard).is_empty());
        let mut ambiguous = gene.clone();
        ambiguous[60] = b'N';
        assert!(longest(&ambiguous, GeneticCode::Standard).is_empty());
        let tandem = [gene.as_slice(), &coding(113)].concat();
        assert_eq!(longest(&tandem, GeneticCode::Standard), coding(113));
    }

    fn tx(path: &[usize]) -> Transcript {
        Transcript {
            path: path.iter().copied().map(Handle::new).collect(),
            sequence: vec![b'C'; 25 + path.len() * 100],
            mass: 100,
            bridges: 0,
        }
    }

    fn reps(tx: &[Transcript]) -> Vec<usize> {
        group(tx, 25, GeneticCode::Standard, |_| 100)
            .iter()
            .map(|c| c.representative)
            .collect()
    }

    #[test]
    fn group_by_direct_overlap_in_one_relative_orientation() {
        let mut reversed = tx(&[3, 2, 1, 0]);
        reversed.path = reversed.path.iter().map(|h| h.rev()).collect();
        let mut mixed = tx(&[0, 1, 6, 7]);
        mixed.path[0] = mixed.path[0].rev();
        // The middle path shares half with either neighbor. It cannot
        // pull the rightmost path into the group of the leftmost.
        let paths = [
            tx(&[0, 1, 2, 3]),
            tx(&[2, 3, 4, 5]),
            tx(&[4, 5, 8, 9]),
            reversed,
            mixed,
        ];
        assert_eq!(reps(&paths), [0, 0, 2, 0, 4]);
        assert_eq!(reps(&[tx(&[1, 2, 3, 4, 5]), tx(&[1])]), [0, 1]);
        assert_eq!(reps(&[tx(&[1, 2, 3, 4]), tx(&[1, 1, 6, 7])]), [0, 1]);
        let hub: Vec<_> = (1..=MAX_PATHS + 1).map(|i| tx(&[0, i])).collect();
        assert_eq!(reps(&hub), (0..hub.len()).collect::<Vec<_>>());
    }

    #[test]
    fn rank_by_coding_length_then_depth_and_fall_back_to_length() {
        let mut paths = [tx(&[0, 1, 2, 3, 4]), tx(&[0, 1, 2, 5])];
        paths[1].mass = 500;
        assert_eq!(reps(&paths), [0, 0]);
        paths[0].sequence[..303].copy_from_slice(&coding(100));
        paths[1].sequence[..303].copy_from_slice(&coding(100));
        assert_eq!(reps(&paths), [1, 1]);
        paths[0].sequence[..306].copy_from_slice(&coding(101));
        assert_eq!(reps(&paths), [0, 0]);
    }
}
