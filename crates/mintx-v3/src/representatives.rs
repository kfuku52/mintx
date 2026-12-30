//! Optional selection of full-length output records, independent of path inference.

use std::borrow::Cow;
use std::cmp::Reverse;
use std::collections::HashMap;

use mintx_kmer::reverse_complement_sequence;

use crate::{compact::Compact, graph::Handle, paths::Transcript};

mod mapped;
mod phase;
pub use crate::genetic_code::GeneticCode;
pub use mapped::{from_gene_map, from_gene_map_with_code, from_gene_map_with_starts, MappedStats};

/// Selection policy applied to the final graph paths before marker assessment.
#[derive(Clone, Copy, Debug)]
pub struct Policy {
    pub grouping: Grouping,
    pub code: GeneticCode,
    /// Use local fragment links to resolve otherwise comparable paths.
    pub phase: bool,
}

/// How graph paths are grouped before choosing representative transcripts.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Grouping {
    /// Group by shared segment span in one relative orientation.
    #[default]
    Standard,
    /// Protect supported coding paths with different branches or segment order.
    Distinct,
}

impl Grouping {
    /// Check that graph-based phase selection is available for this assembly.
    pub fn validate_phase(
        self,
        organism: crate::Organism,
        long: bool,
        enabled: bool,
    ) -> anyhow::Result<()> {
        anyhow::ensure!(
            enabled,
            "--representative-selection phase requires enabled representatives"
        );
        anyhow::ensure!(
            !long && organism == crate::Organism::Eukaryote,
            "--representative-selection phase requires eukaryotic short reads only"
        );
        anyhow::ensure!(
            self == Grouping::Standard,
            "--representative-selection phase requires standard grouping"
        );
        Ok(())
    }
}

impl std::str::FromStr for Grouping {
    type Err = &'static str;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "standard" => Ok(Self::Standard),
            "distinct" => Ok(Self::Distinct),
            _ => Err("expected standard or distinct"),
        }
    }
}

/// The standard-code default is ATG-only for compatibility with earlier rankings.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OrfStarts {
    Atg,
    Table,
}

impl std::str::FromStr for OrfStarts {
    type Err = &'static str;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "atg" => Ok(Self::Atg),
            "table" => Ok(Self::Table),
            _ => Err("expected atg or table"),
        }
    }
}

impl GeneticCode {
    pub fn default_starts(self) -> OrfStarts {
        if self == Self::Standard {
            OrfStarts::Atg
        } else {
            OrfStarts::Table
        }
    }
}

#[derive(Clone, Copy)]
struct Rules {
    code: GeneticCode,
    starts: OrfStarts,
}

impl From<GeneticCode> for Rules {
    fn from(code: GeneticCode) -> Self {
        Self {
            code,
            starts: code.default_starts(),
        }
    }
}

const MIN_AA: usize = 100;
const MIN_NT: usize = (MIN_AA + 1) * 3;

/// Include the stop codon. Ties prefer the earliest start in this orientation.
fn longest_range(seq: &[u8], rules: Rules) -> std::ops::Range<usize> {
    let table = rules.code.table();
    let atg = crate::genetic_code::index(b"ATG").unwrap();
    let mut best = 0..0;
    for frame in 0..3 {
        let mut start = None;
        for i in (frame..seq.len().saturating_sub(2)).step_by(3) {
            let codon = &seq[i..i + 3];
            let Some(idx) = crate::genetic_code::index(codon) else {
                start = None;
                continue;
            };
            match table.signals[idx] {
                b'M' if start.is_none() && (rules.starts == OrfStarts::Table || idx == atg) => {
                    start = Some(i);
                }
                b'*' => {
                    if let Some(begin) = start {
                        let candidate = begin..i + 3;
                        if candidate.len() >= MIN_NT
                            && (candidate.len(), Reverse(begin)) > (best.len(), Reverse(best.start))
                        {
                            best = candidate;
                        }
                    }
                    // A dual-use codon is a possible end and may also be
                    // internal to a longer ORF. Only a definite stop resets.
                    if table.amino[idx] == b'*' {
                        start = None;
                    }
                }
                _ => {}
            }
        }
    }
    best
}

fn longest(seq: &[u8], rules: Rules) -> &[u8] {
    &seq[longest_range(seq, rules)]
}

/// Longest complete representative CDS, including the stop. Coordinates
/// are zero-based, half-open on the input sequence. A strand tie follows
/// the same forward preference as the representative protein export.
pub struct CompleteOrf {
    pub interval: std::ops::Range<usize>,
    pub reverse: bool,
    pub strand_tie: bool,
}

pub fn complete_orf(seq: &[u8], code: GeneticCode, starts: OrfStarts) -> Option<CompleteOrf> {
    let rules = Rules { code, starts };
    let fwd = longest_range(seq, rules);
    let rev = longest_range(&reverse_complement_sequence(seq), rules);
    let reverse = rev.len() > fwd.len();
    let strand_tie = rev.len() == fwd.len();
    let interval = if reverse {
        seq.len() - rev.end..seq.len() - rev.start
    } else {
        fwd
    };
    (!interval.is_empty()).then_some(CompleteOrf {
        interval,
        reverse,
        strand_tie,
    })
}

/// Strand and translated interval in input coordinates, excluding the stop.
/// A tie across strands cannot establish a common reading frame.
pub(crate) fn translated_span(
    seq: &[u8],
    code: GeneticCode,
    starts: OrfStarts,
) -> Option<(bool, std::ops::Range<usize>)> {
    let orf = complete_orf(seq, code, starts)?;
    let mut span = orf.interval;
    if orf.reverse {
        span.start += 3;
    } else {
        span.end -= 3;
    }
    (!orf.strand_tie).then_some((orf.reverse, span))
}

#[derive(Clone, Copy, PartialEq)]
enum Strand {
    Forward,
    Reverse,
    Both,
}

fn cds(seq: &[u8], strand: Strand, rules: Rules) -> Cow<'_, [u8]> {
    if seq.len() < MIN_NT {
        return Cow::Borrowed(&[]);
    }
    let forward = if strand == Strand::Reverse {
        &[]
    } else {
        longest(seq, rules)
    };
    if strand != Strand::Forward {
        let rc = reverse_complement_sequence(seq);
        let reverse = longest(&rc, rules);
        if reverse.len() > forward.len() {
            return Cow::Owned(reverse.to_vec());
        }
    }
    Cow::Borrowed(forward)
}

pub const MAP_HEADER: &str = "transcript\trepresentative\tlength\torf_aa";

/// A row of the representative map, indexed in catalog order.
pub struct Choice {
    /// Zero-based index of this group's selected transcript.
    pub representative: usize,
    pub orf_aa: usize,
}

pub(crate) fn orf_aa(sequence: &[u8], code: GeneticCode, starts: OrfStarts) -> usize {
    (cds(sequence, Strand::Both, Rules { code, starts }).len() / 3).saturating_sub(1)
}

/// Translate the same complete CDS used for map lengths, including strand ties.
pub(crate) fn protein(sequence: &[u8], code: GeneticCode, starts: OrfStarts) -> String {
    let coding = cds(sequence, Strand::Both, Rules { code, starts });
    if coding.is_empty() {
        return String::new();
    }
    // Alternative initiators encode M. Only the final stop is omitted.
    let mut aa = String::with_capacity(coding.len() / 3 - 1);
    aa.push('M');
    for codon in coding[3..coding.len() - 3].as_chunks::<3>().0 {
        aa.push(code.translate(codon).unwrap() as char);
    }
    aa
}

pub(crate) fn select(
    g: &Compact,
    tx: &[Transcript],
    code: GeneticCode,
    starts: OrfStarts,
    grouping: Grouping,
    length_first: bool,
    phase_links: Option<&crate::paths::Links>,
) -> Vec<Choice> {
    group(
        tx,
        g.k,
        Rules { code, starts },
        grouping,
        length_first,
        phase_links.map(|links| (g, links)),
        |id| g.span(id),
    )
}

// A segment shared by many paths is weak evidence for one locus. Excluding
// these also bounds the work of looking up candidates at repeat hubs.
const MAX_PATHS: usize = 64;

// Only compare paths that passed the shared-span thresholds. Each must share
// at least a quarter of its span through segments on at most MAX_PATHS paths.
fn distinct_branches(
    a: &Transcript,
    b: &Transcript,
    reversed: bool,
    k: usize,
    paths: &HashMap<usize, usize>,
    span: &impl Fn(Handle) -> usize,
) -> bool {
    // Missing overlap can also mean a hub, a repeat or a bridge. Count
    // independent bases directly, ignoring ambiguous segments on either path.
    let mut visits = HashMap::<usize, [usize; 2]>::with_capacity(a.path.len() + b.path.len());
    for (side, tx) in [a, b].iter().enumerate() {
        for id in &tx.path {
            if paths[&id.index()] <= MAX_PATHS {
                visits.entry(id.index()).or_default()[side] += 1;
            }
        }
    }
    let mut unique = [0; 2];
    for (&id, &counts) in &visits {
        match counts {
            [1, 0] => unique[0] += span(Handle::new(id)),
            [0, 1] => unique[1] += span(Handle::new(id)),
            _ => {}
        }
    }
    let substantial = |n: usize, tx: &Transcript| n >= 2 * k && n >= tx.sequence.len().div_ceil(10);
    if substantial(unique[0], a) && substantial(unique[1], b) {
        return true;
    }

    // Compare only unambiguous anchors in path order, using the relative
    // strand of the overlap that would otherwise join the two transcripts.
    let anchor = |id: &usize| visits.get(id) == Some(&[1, 1]);
    let left = a.path.iter().map(|h| h.index()).filter(anchor);
    let right = b.path.iter().map(|h| h.index()).filter(anchor);
    if reversed {
        !left.eq(right.rev())
    } else {
        !left.eq(right)
    }
}

fn overlaps(shared: usize, a: usize, b: usize) -> bool {
    shared >= a.min(b).div_ceil(2) && shared >= a.max(b).div_ceil(4)
}

fn group(
    tx: &[Transcript],
    k: usize,
    rules: Rules,
    grouping: Grouping,
    length_first: bool,
    phase_links: Option<(&Compact, &crate::paths::Links)>,
    span: impl Fn(Handle) -> usize,
) -> Vec<Choice> {
    let mut choices: Vec<_> = tx
        .iter()
        .enumerate()
        .map(|(i, t)| Choice {
            representative: i,
            orf_aa: orf_aa(&t.sequence, rules.code, rules.starts),
        })
        .collect();
    let length = |i: usize| tx[i].sequence.len() - k;
    let mut order: Vec<_> = (0..tx.len()).collect();
    // Compare ratios by cross multiplication to keep ties reproducible.
    order.sort_by(|&a, &b| {
        let aa = choices[a].orf_aa;
        let longer = length(b).cmp(&length(a));
        // One complete ORF can be internal to a polycistronic walk.
        // Ranking that ORF alone can discard the other coding regions.
        if length_first && !longer.is_eq() {
            return longer;
        }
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
    let unique_segments = |i: usize, segments: &mut Vec<Handle>| {
        segments.clear();
        segments.extend_from_slice(&tx[i].path);
        segments.sort_unstable();
        segments.dedup_by_key(|id| id.index());
    };
    for &i in &order {
        unique_segments(i, &mut segments);
        for id in &segments {
            *paths.entry(id.index()).or_default() += 1;
        }
    }

    // Only representatives enter this index. Never merge two groups via
    // a third transcript that overlaps each at a different end.
    let mut index = HashMap::<usize, Vec<(usize, usize)>>::new();
    let mut shared = HashMap::<(usize, usize), usize>::new();
    for (rank, &i) in order.iter().enumerate() {
        unique_segments(i, &mut segments);
        segments.retain(|id| paths[&id.index()] <= MAX_PATHS);
        shared.clear();
        for &id in &segments {
            if let Some(hits) = index.get(&id.index()) {
                for &(other, strand) in hits {
                    *shared.entry((other, strand ^ id.strand())).or_default() += span(id);
                }
            }
        }
        // Require a complete ORF and at least two observations per graph
        // base on average on both paths before protecting a branch.
        let supported = |i: usize| choices[i].orf_aa > 0 && tx[i].mass / 2 >= length(i) as u64;
        let best = shared
            .iter()
            .filter_map(|(&(other, strand), &n)| {
                let j = order[other];
                let (a, b) = (length(i), length(j));
                if !overlaps(n, a, b) {
                    return None;
                }
                if grouping == Grouping::Distinct
                    && supported(i)
                    && supported(j)
                    && distinct_branches(&tx[i], &tx[j], strand != 0, k, &paths, &span)
                {
                    return None;
                }
                Some((n, Reverse(other)))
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
    if let Some((graph, links)) = phase_links {
        drop(index);
        phase::rerank(graph, links, tx, &mut choices, &paths);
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
            assert!(cds(s, Strand::Both, GeneticCode::Standard.into()).is_empty());
            assert_eq!(
                cds(s, Strand::Both, GeneticCode::Ciliate.into()).as_ref(),
                seq
            );
        }
        let mut tx = tx(&[0, 1]);
        tx.sequence = seq;
        let rules = GeneticCode::Ciliate.into();
        let choices = group(&[tx], 25, rules, Grouping::Standard, false, None, |_| 100);
        assert_eq!(choices[0].orf_aa, 100);
    }

    #[test]
    fn dual_stops_can_end_a_complete_orf_or_extend_it_to_a_later_stop() {
        for (code, stop) in [("27", "TGA"), ("28", "TAG"), ("31", "TAA")] {
            let rules = Rules::from(code.parse::<GeneticCode>().unwrap());
            let orf = format!("ATG{}{stop}GCT{stop}", "GCT".repeat(99));
            assert_eq!(longest(orf.as_bytes(), rules), orf.as_bytes());
            assert_eq!(
                longest(&orf.as_bytes()[..306], rules),
                &orf.as_bytes()[..303]
            );
            let rc = reverse_complement_sequence(orf.as_bytes());
            assert_eq!(cds(&rc, Strand::Reverse, rules).as_ref(), orf.as_bytes());
            assert_eq!(
                longest(orf.as_bytes(), GeneticCode::Standard.into()),
                &orf.as_bytes()[..303]
            );
        }
    }

    #[test]
    fn graph_ranking_honors_mitochondrial_and_noncanonical_stops() {
        for (id, stop) in [("2", "AGA"), ("22", "TCA"), ("23", "TTA"), ("33", "TAG")] {
            let mut t = tx(&[0, 1]);
            t.sequence = format!("ATG{}{stop}", "GCT".repeat(99)).into_bytes();
            let rules = Rules::from(id.parse::<GeneticCode>().unwrap());
            assert_eq!(
                group(&[t], 25, rules, Grouping::Standard, false, None, |_| 100)[0].orf_aa,
                100
            );
        }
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
                cds(&seq, Strand::Both, GeneticCode::Standard.into()).as_ref(),
                gene
            );
            assert_eq!(
                cds(&rc, Strand::Both, GeneticCode::Standard.into()).as_ref(),
                gene
            );
            assert_eq!(
                cds(&rc, Strand::Reverse, GeneticCode::Standard.into()).as_ref(),
                gene
            );
            assert!(cds(&rc, Strand::Forward, GeneticCode::Standard.into()).is_empty());
        }
        assert!(longest(&coding(99), GeneticCode::Standard.into()).is_empty());
        assert!(longest(&gene[..gene.len() - 1], GeneticCode::Standard.into()).is_empty());
        let mut ambiguous = gene.clone();
        ambiguous[60] = b'N';
        assert!(longest(&ambiguous, GeneticCode::Standard.into()).is_empty());
        let tandem = [gene.as_slice(), &coding(113)].concat();
        assert_eq!(longest(&tandem, GeneticCode::Standard.into()), coding(113));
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
        grouped(tx, Grouping::Standard)
    }

    fn grouped(tx: &[Transcript], grouping: Grouping) -> Vec<usize> {
        group(
            tx,
            25,
            GeneticCode::Standard.into(),
            grouping,
            false,
            None,
            |_| 100,
        )
        .iter()
        .map(|c| c.representative)
        .collect()
    }

    fn coding_path(path: &[usize]) -> Transcript {
        let mut t = tx(path);
        t.sequence[..303].copy_from_slice(&coding(100));
        t.mass = 3 * (t.sequence.len() - 25) as u64;
        t
    }

    #[test]
    fn distinct_requires_supported_coding_branches_on_both_paths() {
        let mut paths = [
            coding_path(&[0, 1, 2, 3]),
            coding_path(&[0, 4, 2, 3]),
            coding_path(&[4, 2, 3]),
        ];
        assert_eq!(reps(&paths), [0, 0, 0]);
        // The contained third path maps directly to the second representative.
        assert_eq!(grouped(&paths, Grouping::Distinct), [0, 1, 1]);
        paths[1].mass = 2 * (paths[1].sequence.len() - 25) as u64 - 1;
        assert_eq!(grouped(&paths[..2], Grouping::Distinct), [0, 0]);
        paths[1].mass = paths[0].mass;
        paths[1].sequence.fill(b'C');
        assert_eq!(grouped(&paths[..2], Grouping::Distinct), [0, 0]);
    }

    #[test]
    fn distinct_compares_single_copy_segments_in_relative_orientation() {
        let reverse = |mut t: Transcript| {
            t.path = t.path.iter().rev().map(|h| h.rev()).collect();
            t.sequence = reverse_complement_sequence(&t.sequence);
            t
        };
        let paths = [
            coding_path(&[0, 1, 2, 3]),
            coding_path(&[0, 2, 1, 3]),
            reverse(coding_path(&[0, 1, 2, 3])),
            reverse(coding_path(&[0, 2, 1, 3])),
        ];
        assert_eq!(reps(&paths), [0, 0, 0, 0]);
        assert_eq!(grouped(&paths, Grouping::Distinct), [0, 1, 0, 1]);
        let repeats = [coding_path(&[0, 1, 2, 1, 3]), coding_path(&[0, 2, 1, 3])];
        assert_eq!(grouped(&repeats, Grouping::Distinct), [0, 0]);
    }

    #[test]
    fn distinct_ignores_hubs_for_overlap_and_independent_bases() {
        // The hub alone cannot nominate a representative. It also cannot
        // supply the missing third of the span as evidence for a split.
        let mut paths: Vec<_> = (0..=MAX_PATHS)
            .map(|i| coding_path(&[0, 2 * i + 1, 2 * i + 2]))
            .collect();
        paths.push(coding_path(&[0, 1, 2]));
        let rules = GeneticCode::Standard.into();
        let choices = group(&paths, 25, rules, Grouping::Distinct, false, None, |id| {
            assert_ne!(
                id.index(),
                0,
                "hub should be excluded before pair comparisons"
            );
            100
        });
        assert_eq!(choices.last().unwrap().representative, 0);
    }

    #[test]
    fn distinct_keeps_containment_and_minor_end_changes_together() {
        let paths = [coding_path(&[0, 1, 2]), coding_path(&[0, 1, 2, 3, 4])];
        assert_eq!(grouped(&paths, Grouping::Distinct), [1, 1]);
        for (common, end, expected) in [(300, 49, 0), (300, 50, 1), (600, 50, 0)] {
            let mut paths = [coding_path(&[0, 1, 2]), coding_path(&[0, 1, 3])];
            for t in &mut paths {
                t.sequence.resize(25 + common + end, b'C');
                t.mass = 2 * (common + end) as u64;
            }
            let choices = group(
                &paths,
                25,
                GeneticCode::Standard.into(),
                Grouping::Distinct,
                false,
                None,
                |h| {
                    if h.index() < 2 {
                        common / 2
                    } else {
                        end
                    }
                },
            );
            assert_eq!(choices[1].representative, expected);
        }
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
        let choices = group(
            &paths,
            25,
            GeneticCode::Standard.into(),
            Grouping::Standard,
            true,
            None,
            |_| 100,
        );
        assert_eq!(choices[1].representative, 0);
        assert_eq!(choices[1].orf_aa, 100);
        paths[0].sequence[..306].copy_from_slice(&coding(101));
        assert_eq!(reps(&paths), [0, 0]);
    }
}
