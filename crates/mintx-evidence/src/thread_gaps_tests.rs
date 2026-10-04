use super::*;
use mintx_cdbg::{spectrum_from_counts, BidirectedGraph, GraphOptions, PackedUnitigStore};
use mintx_kmer::reverse_complement_sequence;

struct FixtureGraph {
    store: PackedUnitigStore,
    successors: Vec<Vec<OrientedUnitig>>,
}

impl ExactGapGraph for FixtureGraph {
    fn unitig_len(&self, unitig: OrientedUnitig) -> usize {
        self.store.unitigs[unitig.id].len
    }
    fn next_unitigs(&self, unitig: OrientedUnitig) -> &[OrientedUnitig] {
        &self.successors[unitig.id * 2 + usize::from(!unitig.forward)]
    }
    fn unitig_range(
        &self,
        unitig: OrientedUnitig,
        range: std::ops::Range<usize>,
    ) -> Option<Vec<u8>> {
        self.store
            .sequence_range(unitig.id, unitig.forward, range)
            .ok()
    }
}

fn fixture_graph(sequences: &[Vec<u8>], links: &[(usize, usize)], k: usize) -> FixtureGraph {
    let mut store = PackedUnitigStore::default();
    for sequence in sequences {
        store
            .push(sequence, 0, 0, 3.0, 30.0, sequence.len() - k + 1)
            .unwrap();
    }
    let mut graph = FixtureGraph {
        store,
        successors: vec![Vec::new(); sequences.len() * 2],
    };
    for &(a, b) in links {
        let from = OrientedUnitig {
            id: a,
            forward: true,
        };
        let to = OrientedUnitig {
            id: b,
            forward: true,
        };
        assert!(exact_link(from, to, &graph, k));
        for (from, to) in [(from, to), (to.reverse(), from.reverse())] {
            let next = &mut graph.successors[from.id * 2 + usize::from(!from.forward)];
            if !next.contains(&to) {
                next.push(to);
            }
        }
    }
    graph
}

fn fixture_hit(id: usize, read: usize, offset: usize) -> PlacementHit {
    PlacementHit {
        unitig: OrientedUnitig { id, forward: true },
        first_read_offset: read,
        last_read_offset: read,
        first_unitig_offset: offset,
        last_unitig_offset: offset,
    }
}

fn random_dna(len: usize, mut state: u64) -> Vec<u8> {
    (0..len)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state & 3) as usize]
        })
        .collect()
}

fn unique_dna(k: usize, len: usize) -> Vec<u8> {
    for seed in 1..10000 {
        let sequence = random_dna(len, seed);
        let mut keys = HashSet::new();
        let mut unique = true;
        for_each_canonical_kmer(&sequence, k, |_, key| unique &= keys.insert(key.bits));
        if unique {
            return sequence;
        }
    }
    panic!("fixture canonical words must be unique");
}

fn check_unique(
    outcome: ExactGapOutcome,
    sequence: &[u8],
    left: PlacementHit,
    right: PlacementHit,
    graph: &FixtureGraph,
    k: usize,
) -> Vec<OrientedUnitig> {
    let ExactGapOutcome::Unique(path) = outcome else {
        panic!("exact unique fixture path required: {outcome:?}")
    };
    let mut spelled = graph.store.sequence(path[0].id, path[0].forward);
    for pair in path.windows(2) {
        assert!(graph.next_unitigs(pair[0]).contains(&pair[1]));
        assert!(exact_link(pair[0], pair[1], graph, k));
        spelled.extend_from_slice(&graph.store.sequence(pair[1].id, pair[1].forward)[k..]);
    }
    let end =
        spelled.len() - graph.unitig_len(*path.last().unwrap()) + right.first_unitig_offset + k;
    assert_eq!(
        &spelled[left.last_unitig_offset..end],
        &sequence[left.last_read_offset..right.first_read_offset + k]
    );
    path
}

#[test]
fn exact_gap_recovers_tiny_unitigs_with_forward_and_reverse_coordinates() {
    let sequence = unique_dna(7, 80);
    let mut units = vec![sequence[..22].to_vec()];
    units.extend((15..21).map(|start| sequence[start..start + 8].to_vec()));
    units.push(sequence[21..].to_vec());
    let links: Vec<_> = (0..units.len() - 1).map(|i| (i, i + 1)).collect();
    let graph = fixture_graph(&units, &links, 7);
    let left = fixture_hit(0, 0, 0);
    let right = fixture_hit(7, 73, 52);
    let mut stats = ThreadGapStats::default();
    let path = check_unique(
        resolve_exact_gap(
            &sequence,
            left,
            right,
            &graph,
            7,
            Default::default(),
            &mut stats,
        ),
        &sequence,
        left,
        right,
        &graph,
        7,
    );
    assert_eq!(path.len(), 8);
    let reverse = reverse_complement_sequence(&sequence);
    let mut left = fixture_hit(7, 0, 0);
    left.unitig = left.unitig.reverse();
    let mut right = fixture_hit(0, 73, 15);
    right.unitig = right.unitig.reverse();
    check_unique(
        resolve_exact_gap(
            &reverse,
            left,
            right,
            &graph,
            7,
            Default::default(),
            &mut ThreadGapStats::default(),
        ),
        &reverse,
        left,
        right,
        &graph,
        7,
    );
}

#[test]
fn exact_gap_positive_competing_routes_are_ambiguous() {
    let sequence = unique_dna(7, 80);
    let graph = fixture_graph(
        &[
            sequence[..22].to_vec(),
            sequence[15..23].to_vec(),
            sequence[15..23].to_vec(),
            sequence[16..].to_vec(),
        ],
        &[(0, 1), (0, 2), (1, 3), (2, 3)],
        7,
    );
    let outcome = resolve_exact_gap(
        &sequence,
        fixture_hit(0, 0, 0),
        fixture_hit(3, 73, 57),
        &graph,
        7,
        Default::default(),
        &mut ThreadGapStats::default(),
    );
    assert!(matches!(outcome, ExactGapOutcome::Ambiguous));
}

#[test]
fn exact_gap_unique_zero_chain_keeps_only_supported_storage_edges() {
    let sequence = unique_dna(7, 80);
    let zero = sequence[15..22].to_vec();
    let graph = fixture_graph(
        &[
            sequence[..22].to_vec(),
            zero.clone(),
            zero,
            sequence[15..].to_vec(),
        ],
        &[(0, 1), (1, 2), (2, 3)],
        7,
    );
    let left = fixture_hit(0, 0, 0);
    let right = fixture_hit(3, 73, 58);
    let mut stats = ThreadGapStats::default();
    let path = check_unique(
        resolve_exact_gap(
            &sequence,
            left,
            right,
            &graph,
            7,
            Default::default(),
            &mut stats,
        ),
        &sequence,
        left,
        right,
        &graph,
        7,
    );
    assert_eq!(stats.zero_progress_states, 2);
    assert_eq!(path.len(), 4);
}

#[test]
fn exact_gap_zero_diamond_and_cycle_are_unphased_storage_not_two_biological_paths() {
    let sequence = unique_dna(7, 80);
    let zero = sequence[15..22].to_vec();
    let units = [
        sequence[..22].to_vec(),
        zero.clone(),
        zero.clone(),
        zero,
        sequence[15..].to_vec(),
    ];
    for links in [
        &[(0, 1), (1, 2), (1, 3), (2, 3), (3, 1), (2, 4), (3, 4)][..],
        &[(0, 1), (1, 2), (2, 1), (1, 4)][..],
    ] {
        let graph = fixture_graph(&units, links, 7);
        let mut stats = ThreadGapStats::default();
        let outcome = resolve_exact_gap(
            &sequence,
            fixture_hit(0, 0, 0),
            fixture_hit(4, 73, 58),
            &graph,
            7,
            Default::default(),
            &mut stats,
        );
        assert!(matches!(outcome, ExactGapOutcome::UnphasedZeroProgress));
        assert!(stats.walk_states < 50);
    }
}

#[test]
fn exact_gap_zero_only_cycle_is_missing_and_dead_cycle_does_not_unphase_other_exit() {
    let sequence = unique_dna(7, 80);
    let zero = sequence[15..22].to_vec();
    let units = [
        sequence[..22].to_vec(),
        zero.clone(),
        zero,
        sequence[15..].to_vec(),
    ];
    let graph = fixture_graph(&units, &[(0, 1), (1, 2), (2, 1)], 7);
    let left = fixture_hit(0, 0, 0);
    let right = fixture_hit(3, 73, 58);
    let mut stats = ThreadGapStats::default();
    assert!(matches!(
        resolve_exact_gap(
            &sequence,
            left,
            right,
            &graph,
            7,
            Default::default(),
            &mut stats
        ),
        ExactGapOutcome::Missing
    ));
    assert!(stats.walk_states < 20);
    let graph = fixture_graph(&units, &[(0, 1), (1, 2), (2, 1), (0, 3)], 7);
    check_unique(
        resolve_exact_gap(
            &sequence,
            left,
            right,
            &graph,
            7,
            Default::default(),
            &mut ThreadGapStats::default(),
        ),
        &sequence,
        left,
        right,
        &graph,
        7,
    );
}

#[test]
fn exact_gap_same_unitig_return_requires_exact_repeat_distance() {
    let k = 7;
    let head = random_dna(k, 771);
    let mut unitig = head.clone();
    unitig.extend(random_dna(16, 445));
    unitig.extend(&head);
    let graph = fixture_graph(&[unitig.clone()], &[(0, 0)], k);
    let mut read = unitig[14..].to_vec();
    read.extend(&unitig[k..10]);
    let left = fixture_hit(0, 0, 14);
    let right = fixture_hit(0, read.len() - k, 3);
    let path = check_unique(
        resolve_exact_gap(
            &read,
            left,
            right,
            &graph,
            k,
            Default::default(),
            &mut ThreadGapStats::default(),
        ),
        &read,
        left,
        right,
        &graph,
        k,
    );
    assert_eq!(path.len(), 2);
    let mut wrong = right;
    wrong.first_read_offset -= 1;
    assert!(matches!(
        resolve_exact_gap(
            &read,
            left,
            wrong,
            &graph,
            k,
            Default::default(),
            &mut ThreadGapStats::default()
        ),
        ExactGapOutcome::Missing
    ));
}

#[test]
fn exact_gap_rejects_read_mismatch_n_and_backward_coordinates() {
    let sequence = unique_dna(7, 80);
    let graph = fixture_graph(&[sequence.clone()], &[], 7);
    let left = fixture_hit(0, 0, 0);
    let right = fixture_hit(0, 73, 73);
    for base in [b'N', if sequence[23] == b'A' { b'C' } else { b'A' }] {
        let mut read = sequence.clone();
        read[23] = base;
        assert!(matches!(
            resolve_exact_gap(
                &read,
                left,
                right,
                &graph,
                7,
                Default::default(),
                &mut ThreadGapStats::default()
            ),
            ExactGapOutcome::Missing
        ));
    }
    let mut wrong = right;
    wrong.first_read_offset = 0;
    assert!(matches!(
        resolve_exact_gap(
            &sequence,
            left,
            wrong,
            &graph,
            7,
            Default::default(),
            &mut ThreadGapStats::default()
        ),
        ExactGapOutcome::Coordinate
    ));
}

#[test]
fn exact_gap_walk_budget_is_shared_across_gaps_and_all_merge_counters_saturate() {
    let sequence = unique_dna(7, 80);
    let graph = fixture_graph(
        &[sequence[..22].to_vec(), sequence[15..].to_vec()],
        &[(0, 1)],
        7,
    );
    let left = fixture_hit(0, 0, 0);
    let right = fixture_hit(1, 73, 58);
    let mut stats = ThreadGapStats::default();
    let options = ThreadGapOptions {
        max_walk_states: 3,
        ..Default::default()
    };
    assert!(matches!(
        resolve_exact_gap(&sequence, left, right, &graph, 7, options, &mut stats),
        ExactGapOutcome::Unique(_)
    ));
    assert!(matches!(
        resolve_exact_gap(&sequence, left, right, &graph, 7, options, &mut stats),
        ExactGapOutcome::Budget
    ));
    assert_eq!(stats.walk_states, 3);
    let mut stats = ThreadGapStats {
        walk_states: usize::MAX,
        unphased_zero_progress_gaps: usize::MAX,
        ..Default::default()
    };
    stats.merge(ThreadGapStats {
        walk_states: 1,
        unphased_zero_progress_gaps: 1,
        ..Default::default()
    });
    assert_eq!(stats.walk_states, usize::MAX);
    assert_eq!(stats.unphased_zero_progress_gaps, usize::MAX);
}

fn native_graph(sequences: &[Vec<u8>], k: usize) -> UnitigGraph {
    let counts: Vec<_> = sequences
        .iter()
        .flat_map(|sequence| sequence.windows(k).map(|word| (word, 5)))
        .collect();
    let graph = BidirectedGraph::from_spectrum(
        &spectrum_from_counts(&counts, k),
        k,
        GraphOptions::default(),
    )
    .unwrap();
    UnitigGraph::build(&graph).unwrap()
}

#[test]
fn public_thread_gap_api_recovers_native_dense_boundary_chain() {
    let sequence = unique_dna(7, 80);
    let mut sequences = vec![sequence.clone()];
    for start in 15..21 {
        let mut branch = sequence[start..start + 7].to_vec();
        branch.push(if sequence[start + 7] == b'A' {
            b'C'
        } else {
            b'A'
        });
        branch.extend(random_dna(12, start as u64 + 613));
        sequences.push(branch);
    }
    let graph = native_graph(&sequences, 7);
    let index = PlacementIndex::build(&graph, 7);
    for read in [sequence.clone(), reverse_complement_sequence(&sequence)] {
        let result = index.thread_with_offsets_resolving_gaps(&read, &graph, Default::default());
        assert!(result.stats.legacy_read_bases < read.len());
        assert_eq!(result.stats.refined_read_bases, read.len());
        assert!(result.stats.recovered_unitigs > 0);
        let spelled = graph.materialize_path(&result.threaded.path, 7).unwrap();
        let end = spelled.len() - graph.store.unitigs[result.threaded.path.last().unwrap().id].len
            + result.threaded.last_unitig_offset
            + 7;
        assert_eq!(&spelled[result.threaded.first_unitig_offset..end], &read);
    }
}

#[test]
fn public_thread_gap_api_splits_same_unitig_offset_discontinuity_and_palindromic_seed() {
    // Nonpalindromic unique k-1 contexts ensure a single native unitig. Unique
    // k words alone can branch through repeated or palindromic k-1 contexts.
    let sequence = (1..10000)
        .map(|seed| random_dna(80, seed))
        .find(|sequence| {
            let mut keys = HashSet::new();
            let mut valid = true;
            for_each_canonical_kmer(sequence, 6, |_, key| {
                valid &= keys.insert(key.bits)
                    && mintx_kmer::reverse_complement_bits(key.bits, 6) != key.bits;
            });
            valid
        })
        .expect("single-unitig context fixture");
    let graph = native_graph(&[sequence.clone()], 7);
    assert_eq!(graph.store.len(), 1);
    let index = PlacementIndex::build(&graph, 7);
    let mut read = sequence[..20].to_vec();
    read.extend(&sequence[30..]);
    let result = index.thread_with_offsets_resolving_gaps(&read, &graph, Default::default());
    assert_eq!(result.stats.resolved_gaps, 0);
    assert!(result.stats.missing_gaps > 0);
    assert_eq!(result.stats.refined_read_bases, 50);
    let graph = native_graph(&[b"ACGT".to_vec()], 4);
    let index = PlacementIndex::build(&graph, 4);
    let result = index.thread_with_offsets_resolving_gaps(b"ACGT", &graph, Default::default());
    assert!(result.threaded.path.is_empty());
    assert_eq!(result.stats.refined_read_bases, 0);
}
