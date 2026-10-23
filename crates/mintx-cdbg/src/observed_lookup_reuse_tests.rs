//! Compare lookup reuse with the exact pre-reuse ingestion algorithm.
use super::*;

fn frozen_ingest(index: &mut ObservedEdgeIndex<'_>, sequence: &[u8]) {
    let mut previous: Option<(usize, mintx_kmer::Canonical)> = None;
    for_each_canonical_kmer(sequence, index.k, |offset, current| {
        if let Some((previous_offset, previous_kmer)) = previous {
            if offset == previous_offset + 1 {
                let source = index.lookup(previous_kmer.bits);
                let target = index.lookup(current.bits);
                if let (Some(source), Some(target)) = (source, target) {
                    let appended = mintx_kmer::encode_base(sequence[offset + index.k - 1]);
                    let first = mintx_kmer::encode_base(sequence[previous_offset]);
                    if let (Some(appended), Some(first)) = (appended, first) {
                        let source_orientation = usize::from(!previous_kmer.forward);
                        index.edges[source][source_orientation] |= 1 << appended;
                        let reverse_target_orientation = usize::from(current.forward);
                        index.edges[target][reverse_target_orientation] |= 1 << (first ^ 3);
                    }
                }
            }
        }
        previous = Some((offset, current));
    });
}

fn random_sequence(length: usize, mut seed: u64) -> Vec<u8> {
    (0..length)
        .map(|_| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            b"ACGT"[(seed >> 32) as usize & 3]
        })
        .collect()
}

fn graph_for(sequences: &[Vec<u8>], k: usize, stride: usize) -> BidirectedGraph {
    let counts = sequences
        .iter()
        .flat_map(|sequence| sequence.windows(k))
        .enumerate()
        .filter(|(i, _)| i % stride == 0)
        .map(|(_, window)| (window, 5))
        .collect::<Vec<_>>();
    BidirectedGraph::from_spectrum(
        &spectrum_from_counts(&counts, k),
        k,
        GraphOptions::default(),
    )
    .unwrap()
}

fn compare_every_ingest(graph: &BidirectedGraph, sequences: &[Vec<u8>]) {
    let mut frozen = ObservedEdgeIndex::new(graph).unwrap();
    let mut candidate = ObservedEdgeIndex::new(graph).unwrap();
    for sequence in sequences {
        let mut fresh_frozen = ObservedEdgeIndex::new(graph).unwrap();
        let mut fresh_candidate = ObservedEdgeIndex::new(graph).unwrap();
        frozen_ingest(&mut fresh_frozen, sequence);
        fresh_candidate.ingest(sequence);
        assert_eq!(fresh_frozen.into_masks(), fresh_candidate.into_masks());
        frozen_ingest(&mut frozen, sequence);
        candidate.ingest(sequence);
        assert_eq!(
            frozen.edges, candidate.edges,
            "k={} seq={sequence:?}",
            graph.k
        );
        assert_eq!(frozen.memory_bytes(), candidate.memory_bytes());
    }
    assert_eq!(frozen.into_masks(), candidate.into_masks());
}

#[test]
fn all_supported_k_exact_masks_gaps_orientations_and_missing_nodes() {
    for k in 3..=63 {
        let mut truth = (1..=4)
            .map(|seed| random_sequence(k + 80, seed * 0x1234567))
            .collect::<Vec<_>>();
        if k % 2 == 0 {
            let half = random_sequence(k / 2, 0xabc123);
            let mut palindrome = half.clone();
            palindrome.extend(reverse_complement_sequence(&half));
            let mut sequence = random_sequence(k + 80, 0xdef456);
            sequence[..k].copy_from_slice(&palindrome);
            truth.push(sequence);
        }
        let mut inputs = vec![Vec::new(), vec![b'N'; k + 20], vec![b'A'; k - 1]];
        for sequence in &truth {
            inputs.push(sequence.clone());
            inputs.push(reverse_complement_sequence(sequence));
            inputs.push(sequence[..k].to_vec());
            inputs.push(sequence[..k + 1].to_vec());
            let mut lowercase_u = sequence.to_ascii_lowercase();
            for base in &mut lowercase_u {
                if *base == b't' {
                    *base = b'u';
                }
            }
            inputs.push(lowercase_u);
            for position in [0, k - 1, k, k + 1, k + 20, sequence.len() - 1] {
                let mut broken = sequence.clone();
                broken[position] = b'N';
                inputs.push(broken);
            }
            let mut singletons = sequence[..k].to_vec();
            singletons.push(b'N');
            singletons.extend_from_slice(&sequence[k..2 * k]);
            singletons.extend_from_slice(b"!?-");
            singletons.extend_from_slice(&sequence[..k]);
            inputs.push(singletons);
        }
        // Dense and sparse tables exercise cached hits and cached misses.
        for stride in [1, 3, 17] {
            compare_every_ingest(&graph_for(&truth, k, stride), &inputs);
        }
        compare_every_ingest(&graph_for(&[], k, 1), &inputs);
    }
}

#[test]
fn no_edges_cross_invalid_base_or_record_boundaries() {
    let graph = graph_for(&[b"AAAAAA".to_vec()], 3, 1);
    let mut observed = ObservedEdgeIndex::new(&graph).unwrap();
    for sequence in [b"AAA".as_slice(), b"AAANAAA", b"", b"AA", b"AAA!AAA"] {
        observed.ingest(sequence);
        assert!(observed.edges.iter().all(|mask| *mask == [0; 2]));
    }
    observed.ingest(b"AAAA");
    assert!(observed.edges.iter().any(|mask| *mask != [0; 2]));
}

#[test]
fn exhaustive_short_inputs_match_in_branching_graph_and_pruned_masks() {
    let truth = [b"AACCGTTA".to_vec(), b"AACCATTA".to_vec()];
    let graph = graph_for(&truth, 3, 1);
    let mut frozen = ObservedEdgeIndex::new(&graph).unwrap();
    let mut candidate = ObservedEdgeIndex::new(&graph).unwrap();
    for value in 0..5_usize.pow(6) {
        let mut value = value;
        let sequence = (0..6)
            .map(|_| {
                let base = b"ACGTN"[value % 5];
                value /= 5;
                base
            })
            .collect::<Vec<_>>();
        frozen_ingest(&mut frozen, &sequence);
        candidate.ingest(&sequence);
        assert_eq!(frozen.edges, candidate.edges, "{sequence:?}");
    }
    let frozen_masks = frozen.into_masks();
    let candidate_masks = candidate.into_masks();
    assert_eq!(frozen_masks, candidate_masks);
    let mut frozen_graph = graph_for(&truth, 3, 1);
    let mut candidate_graph = graph_for(&truth, 3, 1);
    assert_eq!(
        frozen_graph.retain_observed_edges(&frozen_masks),
        candidate_graph.retain_observed_edges(&candidate_masks)
    );
    for (old, new) in frozen_graph.nodes.iter().zip(&candidate_graph.nodes) {
        assert_eq!(
            (old.bits, old.in_mask, old.out_mask),
            (new.bits, new.in_mask, new.out_mask)
        );
    }
}

#[test]
fn branched_graph_retention_matches_exact_masks_and_reverse_arcs() {
    let truth = [b"AACCGTTA".to_vec(), b"AACCATTA".to_vec()];
    let graph = graph_for(&truth, 3, 1);
    let mut frozen = ObservedEdgeIndex::new(&graph).unwrap();
    let mut candidate = ObservedEdgeIndex::new(&graph).unwrap();
    for sequence in &truth {
        frozen_ingest(&mut frozen, sequence);
        candidate.ingest(sequence);
    }
    let frozen_masks = frozen.into_masks();
    let candidate_masks = candidate.into_masks();
    assert_eq!(frozen_masks, candidate_masks);
    let mut old_graph = graph_for(&truth, 3, 1);
    let mut new_graph = graph_for(&truth, 3, 1);
    let old_stats = old_graph.retain_observed_edges(&frozen_masks);
    let new_stats = new_graph.retain_observed_edges(&candidate_masks);
    assert_eq!(old_stats, new_stats);
    assert!(new_stats.pruned_oriented_arcs > 0);
    for (old, new) in old_graph.nodes.iter().zip(&new_graph.nodes) {
        assert_eq!(
            (old.bits, old.in_mask, old.out_mask),
            (new.bits, new.in_mask, new.out_mask)
        );
    }
}
