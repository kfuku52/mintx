//! Differential references frozen from 7ffc716554ee7d10a29309726ee948901f64b70e.
//! Keep the original traversal and collect-to-Vec tip predicate independent of
//! the production lookup refinements; compare exact packed bytes and float bits.
use super::*;

fn frozen_compact_unitigs(graph: &BidirectedGraph) -> Result<PackedUnitigStore> {
    let state_count = graph.nodes.len() * 2;
    let mut used = vec![0_u8; state_count];
    let mut store = PackedUnitigStore::default();
    let mut seen_sequences = HashSet::<Vec<u8>>::new();

    for state in 0..state_count {
        if graph.in_degree(state) == 1 && graph.out_degree(state) == 1 {
            continue;
        }
        for (base, _) in graph.successors(state) {
            if used[state] & (1 << base) != 0 {
                continue;
            }
            let walk = frozen_walk_unitig(graph, state, base, &mut used);
            add_walk(graph, walk, &mut store, &mut seen_sequences)?;
        }
    }
    for state in 0..state_count {
        for (base, _) in graph.successors(state) {
            if used[state] & (1 << base) != 0 {
                continue;
            }
            let walk = frozen_walk_unitig(graph, state, base, &mut used);
            add_walk(graph, walk, &mut store, &mut seen_sequences)?;
        }
    }
    for node_index in 0..graph.nodes.len() {
        let state = node_index * 2;
        if graph.in_degree(state) == 0 && graph.out_degree(state) == 0 {
            let seq = decode_kmer(graph.nodes[node_index].bits, graph.k);
            if seen_sequences.insert(seq.clone()) {
                store.push(
                    &seq,
                    state,
                    state,
                    graph.nodes[node_index].count as f32,
                    graph.nodes[node_index].mean_quality as f32,
                    1,
                )?;
            }
        }
    }
    Ok(store)
}

fn frozen_walk_unitig(
    graph: &BidirectedGraph,
    start: usize,
    first_base: u8,
    used: &mut [u8],
) -> Walk {
    let mut seq = decode_kmer(graph.oriented_bits(start), graph.k);
    let mut nodes = vec![start / 2];
    let mut state = start;
    let mut base = first_base;
    loop {
        if used[state] & (1 << base) != 0 {
            break;
        }
        let Some(next) = graph.successor(state, base) else {
            break;
        };
        used[state] |= 1 << base;
        let first = ((graph.oriented_bits(state) >> (2 * (graph.k - 1))) & 3) as u8;
        used[BidirectedGraph::reverse_state(next)] |= 1 << (first ^ 3);
        seq.push(decode_base(base));
        nodes.push(next / 2);
        state = next;
        if graph.in_degree(state) != 1 || graph.out_degree(state) != 1 {
            break;
        }
        let Some((next_base, _)) = graph.successors(state).next() else {
            break;
        };
        base = next_base;
    }
    Walk {
        seq,
        start_state: start,
        end_state: state,
        coverage_sum: nodes.iter().map(|&i| graph.nodes[i].count as u64).sum(),
        quality_sum: nodes
            .iter()
            .map(|&i| graph.nodes[i].mean_quality as u64)
            .sum(),
    }
}

fn frozen_attached_weak_tip(
    graph: &BidirectedGraph,
    start: usize,
    trusted_count: u32,
    max_tip_kmers: usize,
) -> Vec<usize> {
    if graph.in_degree(start) != 0 {
        return Vec::new();
    }
    let mut state = start;
    let mut path = Vec::new();
    let mut seen = HashSet::new();
    loop {
        let node = state / 2;
        if graph.nodes[node].count >= trusted_count || !seen.insert(node) {
            return Vec::new();
        }
        path.push(node);
        if path.len() > max_tip_kmers {
            return Vec::new();
        }
        let successors = graph.successors(state).collect::<Vec<_>>();
        if successors.len() != 1 {
            // Do not discard isolated components or a weak branching hub.
            return Vec::new();
        }
        let next = successors[0].1;
        if graph.nodes[next / 2].count >= trusted_count || graph.in_degree(next) > 1 {
            return path;
        }
        state = next;
    }
}

fn frozen_prune_weak_tips(
    graph: &mut BidirectedGraph,
    options: GraphOptions,
    max_tip_kmers: usize,
    protected_keys: &HashSet<u128>,
) -> WeakTipPruneStats {
    if max_tip_kmers == 0 || graph.nodes.is_empty() {
        return WeakTipPruneStats::default();
    }
    let mut remove = vec![false; graph.nodes.len()];
    let mut candidate_tips = 0;
    for state in 0..graph.nodes.len() * 2 {
        let path = frozen_attached_weak_tip(graph, state, options.trusted_count, max_tip_kmers);
        if path.is_empty() {
            continue;
        }
        candidate_tips += 1;
        for index in path {
            if !protected_keys.contains(&graph.nodes[index].bits) {
                remove[index] = true;
            }
        }
    }
    let removed_nodes = remove.iter().filter(|&&value| value).count();
    if removed_nodes > 0 {
        let mut index = 0;
        graph.nodes.retain(|_| {
            let keep = !remove[index];
            index += 1;
            keep
        });
        for node in &mut graph.nodes {
            node.out_mask = [0; 2];
            node.in_mask = [0; 2];
        }
        graph.rebuild_lookup_index();
        graph.build_edges(options);
    }
    WeakTipPruneStats {
        candidate_tips,
        removed_nodes,
    }
}

fn frozen_unitig_graph(graph: &BidirectedGraph) -> Result<UnitigGraph> {
    let store = frozen_compact_unitigs(graph)?;
    // Only unitig boundaries need a start index. An empty Vec header for
    // every oriented k-mer previously dominated compaction's peak memory.
    let mut starts = Vec::with_capacity(store.len() * 2);
    for id in 0..store.len() {
        for forward in [true, false] {
            let oriented = OrientedUnitig { id, forward };
            starts.push((store.oriented_start_state(oriented), oriented));
        }
    }
    starts.sort_unstable_by_key(|&(state, oriented)| (state, oriented_index(oriented)));
    let mut successors = vec![Vec::new(); store.len() * 2];
    let mut predecessors = vec![Vec::new(); store.len() * 2];
    for id in 0..store.len() {
        for forward in [true, false] {
            let current = OrientedUnitig { id, forward };
            let current_index = oriented_index(current);
            let end = store.oriented_end_state(current);
            let first = starts.partition_point(|&(state, _)| state < end);
            for &(_, next) in starts[first..]
                .iter()
                .take_while(|&&(state, _)| state == end)
            {
                if next == current.reverse() {
                    continue;
                }
                successors[current_index].push(next);
                predecessors[oriented_index(next)].push(current);
            }
            successors[current_index].sort_unstable();
            successors[current_index].dedup();
        }
    }
    for values in &mut predecessors {
        values.sort_unstable();
        values.dedup();
    }
    fn flat_reference(rows: Vec<Vec<OrientedUnitig>>) -> UnitigAdjacency {
        let mut edges = Vec::new();
        let mut offsets = vec![0];
        for row in rows {
            edges.extend(row);
            offsets.push(edges.len());
        }
        UnitigAdjacency::new(offsets, edges)
    }
    Ok(UnitigGraph {
        store,
        successors: flat_reference(successors),
        predecessors: flat_reference(predecessors),
    })
}

fn copy_graph(graph: &BidirectedGraph) -> BidirectedGraph {
    BidirectedGraph {
        k: graph.k,
        nodes: graph.nodes.clone(),
        lookup_slots: graph.lookup_slots.clone(),
        lookup_mask: graph.lookup_mask,
        lookup_id_mask: graph.lookup_id_mask,
        build_threads: graph.build_threads,
    }
}

fn assert_store_equal(actual: &PackedUnitigStore, expected: &PackedUnitigStore) {
    assert_eq!(actual.words, expected.words);
    assert_eq!(actual.base_len, expected.base_len);
    assert_eq!(actual.unitigs.len(), expected.unitigs.len());
    for (id, (a, b)) in actual.unitigs.iter().zip(&expected.unitigs).enumerate() {
        let fields = |u: &Unitig| {
            (
                u.start_base,
                u.len,
                u.start_state,
                u.end_state,
                u.mean_coverage.to_bits(),
                u.mean_quality.to_bits(),
                u.kmer_count,
            )
        };
        assert_eq!(fields(a), fields(b), "unitig={id}");
        for forward in [true, false] {
            assert_eq!(actual.sequence(id, forward), expected.sequence(id, forward));
        }
    }
}

fn assert_graph_equal(actual: &BidirectedGraph, expected: &BidirectedGraph) {
    assert_eq!(actual.lookup_slots, expected.lookup_slots);
    assert_eq!(actual.lookup_mask, expected.lookup_mask);
    assert_eq!(actual.nodes.len(), expected.nodes.len());
    for (a, b) in actual.nodes.iter().zip(&expected.nodes) {
        assert_eq!(
            (a.bits, a.count, a.mean_quality, a.out_mask, a.in_mask),
            (b.bits, b.count, b.mean_quality, b.out_mask, b.in_mask)
        );
    }
}

fn assert_compaction_equal(graph: &BidirectedGraph) {
    let actual = UnitigGraph::build(graph).unwrap();
    let expected = frozen_unitig_graph(graph).unwrap();
    assert_store_equal(&actual.store, &expected.store);
    for id in 0..actual.store.len() {
        for forward in [true, false] {
            let unitig = OrientedUnitig { id, forward };
            assert_eq!(actual.successors(unitig), expected.successors(unitig));
            assert_eq!(actual.predecessors(unitig), expected.predecessors(unitig));
        }
    }
    let mut actual_gfa = Vec::new();
    let mut expected_gfa = Vec::new();
    actual.write_gfa(&mut actual_gfa, graph.k).unwrap();
    expected.write_gfa(&mut expected_gfa, graph.k).unwrap();
    assert_eq!(actual_gfa, expected_gfa);

    // Compare private walks too, including an already-used first arc and
    // premarked reverse arcs. The outer-loop oracle checks traversal ordering.
    for (state, base, _) in (0..graph.nodes.len() * 2)
        .flat_map(|state| graph.successors(state).map(move |(b, n)| (state, b, n)))
        .take(32)
    {
        for pattern in [0_u8, 1 << base, 0b1010] {
            let mut actual_used = vec![pattern; graph.nodes.len() * 2];
            let mut expected_used = actual_used.clone();
            let a = walk_unitig(graph, state, base, &mut actual_used, &[]);
            let b = frozen_walk_unitig(graph, state, base, &mut expected_used);
            assert_eq!(
                (
                    a.seq,
                    a.start_state,
                    a.end_state,
                    a.coverage_sum,
                    a.quality_sum
                ),
                (
                    b.seq,
                    b.start_state,
                    b.end_state,
                    b.coverage_sum,
                    b.quality_sum
                )
            );
            assert_eq!(actual_used, expected_used);
        }
    }
}

fn assert_weak_predicates_equal(graph: &BidirectedGraph) {
    for state in 0..graph.nodes.len() * 2 {
        for trusted in [0, 1, 2, 3, 8] {
            for bound in [0, 1, 2, 4, 16, usize::MAX] {
                assert_eq!(
                    graph.attached_weak_tip(state, trusted, bound),
                    frozen_attached_weak_tip(graph, state, trusted, bound),
                    "k={} state={state} trusted={trusted} bound={bound}",
                    graph.k
                );
            }
        }
    }
}

fn assert_pruning_equal(graph: &BidirectedGraph, options: GraphOptions, inferred: bool) {
    for bound in [0, 1, 4, 16] {
        for protected in [false, true] {
            let keys = if protected {
                graph
                    .nodes
                    .iter()
                    .step_by(3)
                    .map(|n| n.bits)
                    .collect::<HashSet<_>>()
            } else {
                HashSet::new()
            };
            let mut actual = copy_graph(graph);
            let mut expected = copy_graph(graph);
            let a = if inferred {
                actual.prune_inferred_weak_tips(options, bound, &keys)
            } else {
                actual.prune_weak_tips_with_protected_keys(options, bound, &keys)
            };
            let b = frozen_prune_weak_tips(&mut expected, options, bound, &keys);
            assert_eq!(a, b);
            assert_graph_equal(&actual, &expected);
            assert_compaction_equal(&actual);
        }
    }
}

fn next_base(state: &mut u64) -> u8 {
    *state = state
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    b"ACGT"[(*state >> 32) as usize & 3]
}

fn random_sequences(k: usize, seed: u64) -> Vec<Vec<u8>> {
    let mut state = seed;
    let backbone = (0..k + 48)
        .map(|_| next_base(&mut state))
        .collect::<Vec<_>>();
    let mut branch = backbone.clone();
    for base in &mut branch[k + 4..k + 11] {
        *base = b"ACGT"[(mintx_kmer::encode_base(*base).unwrap() + 1) as usize & 3];
    }
    let isolated = (0..k).map(|_| next_base(&mut state)).collect::<Vec<_>>();
    vec![
        backbone,
        branch,
        isolated,
        vec![b'A'; k + 5],
        (0..k + 12).map(|i| b"ATG"[i % 3]).collect(),
        (0..k + 9).map(|i| b"AT"[i % 2]).collect(),
    ]
}

fn graph_from_sequences(sequences: &[Vec<u8>], k: usize, threads: usize) -> BidirectedGraph {
    let counts = sequences
        .iter()
        .enumerate()
        .flat_map(|(i, seq)| seq.windows(k).map(move |window| (window, 1 + i as u32 % 5)))
        .collect::<Vec<_>>();
    let mut spectrum = spectrum_from_counts(&counts, k);
    for (i, entry) in spectrum.entries.iter_mut().enumerate() {
        entry.quality_sum = entry.count as u64 * (12 + i as u64 * 17 % 49);
    }
    BidirectedGraph::from_spectrum_with_threads(&spectrum, k, GraphOptions::default(), threads)
        .unwrap()
}

#[test]
fn frozen_compaction_matches_random_graphs_both_widths_threads_and_observed_pruning() {
    for k in [3, 5, 27, 32, 33, 63] {
        for seed in [7, 31, 773, 1006] {
            let sequences = random_sequences(k, seed);
            let serial = graph_from_sequences(&sequences, k, 1);
            for threads in [1, 4] {
                let mut graph = graph_from_sequences(&sequences, k, threads);
                assert_graph_equal(&graph, &serial);
                for retain_observed in [false, true] {
                    if retain_observed {
                        let mut observed = ObservedEdgeIndex::new(&graph).unwrap();
                        for sequence in sequences.iter().step_by(2) {
                            observed.ingest(sequence);
                        }
                        graph.retain_observed_edges(&observed.into_masks());
                    }
                    assert_compaction_equal(&graph);
                    assert_weak_predicates_equal(&graph);
                    assert_pruning_equal(&graph, GraphOptions::default(), !retain_observed);
                }
            }
        }
    }
}

#[test]
fn frozen_compaction_matches_empty_isolated_self_loop_cycle_palindrome_and_branch() {
    let cases: &[(usize, &[&[u8]])] = &[
        (5, &[]),
        (5, &[b"AAACG"]),
        (3, &[b"AAAAAAAA"]),
        (3, &[b"ATGATGATG"]),
        (3, &[b"AACCGTTA", b"AACCGCTA"]),
        (32, &[b"ATATATATATATATATATATATATATATATATATATATATAT"]),
    ];
    let mut saw_isolated = false;
    let mut saw_self_loop = false;
    let mut saw_palindrome = false;
    let mut saw_branch = false;
    for &(k, sequences) in cases {
        let seqs = sequences.iter().map(|s| s.to_vec()).collect::<Vec<_>>();
        let graph = graph_from_sequences(&seqs, k, 1);
        saw_isolated |=
            (0..graph.nodes.len() * 2).any(|s| graph.in_degree(s) == 0 && graph.out_degree(s) == 0);
        saw_self_loop |=
            (0..graph.nodes.len() * 2).any(|s| graph.successors(s).any(|(_, n)| n == s));
        saw_palindrome |= graph
            .nodes
            .iter()
            .any(|n| n.bits == reverse_complement_bits(n.bits, k));
        saw_branch |= (0..graph.nodes.len() * 2).any(|s| graph.out_degree(s) > 1);
        assert_compaction_equal(&graph);
        assert_weak_predicates_equal(&graph);
    }
    assert!(saw_isolated && saw_self_loop && saw_palindrome && saw_branch);
}

#[test]
fn frozen_weak_tip_matches_attachment_length_trust_and_missing_successor_boundaries() {
    let k = 5;
    let backbone = b"AACCGTTAGGCA";
    let tip = b"AACCGACCCC";
    let isolated = b"TATATCGCGA";
    let mut counts = backbone.windows(k).map(|w| (w, 5)).collect::<Vec<_>>();
    counts.extend(tip.windows(k).map(|w| (w, 2)));
    counts.extend(isolated.windows(k).map(|w| (w, 2)));
    let options = GraphOptions::default();
    let mut graph =
        BidirectedGraph::from_spectrum(&spectrum_from_counts(&counts, k), k, options).unwrap();
    let (start, path) = (0..graph.nodes.len() * 2)
        .find_map(|start| {
            let path = frozen_attached_weak_tip(&graph, start, 3, 16);
            (!path.is_empty()).then_some((start, path))
        })
        .expect("fixture must have an attached weak tip");
    assert!(graph.attached_weak_tip(start, 3, path.len() - 1).is_empty());
    assert_eq!(graph.attached_weak_tip(start, 3, path.len()), path);
    assert_eq!(graph.attached_weak_tip(start, 3, path.len() + 1), path);
    assert!(graph
        .attached_weak_tip(start, graph.nodes[start / 2].count, 16)
        .is_empty());
    assert_weak_predicates_equal(&graph);
    assert_pruning_equal(&graph, options, true);

    // successors() filters an out-mask bit whose target key is missing.
    // out_degree is then two although the old Vec has exactly one element.
    let missing = (0_u8..4)
        .find(|&base| graph.successor(start, base).is_none())
        .unwrap();
    assert_eq!(graph.successors(start).count(), 1);
    graph.nodes[start / 2].out_mask[start & 1] |= 1 << missing;
    assert_eq!(graph.out_degree(start), 2);
    assert_eq!(graph.successors(start).count(), 1);
    assert_eq!(graph.attached_weak_tip(start, 3, 16), path);
    assert_weak_predicates_equal(&graph);
    assert_pruning_equal(&graph, options, false);
    assert_compaction_equal(&graph);

    // Also retain a dangling mask in an otherwise isolated component.
    let mut isolated_graph = graph_from_sequences(&[b"AAACG".to_vec()], k, 1);
    for node in &mut isolated_graph.nodes {
        node.out_mask = [0b1111; 2];
    }
    assert_compaction_equal(&isolated_graph);
    assert_weak_predicates_equal(&isolated_graph);
}

#[test]
fn batched_walks_match_serial_order_past_batch_and_prefix_boundaries() {
    let mut seed = 577;
    let mut sequences = (0..2200)
        .map(|_| (0..36).map(|_| next_base(&mut seed)).collect::<Vec<u8>>())
        .collect::<Vec<_>>();
    let long = (0..WALK_PREFIX * 2 + 60)
        .map(|_| next_base(&mut seed))
        .collect::<Vec<_>>();
    let mut hairpin = long.clone();
    hairpin.extend(reverse_complement_sequence(&long));
    sequences.extend([long, hairpin]);
    let graph = graph_from_sequences(&sequences, 27, 4);
    let starts = (0..2 * graph.nodes.len())
        .filter(|&s| graph.in_degree(s) != 1 || graph.out_degree(s) != 1)
        .map(|s| graph.out_degree(s) as usize)
        .sum::<usize>();
    assert!(starts > WALK_BATCH);
    assert_compaction_equal(&graph);
}
