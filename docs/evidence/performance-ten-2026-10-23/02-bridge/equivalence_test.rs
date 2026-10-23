
#[cfg(test)]
mod bridge_visited_equivalence {
    use super::*;
    use mintx_cdbg::{spectrum_from_counts, BidirectedGraph, GraphOptions};

    mod reference {
        use super::*;
pub(super) fn unique_bridge(
    start: OrientedUnitig,
    target: OrientedUnitig,
    graph: &UnitigGraph,
    k: usize,
    max_hops: usize,
    max_bases: usize,
) -> Option<Vec<OrientedUnitig>> {
    if start == target {
        return Some(vec![start]);
    }
    let mut solutions = Vec::new();
    let mut path = vec![start];
    let mut seen = HashSet::from([start]);
    enumerate_bridges(
        target,
        graph,
        k,
        max_hops,
        max_bases,
        0,
        &mut path,
        &mut seen,
        &mut solutions,
    );
    (solutions.len() == 1).then(|| solutions.pop().unwrap())
}

pub(super) fn enumerate_bridges(
    target: OrientedUnitig,
    graph: &UnitigGraph,
    k: usize,
    max_hops: usize,
    max_bases: usize,
    internal_bases: usize,
    path: &mut Vec<OrientedUnitig>,
    seen: &mut HashSet<OrientedUnitig>,
    solutions: &mut Vec<Vec<OrientedUnitig>>,
) {
    if solutions.len() > 1 || path.len().saturating_sub(1) >= max_hops {
        return;
    }
    let current = *path.last().unwrap();
    for &next in graph.successors(current) {
        if next == target {
            let mut solution = path.clone();
            solution.push(next);
            solutions.push(solution);
            if solutions.len() > 1 {
                return;
            }
            continue;
        }
        if !seen.insert(next) {
            continue;
        }
        let next_internal_bases =
            internal_bases.saturating_add(graph.store.unitigs[next.id].len.saturating_sub(k));
        if next_internal_bases > max_bases {
            seen.remove(&next);
            continue;
        }
        path.push(next);
        enumerate_bridges(
            target,
            graph,
            k,
            max_hops,
            max_bases,
            next_internal_bases,
            path,
            seen,
            solutions,
        );
        path.pop();
        seen.remove(&next);
    }
}

    }

    #[test]
    fn bridge_visited_matches_hashset_across_orientations_and_limits() {
        let fixtures: &[&[&[u8]]] = &[
            &[b"AAACCCGGGTTT", b"AAACCAGGGTTT", b"AAACCCGAGTTT"],
            &[b"AACCAACCAACC", b"TTAACCAACCTT"],
            &[b"AACCGGTT", b"ACGTACGT"],
        ];
        let mut solutions = [0_usize; 3];
        for sequences in fixtures {
            let counts = sequences
                .iter()
                .flat_map(|sequence| sequence.windows(3).map(|window| (window, 5)))
                .collect::<Vec<_>>();
            let graph = BidirectedGraph::from_spectrum(
                &spectrum_from_counts(&counts, 3),
                3,
                GraphOptions::default(),
            ).unwrap();
            let graph = UnitigGraph::build(&graph).unwrap();
            let nodes = (0..graph.store.len())
                .flat_map(|id| [OrientedUnitig {id, forward: true}, OrientedUnitig {id, forward: false}])
                .collect::<Vec<_>>();
            for &start in &nodes {
                for &target in &nodes {
                    for hops in [0, 1, 2, 3, 8, 16, 32, 33, 64] {
                        for bases in [0, 1, 4, 8, usize::MAX] {
                            let expected = reference::unique_bridge(start, target, &graph, 3, hops, bases);
                            assert_eq!(unique_bridge(start, target, &graph, 3, hops, bases), expected,
                                "start={start:?}, target={target:?}, hops={hops}, bases={bases}");
                            let mut path = vec![start];
                            let mut seen = HashSet::from([start]);
                            let mut found = Vec::new();
                            reference::enumerate_bridges(target, &graph, 3, hops, bases, 0, &mut path, &mut seen, &mut found);
                            solutions[found.len().min(2)] += 1;
                        }
                    }
                }
            }
        }
        assert!(solutions.iter().all(|&count| count > 0), "{solutions:?}");
    }
}
