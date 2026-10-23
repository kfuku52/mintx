fn unique_bridge(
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
    // Short searches already keep every visited node in path. Avoid allocating
    // and hashing a second copy, while retaining constant-time lookup for long paths.
    let mut seen = (max_hops > 32).then(|| HashSet::from([start]));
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

fn enumerate_bridges(
    target: OrientedUnitig,
    graph: &UnitigGraph,
    k: usize,
    max_hops: usize,
    max_bases: usize,
    internal_bases: usize,
    path: &mut Vec<OrientedUnitig>,
    seen: &mut Option<HashSet<OrientedUnitig>>,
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
        let already_seen = match seen {
            Some(seen) => !seen.insert(next),
            None => path.contains(&next),
        };
        if already_seen {
            continue;
        }
        let next_internal_bases =
            internal_bases.saturating_add(graph.store.unitigs[next.id].len.saturating_sub(k));
        if next_internal_bases > max_bases {
            if let Some(seen) = seen {
                seen.remove(&next);
            }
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
        if let Some(seen) = seen {
            seen.remove(&next);
        }
    }
}
