use std::collections::HashSet;

use mintx_cdbg::{OrientedUnitig, UnitigGraph};
use mintx_kmer::for_each_canonical_kmer;

use super::{
    decode_placement, longest_graph_compatible_segment, PlacementHit, PlacementIndex, ThreadedRead,
};

/// Bounds for exact recovery between existing uniquely placed k-mer hits.
/// Unitig count is a resource bound; gap length is measured in read bases.
#[derive(Debug, Clone, Copy)]
pub struct ThreadGapOptions {
    pub max_walk_states: usize,
    pub max_gap_bases: usize,
    pub max_path_unitigs: usize,
}

impl Default for ThreadGapOptions {
    fn default() -> Self {
        Self {
            max_walk_states: 20_000,
            max_gap_bases: 1_024,
            max_path_unitigs: 4_096,
        }
    }
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ThreadGapStats {
    pub attempted_gaps: usize,
    pub resolved_gaps: usize,
    pub missing_gaps: usize,
    pub ambiguous_gaps: usize,
    pub budget_exceeded_gaps: usize,
    pub coordinate_rejected_gaps: usize,
    pub zero_progress_states: usize,
    pub unphased_zero_progress_gaps: usize,
    pub walk_states: usize,
    pub recovered_unitigs: usize,
    pub legacy_read_bases: usize,
    pub refined_read_bases: usize,
}

impl ThreadGapStats {
    pub fn merge(&mut self, other: Self) {
        macro_rules! add { ($($field:ident),* $(,)?) => { $(self.$field = self.$field.saturating_add(other.$field);)* }; }
        add!(
            attempted_gaps,
            resolved_gaps,
            missing_gaps,
            ambiguous_gaps,
            budget_exceeded_gaps,
            coordinate_rejected_gaps,
            zero_progress_states,
            unphased_zero_progress_gaps,
            walk_states,
            recovered_unitigs,
            legacy_read_bases,
            refined_read_bases
        );
    }
}

/// `threaded` is an exact connected segment between existing unique hits.
/// Unanchored read ends are not extended. Ambiguous, missing, or budget-limited
/// gaps remain disconnected. Nonunique zero-base storage routes receive no
/// branch support. A segment is anchored partial evidence, not a whole-read,
/// candidate, PCR-independent-fragment, or FR certificate.
#[derive(Debug, Clone, Default)]
pub struct ThreadGapResult {
    pub threaded: ThreadedRead,
    pub stats: ThreadGapStats,
}

#[derive(Debug)]
enum ExactGapOutcome {
    Unique(Vec<OrientedUnitig>),
    Missing,
    Ambiguous,
    Budget,
    Coordinate,
    UnphasedZeroProgress,
}

#[derive(Clone, Copy)]
struct GapTrace {
    unitig: OrientedUnitig,
    parent: Option<usize>,
    depth: usize,
    unphased_zero: bool,
}

#[derive(Clone, Copy)]
struct GapWalk {
    unitig: OrientedUnitig,
    cursor: usize,
    consumed: usize,
    trace: usize,
}

// A private adapter lets adversarial fixtures exercise the same solver without
// adding a public graph constructor or changing production adjacency.
trait ExactGapGraph {
    fn unitig_len(&self, unitig: OrientedUnitig) -> usize;
    fn next_unitigs(&self, unitig: OrientedUnitig) -> &[OrientedUnitig];
    fn unitig_range(
        &self,
        unitig: OrientedUnitig,
        range: std::ops::Range<usize>,
    ) -> Option<Vec<u8>>;
}

impl ExactGapGraph for UnitigGraph {
    fn unitig_len(&self, unitig: OrientedUnitig) -> usize {
        self.store.unitigs[unitig.id].len
    }
    fn next_unitigs(&self, unitig: OrientedUnitig) -> &[OrientedUnitig] {
        self.successors(unitig)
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

fn traced_gap_path(arena: &[GapTrace], mut trace: usize) -> Vec<OrientedUnitig> {
    let mut path = Vec::new();
    loop {
        path.push(arena[trace].unitig);
        if let Some(parent) = arena[trace].parent {
            trace = parent;
        } else {
            break;
        }
    }
    path.reverse();
    path
}

fn take_gap_state(stats: &mut ThreadGapStats, options: ThreadGapOptions) -> bool {
    if stats.walk_states >= options.max_walk_states {
        return false;
    }
    stats.walk_states += 1;
    true
}

fn exact_link(
    from: OrientedUnitig,
    to: OrientedUnitig,
    graph: &impl ExactGapGraph,
    k: usize,
) -> bool {
    let from_len = graph.unitig_len(from);
    let to_len = graph.unitig_len(to);
    if from_len < k || to_len < k {
        return false;
    }
    match (
        graph.unitig_range(from, from_len - k..from_len),
        graph.unitig_range(to, 0..k),
    ) {
        (Some(left), Some(right)) => left == right,
        _ => false,
    }
}

fn resolve_exact_gap(
    sequence: &[u8],
    left: PlacementHit,
    right: PlacementHit,
    graph: &impl ExactGapGraph,
    k: usize,
    options: ThreadGapOptions,
    stats: &mut ThreadGapStats,
) -> ExactGapOutcome {
    if right.first_read_offset <= left.last_read_offset {
        return ExactGapOutcome::Coordinate;
    }
    let advance = right.first_read_offset - left.last_read_offset;
    if advance > options.max_gap_bases {
        return ExactGapOutcome::Budget;
    }
    let Some(end) = right.first_read_offset.checked_add(k) else {
        return ExactGapOutcome::Coordinate;
    };
    let Some(right_cursor) = right.first_unitig_offset.checked_add(k) else {
        return ExactGapOutcome::Coordinate;
    };
    let Some(expected) = sequence.get(left.last_read_offset..end) else {
        return ExactGapOutcome::Coordinate;
    };
    if !expected
        .iter()
        .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't'))
    {
        return ExactGapOutcome::Missing;
    }
    if options.max_path_unitigs == 0 || !take_gap_state(stats, options) {
        return ExactGapOutcome::Budget;
    }
    let mut arena = vec![GapTrace {
        unitig: left.unitig,
        parent: None,
        depth: 1,
        unphased_zero: false,
    }];
    let mut pending = vec![GapWalk {
        unitig: left.unitig,
        cursor: left.last_unitig_offset,
        consumed: 0,
        trace: 0,
    }];
    let mut complete: Option<(Vec<OrientedUnitig>, bool)> = None;
    while let Some(mut state) = pending.pop() {
        let len = graph.unitig_len(state.unitig);
        if state.cursor > len {
            return ExactGapOutcome::Coordinate;
        }
        let take = (expected.len() - state.consumed).min(len - state.cursor);
        let Some(observed) = graph.unitig_range(state.unitig, state.cursor..state.cursor + take)
        else {
            return ExactGapOutcome::Coordinate;
        };
        if !observed
            .iter()
            .zip(&expected[state.consumed..state.consumed + take])
            .all(|(a, b)| a.eq_ignore_ascii_case(b))
        {
            continue;
        }
        state.cursor += take;
        state.consumed += take;
        if state.consumed == expected.len() {
            if state.unitig != right.unitig || state.cursor != right_cursor {
                continue;
            }
            let path = traced_gap_path(&arena, state.trace);
            if complete.is_some() {
                return ExactGapOutcome::Ambiguous;
            }
            complete = Some((path, arena[state.trace].unphased_zero));
            continue;
        }
        // A sole positive-advance edge has no epsilon competition. It still
        // charges the same state budget and validates overlap/trace limits.
        if let [to] = graph.next_unitigs(state.unitig) {
            let to = *to;
            if graph.unitig_len(to) > k {
                if !take_gap_state(stats, options) {
                    return ExactGapOutcome::Budget;
                }
                if !exact_link(state.unitig, to, graph, k) {
                    return ExactGapOutcome::Coordinate;
                }
                if arena[state.trace].depth >= options.max_path_unitigs {
                    return ExactGapOutcome::Budget;
                }
                let trace = arena.len();
                arena.push(GapTrace {
                    unitig: to,
                    parent: Some(state.trace),
                    depth: arena[state.trace].depth + 1,
                    unphased_zero: arena[state.trace].unphased_zero,
                });
                pending.push(GapWalk {
                    unitig: to,
                    cursor: k,
                    consumed: state.consumed,
                    trace,
                });
                continue;
            }
        }
        // Epsilon closure removes only shared-k, zero-base storage aliases.
        // Positive-base unitigs remain distinct competing routes. Each exit
        // keeps one valid representative zero-unit path for materialization.
        let mut epsilon = vec![(state.unitig, state.trace)];
        let mut zero_seen = HashSet::from([state.unitig]);
        let mut positive_exits = HashSet::new();
        let mut unphased_zero_nodes = HashSet::new();
        let mut unphased_positive_exits = HashSet::new();
        let first_new_trace = arena.len();
        while let Some((from, trace)) = epsilon.pop() {
            for &to in graph.next_unitigs(from) {
                // Charge every inspected edge, including an already visited
                // alias, so high-degree adjacency cannot escape the read cap.
                if !take_gap_state(stats, options) {
                    return ExactGapOutcome::Budget;
                }
                if !exact_link(from, to, graph, k) {
                    return ExactGapOutcome::Coordinate;
                }
                let len = graph.unitig_len(to);
                if len == k {
                    if !zero_seen.insert(to) {
                        unphased_zero_nodes.insert(to);
                        continue;
                    }
                    stats.zero_progress_states = stats.zero_progress_states.saturating_add(1);
                } else if !positive_exits.insert(to) {
                    unphased_positive_exits.insert(to);
                    continue;
                }
                if arena[trace].depth >= options.max_path_unitigs {
                    return ExactGapOutcome::Budget;
                }
                let next_trace = arena.len();
                arena.push(GapTrace {
                    unitig: to,
                    parent: Some(trace),
                    depth: arena[trace].depth + 1,
                    unphased_zero: arena[trace].unphased_zero,
                });
                if len == k {
                    epsilon.push((to, next_trace));
                } else {
                    pending.push(GapWalk {
                        unitig: to,
                        cursor: k,
                        consumed: state.consumed,
                        trace: next_trace,
                    });
                }
            }
        }
        // Alias routes are one physical k-state, but do not uniquely phase
        // their storage edges. Mark only representative routes reachable
        // through a repeated zero node or a nonunique positive exit. Trace
        // parents precede children, so this propagation is linear and bounded.
        arena[state.trace].unphased_zero |= unphased_zero_nodes.contains(&state.unitig);
        for trace in first_new_trace..arena.len() {
            let parent_unphased = arena[trace]
                .parent
                .map(|parent| arena[parent].unphased_zero)
                .unwrap_or(false);
            arena[trace].unphased_zero |= parent_unphased
                || unphased_zero_nodes.contains(&arena[trace].unitig)
                || unphased_positive_exits.contains(&arena[trace].unitig);
        }
    }
    match complete {
        Some((_, true)) => ExactGapOutcome::UnphasedZeroProgress,
        Some((path, false)) => ExactGapOutcome::Unique(path),
        None => ExactGapOutcome::Missing,
    }
}

fn gap_read_bases(read: &ThreadedRead, k: usize) -> usize {
    if read.path.is_empty() {
        0
    } else {
        read.last_read_offset
            .saturating_sub(read.first_read_offset)
            .saturating_add(k)
    }
}

impl PlacementIndex {
    /// Recover only exact, unique internal graph gaps between existing unique
    /// hits. The walk budget is shared by all gaps in this read. A shared-k
    /// epsilon cycle cannot consume read bases or create repeated solutions.
    /// A nonunique storage route through that closure remains unresolved and
    /// cannot add votes to arbitrarily selected graph edges.
    pub fn thread_with_offsets_resolving_gaps(
        &self,
        sequence: &[u8],
        graph: &UnitigGraph,
        options: ThreadGapOptions,
    ) -> ThreadGapResult {
        let mut stats = ThreadGapStats::default();
        let mut legacy_hits = Vec::<PlacementHit>::new();
        let mut hits = Vec::<PlacementHit>::new();
        let mut hint = usize::MAX;
        for_each_canonical_kmer(sequence, self.k, |read_offset, canonical| {
            let Some(metadata) = self.lookup(canonical, &mut hint) else {
                return;
            };
            let placement = decode_placement(metadata);
            let unitig = OrientedUnitig {
                id: placement.unitig,
                forward: canonical.forward == placement.canonical_forward,
            };
            let len = graph.store.unitigs[unitig.id].len;
            // Preserve every legacy hit, including even-k palindromic keys.
            let legacy_offset = if unitig.forward {
                placement.offset
            } else {
                len.saturating_sub(self.k + placement.offset)
            };
            if let Some(last) = legacy_hits.last_mut().filter(|hit| hit.unitig == unitig) {
                last.last_read_offset = read_offset;
                last.last_unitig_offset = legacy_offset;
            } else {
                legacy_hits.push(PlacementHit {
                    unitig,
                    first_unitig_offset: legacy_offset,
                    last_unitig_offset: legacy_offset,
                    first_read_offset: read_offset,
                    last_read_offset: read_offset,
                });
            }
            if self.k % 2 == 0
                && mintx_kmer::reverse_complement_bits(canonical.bits, self.k) == canonical.bits
            {
                return;
            }
            let Some(offset) = (if unitig.forward {
                Some(placement.offset)
            } else {
                len.checked_sub(self.k + placement.offset)
            }) else {
                return;
            };
            if let Some(last) = hits.last_mut().filter(|last| {
                last.unitig == unitig
                    && last.last_read_offset.checked_add(1) == Some(read_offset)
                    && last.last_unitig_offset.checked_add(1) == Some(offset)
            }) {
                last.last_read_offset = read_offset;
                last.last_unitig_offset = offset;
            } else {
                hits.push(PlacementHit {
                    unitig,
                    first_unitig_offset: offset,
                    last_unitig_offset: offset,
                    first_read_offset: read_offset,
                    last_read_offset: read_offset,
                });
            }
        });
        let selected = longest_graph_compatible_segment(&legacy_hits, graph);
        stats.legacy_read_bases = selected
            .first()
            .zip(selected.last())
            .map(|(first, last)| {
                last.last_read_offset
                    .saturating_sub(first.first_read_offset)
                    .saturating_add(self.k)
            })
            .unwrap_or(0);
        let Some(&first) = hits.first() else {
            return ThreadGapResult {
                threaded: ThreadedRead {
                    read_len: sequence.len(),
                    ..Default::default()
                },
                stats,
            };
        };
        if options.max_path_unitigs == 0 {
            stats.budget_exceeded_gaps = 1;
            return ThreadGapResult {
                threaded: ThreadedRead {
                    read_len: sequence.len(),
                    ..Default::default()
                },
                stats,
            };
        }
        let from_hit = |hit: PlacementHit| ThreadedRead {
            path: vec![hit.unitig],
            first_unitig_offset: hit.first_unitig_offset,
            last_unitig_offset: hit.last_unitig_offset,
            first_read_offset: hit.first_read_offset,
            last_read_offset: hit.last_read_offset,
            read_len: sequence.len(),
        };
        let mut current = from_hit(first);
        let mut best = ThreadedRead {
            read_len: sequence.len(),
            ..Default::default()
        };
        for pair in hits.windows(2) {
            stats.attempted_gaps = stats.attempted_gaps.saturating_add(1);
            match resolve_exact_gap(
                sequence, pair[0], pair[1], graph, self.k, options, &mut stats,
            ) {
                ExactGapOutcome::Unique(path)
                    if current
                        .path
                        .len()
                        .saturating_add(path.len().saturating_sub(1))
                        <= options.max_path_unitigs =>
                {
                    stats.resolved_gaps = stats.resolved_gaps.saturating_add(1);
                    stats.recovered_unitigs = stats
                        .recovered_unitigs
                        .saturating_add(path.len().saturating_sub(2));
                    current.path.extend_from_slice(&path[1..]);
                    current.last_unitig_offset = pair[1].last_unitig_offset;
                    current.last_read_offset = pair[1].last_read_offset;
                }
                outcome => {
                    match outcome {
                        ExactGapOutcome::Unique(_) | ExactGapOutcome::Budget => {
                            stats.budget_exceeded_gaps =
                                stats.budget_exceeded_gaps.saturating_add(1)
                        }
                        ExactGapOutcome::Missing => {
                            stats.missing_gaps = stats.missing_gaps.saturating_add(1)
                        }
                        ExactGapOutcome::Ambiguous => {
                            stats.ambiguous_gaps = stats.ambiguous_gaps.saturating_add(1)
                        }
                        ExactGapOutcome::Coordinate => {
                            stats.coordinate_rejected_gaps =
                                stats.coordinate_rejected_gaps.saturating_add(1)
                        }
                        ExactGapOutcome::UnphasedZeroProgress => {
                            stats.unphased_zero_progress_gaps =
                                stats.unphased_zero_progress_gaps.saturating_add(1)
                        }
                    }
                    if gap_read_bases(&current, self.k) > gap_read_bases(&best, self.k) {
                        best = current;
                    }
                    current = from_hit(pair[1]);
                }
            }
        }
        if gap_read_bases(&current, self.k) > gap_read_bases(&best, self.k) {
            best = current;
        }
        stats.refined_read_bases = gap_read_bases(&best, self.k);
        ThreadGapResult {
            threaded: best,
            stats,
        }
    }
}

#[cfg(test)]
#[path = "thread_gaps_tests.rs"]
mod tests;
