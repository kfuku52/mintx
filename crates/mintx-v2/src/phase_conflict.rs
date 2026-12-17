//! Detect weak crossovers at one junction or across a short shared unitig.
//! A path through A-B-C is suspect if fragments through A-B consistently go
//! elsewhere AND those through B-C consistently arrive from somewhere else.
//! Also check for unobserved arms and paths that double back on themselves.

use super::local_repair::graph_reaches_limited;
use super::{ConfidenceTier, Config, EvidenceHypergraph, Transcript, UnitigGraph};
use mintx_cdbg::OrientedUnitig;
use std::collections::HashMap;

#[derive(Default)]
enum Extension {
    #[default]
    Unseen,
    Unique {
        neighbor: OrientedUnitig,
        pairs: u32,
        last_class: usize,
    },
    Mixed,
}

impl Extension {
    fn observe(&mut self, unitig: OrientedUnitig, count: u32, class: usize) {
        match self {
            Self::Unseen => {
                *self = Self::Unique {
                    neighbor: unitig,
                    pairs: count,
                    last_class: class,
                }
            }
            Self::Unique {
                neighbor,
                pairs,
                last_class,
            } => {
                if *neighbor != unitig {
                    *self = Self::Mixed;
                } else if *last_class != class {
                    // A repeat or its reverse view must not multiply one fragment.
                    *pairs = pairs.saturating_add(count);
                    *last_class = class;
                }
            }
            Self::Mixed => {}
        }
    }

    fn opposing_pairs(&self, chosen: OrientedUnitig) -> u32 {
        match self {
            Self::Unique {
                neighbor, pairs, ..
            } if *neighbor != chosen => *pairs,
            _ => 0,
        }
    }

    fn opposes(&self, chosen: OrientedUnitig, minimum: u32) -> bool {
        self.opposing_pairs(chosen) >= minimum
    }
}

#[derive(Default)]
struct Context {
    incoming: Extension,
    outgoing: Extension,
    unobserved_fold: bool,
}

type Contexts<'a> = HashMap<&'a [OrientedUnitig], Context>;

fn collect(
    contexts: &mut Contexts<'_>,
    edges: &mut HashMap<Edge, EdgeSupport>,
    evidence: &EvidenceHypergraph,
) {
    let mut reverse = Vec::new();
    for (id, class) in evidence.classes.iter().enumerate() {
        if class.path.len() < 2 {
            continue;
        }
        if !edges.is_empty() {
            for w in class.path.windows(2) {
                if let Some(counts) = edges.get_mut(&edge(w[0], w[1])) {
                    counts.observe(id, class.pair_support);
                }
            }
        }
        if contexts.is_empty() {
            continue;
        }
        reverse.clear();
        reverse.extend(class.path.iter().rev().map(|u| u.reverse()));
        // A single read or long read can veto uniqueness, but only paired
        // fragments contribute to the minimum support for an alternative.
        for path in [&class.path, &reverse] {
            for len in 1..=2 {
                for (i, key) in path.windows(len).enumerate() {
                    if let Some(context) = contexts.get_mut(key) {
                        // A single fragment traversing the anchor in both
                        // orientations protects the turn, even via a different
                        // internal route. This flag is only set on singletons.
                        if context.unobserved_fold && path.contains(&key[0].reverse()) {
                            context.unobserved_fold = false;
                        }
                        if i > 0 {
                            context
                                .incoming
                                .observe(path[i - 1], class.pair_support, id);
                        }
                        if let Some(&next) = path.get(i + len) {
                            context.outgoing.observe(next, class.pair_support, id);
                        }
                    }
                }
            }
        }
    }
}

fn unlinked(a: OrientedUnitig, b: OrientedUnitig, evidence: &EvidenceHypergraph) -> bool {
    [(a, b), (b.reverse(), a.reverse())].iter().all(|key| {
        !evidence.pair_links.contains_key(key) && !evidence.ambiguous_pair_links.contains_key(key)
    })
}

// Look for a long run traversed twice on opposite strands. Strong support
// for either arm alone cannot establish the turn that joins the two copies.
fn fold_anchor<'a>(
    tx: &'a Transcript,
    config: &Config,
    graph: &UnitigGraph,
    evidence: &EvidenceHypergraph,
) -> Option<&'a [OrientedUnitig]> {
    let k = config.k;
    let path = &tx.path;
    if tx.non_dominant_transitions == 0 || tx.sequence.len() < 8 * k || path.len() < 2 {
        return None;
    }
    let width = |u: OrientedUnitig| graph.store.unitigs[u.id].len - k;
    let minimum = (4 * k).max(tx.sequence.len().div_ceil(4));
    for (i, &a) in path.iter().enumerate() {
        for (offset, &b) in path[i + 1..]
            .iter()
            .take(config.max_pair_bridge_hops)
            .enumerate()
        {
            if b != a.reverse() {
                continue;
            }
            let j = i + 1 + offset;
            // Only the innermost opposite pair bounds the turn. Do not
            // infer missing support beyond the configured bridge limits.
            if i + 1 < j && path[i + 1] == path[j - 1].reverse() {
                continue;
            }
            let inner = path[i + 1..j].iter().copied().map(width).sum::<usize>();
            if inner > config.max_pair_bridge_bases || inner + k > config.max_pair_fragment_bases {
                continue;
            }
            // Exclude the shared junction k-mer from each arm's length.
            let arm = path[..=i]
                .iter()
                .rev()
                .zip(&path[j..])
                .take_while(|(left, right)| left.reverse() == **right)
                .map(|(&left, _)| width(left))
                .sum::<usize>();
            if arm < minimum
                || path[..=i].iter().any(|&left| {
                    path[j..]
                        .iter()
                        .any(|&right| !unlinked(left, right, evidence))
                })
            {
                continue;
            }
            return Some(&path[i..=i]);
        }
    }
    None
}

// A long arm has at least k bases outside the junction. For a shorter
// connector, require two flanking forks and check both sides together.
fn arm_candidate(w: &[OrientedUnitig], graph: &UnitigGraph, k: usize) -> bool {
    let first = w[0];
    let last = w[w.len() - 1];
    let splits = graph.successors(first).len();
    let merges = graph.predecessors(last).len();
    if w.len() == 2 {
        return (splits == 1 && merges > 1 && graph.store.unitigs[first.id].len >= 2 * k)
            || (merges == 1 && splits > 1 && graph.store.unitigs[last.id].len >= 2 * k);
    }
    splits > 1
        && merges > 1
        && graph.store.unitigs[w[1].id].len < 2 * k
        && graph.predecessors(w[1]).len() == 1
        && graph.successors(w[1]).len() == 1
}

fn arm_conflict(
    tx: &Transcript,
    start: usize,
    w: &[OrientedUnitig],
    contexts: &Contexts<'_>,
    evidence: &EvidenceHypergraph,
    minimum: u32,
) -> bool {
    let last = w.len() - 1;
    let left = &contexts[&w[..1]].outgoing;
    let right = &contexts[&w[last..]].incoming;
    let a = left.opposing_pairs(w[1]);
    let b = right.opposing_pairs(w[last - 1]);
    if a.max(b) < minimum || a.max(b) <= tx.read_support.saturating_add(tx.pair_support) {
        return false;
    }
    // A mate on the arm can support this path even if it skips the
    // immediate junction. Check farther placements only after the votes.
    let no_incoming = |i: usize| {
        tx.path[..i]
            .iter()
            .all(|&u| unlinked(u, tx.path[i], evidence))
    };
    let no_outgoing = |i: usize| {
        tx.path[i + 1..]
            .iter()
            .all(|&u| unlinked(tx.path[i], u, evidence))
    };
    if last == 1 {
        return (matches!(left, Extension::Unseen) && no_outgoing(start))
            || (matches!(right, Extension::Unseen) && no_incoming(start + 1));
    }
    let middle = &contexts[&w[1..2]];
    a.min(b) >= minimum
        && matches!(middle.incoming, Extension::Unseen)
        && matches!(middle.outgoing, Extension::Unseen)
        && unlinked(w[0], w[2], evidence)
        && no_incoming(start + 1)
        && no_outgoing(start + 1)
}

// A short connector between two forks can be carried entirely by
// one observed path. Look for strong continuations on both sides
// before excluding this combination from the primary output.
type Edge = (OrientedUnitig, OrientedUnitig);

fn edge(a: OrientedUnitig, b: OrientedUnitig) -> Edge {
    (a, b).min((b.reverse(), a.reverse()))
}

#[derive(Default)]
struct EdgeSupport {
    pairs: u32,
    last: Option<usize>,
    repeated: bool,
    multiple_paired_classes: bool,
}

impl EdgeSupport {
    fn observe(&mut self, id: usize, pairs: u32) {
        // Repeated edges within one class cannot add independent votes.
        // They also cannot localize the weak passage through the connector.
        self.repeated |= self.last.is_some();
        if self.last != Some(id) {
            self.multiple_paired_classes |= self.pairs > 0 && pairs > 0;
            self.pairs = self.pairs.saturating_add(pairs);
            self.last = Some(id);
        }
    }
}

// Two high counts suffice for the original one- or two-pair passage.
// Otherwise require evidence from different paired paths on at least
// one competing arm. Extra copies of the same path cannot qualify.
fn competing_arms([left, right]: [&EdgeSupport; 2], passage_pairs: u32, config: &Config) -> bool {
    if !(1..=3).contains(&passage_pairs) {
        return false;
    }
    let strong = config
        .discovery_min_read_support
        .max(config.discovery_min_pair_support)
        .max(8);
    let weaker = left.pairs.min(right.pairs);
    if passage_pairs <= 2 && weaker >= strong {
        return true;
    }
    // Keep the full threshold on one arm. On the other count both
    // reads of a pair, while respecting the configured pair floor.
    let paired = config
        .discovery_min_pair_support
        .max(strong.div_ceil(2))
        .max(2 * passage_pairs);
    left.pairs.max(right.pairs) >= strong
        && weaker >= paired
        && (left.multiple_paired_classes || right.multiple_paired_classes)
}

struct Passage {
    transcript: usize,
    middle: usize,
    weak: [Edge; 2],
    alternatives: [Edge; 2],
}

// Distinct arms may still form a longer splice bubble. Require proof that
// no directed path joins them. If both searches run out of budget, keep it.
fn disconnected(graph: &UnitigGraph, d: OrientedUnitig, e: OrientedUnitig) -> bool {
    const MAX_STATES: usize = 64;
    graph_reaches_limited(graph, d, e, MAX_STATES)
        .or_else(|| graph_reaches_limited(graph, e.reverse(), d.reverse(), MAX_STATES))
        == Some(false)
}

fn alternative(options: &[OrientedUnitig], chosen: OrientedUnitig) -> Option<OrientedUnitig> {
    match options {
        [a, b] if *a == chosen => Some(*b),
        [a, b] if *b == chosen => Some(*a),
        _ => None,
    }
}

fn passages(
    index: usize,
    tx: &Transcript,
    graph: &UnitigGraph,
    k: usize,
    checks: &mut Vec<Passage>,
    edges: &mut HashMap<Edge, EdgeSupport>,
) {
    if tx.non_dominant_transitions < 2 || tx.path.len() < 3 {
        return;
    }
    let width = |u: OrientedUnitig| graph.store.unitigs[u.id].len - k;
    let total = tx.path.iter().copied().map(width).sum::<usize>();
    let mut before = 0;
    for (start, w) in tx.path.windows(3).enumerate() {
        let (a, x, b) = (w[0], w[1], w[2]);
        before += width(a);
        // The two junction k-mers leave at most one internal base.
        // Count only graph sequence outside the junctions on each side.
        if width(x) > k + 1
            || before.min(total - before - width(x)) < 4 * k
            || a.id == b.id
            || a.id == x.id
            || x.id == b.id
            || graph.predecessors(x) != [a]
            || graph.successors(x) != [b]
        {
            continue;
        }
        let Some(d) = alternative(graph.successors(a), x) else {
            continue;
        };
        let Some(e) = alternative(graph.predecessors(b), x) else {
            continue;
        };
        // Preserve bubbles, including adjacent ones. A and E can start at
        // the same junction (or D and B end together) even if D cannot
        // reach E. Such alternatives can belong to the same transcript.
        if d.id == e.id
            || graph.store.oriented_start_state(a) == graph.store.oriented_start_state(e)
            || graph.store.oriented_end_state(b) == graph.store.oriented_end_state(d)
            || tx.path.iter().any(|u| u.id == d.id || u.id == e.id)
            || !disconnected(graph, d, e)
        {
            continue;
        }
        let weak = [edge(a, x), edge(x, b)];
        let alternatives = [edge(a, d), edge(e, b)];
        for key in weak.into_iter().chain(alternatives) {
            edges.entry(key).or_default();
        }
        checks.push(Passage {
            transcript: index,
            middle: start + 1,
            weak,
            alternatives,
        });
    }
}

impl Passage {
    fn conflict(
        &self,
        tx: &Transcript,
        edges: &HashMap<Edge, EdgeSupport>,
        evidence: &EvidenceHypergraph,
        config: &Config,
    ) -> bool {
        let [first, second] = self.weak.map(|key| &edges[&key]);
        let Some(id) = first.last else { return false };
        if first.repeated
            || second.repeated
            || second.last != Some(id)
            || !competing_arms(
                self.alternatives.map(|key| &edges[&key]),
                first.pairs,
                config,
            )
        {
            return false;
        }
        let class = &evidence.classes[id];
        // The two edges must describe one consecutive walk, not two visits
        // to the same unitig in a cycle.
        let middle = tx.path[self.middle].id;
        if class.read_support != 0
            || class.long_support != 0
            || class.path.iter().filter(|u| u.id == middle).count() != 1
        {
            return false;
        }
        // A mate link may skip the immediate neighbors. Protect either
        // junction if a fragment reaches across it, even ambiguously.
        let (left, rest) = tx.path.split_at(self.middle);
        left.iter()
            .all(|&a| rest.iter().all(|&b| unlinked(a, b, evidence)))
            && rest[1..].iter().all(|&b| unlinked(rest[0], b, evidence))
    }
}

pub(super) fn prune(
    transcripts: &[Transcript],
    config: &Config,
    graph: &UnitigGraph,
    evidence: &EvidenceHypergraph,
    selected: &mut [bool],
) {
    let mut contexts = Contexts::new();
    let mut checks = Vec::new();
    let mut arms = Vec::new();
    let mut folds = Vec::new();
    let mut crossings = Vec::new();
    let mut edges = HashMap::new();
    for (index, tx) in transcripts.iter().enumerate() {
        if !selected[index] || tx.tier == ConfidenceTier::High || tx.long_support > 0 {
            continue;
        }
        if evidence.capture_ambiguous_pair_links {
            passages(index, tx, graph, config.k, &mut crossings, &mut edges);
            if let Some(anchor) = fold_anchor(tx, config, graph, evidence) {
                contexts.entry(anchor).or_default().unobserved_fold = true;
                folds.push((index, anchor));
            }
        }
        if tx.unsupported_ambiguous_transitions == 0 {
            continue;
        }
        for len in 2..=3 {
            for (start, w) in tx.path.windows(len).enumerate() {
                if w[0].id == w[len - 1].id
                    || (len == 3
                        && (w[1].id == w[0].id
                            || w[1].id == w[2].id
                            || graph.store.unitigs[w[1].id].len > 2 * config.k))
                {
                    continue;
                }
                if tx.unsupported_ambiguous_transitions >= 2 && arm_candidate(w, graph, config.k) {
                    for unitig in w.windows(1) {
                        contexts.entry(unitig).or_default();
                    }
                    arms.push((index, start, w));
                    continue;
                }
                if graph.predecessors(w[1]).len() < 2 || graph.successors(w[len - 2]).len() < 2 {
                    continue;
                }
                contexts.entry(&w[..len - 1]).or_default();
                contexts.entry(&w[1..]).or_default();
                checks.push((index, w));
            }
        }
    }
    if contexts.is_empty() && edges.is_empty() {
        return;
    }
    collect(&mut contexts, &mut edges, evidence);
    for (index, anchor) in folds {
        if contexts[anchor].unobserved_fold {
            // Inference already spelled this path against the primary
            // graph. Require the core to remain intact after end repairs.
            let tx = &transcripts[index];
            let core = graph
                .materialize_path(&tx.path, config.k)
                .expect("retained primary path must still spell its original sequence");
            if tx.sequence.windows(core.len()).any(|w| w == core) {
                selected[index] = false;
            }
        }
    }
    for crossing in crossings {
        let index = crossing.transcript;
        if selected[index] && crossing.conflict(&transcripts[index], &edges, evidence, config) {
            selected[index] = false;
        }
    }
    // Unsupported arms require both discovery floors in pairs alone.
    let minimum = config
        .discovery_min_read_support
        .max(config.discovery_min_pair_support)
        .max(2);
    for (index, start, w) in arms {
        if !selected[index] {
            continue;
        }
        if arm_conflict(&transcripts[index], start, w, &contexts, evidence, minimum) {
            selected[index] = false;
        }
    }
    for (index, w) in checks {
        let last = w.len() - 1;
        if contexts[&w[..last]].outgoing.opposes(w[last], minimum)
            && contexts[&w[1..]].incoming.opposes(w[0], minimum)
            && unlinked(w[0], w[last], evidence)
        {
            selected[index] = false;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repeated_edges_and_unpaired_classes_do_not_establish_path_diversity() {
        let mut support = EdgeSupport::default();
        support.observe(0, 0);
        support.observe(1, 4);
        support.observe(1, 4);
        support.observe(2, 0);
        assert!(support.repeated);
        assert!(!support.multiple_paired_classes);
        assert_eq!(support.pairs, 4);
        support.observe(3, 1);
        assert!(support.multiple_paired_classes);
        assert_eq!(support.pairs, 5);
    }

    #[test]
    fn distinct_paired_paths_can_confirm_asymmetric_competition() {
        let mut config = crate::tests::low_k_thread_test_config(&std::env::temp_dir());
        config.discovery_min_read_support = 8;
        config.discovery_min_pair_support = 2;
        let arm = |pairs, extra| {
            let mut support = EdgeSupport::default();
            support.observe(0, pairs);
            if extra > 0 {
                support.observe(1, extra);
            }
            support
        };
        let strong = arm(8, 0);
        let four = arm(3, 1);
        let six = arm(3, 3);
        for sides in [[&strong, &four], [&four, &strong]] {
            assert!(competing_arms(sides, 2, &config));
            assert!(!competing_arms(sides, 3, &config));
        }
        assert!(!competing_arms([&strong, &arm(4, 0)], 2, &config));
        assert!(!competing_arms([&strong, &arm(2, 1)], 1, &config));
        assert!(!competing_arms([&arm(7, 0), &six], 2, &config));
        assert!(!competing_arms([&strong, &strong], 3, &config));
        assert!(competing_arms([&strong, &six], 3, &config));
        assert!(!competing_arms([&strong, &arm(4, 4)], 4, &config));
        assert!(!competing_arms([&strong, &six], 0, &config));

        config.discovery_min_pair_support = 5;
        assert!(!competing_arms([&strong, &four], 2, &config));
        config.discovery_min_read_support = 11;
        assert!(!competing_arms([&arm(11, 0), &arm(3, 2)], 2, &config));
        assert!(competing_arms([&arm(11, 0), &six], 2, &config));
    }

    #[test]
    fn repeated_contexts_count_each_class_once_and_disagreement_is_permanent() {
        let a = OrientedUnitig {
            id: 0,
            forward: true,
        };
        let b = OrientedUnitig {
            id: 1,
            forward: true,
        };
        let mut extension = Extension::default();
        extension.observe(a, 3, 0);
        extension.observe(a, 3, 0);
        assert!(!extension.opposes(b, 4));
        extension.observe(a, 1, 1);
        assert!(extension.opposes(b, 4));
        assert!(!extension.opposes(a, 4));
        extension.observe(b, 0, 2);
        extension.observe(a, 40, 3);
        assert!(!extension.opposes(b, 4));
    }
}
