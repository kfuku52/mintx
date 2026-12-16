//! Detect unsupported crossovers at one junction or across a short shared unitig.
//! A path through A-B-C is suspect if fragments through A-B consistently go
//! elsewhere AND those through B-C consistently arrive from somewhere else.
//! Also check for unobserved arms at multiple unsupported forks.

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
}

type Contexts<'a> = HashMap<&'a [OrientedUnitig], Context>;

fn collect(contexts: &mut Contexts<'_>, evidence: &EvidenceHypergraph) {
    let mut reverse = Vec::new();
    for (id, class) in evidence.classes.iter().enumerate() {
        if class.path.len() < 2 {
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
    for (index, tx) in transcripts.iter().enumerate() {
        if !selected[index]
            || tx.tier == ConfidenceTier::High
            || tx.long_support > 0
            || tx.unsupported_ambiguous_transitions == 0
        {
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
    if checks.is_empty() && arms.is_empty() {
        return;
    }
    collect(&mut contexts, evidence);
    // Each competing arm must meet both discovery floors with independent
    // fragments alone. Seed counts elsewhere on the path cannot phase a fork.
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
