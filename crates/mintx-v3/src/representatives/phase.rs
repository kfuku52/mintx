//! Rerank near-identical members using the short-read fragment index.
use super::{Choice, Compact, Handle, HashMap, Transcript, MAX_PATHS};
use crate::paths::{key, Links};

const MIN_LINKS: u32 = 2;

struct Junction {
    mid: Handle,
    observed: u32,
    competing: u32,
    reciprocal: bool,
}

// A single segment between a binary merge and a binary fork. The counts
// come from whole fragments, so two mates do not supply two votes.
fn junctions<'a>(
    g: &'a Compact,
    links: &'a Links,
    t: &'a Transcript,
) -> impl Iterator<Item = Junction> + 'a {
    t.path.windows(3).filter_map(|w| {
        let (a, mid, b) = (w[0], w[1], w[2]);
        if g.span(mid) > 600 || a.index() == b.index() {
            return None;
        }
        let l = g.end(mid.rev());
        let r = g.end(mid);
        let incoming = g.outgoing(l);
        let outgoing = g.outgoing(r);
        if incoming.len() != 2
            || outgoing.len() != 2
            || g.outgoing(l.rev()) != [mid]
            || g.outgoing(r.rev()) != [mid.rev()]
        {
            return None;
        }
        let left = incoming.iter().find(|&&x| x != a.rev())?.rev();
        let right = *outgoing.iter().find(|&&x| x != b)?;
        let observed = links.get(key(a, b));
        let competing = links.get(key(left, b)).max(links.get(key(a, right)));
        Some(Junction {
            mid,
            observed,
            competing,
            reciprocal: competing == 0
                && observed >= MIN_LINKS
                && links.get(key(left, right)) >= MIN_LINKS,
        })
    })
}

// The new path must resolve every conflict at the same graph segment
// and must not contain a competing fragment at another eligible junction.
fn resolves(bad: &[usize], minimum: u32, votes: impl Iterator<Item = Junction>) -> bool {
    let mut found = 0;
    // A single fragment is only usable with independent evidence for
    // two complementary pairings at a different junction on this path.
    let mut corroborated = minimum >= MIN_LINKS;
    for j in votes {
        if j.competing > 0 {
            return false;
        }
        if bad.binary_search(&j.mid.index()).is_ok() {
            if j.observed < minimum {
                return false;
            }
            found += 1;
        } else {
            corroborated |= j.reciprocal;
        }
    }
    corroborated && found == bad.len()
}

fn simple(t: &Transcript) -> bool {
    let mut ids: Vec<_> = t.path.iter().map(|h| h.index()).collect();
    ids.sort_unstable();
    !ids.windows(2).any(|w| w[0] == w[1])
}

fn similar(a: &[u8], b: &[u8]) -> bool {
    let bound = a.len() / 50;
    let matches = |s: &[u8]| {
        let n = a
            .iter()
            .zip(s)
            .filter(|(x, y)| x != y)
            .take(bound + 1)
            .count();
        (1..=bound).contains(&n)
    };
    a.len() == b.len() && (matches(b) || matches(&mintx_kmer::reverse_complement_sequence(b)))
}

fn direct(g: &Compact, a: &Transcript, b: &Transcript, paths: &HashMap<usize, usize>) -> bool {
    let ids = |t: &Transcript| {
        let mut v = t.path.clone();
        v.sort_unstable();
        v.dedup_by_key(|h| h.index());
        v
    };
    let right = ids(b);
    let mut span = [0; 2];
    for h in ids(a) {
        if paths[&h.index()] > MAX_PATHS {
            continue;
        }
        if let Ok(i) = right.binary_search_by_key(&h.index(), |s| s.index()) {
            span[h.strand() ^ right[i].strand()] += g.span(h);
        }
    }
    let x = a.sequence.len() - g.k;
    let y = b.sequence.len() - g.k;
    super::overlaps(span[0].max(span[1]), x, y)
}

pub(super) fn rerank(
    g: &Compact,
    links: &Links,
    tx: &[Transcript],
    choices: &mut [Choice],
    paths: &HashMap<usize, usize>,
) {
    let mut groups = HashMap::<usize, Vec<usize>>::new();
    for (i, c) in choices.iter().enumerate() {
        if c.representative != i {
            groups.entry(c.representative).or_default().push(i);
        }
    }
    for (p, group) in groups {
        let old = &tx[p];
        if group.len() >= MAX_PATHS || old.path.len() < 3 {
            continue;
        }
        let conflicts: Vec<_> = junctions(g, links, old)
            .filter(|j| j.observed == 0 && j.competing > 0)
            .collect();
        if conflicts.is_empty() || !simple(old) {
            continue;
        }
        let select = |minimum| {
            let mut bad: Vec<_> = conflicts
                .iter()
                .filter(|j| j.competing >= minimum)
                .map(|j| j.mid.index())
                .collect();
            if bad.is_empty() {
                return None;
            }
            bad.sort_unstable();
            group
                .iter()
                .copied()
                .filter(|&q| {
                    let other = &tx[q];
                    choices[q].orf_aa == choices[p].orf_aa
                        && similar(&old.sequence, &other.sequence)
                        && simple(other)
                        && resolves(&bad, minimum, junctions(g, links, other))
                        && group
                            .iter()
                            .all(|&i| i == q || direct(g, other, &tx[i], paths))
                })
                .max_by_key(|&q| (tx[q].mass, std::cmp::Reverse(q)))
        };
        if let Some(q) = select(MIN_LINKS).or_else(|| select(1)) {
            for i in group.into_iter().chain([p]) {
                choices[i].representative = q;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn vote(mid: usize, observed: u32, competing: u32) -> Junction {
        Junction {
            mid: Handle::new(mid).rev(),
            observed,
            competing,
            reciprocal: false,
        }
    }

    #[test]
    fn require_all_original_sites_and_veto_even_one_competing_vote() {
        let ok = || [vote(3, 3, 0), vote(1, 2, 0)];
        assert!(resolves(&[1, 3], 2, ok().into_iter()));
        assert!(!resolves(&[1, 2], 2, ok().into_iter()));
        assert!(!resolves(
            &[1, 3],
            2,
            [vote(1, 1, 0), vote(3, 2, 0)].into_iter()
        ));
        assert!(!resolves(
            &[1, 3],
            2,
            ok().into_iter().chain([vote(2, 5, 1)])
        ));
    }

    #[test]
    fn a_single_fragment_requires_separate_reciprocal_support() {
        let pair = || Junction {
            reciprocal: true,
            ..vote(2, 3, 0)
        };
        let trial = || [vote(1, 1, 0), pair()].into_iter();
        assert!(resolves(&[1], 1, trial()));
        assert!(!resolves(&[1, 2], 1, trial()));
        assert!(!resolves(
            &[1],
            1,
            [vote(1, 1, 0), vote(2, 5, 0)].into_iter()
        ));
        assert!(!resolves(&[1], 1, [vote(1, 0, 0), pair()].into_iter()));
        assert!(!resolves(&[1], 1, trial().chain([vote(4, 3, 1)])));
    }

    #[test]
    fn equal_length_comparison_accepts_reverse_but_excludes_large_changes() {
        let original = [b'A'; 100];
        let mut alt = original;
        alt[..2].fill(b'C');
        assert!(similar(
            &original,
            &mintx_kmer::reverse_complement_sequence(&alt)
        ));
        assert!(!similar(&original, &alt[..99]));
        assert!(!similar(&original, &original));
        alt[2] = b'G';
        assert!(!similar(&original, &alt));
    }
}
