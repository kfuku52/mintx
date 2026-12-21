//! A walk can stop at a fork that a later seed traverses from the other
//! side. Suppress the shorter walk only if the longer one follows its
//! complete path and fragments link the extension across its last junction.

use super::{Audit, Handle, Reason, Support, Transcript};

fn steps(path: &[Handle], reverse: bool) -> impl DoubleEndedIterator<Item = Handle> + '_ {
    (0..path.len()).map(move |i| {
        if reverse {
            path[path.len() - 1 - i].rev()
        } else {
            path[i]
        }
    })
}

pub(super) fn remove_supported_prefixes(
    paths: &mut Vec<Transcript>,
    support: &Support,
    audit: &mut Audit,
) {
    let mut order = Vec::new();
    for (i, tx) in paths.iter().enumerate() {
        if tx.path.len() >= 2 {
            order.extend([(i, false), (i, true)]);
        }
    }
    // Sort indices on both strands. All extensions of a path follow it
    // consecutively, even when several different arms extend the same end.
    let walk = |(i, rev): (usize, bool)| steps(&paths[i].path, rev);
    order.sort_unstable_by(|&a, &b| walk(a).cmp(walk(b)));
    let mut redundant = vec![false; paths.len()];
    for (pos, &short) in order.iter().enumerate() {
        if redundant[short.0] {
            continue;
        }
        for &long in &order[pos + 1..] {
            let mut rest = walk(long);
            if !walk(short).all(|h| rest.next() == Some(h)) {
                break;
            }
            let Some(next) = rest.next() else { continue };
            if walk(short).rev().take(2).all(|h| support.get(h, next) >= 2) {
                redundant[short.0] = true;
                break;
            }
        }
    }
    // Preserve the original order for transcript IDs and later walks.
    let mut flags = redundant.into_iter();
    paths.retain(|tx| {
        let remove = flags.next().unwrap();
        if remove {
            audit.record(Reason::Prefix, &tx.sequence);
        }
        !remove
    });
}

#[cfg(test)]
mod tests {
    use super::super::key;
    use super::*;

    fn tx(path: &[Handle]) -> Transcript {
        Transcript {
            path: path.to_vec(),
            sequence: Vec::new(),
            mass: 0,
            bridges: 0,
        }
    }

    fn votes(a: Handle, b: Handle, c: Handle) -> Support {
        let mut support = Support::default();
        support.links.insert(key(a, c), 2);
        support.links.insert(key(b, c), 2);
        support
    }

    #[test]
    fn removes_only_terminal_walks_on_either_strand_and_preserves_order() {
        let [a, b, c, d, x] = [0, 1, 2, 3, 4].map(Handle::new);
        let mut paths = vec![
            tx(&[b.rev(), a.rev()]),
            tx(&[a, x]),
            tx(&[b, c]),
            tx(&[a, b, c, d]),
            tx(&[c, d]),
            tx(&[d]),
        ];
        let mut support = votes(a, b, c);
        support.links.extend(votes(d.rev(), c.rev(), b.rev()).links);
        remove_supported_prefixes(&mut paths, &support, &mut Audit::default());
        assert_eq!(
            paths.into_iter().map(|tx| tx.path).collect::<Vec<_>>(),
            [vec![a, x], vec![b, c], vec![a, b, c, d], vec![d]]
        );
    }

    #[test]
    fn requires_repeated_links_to_both_terminal_segments() {
        let [a, b, c] = [0, 1, 2].map(Handle::new);
        for arm in [a, b] {
            let mut support = votes(a, b, c);
            support.links.insert(key(arm, c), 1);
            let mut paths = vec![tx(&[a, b]), tx(&[a, b, c])];
            remove_supported_prefixes(&mut paths, &support, &mut Audit::default());
            assert_eq!(paths.len(), 2);
        }
    }

    #[test]
    fn considers_every_extension_of_the_complete_path() {
        let [a, b, c, d, x] = [0, 1, 2, 3, 4].map(Handle::new);
        let mut paths = vec![tx(&[a, b, c]), tx(&[a, b]), tx(&[x, b]), tx(&[a, b, d])];
        remove_supported_prefixes(&mut paths, &votes(a, b, d), &mut Audit::default());
        assert_eq!(
            paths.into_iter().map(|tx| tx.path).collect::<Vec<_>>(),
            [vec![a, b, c], vec![x, b], vec![a, b, d]]
        );
    }
}
