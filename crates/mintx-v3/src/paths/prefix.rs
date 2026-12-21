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
    use super::super::{key, links};
    use super::*;

    fn tx(path: &[Handle]) -> Transcript {
        Transcript {
            path: path.to_vec(),
            sequence: Vec::new(),
            mass: 0,
            bridges: 0,
        }
    }

    fn votes(pairs: &[(Handle, Handle, usize)]) -> Support {
        let mut counter = links::Counter::new(5);
        for &(a, b, n) in pairs {
            for _ in 0..n {
                counter.add(key(a, b));
            }
        }
        Support {
            links: counter.finish(),
            ..Support::default()
        }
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
        let support = votes(&[(a, c, 2), (b, c, 2), (d.rev(), b.rev(), 2)]);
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
            let support = votes(&[
                (a, c, if arm == a { 1 } else { 2 }),
                (b, c, if arm == b { 1 } else { 2 }),
            ]);
            let mut paths = vec![tx(&[a, b]), tx(&[a, b, c])];
            remove_supported_prefixes(&mut paths, &support, &mut Audit::default());
            assert_eq!(paths.len(), 2);
        }
    }

    #[test]
    fn considers_every_extension_of_the_complete_path() {
        let [a, b, c, d, x] = [0, 1, 2, 3, 4].map(Handle::new);
        let mut paths = vec![tx(&[a, b, c]), tx(&[a, b]), tx(&[x, b]), tx(&[a, b, d])];
        remove_supported_prefixes(
            &mut paths,
            &votes(&[(a, d, 2), (b, d, 2)]),
            &mut Audit::default(),
        );
        assert_eq!(
            paths.into_iter().map(|tx| tx.path).collect::<Vec<_>>(),
            [vec![a, b, c], vec![x, b], vec![a, b, d]]
        );
    }
}
