use super::*;

fn reference(path: Vec<OrientedUnitig>) -> Vec<OrientedUnitig> {
    let reverse = path.iter().rev().map(|u| u.reverse()).collect::<Vec<_>>();
    if reverse < path {
        reverse
    } else {
        path
    }
}

fn reverse(path: &[OrientedUnitig]) -> Vec<OrientedUnitig> {
    path.iter().rev().map(|u| u.reverse()).collect()
}

fn step(seed: &mut u64) -> u64 {
    *seed ^= *seed << 13;
    *seed ^= *seed >> 7;
    *seed ^= *seed << 17;
    *seed
}

#[test]
fn canonical_matches_allocating_reference_for_boundaries_and_random_paths() {
    let u = OrientedUnitig {
        id: 0,
        forward: false,
    };
    let v = OrientedUnitig {
        id: usize::MAX,
        forward: true,
    };
    let mut paths = vec![
        vec![],
        vec![u],
        vec![u.reverse()],
        vec![v],
        vec![v.reverse()],
        vec![u, u.reverse()],
        vec![u, v, v.reverse(), u.reverse()],
        vec![u; 64],
        vec![v; 65],
    ];
    let mut seed = 0x1293_4567_89ab_cdef;
    for i in 0..20_000 {
        let len = i % 129;
        paths.push(
            (0..len)
                .map(|_| {
                    let n = step(&mut seed);
                    OrientedUnitig {
                        id: (n >> 1) as usize % 17,
                        forward: n & 1 != 0,
                    }
                })
                .collect(),
        );
    }
    for path in paths {
        let expected = reference(path.clone());
        assert_eq!(canonical_path(path.clone()), expected);
        assert_eq!(canonical_path(reverse(&path)), expected);
        assert_eq!(canonical_path(expected.clone()), expected);
        let mut spare = Vec::with_capacity(path.len() + 4096);
        spare.extend_from_slice(&path);
        assert_eq!(canonical_path(spare), expected);
    }
}

#[derive(Default)]
struct ReferenceGraph {
    classes: Vec<EvidenceClass>,
    stats: EvidenceStats,
}

impl ReferenceGraph {
    fn class_mut(&mut self, path: Vec<OrientedUnitig>) -> &mut EvidenceClass {
        let path = reference(path);
        let index = if let Some(i) = self.classes.iter().position(|c| c.path == path) {
            i
        } else {
            self.classes.push(EvidenceClass {
                path,
                ..EvidenceClass::default()
            });
            self.classes.len() - 1
        };
        &mut self.classes[index]
    }
    fn add(&mut self, path: Vec<OrientedUnitig>, kind: usize) {
        if path.is_empty() {
            if kind == 0 {
                self.stats.unthreaded_reads += 1;
            }
            return;
        }
        match kind {
            0 => self.stats.threaded_reads += 1,
            1 => self.stats.threaded_long_reads += 1,
            _ => (),
        }
        let class = self.class_mut(path);
        match kind {
            0 => class.read_support = class.read_support.saturating_add(1),
            1 => class.long_support = class.long_support.saturating_add(1),
            _ => class.pair_support = class.pair_support.saturating_add(1),
        }
    }
    fn merge(&mut self, other: Self) {
        for class in other.classes {
            let target = self.class_mut(class.path);
            target.read_support = target.read_support.saturating_add(class.read_support);
            target.pair_support = target.pair_support.saturating_add(class.pair_support);
            target.long_support = target.long_support.saturating_add(class.long_support);
        }
        self.stats.threaded_reads += other.stats.threaded_reads;
        self.stats.unthreaded_reads += other.stats.unthreaded_reads;
        self.stats.threaded_long_reads += other.stats.threaded_long_reads;
    }
    fn assert_matches(&self, actual: &EvidenceHypergraph) {
        assert_eq!(self.classes.len(), actual.classes.len());
        assert_eq!(self.stats, actual.stats);
        for (index, (a, b)) in self.classes.iter().zip(&actual.classes).enumerate() {
            assert_eq!(a.path, b.path);
            assert_eq!(a.read_support, b.read_support);
            assert_eq!(a.pair_support, b.pair_support);
            assert_eq!(a.long_support, b.long_support);
            assert_eq!(actual.class_index.get(&a.path), Some(&index));
        }
    }
}

#[test]
fn canonical_preserves_evidence_class_order_support_and_merge() {
    let mut actual = EvidenceHypergraph::default();
    let mut expected = ReferenceGraph::default();
    let mut seed = 0x9234_5678_abcdef12;
    let paths: Vec<Vec<_>> = (0..512)
        .map(|i| {
            (0..i % 9)
                .map(|_| {
                    let n = step(&mut seed);
                    OrientedUnitig {
                        id: (n >> 1) as usize % 13,
                        forward: n & 1 != 0,
                    }
                })
                .collect()
        })
        .collect();
    for shard in 0..5 {
        let mut a = EvidenceHypergraph::default();
        let mut e = ReferenceGraph::default();
        for i in 0..4096 {
            let original = &paths[(i * 17 + shard * 23) % paths.len()];
            let path = if i % 2 == 0 {
                original.clone()
            } else {
                reverse(original)
            };
            let kind = (i + shard) % 3;
            e.add(path.clone(), kind);
            match kind {
                0 => a.add_read(path),
                1 => a.add_long_read(path),
                _ if !path.is_empty() => {
                    let class = a.class_mut(path);
                    class.pair_support = class.pair_support.saturating_add(1);
                }
                _ => (),
            }
        }
        e.assert_matches(&a);
        actual.merge(a);
        expected.merge(e);
        expected.assert_matches(&actual);
    }
    let path = paths.iter().find(|p| !p.is_empty()).unwrap();
    actual.class_mut(path.clone()).read_support = u32::MAX;
    expected.class_mut(path.clone()).read_support = u32::MAX;
    actual.add_read(reverse(path));
    expected.add(reverse(path), 0);
    expected.assert_matches(&actual);
}

#[test]
fn canonical_retained_classes_do_not_keep_spare_input_capacity() {
    let mut evidence = EvidenceHypergraph::default();
    for id in 0..8 {
        for forward in [false, true] {
            let mut path = Vec::with_capacity(4096);
            path.push(OrientedUnitig { id, forward });
            evidence.add_read(path);
        }
    }
    assert_eq!(evidence.classes.len(), 8);
    for class in &evidence.classes {
        assert_eq!(class.path.capacity(), class.path.len());
        assert_eq!(class.read_support, 2);
    }
    for path in evidence.class_index.keys() {
        assert_eq!(path.capacity(), path.len());
    }
}
