//! Read-only, disposable extension of the exact-walk probe.
use super::{Gap, Graph, Handle, Seed, STEP};
use std::collections::{HashMap, HashSet};
use std::fs::{read_to_string, File};
use std::io::{BufWriter, Write};
use std::sync::OnceLock;

type Targets = Vec<(String, Vec<u8>)>;

pub(super) fn targets() -> &'static Targets {
    static LIST: OnceLock<Targets> = OnceLock::new();
    LIST.get_or_init(|| {
        if !std::path::Path::new("coverage").exists() {
            return vec![];
        }
        read_to_string("coverage")
            .unwrap()
            .lines()
            .map(|line| {
                let (name, seq) = line.split_once('\t').unwrap();
                (name.into(), seq.as_bytes().to_vec())
            })
            .collect()
    })
}

// Inventory the proposed exception on the original graph without making
// edits. Count physical edges once across the two possible nominations.
#[derive(Default)]
struct Census {
    weak: HashMap<usize, u32>,
    paired: HashSet<usize>,
    paths: HashSet<Vec<Handle>>,
}

fn bounded(g: &Graph, v: Handle) -> bool {
    [v, v.rev()]
        .into_iter()
        .all(|h| g.outgoing(h).take(9).count() <= 8)
}

impl Census {
    fn candidate(&self, g: &Graph, e: Handle) -> bool {
        g.count(e) >= 2 && g.varied_starts(e) && self.weak.contains_key(&e.index())
    }

    // Bound the *total* number of extensions examined per oriented start,
    // including dead/revisited ones. Distance is between left seed offsets.
    fn visit(&mut self, g: &Graph, path: &mut Vec<Handle>, dist: usize, budget: &mut usize) {
        let prev = *path.last().unwrap();
        let next_dist = dist + g.gap(prev);
        if next_dist > 2 * g.k {
            return;
        }
        for edge in g.outgoing(g.end(prev)) {
            if *budget == 0 {
                return;
            }
            *budget -= 1;
            let v = g.end(edge);
            if v.index() == g.end(path[0].rev()).index()
                || path.iter().any(|&e| v.index() == g.end(e).index())
                || !bounded(g, v)
            {
                continue;
            }
            path.push(edge);
            if self.candidate(g, edge) {
                self.paired.extend([path[0].index(), edge.index()]);
                self.paths.insert(path.clone());
                self.paths
                    .insert(path.iter().rev().map(|h| h.rev()).collect());
            }
            self.visit(g, path, next_dist, budget);
            path.pop();
        }
    }

    fn measure(g: &Graph) -> Self {
        let mut census = Self::default();
        for v in g.states().filter(|&v| g.fork(v)) {
            let high = g.outgoing(v).map(|e| g.count(e)).max().unwrap();
            if high < 20 {
                continue;
            }
            for e in g.outgoing(v).filter(|&e| g.count(e) <= 15.min(high / 20)) {
                let old = census.weak.entry(e.index()).or_default();
                *old = (*old).max(high);
            }
        }
        let starts: Vec<_> = census
            .weak
            .keys()
            .map(|&i| Handle::new(i))
            .filter(|&e| census.candidate(g, e))
            .collect();
        for &edge in &starts {
            let (a, b) = (g.end(edge.rev()), g.end(edge));
            if a.index() != b.index() && bounded(g, a) && bounded(g, b) {
                for first in [edge, edge.rev()] {
                    let mut budget = 64;
                    census.visit(g, &mut vec![first], 0, &mut budget);
                }
            }
        }
        writeln!(
            File::create("census").unwrap(),
            "{} {} {}",
            census.weak.len(),
            starts.len(),
            census.paired.len()
        )
        .unwrap();
        census
    }

    fn nominations(&self, g: &Graph, steps: &[Handle], seeds: &[Seed]) -> String {
        let mut hits = vec![];
        for (i, &e) in steps.iter().enumerate() {
            let Some(high) = self.weak.get(&e.index()) else {
                continue;
            };
            let paired = self.paired.contains(&e.index());
            let mut mates = vec![];
            if paired {
                // Also require the actual intervening sequence for a
                // same-reference witness. Check the reverse discoveries too.
                for j in i + 1..steps.len() {
                    if steps[j] == Handle::NONE || seeds[j].pos - seeds[i].pos > 2 * g.k + STEP {
                        break;
                    }
                    if self.paired.contains(&steps[j].index()) && self.paths.contains(&steps[i..=j])
                    {
                        mates.push(seeds[j].pos.to_string());
                    }
                }
            }
            hits.push(format!(
                "{}:{}:{}:{}:{}:{}",
                seeds[i].pos,
                g.count(e),
                high,
                g.varied_starts(e) as u8,
                paired as u8,
                mates.join("+")
            ));
        }
        hits.join(",")
    }
}

// At each snapshot return a mask on exactly the same full-reference grid.
// A gap over STEP spans ambiguity and can never connect successive seeds.
pub(super) fn snapshot(
    g: &Graph,
    stage: &str,
    lists: &[Vec<Seed>],
    node: impl Fn(&Seed) -> Handle,
    gaps: &mut Vec<Gap>,
    offset: usize,
) {
    let census = (stage == "built").then(|| Census::measure(g));
    let mut out = BufWriter::new(File::create(format!("coverage.{stage}")).unwrap());
    for (j, ((name, _), seeds)) in targets().iter().zip(lists).enumerate() {
        let mut steps = Vec::new();
        let mut mask = String::new();
        let mut last: Option<(usize, Handle)> = None;
        for (i, w) in seeds.windows(2).enumerate() {
            let (a, b) = (node(&w[0]), node(&w[1]));
            let gap = w[1].pos - w[0].pos;
            let edge = if a == Handle::NONE || b == Handle::NONE || gap > STEP {
                None
            } else {
                g.outgoing(a).find(|&e| g.end(e) == b && g.gap(e) == gap)
            };
            mask.push(match (edge, gap > STEP) {
                (_, true) => 'x',
                (Some(_), _) => '1',
                _ => '0',
            });
            if let Some(e) = edge {
                if let Some((n, prev)) = last {
                    if n < i && stage == "simplified" {
                        gaps.push((offset + j, seeds[n].pos, prev, e));
                    }
                }
                last = Some((i + 1, e));
            }
            steps.push(edge.unwrap_or(Handle::NONE));
        }
        let coords = seeds
            .iter()
            .map(|s| s.pos.to_string())
            .collect::<Vec<_>>()
            .join(",");
        let lost = census
            .as_ref()
            .map(|c| c.nominations(g, &steps, seeds))
            .unwrap_or_default();
        writeln!(out, "{name}\t{coords}\t{mask}\t{lost}").unwrap();
    }
    out.flush().unwrap();
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Builder;

    #[test]
    fn offset_diversity_and_a_connected_short_pair_are_required() {
        let mut state = 33u64;
        let seq: Vec<_> = (0..220)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(state >> 62) as usize]
            })
            .collect();
        for (shift, mutations, expected) in [
            (0, vec![110], 0),
            (1, vec![110], 2),
            (1, (60..160).collect(), 0),
        ] {
            let mut minor = seq.clone();
            for pos in mutations {
                minor[pos] = if minor[pos] == b'A' { b'C' } else { b'A' };
            }
            let mut builder = Builder::new(25);
            for _ in 0..60 {
                builder.add_read(&seq).unwrap();
            }
            builder.add_read(&minor).unwrap();
            builder.add_read(&minor[shift..]).unwrap();
            let (mut g, _) = builder.finish();
            let census = Census::measure(&g);
            assert_eq!(census.weak.len(), 2);
            assert_eq!(census.paired.len(), expected);
            assert_eq!(g.simplify().low_fraction, 2);
            for &idx in census.weak.keys() {
                assert_eq!(g.count(Handle::new(idx)), 0);
            }
        }
    }
}
