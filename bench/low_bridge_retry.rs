//! Offline A/B only. One canonical two-sided seed per selected, unused bridge.
//! No feedback from newly accepted walks to selection or extension.
use super::{key, prefix, Extender, Handle, Reason, Transcript};
use mintx_kmer::reverse_complement_sequence;
use std::collections::{HashMap, HashSet};
use std::fmt::Write;

type Pair = (Handle, Handle);

pub(crate) fn canonical(path: &[Handle]) -> Vec<Handle> {
    let rev = path.iter().rev().map(|x| x.rev());
    if rev.clone().lt(path.iter().copied()) {
        rev.collect()
    } else {
        path.to_vec()
    }
}

fn label(h: Handle) -> String {
    format!(
        "{}{}",
        h.index() + 1,
        if h.strand() == 0 { '+' } else { '-' }
    )
}

fn reason(r: Reason) -> &'static str {
    match r {
        Reason::Length => "length",
        Reason::Depth => "depth",
        Reason::Singleton => "singleton",
        Reason::Incomplete => "incomplete",
        Reason::Tail => "tail",
        Reason::Prefix => "prefix",
    }
}

struct Attempt {
    seed: Pair,
    votes: u32,
    status: String,
    length: usize,
}

fn unique<'a>(seen: &mut HashSet<&'a [u8]>, seq: &'a [u8]) -> bool {
    !seen.contains(reverse_complement_sequence(seq).as_slice()) && seen.insert(seq)
}

impl Extender<'_> {
    fn propose_bridge(
        &mut self,
        attempt: &mut Attempt,
        seen: &mut HashSet<Vec<Handle>>,
        emitted: &[bool],
        config: &crate::Config,
        fragment_limit: usize,
        walk_limit: usize,
    ) -> Result<Transcript, String> {
        let (a, b) = attempt.seed;
        let pos = self.walk(&[a, b]);
        debug_assert_eq!(&self.path[pos - 1..=pos], &[a, b]);
        let path = canonical(&self.path);
        if let Some(&(r, len)) = self.audit.rejected.get(&path) {
            attempt.length = len;
            return Err(format!("prior_{}", reason(r)));
        }
        if !seen.insert(path) {
            return Err("repeat".into());
        }
        if self.path[1..self.path.len() - 1]
            .iter()
            .any(|&x| self.repeated_cross(x))
            || self.isolated_cross(pos - 1, emitted)
            || self.isolated_cross(pos, emitted)
        {
            return Err("cross".into());
        }
        if !self.witnessed() {
            return Err("witness".into());
        }
        // Use transcript's spelling and cutoffs without charging the normal audit.
        let (sequence, mass, bridges) = self.spell();
        let len = sequence.len();
        attempt.length = len;
        if len < config.min_len {
            return Err("length".into());
        }
        if !self.supported((len - self.graph.k) as u64, mass) {
            return Err("depth".into());
        }
        let tx = Transcript {
            sequence,
            mass,
            bridges,
            path: self.path.clone(),
        };
        if len < walk_limit {
            if self.incomplete(&tx, fragment_limit, self.support.high_depth) {
                return Err("incomplete".into());
            }
            if len >= fragment_limit && self.weak_tail(&tx) {
                return Err("tail".into());
            }
            if config.prune_shallow_fragments {
                if let Some(r) = self.partial_walk(&tx, fragment_limit) {
                    return Err(reason(r).into());
                }
            }
        }
        Ok(tx)
    }

    pub(super) fn retry_bridges(
        &mut self,
        paths: &mut Vec<Transcript>,
        config: &crate::Config,
        fragment_limit: usize,
        walk_limit: usize,
    ) -> String {
        let base = paths.len();
        let mut used = HashSet::new();
        let mut emitted = vec![false; self.graph.segments.len()];
        for tx in paths.iter() {
            for h in &tx.path {
                emitted[h.index()] = true;
            }
            used.extend(tx.path.windows(2).map(|w| key(w[0], w[1])));
        }
        let mut trials = Vec::new();
        let mut eligible = 0;
        for (&a, link) in &self.bridges.links {
            let b = link.next;
            if a.index() == b.index() || key(a, b) != (a, b) {
                continue;
            }
            let votes = self.support.get(a, b);
            if votes < 2 {
                continue;
            }
            eligible += 1;
            if !used.contains(&(a, b)) {
                trials.push(Attempt {
                    seed: (a, b),
                    votes,
                    status: String::new(),
                    length: 0,
                });
            }
        }
        trials.sort_unstable_by_key(|trial| trial.seed);
        let mut seen = HashSet::new();
        let mut pending = Vec::new();
        for (i, trial) in trials.iter_mut().enumerate() {
            match self.propose_bridge(
                trial,
                &mut seen,
                &emitted,
                config,
                fragment_limit,
                walk_limit,
            ) {
                Err(status) => trial.status = status,
                Ok(tx) => {
                    pending.push(i);
                    paths.push(tx);
                }
            }
        }
        let mut crossed = HashMap::<Pair, Vec<String>>::new();
        if !pending.is_empty() {
            // Evaluate prefix suppression jointly but never remove an old record.
            let redundant = prefix::redundant(paths, &self.support);
            let proposed = paths.split_off(base);
            let mut keep = vec![false; proposed.len()];
            {
                let mut sequences: HashSet<_> =
                    paths.iter().map(|tx| tx.sequence.as_slice()).collect();
                for (j, tx) in proposed.iter().enumerate() {
                    let trial = &mut trials[pending[j]];
                    if redundant[base + j] {
                        trial.status = "prefix".into();
                    } else if !unique(&mut sequences, &tx.sequence) {
                        trial.status = "duplicate".into();
                    } else {
                        keep[j] = true;
                        trial.status = "emit".into();
                    }
                }
            }
            for (tx, save) in proposed.into_iter().zip(keep) {
                if save {
                    let id = format!("tx{}", paths.len() + 1);
                    for w in tx.path.windows(2) {
                        crossed.entry(key(w[0], w[1])).or_default().push(id.clone());
                    }
                    paths.push(tx);
                }
            }
        }
        let mut log = format!(
            "retry-summary {} {} {} {}\n",
            self.bridges.len(),
            eligible,
            trials.len(),
            paths.len() - base
        );
        for trial in trials {
            let (a, b) = trial.seed;
            let link = self.bridges.next(a).unwrap();
            let records = crossed
                .get(&(a, b))
                .map_or_else(|| ".".into(), |ids| ids.join(","));
            writeln!(
                log,
                "retry {} {} {} {} {} {} {} {}",
                label(a),
                label(b),
                trial.votes,
                link.overlap,
                u8::from(link.fragment),
                trial.status,
                trial.length,
                records
            )
            .unwrap();
        }
        log
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Builder;
    use crate::paths::{Audit, Bridges, Compact, Support};

    // Exercise real fragment translation, overlap selection, walk and spelling.
    // Withhold the original seed to create a known unused bridge.
    fn fixture(votes: usize, minimum: usize, prior: bool) -> String {
        let mut state = 1337u64;
        let seq: Vec<_> = (0..190)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(state >> 62) as usize]
            })
            .collect();
        let mut builder = Builder::new(25);
        for _ in 0..votes {
            builder.add_read(&seq[..100]).unwrap();
            builder.add_read(&seq[90..]).unwrap();
            builder.fragments.finish_fragment();
        }
        let (graph, mut fragments) = builder.finish();
        let (mut graph, translation, _) =
            Compact::build(graph, std::mem::take(&mut fragments.tails));
        let n = graph.segments.len();
        let config = crate::Config {
            min_len: minimum,
            ..crate::Config::new("in", "out")
        };
        let support = Support::build(
            fragments,
            translation,
            n,
            config.high_depth,
            Default::default(),
            1,
            None,
        )
        .unwrap();
        let bridges = Bridges::build(&mut graph, &support, 1).unwrap();
        assert_eq!(bridges.len(), 1);
        let mut audit = Audit::default();
        if prior {
            let (&a, b) = bridges.links.iter().next().unwrap();
            audit.record_walk(Reason::Tail, &[b.next.rev(), a.rev()], &seq);
        }
        let mut ext = Extender {
            graph: &graph,
            audit: &mut audit,
            support,
            bridges,
            path: Vec::new(),
            on_path: vec![false; n],
        };
        let mut paths = Vec::new();
        let log = ext.retry_bridges(&mut paths, &config, 0, 0);
        assert!(ext.on_path.iter().all(|v| !v));
        if votes >= 2 && minimum <= 190 && !prior {
            assert_eq!(paths.len(), 1);
            assert!(
                paths[0].sequence == seq || paths[0].sequence == reverse_complement_sequence(&seq)
            );
            assert_eq!(paths[0].bridges, 1);
            assert_eq!(
                ext.retry_bridges(&mut paths, &config, 0, 0),
                "retry-summary 1 1 0 0\n"
            );
        } else {
            assert!(paths.is_empty());
        }
        log
    }

    #[test]
    fn reciprocal_pair_once_then_used() {
        let trace = fixture(2, 190, false);
        assert!(trace.starts_with("retry-summary 1 1 1 1\n"));
        assert!(trace.ends_with("2 10 1 emit 190 tx1\n"));
    }

    #[test]
    fn one_vote_and_short_walk_and_prior_tail() {
        assert_eq!(fixture(1, 100, false), "retry-summary 1 0 0 0\n");
        assert!(fixture(2, 191, false).ends_with("length 190 .\n"));
        assert!(fixture(2, 100, true).ends_with("prior_tail 190 .\n"));
    }

    #[test]
    fn same_and_reverse_are_duplicates() {
        let mut seen = HashSet::new();
        assert!(unique(&mut seen, b"ACCA"));
        assert!(!unique(&mut seen, b"ACCA"));
        assert!(!unique(&mut seen, b"TGGT"));
        assert!(unique(&mut seen, b"TTGT"));
        let [x, y, z] = [1, 2, 3].map(Handle::new);
        assert_eq!(
            canonical(&[x, y, z]),
            canonical(&[z.rev(), y.rev(), x.rev()])
        );
        assert_ne!(canonical(&[x, y]), canonical(&[x, y.rev()]));
    }
}
