//! Fractional fragment counts for read quantification.
//! A class contributes its multiplicity once, regardless of the number of hits.
mod refine;
mod subsets;
use std::collections::BTreeMap;

const MAX_STEPS: usize = 12_000;

type WeightedClass = (Vec<(usize, f64)>, u64);

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

#[derive(Default)]
pub(crate) struct Classes {
    unique: Vec<u64>,
    shared: BTreeMap<Vec<usize>, u64>,
    weighted: Vec<WeightedClass>,
}

pub(crate) struct Estimate {
    pub unique: Vec<u64>,
    pub ambiguous: Vec<u64>,
    pub counts: Vec<f64>,
    pub iterations: usize,
    pub converged: bool,
}

impl Classes {
    pub fn new(n: usize) -> Self {
        Self {
            unique: vec![0; n],
            ..Self::default()
        }
    }

    /// Caller supplies distinct transcript indices in ascending order.
    pub fn add(&mut self, ids: &[usize], count: u64) {
        debug_assert!(ids.windows(2).all(|w| w[0] < w[1]));
        match ids {
            [] => {}
            &[id] => self.unique[id] += count,
            _ => {
                if let Some(n) = self.shared.get_mut(ids) {
                    *n += count;
                } else {
                    self.shared.insert(ids.to_vec(), count);
                }
            }
        }
    }

    /// Relative placement likelihoods, before dividing by effective length.
    pub fn add_weighted(&mut self, weights: Vec<(usize, f64)>, count: u64) {
        debug_assert!(weights.windows(2).all(|w| w[0].0 < w[1].0));
        debug_assert!(weights.len() >= 2 && weights.iter().all(|&(_, w)| w > 0.0 && w.is_finite()));
        self.weighted.push((weights, count));
    }

    /// Stable order for resampling. Skip unsupported targets, which can
    /// greatly outnumber the observed classes on a sparse catalog.
    pub fn multiplicities(&self) -> impl Iterator<Item = u64> + '_ {
        self.unique
            .iter()
            .copied()
            .filter(|&n| n != 0)
            .chain(self.shared.values().copied())
            .chain(self.weighted.iter().map(|c| c.1))
    }

    /// Preserve the original relative weights. Omit absent classes so that
    /// the replicate can split into smaller, independently solved components.
    pub fn resampled(&self, counts: &[u64]) -> Self {
        let mut draws = counts.iter().copied();
        let mut sample = Self::new(self.unique.len());
        for (i, &n) in self.unique.iter().enumerate() {
            if n != 0 {
                sample.unique[i] = draws.next().unwrap();
            }
        }
        for ids in self.shared.keys() {
            let n = draws.next().unwrap();
            if n != 0 {
                sample.add(ids, n);
            }
        }
        for (weights, _) in &self.weighted {
            let n = draws.next().unwrap();
            if n != 0 {
                sample.add_weighted(weights.clone(), n);
            }
        }
        debug_assert!(draws.next().is_none());
        sample
    }

    pub fn fit(self, effective: &[f64]) -> Estimate {
        self.fit_with_limit(effective, MAX_STEPS)
    }

    pub(crate) fn fit_with_limit(self, effective: &[f64], limit: usize) -> Estimate {
        debug_assert_eq!(effective.len(), self.unique.len());
        debug_assert!(effective.iter().all(|&n| n >= 1.0 && n.is_finite()));
        let mut result = Estimate {
            counts: self.unique.iter().map(|&n| n as f64).collect(),
            ambiguous: vec![0; self.unique.len()],
            unique: self.unique,
            iterations: 0,
            converged: true,
        };
        // A fragment never links two different components. Solving them
        // separately keeps difficult repeats from slowing unrelated loci.
        let mut parent: Vec<_> = (0..effective.len()).collect();
        let mut shared = self.weighted;
        shared.extend(
            self.shared
                .into_iter()
                .map(|(ids, count)| (ids.into_iter().map(|i| (i, 1.0)).collect(), count)),
        );
        for (members, n) in &mut shared {
            let head = root(&mut parent, members[0].0);
            for (i, w) in members {
                let other = root(&mut parent, *i);
                parent[other] = head;
                result.ambiguous[*i] += *n;
                *w /= effective[*i];
            }
        }
        let mut groups = BTreeMap::<usize, Vec<WeightedClass>>::new();
        for (ids, n) in shared {
            groups
                .entry(root(&mut parent, ids[0].0))
                .or_default()
                .push((ids, n));
        }
        let mut local = vec![usize::MAX; effective.len()];
        for (_, mut group) in groups {
            let mut active = Vec::new();
            for (ids, _) in &mut group {
                for (i, _) in ids {
                    if local[*i] == usize::MAX {
                        local[*i] = active.len();
                        active.push(*i);
                    }
                    *i = local[*i];
                }
            }
            let fixed: Vec<_> = active.iter().map(|&i| result.unique[i] as f64).collect();
            let (counts, steps, ok) = solve(&group, &fixed, limit);
            for (i, n) in active.into_iter().zip(counts) {
                result.counts[i] = n;
            }
            result.iterations = result.iterations.max(steps);
            result.converged &= ok;
        }
        result
    }
}

fn solve(shared: &[WeightedClass], fixed: &[f64], limit: usize) -> (Vec<f64>, usize, bool) {
    let mut counts = fixed.to_vec();
    for (ids, n) in shared {
        for &(i, _) in ids {
            counts[i] += *n as f64 / ids.len() as f64;
        }
    }
    // Bound the change in total fragment mass, including rare targets.
    let mass: f64 = counts.iter().sum();
    let tolerance = 1e-7 * mass;
    let mut iterations = 0;
    let mut converged = false;
    let mut matrix = subsets::Subsets::new(shared, fixed.len());
    let step = |from: &[f64], to: &mut [f64], matrix: &mut Option<subsets::Subsets>| {
        to.copy_from_slice(fixed);
        if let Some(m) = matrix {
            return m.step(from, to);
        }
        for (members, n) in shared {
            let total: f64 = members.iter().map(|&(i, w)| w * from[i]).sum();
            for &(i, w) in members {
                to[i] += *n as f64 * (w * from[i]) / total;
            }
        }
    };
    let likelihood = |x: &[f64], matrix: &mut Option<subsets::Subsets>| {
        let mut ll = 0.0;
        for i in 0..fixed.len() {
            if fixed[i] > 0.0 {
                ll += fixed[i] * x[i].ln();
            }
        }
        if let Some(m) = matrix {
            return ll + m.likelihood(x);
        }
        for (members, n) in shared {
            ll += *n as f64 * members.iter().map(|&(i, w)| w * x[i]).sum::<f64>().ln();
        }
        ll
    };
    let mut first = fixed.to_vec();
    let mut second = fixed.to_vec();
    let mut proposal = fixed.to_vec();
    while !converged && iterations + 2 <= limit {
        step(&counts, &mut first, &mut matrix);
        step(&first, &mut second, &mut matrix);
        iterations += 2;
        // Always measure the ordinary EM residual, never the extrapolation.
        converged = second
            .iter()
            .zip(&first)
            .map(|(a, b)| (a - b).abs())
            .sum::<f64>()
            < tolerance;
        if !converged && iterations < limit {
            // Squared extrapolation for nearly indistinguishable isoforms.
            // Reject steps that lower the likelihood. A positive floor
            // keeps a class alive even when all of its targets lack unique reads.
            let mut rr = 0.0;
            let mut vv = 0.0;
            for i in 0..fixed.len() {
                let r = first[i] - counts[i];
                rr += r * r;
                vv += (second[i] - first[i] - r).powi(2);
            }
            let alpha = (rr / vv).sqrt().clamp(1.0, 1000.0);
            let mut sum = 0.0;
            for i in 0..fixed.len() {
                let r = first[i] - counts[i];
                let v = second[i] - first[i] - r;
                proposal[i] = (counts[i] + alpha * (2.0 * r + alpha * v))
                    .max(fixed[i])
                    .max(1e-12);
                sum += proposal[i];
            }
            for value in &mut proposal {
                *value *= mass / sum;
            }
            // Limit the extra line searches to one three-step cycle per
            // target at the end of a stalled small fit. A transfer must
            // still pass the likelihood check and a fresh ordinary pair.
            if fixed.len() <= 32 && (3..=3 * fixed.len()).contains(&(limit - iterations)) {
                refine::transfer(shared, fixed, &first, &second, &mut counts);
                if likelihood(&counts, &mut matrix) > likelihood(&proposal, &mut matrix) {
                    std::mem::swap(&mut counts, &mut proposal);
                }
            }
            step(&proposal, &mut first, &mut matrix);
            iterations += 1;
            if likelihood(&first, &mut matrix) >= likelihood(&second, &mut matrix) {
                std::mem::swap(&mut first, &mut second);
            }
        }
        std::mem::swap(&mut counts, &mut second);
    }
    (counts, iterations, converged)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn slow_weighted_split_reaches_optimum_and_passes_ordinary_em() {
        let weights = [1., 0.99999, 0.9, 0.995, 0.993];
        let mut classes = Classes::new(5);
        classes.add(&[2], 3);
        classes.add_weighted(weights.into_iter().enumerate().collect(), 97);
        let fit = classes.fit(&[1.; 5]);
        assert!(fit.converged && fit.iterations < MAX_STEPS);
        let x = &fit.counts;
        assert!(x.iter().all(|&v| v.is_finite() && v >= 0.));
        assert!((x.iter().sum::<f64>() - 100.).abs() < 1e-10);
        // Only targets 0 and 2 can have mass at the maximum.
        // Maximizing 3 log(y) + 97 log(100 - 0.1 y) gives y = 30 on 2.
        assert!((x[0] - 70.).abs() < 0.001 && (x[2] - 30.).abs() < 0.001);
        let total: f64 = x.iter().zip(weights).map(|(a, w)| a * w).sum();
        let residual: f64 = (0..5)
            .map(|i| (fit.unique[i] as f64 + 97. * x[i] * weights[i] / total - x[i]).abs())
            .sum();
        assert!(residual < 1e-7 * 100., "{residual}");
    }

    #[test]
    fn conserves_counts_and_shares_in_proportion_to_unique_evidence() {
        let mut classes = Classes::new(3);
        classes.add(&[0], 10);
        classes.add(&[1], 30);
        classes.add(&[0, 1], 4);
        classes.add(&[0, 1], 56);
        classes.add(&[], 1000);
        let est = classes.fit(&[500.0; 3]);
        assert!(est.converged);
        assert_eq!(est.unique, [10, 30, 0]);
        assert_eq!(est.ambiguous, [60, 60, 0]);
        assert!((est.counts[0] - 25.0).abs() < 0.001);
        assert!((est.counts.iter().sum::<f64>() - 100.0).abs() < 1e-9);
        assert_eq!(est.counts[2], 0.0);
    }

    #[test]
    fn symmetric_targets_stay_ambiguous_and_effective_lengths_matter() {
        let mut classes = Classes::new(4);
        classes.add(&[0, 1], 50);
        classes.add(&[2, 3], 50);
        classes.add(&[2], 10);
        classes.add(&[3], 10);
        let est = classes.fit(&[300., 300., 300., 600.]);
        assert_eq!(est.counts[..2], [25., 25.]);
        assert!(est.counts[2] > est.counts[3]);
        assert!(est.iterations > 1 && est.converged);
    }
}
