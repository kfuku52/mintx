//! Fractional fragment counts shared by graph evidence and read quantification.
//! A class contributes its multiplicity once, regardless of the number of hits.
use std::collections::BTreeMap;

const MAX_STEPS: usize = 12_000;

#[derive(Default)]
pub(crate) struct Classes {
    unique: Vec<u64>,
    shared: BTreeMap<Vec<usize>, u64>,
    weighted: Vec<(Vec<(usize, f64)>, u64)>,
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

    /// For paired placements which imply different insert lengths.
    pub fn add_weighted(&mut self, weights: Vec<(usize, f64)>, count: u64) {
        debug_assert!(weights.len() >= 2 && weights.iter().all(|&(_, w)| w > 0.0 && w.is_finite()));
        self.weighted.push((weights, count));
    }

    pub fn fit(self, effective: &[f64]) -> Estimate {
        debug_assert_eq!(effective.len(), self.unique.len());
        debug_assert!(effective.iter().all(|&n| n >= 1.0 && n.is_finite()));
        let mut ambiguous = vec![0; self.unique.len()];
        let fixed: Vec<_> = self.unique.iter().map(|&n| n as f64).collect();
        let mut counts = fixed.clone();
        let mut shared = self.weighted;
        shared.extend(
            self.shared
                .into_iter()
                .map(|(ids, count)| (ids.into_iter().map(|i| (i, 1.0)).collect(), count)),
        );
        for (ids, n) in &shared {
            for &(i, _) in ids {
                ambiguous[i] += n;
                counts[i] += *n as f64 / ids.len() as f64;
            }
        }
        let active: Vec<_> = (0..counts.len()).filter(|&i| ambiguous[i] > 0).collect();
        // Bound the change in total fragment mass, including rare targets.
        let tolerance = 1e-7 * counts.iter().sum::<f64>();
        let mut iterations = 0;
        let mut converged = active.is_empty();
        // Precompute the length-corrected weights. Ordered classes make
        // floating-point reductions independent of scheduling and hash order.
        for (members, _) in &mut shared {
            for (i, w) in members {
                *w /= effective[*i];
            }
        }
        let step = |from: &[f64], to: &mut [f64]| {
            for &i in &active {
                to[i] = fixed[i];
            }
            for (members, n) in &shared {
                let total: f64 = members.iter().map(|&(i, w)| w * from[i]).sum();
                for &(i, w) in members {
                    to[i] += *n as f64 * (w * from[i]) / total;
                }
            }
        };
        let likelihood = |x: &[f64]| {
            let mut ll = 0.0;
            for &i in &active {
                if fixed[i] > 0.0 {
                    ll += fixed[i] * x[i].ln();
                }
            }
            for (members, n) in &shared {
                ll += *n as f64 * members.iter().map(|&(i, w)| w * x[i]).sum::<f64>().ln();
            }
            ll
        };
        let mut first = fixed.clone();
        let mut second = fixed.clone();
        let mut proposal = fixed.clone();
        let mass: f64 = active.iter().map(|&i| counts[i]).sum();
        while !converged && iterations < MAX_STEPS {
            step(&counts, &mut first);
            step(&first, &mut second);
            iterations += 2;
            // Always measure the ordinary EM residual, never the extrapolation.
            converged = active
                .iter()
                .map(|&i| (second[i] - first[i]).abs())
                .sum::<f64>()
                < tolerance;
            if !converged && iterations < MAX_STEPS {
                // Squared extrapolation for nearly indistinguishable isoforms.
                // Reject steps that lower the likelihood. A positive floor
                // keeps a class alive even when all of its targets lack unique reads.
                let mut rr = 0.0;
                let mut vv = 0.0;
                for &i in &active {
                    let r = first[i] - counts[i];
                    rr += r * r;
                    vv += (second[i] - first[i] - r).powi(2);
                }
                let alpha = (rr / vv).sqrt().clamp(1.0, 1000.0);
                let mut sum = 0.0;
                for &i in &active {
                    let r = first[i] - counts[i];
                    let v = second[i] - first[i] - r;
                    proposal[i] = (counts[i] + alpha * (2.0 * r + alpha * v))
                        .max(fixed[i])
                        .max(1e-12);
                    sum += proposal[i];
                }
                for &i in &active {
                    proposal[i] *= mass / sum;
                }
                step(&proposal, &mut first);
                iterations += 1;
                if likelihood(&first) >= likelihood(&second) {
                    std::mem::swap(&mut first, &mut second);
                }
            }
            std::mem::swap(&mut counts, &mut second);
        }
        Estimate {
            unique: self.unique,
            ambiguous,
            counts,
            iterations,
            converged,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
