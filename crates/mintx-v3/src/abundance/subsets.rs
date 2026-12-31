//! Factor large unweighted membership matrices into shared sums.
//! The reverse pass accumulates one multiplier per target, so neither
//! pass has to visit every target in every overlapping class.
use std::collections::HashMap;

use super::WeightedClass;

pub(super) struct Subsets {
    weights: Vec<f64>,
    sums: Vec<(usize, usize)>,
    classes: Vec<(usize, f64)>,
    values: Vec<f64>,
    multipliers: Vec<f64>,
}

impl Subsets {
    pub fn new(shared: &[WeightedClass], n: usize) -> Option<Self> {
        if shared.iter().map(|(ids, _)| ids.len()).sum::<usize>() < shared.len() * 32 {
            return None;
        }
        let mut weights = vec![0.0; n];
        let mut classes = Vec::with_capacity(shared.len());
        let mut masks = vec![0u64; n.div_ceil(64)];
        let mut used = Vec::new();
        let mut sums = Vec::new();
        let mut known = HashMap::new();
        for (members, count) in shared {
            for &(i, w) in members.iter() {
                // Insert-specific factors require the general weighted step.
                if weights[i] != 0.0 && weights[i] != w {
                    return None;
                }
                weights[i] = w;
                if masks[i / 64] == 0 {
                    used.push(i / 64);
                }
                masks[i / 64] |= 1 << (i % 64);
            }
            for j in &mut used {
                let mask = std::mem::take(&mut masks[*j]);
                *j = intern(&mut known, &mut sums, n, *j * 64, mask);
            }
            let head = used
                .drain(..)
                .reduce(|a, b| {
                    sums.push((a, b));
                    n + sums.len() - 1
                })
                .unwrap();
            classes.push((head, *count as f64));
        }
        let size = n + sums.len();
        Some(Self {
            weights,
            sums,
            classes,
            values: vec![0.; size],
            multipliers: vec![0.; size],
        })
    }

    fn forward(&mut self, x: &[f64]) {
        for (i, (&a, &w)) in x.iter().zip(&self.weights).enumerate() {
            self.values[i] = a * w;
        }
        for (j, &(a, b)) in self.sums.iter().enumerate() {
            self.values[x.len() + j] = self.values[a] + self.values[b];
        }
    }

    pub fn likelihood(&mut self, x: &[f64]) -> f64 {
        self.forward(x);
        self.classes
            .iter()
            .map(|&(i, n)| n * self.values[i].ln())
            .sum()
    }

    pub fn step(&mut self, x: &[f64], to: &mut [f64]) {
        self.forward(x);
        let scales = &mut self.multipliers;
        scales.fill(0.);
        for &(i, n) in &self.classes {
            scales[i] += n / self.values[i];
        }
        for (j, &(a, b)) in self.sums.iter().enumerate().rev() {
            let value = scales[x.len() + j];
            scales[a] += value;
            scales[b] += value;
        }
        for i in 0..x.len() {
            to[i] += self.values[i] * scales[i];
        }
    }
}

// A bit represents one local transcript ID in a block of 64. Split at
// aligned boundaries so subsets can be reused across different supersets.
fn intern(
    known: &mut HashMap<(usize, u64), usize>,
    sums: &mut Vec<(usize, usize)>,
    n: usize,
    offset: usize,
    mask: u64,
) -> usize {
    if mask.is_power_of_two() {
        return offset + mask.trailing_zeros() as usize;
    }
    if let Some(&i) = known.get(&(offset, mask)) {
        return i;
    }
    let first = mask.trailing_zeros();
    let last = 63 - mask.leading_zeros();
    let middle = last & (!0 << (first ^ last).ilog2());
    let left = mask & ((1 << middle) - 1);
    let a = intern(known, sums, n, offset, left);
    let b = intern(known, sums, n, offset, mask ^ left);
    let i = n + sums.len();
    sums.push((a, b));
    known.insert((offset, mask), i);
    i
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn overlapping_subsets_match_direct_weighted_step_and_likelihood() {
        let n = 195;
        let mut classes: Vec<_> = (0..65)
            .map(|k| {
                let members = (0..n)
                    .rev()
                    .filter(|&i| (i * 11 + k) % (k + 2) != 1)
                    .map(|i| (i, 1. / (100 + i) as f64))
                    .collect();
                (members, k as u64 + 1)
            })
            .collect();
        classes.push((vec![(63, 1. / 163.), (64, 1. / 164.)], 7));
        let factor = |classes: &mut [(Vec<(usize, f64)>, u64)]| {
            let rows: Vec<_> = classes
                .iter_mut()
                .map(|(ids, n)| (ids.as_mut_slice(), *n))
                .collect();
            Subsets::new(&rows, n)
        };
        let mut fast = factor(&mut classes).unwrap();
        let mut x: Vec<_> = (1..=n).map(|i| i as f64).collect();
        for _ in 0..5 {
            let mut expected = vec![1.; n];
            let mut actual = expected.clone();
            let mut ll = 0.;
            for (ids, count) in &classes {
                let sum: f64 = ids.iter().map(|&(i, w)| x[i] * w).sum();
                ll += *count as f64 * sum.ln();
                for &(i, w) in ids {
                    expected[i] += *count as f64 * x[i] * w / sum;
                }
            }
            fast.step(&x, &mut actual);
            for (a, b) in actual.iter().zip(expected) {
                assert!((a - b).abs() < 1e-10);
            }
            assert!((fast.likelihood(&x) - ll).abs() < 1e-9);
            x = actual;
        }
        classes.last_mut().unwrap().0[0].1 = 0.01;
        assert!(factor(&mut classes).is_none());
    }
}
