//! Fractional fragment counts for read quantification.
//! A class contributes its multiplicity once, regardless of the number of hits.
mod refine;
mod subsets;
use std::collections::BTreeMap;

pub(crate) const MAX_STEPS: usize = 12_000;

type WeightedClass<'a> = (&'a mut [(usize, f64)], u64);

/// Store the terms in traversal order. Each pass over a component can
/// revisit thousands of short rows, including during bootstrap fits.
#[derive(Default)]
struct Rows {
    terms: Vec<(usize, f64)>,
    // Number of terms in the row, then its multiplicity.
    sizes: Vec<(usize, u64)>,
}

impl Rows {
    fn push(&mut self, weights: impl Iterator<Item = (usize, f64)>, count: u64) {
        let start = self.terms.len();
        self.terms.extend(weights);
        self.sizes.push((self.terms.len() - start, count));
    }

    #[cfg(test)]
    fn iter(&self) -> impl Iterator<Item = (&[(usize, f64)], u64)> {
        let mut terms = self.terms.as_slice();
        self.sizes
            .iter()
            .map(move |&(len, n)| (terms.split_off(..len).unwrap(), n))
    }

    fn active<'a>(
        &'a mut self,
        draws: Option<&'a [u64]>,
    ) -> impl Iterator<Item = WeightedClass<'a>> {
        let mut terms = self.terms.as_mut_slice();
        self.sizes
            .iter()
            .enumerate()
            .filter_map(move |(i, &(len, n))| {
                let row = terms.split_off_mut(..len).unwrap();
                match draws {
                    Some(draws) => (draws[i] != 0).then_some((row, draws[i])),
                    None => Some((row, n)),
                }
            })
    }
}

#[derive(Default)]
struct Component<'a> {
    targets: Vec<usize>,
    classes: Vec<WeightedClass<'a>>,
}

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
    weighted: Rows,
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

    /// Reserve a single allocation per column before filling the rows.
    pub fn reserve_weighted(&mut self, rows: usize, terms: usize) {
        self.weighted.sizes.reserve_exact(rows);
        self.weighted.terms.reserve_exact(terms);
    }

    /// Relative placement likelihoods, before dividing by effective length.
    pub fn add_weighted(&mut self, weights: &[(usize, f64)], count: u64) {
        debug_assert!(weights.windows(2).all(|w| w[0].0 < w[1].0));
        debug_assert!(weights.len() >= 2 && weights.iter().all(|&(_, w)| w > 0.0 && w.is_finite()));
        self.weighted.push(weights.iter().copied(), count);
    }

    // Reference for testing the in-place solver. Omit absent classes so
    // a replicate can split into independently solved components.
    #[cfg(test)]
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
        for (weights, _) in self.weighted.iter() {
            let n = draws.next().unwrap();
            if n != 0 {
                sample.add_weighted(weights, n);
            }
        }
        debug_assert!(draws.next().is_none());
        sample
    }

    #[cfg(test)]
    pub fn fit(self, effective: &[f64]) -> Estimate {
        self.prepare(effective).fit()
    }

    pub fn prepare(self, effective: &[f64]) -> Prepared {
        debug_assert_eq!(effective.len(), self.unique.len());
        debug_assert!(effective.iter().all(|&n| n >= 1.0 && n.is_finite()));
        // A draw changes only multiplicities. Compute exactly the same
        // effective-length adjustment once, before any component remaps.
        let mut weighted = self.weighted;
        for (i, w) in &mut weighted.terms {
            *w /= effective[*i];
        }
        let mut shared = Rows {
            terms: Vec::with_capacity(self.shared.keys().map(Vec::len).sum()),
            sizes: Vec::with_capacity(self.shared.len()),
        };
        for (ids, count) in self.shared {
            shared.push(ids.into_iter().map(|i| (i, 1.0 / effective[i])), count);
        }
        Prepared {
            unique: self.unique,
            weighted,
            shared,
        }
    }
}

/// All fits use the same terms in their original order.
pub(crate) struct Prepared {
    unique: Vec<u64>,
    weighted: Rows,
    shared: Rows,
}

impl Prepared {
    // Draw order is unique, shared, then weighted. Zero unique counts
    // do not have columns in the sampler.
    pub fn multiplicities(&self) -> impl Iterator<Item = u64> + '_ {
        self.unique
            .iter()
            .copied()
            .filter(|&n| n != 0)
            .chain(self.shared.sizes.iter().map(|c| c.1))
            .chain(self.weighted.sizes.iter().map(|c| c.1))
    }

    pub fn fit_draw(&mut self, counts: &[u64], limit: usize) -> Estimate {
        let mut rest = counts.iter();
        let unique = self
            .unique
            .iter()
            .map(|&n| if n == 0 { 0 } else { *rest.next().unwrap() })
            .collect();
        let (shared, weighted) = rest.as_slice().split_at(self.shared.sizes.len());
        debug_assert_eq!(weighted.len(), self.weighted.sizes.len());
        self.solve(unique, Some((weighted, shared)), limit)
    }

    pub fn fit(self) -> Estimate {
        self.fit_with_limit(MAX_STEPS)
    }

    fn fit_with_limit(mut self, limit: usize) -> Estimate {
        let unique = std::mem::take(&mut self.unique);
        self.solve(unique, None, limit)
    }

    fn solve(
        &mut self,
        unique: Vec<u64>,
        draws: Option<(&[u64], &[u64])>,
        limit: usize,
    ) -> Estimate {
        let len = unique.len();
        let mut result = Estimate {
            counts: unique.iter().map(|&n| n as f64).collect(),
            ambiguous: vec![0; len],
            unique,
            iterations: 0,
            converged: true,
        };
        if self.weighted.sizes.is_empty() && self.shared.sizes.is_empty() {
            return result;
        }
        // Omitting a row may split a component. Rebuild connectivity,
        // scanning weighted rows before shared rows as in the final fit.
        let (w, s) = draws.unzip();
        let mut parent: Vec<_> = (0..len).collect();
        for (members, n) in self.weighted.active(w).chain(self.shared.active(s)) {
            let head = root(&mut parent, members[0].0);
            result.ambiguous[members[0].0] += n;
            for (i, _) in &members[1..] {
                if parent[*i] != head {
                    let other = root(&mut parent, *i);
                    parent[other] = head;
                }
                result.ambiguous[*i] += n;
            }
        }
        // Each target belongs to exactly one component. Assign its local
        // number on first use, retaining row and target order within each.
        // Index::build limits transcript IDs to u32. Both tables together
        // take eight bytes per transcript, including the vacant markers.
        debug_assert!(len <= u32::MAX as usize);
        let mut local = vec![u32::MAX; len];
        let mut groups = Vec::new();
        let mut component = vec![u32::MAX; len];

        for (ids, count) in self.weighted.active(w).chain(self.shared.active(s)) {
            let owner = root(&mut parent, ids[0].0);
            if component[owner] == u32::MAX {
                component[owner] = groups.len() as u32;
                groups.push(Component::default());
            }
            let group = &mut groups[component[owner] as usize];
            for (i, _) in ids.iter_mut() {
                if local[*i] == u32::MAX {
                    local[*i] = group.targets.len() as u32;
                    group.targets.push(*i);
                }
                *i = local[*i] as usize;
            }
            group.classes.push((ids, count));
        }
        for group in groups {
            let active = group.targets;
            let fixed: Vec<_> = active.iter().map(|&i| result.unique[i] as f64).collect();
            let (counts, steps, ok) = solve(&group.classes, &fixed, limit);
            // Only the final fit consumes the rows. Restore a draw's
            // global IDs through the group's existing inverse mapping.
            if draws.is_some() {
                for (row, _) in group.classes {
                    for (i, _) in row {
                        *i = active[*i];
                    }
                }
            }
            for (i, n) in active.into_iter().zip(counts) {
                result.counts[i] = n;
            }
            result.iterations = result.iterations.max(steps);
            result.converged &= ok;
        }
        result
    }
}

// Reuse class totals for this estimate when available. Otherwise interleave
// two independent sums to shorten the chain of dependent additions. Preserve
// the order of both the terms and the classes, including for log likelihood.
fn with_totals(
    shared: &[WeightedClass],
    from: &[f64],
    known: &[f64],
    mut visit: impl FnMut(&WeightedClass, f64),
) {
    if !known.is_empty() {
        debug_assert_eq!(known.len(), shared.len());
        for (row, &total) in shared.iter().zip(known) {
            visit(row, total);
        }
        return;
    }
    let (pairs, last) = shared.as_chunks::<2>();
    for [a, b] in pairs {
        let common = a.0.len().min(b.0.len());
        let (left, rest_a) = a.0.split_at(common);
        let (right, rest_b) = b.0.split_at(common);
        let (mut x, mut y) = (0.0, 0.0);
        for (&(i, u), &(j, v)) in left.iter().zip(right) {
            x += u * from[i];
            y += v * from[j];
        }
        for &(i, w) in rest_a {
            x += w * from[i];
        }
        for &(i, w) in rest_b {
            y += w * from[i];
        }
        visit(a, x);
        visit(b, y);
    }
    if let [class] = last {
        let total = class.0.iter().map(|&(i, w)| w * from[i]).sum();
        visit(class, total);
    }
}

fn add_class_counts(
    from: &[f64],
    to: &mut [f64],
    members: &[(usize, f64)],
    count: u64,
    total: f64,
) {
    // Expose independent divisions without changing their rounding.
    let mut add = |&(i, w): &(usize, f64)| {
        to[i] += count as f64 * (w * from[i]) / total;
    };
    if members.len() < 8 {
        members.iter().for_each(add);
        return;
    }
    let (blocks, tail) = members.as_chunks::<8>();
    for block in blocks {
        block.iter().for_each(&mut add);
    }
    tail.iter().for_each(add);
}

fn solve(shared: &[WeightedClass], fixed: &[f64], limit: usize) -> (Vec<f64>, usize, bool) {
    let mut counts = fixed.to_vec();
    for (ids, n) in shared {
        for &(i, _) in ids.iter() {
            counts[i] += *n as f64 / ids.len() as f64;
        }
    }
    // Bound the change in total fragment mass, including rare targets.
    let mass: f64 = counts.iter().sum();
    let tolerance = 1e-7 * mass;
    let mut iterations = 0;
    let mut converged = false;
    let mut matrix = subsets::Subsets::new(shared, fixed.len());
    // A likelihood evaluation has already summed each class for the
    // estimate chosen for the next step. Reuse just those sums. Keep both
    // candidates within 1 MiB combined and skip small or factored systems.
    let cache = matrix.is_none() && (64..=65_536).contains(&shared.len());
    let capacity = if cache { shared.len() } else { 0 };
    let mut current = Vec::with_capacity(capacity);
    let mut alternate = Vec::with_capacity(capacity);
    let step =
        |from: &[f64], to: &mut [f64], matrix: &mut Option<subsets::Subsets>, totals: &[f64]| {
            to.copy_from_slice(fixed);
            if let Some(m) = matrix {
                return m.step(from, to);
            }
            with_totals(shared, from, totals, |(members, n), total| {
                add_class_counts(from, to, members, *n, total);
            });
        };
    let likelihood = |x: &[f64], matrix: &mut Option<subsets::Subsets>, totals: &mut Vec<f64>| {
        let mut ll = 0.0;
        for i in 0..fixed.len() {
            if fixed[i] > 0.0 {
                ll += fixed[i] * x[i].ln();
            }
        }
        if let Some(m) = matrix {
            return ll + m.likelihood(x);
        }
        totals.clear();
        with_totals(shared, x, &[], |(_, n), total| {
            if cache {
                totals.push(total);
            }
            ll += *n as f64 * total.ln();
        });
        ll
    };
    let mut first = fixed.to_vec();
    let mut second = fixed.to_vec();
    let mut proposal = fixed.to_vec();
    while !converged && iterations + 2 <= limit {
        step(&counts, &mut first, &mut matrix, &current);
        step(&first, &mut second, &mut matrix, &[]);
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
                if likelihood(&counts, &mut matrix, &mut current)
                    > likelihood(&proposal, &mut matrix, &mut alternate)
                {
                    std::mem::swap(&mut counts, &mut proposal);
                }
            }
            // The transfer comparison can overwrite both buffers. The
            // proposal always gets a fresh step, then the two likelihoods
            // refresh the sums for the next iteration.
            step(&proposal, &mut first, &mut matrix, &[]);
            iterations += 1;
            if likelihood(&first, &mut matrix, &mut alternate)
                >= likelihood(&second, &mut matrix, &mut current)
            {
                std::mem::swap(&mut alternate, &mut current);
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
    fn selected_class_totals_follow_the_winning_estimate() {
        let fixed = [8.0, 0.0, 4.0, 2.0, 1.0];
        let mut data = Rows::default();
        data.push([(0, 0.988), (1, 1.0), (2, 0.8)].into_iter(), 1024);
        data.push([(1, 0.2), (3, 0.3), (4, 0.21)].into_iter(), 257);
        data.push([(0, 0.25), (2, 0.15)].into_iter(), 19);
        // Zero multiplicities leave the fit unchanged, but take it past
        // the threshold for keeping the class totals between iterations.
        for _ in 3..64 {
            data.push([(0, 0.5), (1, 0.25)].into_iter(), 0);
        }
        let rows: Vec<_> = data.active(None).collect();
        for limit in [2, 5, 9, 15, 23, 67, MAX_STEPS] {
            let direct = solve(&rows[..3], &fixed, limit);
            assert_eq!(direct, solve(&rows, &fixed, limit), "limit={limit}");
        }
    }

    #[test]
    fn resampling_keeps_weight_order_when_the_middle_row_disappears() {
        let mut c = Classes::new(6);
        c.add(&[5], 7);
        c.add(&[0, 2], 4);
        c.add_weighted(&[(2, 3.0), (3, 1.5)], 11);
        c.add_weighted(&[(1, 1.25), (2, 2.0), (4, 3.0)], 5);
        c.add_weighted(&[(1, 2.0), (4, 1.0)], 17);
        let draw = c.resampled(&[0, 3, 9, 0, 2]);

        let mut expected = Classes::new(6);
        expected.add(&[0, 2], 3);
        expected.add_weighted(&[(2, 3.0), (3, 1.5)], 9);
        expected.add_weighted(&[(1, 2.0), (4, 1.0)], 2);
        let lengths = [11., 5., 2., 23., 42., 1.];
        let ready = draw.prepare(&lengths);
        assert_eq!(ready.multiplicities().collect::<Vec<_>>(), [3, 9, 2]);
        let actual = ready.fit();
        let direct = expected.fit(&lengths);
        assert_eq!(actual.counts, direct.counts);
        assert_eq!(actual.ambiguous, direct.ambiguous);
        assert_eq!(actual.iterations, direct.iterations);
        assert_eq!(actual.converged, direct.converged);
    }

    #[test]
    fn draws_rebuild_components_and_restore_the_full_fit() {
        let classes = || {
            let mut c = Classes::new(9);
            c.add(&[1], 9);
            c.add(&[5], 3);
            c.add(&[1, 3], 4);
            c.add(&[2, 4, 7], 8);
            c.add_weighted(&[(2, 0.3), (5, 2.7)], 2);
            c.add_weighted(&[(3, 1.0), (7, 0.05)], 6);
            c.add_weighted(&[(0, 1.25), (5, 7.1), (8, 0.04)], 3);
            c
        };
        let lengths = [1., 3.1, 101., 200., 2., 4., 5., 60., 255.];
        let source = classes();
        let mut prepared = classes().prepare(&lengths);
        let original = prepared.multiplicities().collect::<Vec<_>>();
        assert_eq!(original, [9, 3, 4, 8, 2, 6, 3]);
        let check = |a: Estimate, b: Estimate| {
            assert_eq!(a.counts, b.counts);
            assert_eq!(a.ambiguous, b.ambiguous);
            assert_eq!(a.unique, b.unique);
            assert_eq!(a.iterations, b.iterations);
            assert_eq!(a.converged, b.converged);
        };
        // Each subset can omit a bridge, isolate a target, or merge
        // components that had different local target IDs on the last draw.
        for mask in 0..1 << original.len() {
            let draws: Vec<_> = (0..original.len())
                .map(|i| {
                    if mask & (1 << i) == 0 {
                        0
                    } else {
                        1 + i as u64
                    }
                })
                .collect();
            let expected = source.resampled(&draws).prepare(&lengths);
            check(prepared.fit_draw(&draws, 7), expected.fit_with_limit(7));
        }
        assert_eq!(prepared.multiplicities().collect::<Vec<_>>(), original);
        check(prepared.fit(), source.fit(&lengths));
    }

    #[test]
    fn paired_rows_and_partial_blocks_preserve_ordinary_em_rounding() {
        let unique = [5.0; 31];
        let effective = std::array::from_fn::<_, 31, _>(|i| 101.0 + 1.75 * i as f64);
        let mut classes = Classes::new(unique.len());
        for (i, count) in unique.iter().enumerate() {
            classes.add(&[i], *count as u64);
        }
        let mut expected = unique;
        // Odd row count, both orders of unequal widths, complete blocks
        // and remainders. All targets belong to one connected component.
        for (j, width) in [31, 2, 7, 9, 8, 8, 16].into_iter().enumerate() {
            let count = (j * 19 + 3) as u64;
            let row = (0..width)
                .map(|i| (i, 1.0 / (1 + i * 5 + j) as f64))
                .collect::<Vec<_>>();
            classes.add_weighted(&row, count);
            for n in &mut expected[..width] {
                *n += count as f64 / width as f64;
            }
        }
        for _ in 0..2 {
            let from = expected;
            expected = unique;
            for (members, count) in classes.weighted.iter() {
                let product = |&(i, w): &(usize, f64)| (w / effective[i]) * from[i];
                let total: f64 = members.iter().map(product).sum();
                for member in members {
                    expected[member.0] += count as f64 * product(member) / total;
                }
            }
        }
        let result = classes.prepare(&effective).fit_with_limit(2);
        assert_eq!(result.iterations, 2);
        assert_eq!(result.counts, expected);
    }

    #[test]
    fn slow_weighted_split_reaches_optimum_and_passes_ordinary_em() {
        let weights = [1., 0.99999, 0.9, 0.995, 0.993];
        let mut classes = Classes::new(5);
        classes.add(&[2], 3);
        classes.add_weighted(&weights.into_iter().enumerate().collect::<Vec<_>>(), 97);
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
