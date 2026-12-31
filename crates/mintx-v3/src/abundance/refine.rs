use super::WeightedClass;

// Transfer mass from the largest loss to the largest gain in the last
// ordinary step. Split both sides equally across ties to preserve symmetry.
pub(super) fn transfer(
    shared: &[WeightedClass],
    fixed: &[f64],
    first: &[f64],
    second: &[f64],
    proposal: &mut [f64],
) {
    let mut dir: Vec<_> = second.iter().zip(first).map(|(b, a)| b - a).collect();
    let min = dir.iter().copied().fold(0., f64::min);
    let max = dir.iter().copied().fold(0., f64::max);
    proposal.copy_from_slice(second);
    if min >= 0. || max <= 0. {
        return;
    }
    let donors = dir.iter().filter(|&&d| d == min).count() as f64;
    let recipients = dir.iter().filter(|&&d| d == max).count() as f64;
    let mut limit = f64::INFINITY;
    for i in 0..dir.len() {
        dir[i] = if dir[i] == min {
            limit = limit.min((first[i] - fixed[i].max(1e-12)) * donors);
            -1. / donors
        } else if dir[i] == max {
            1. / recipients
        } else {
            0.
        };
    }
    if limit <= 0. {
        return;
    }
    // At first, the likelihood gradient is second[i] / first[i], so
    // this direction is uphill. Each log term has nonincreasing slope
    // n * (w.dir) / (w.x). Try the endpoint, then bisect to ~1e-12.
    let mut lo = 0.;
    let mut hi = limit;
    let mut t = hi;
    for _ in 0..40 {
        let mut slope = 0.;
        for i in 0..dir.len() {
            proposal[i] = (first[i] + t * dir[i]).max(fixed[i]).max(1e-12);
            if fixed[i] > 0. {
                slope += fixed[i] * dir[i] / proposal[i];
            }
        }
        for (row, n) in shared {
            let change: f64 = row.iter().map(|&(i, w)| w * dir[i]).sum();
            let sum: f64 = row.iter().map(|&(i, w)| w * proposal[i]).sum();
            slope += *n as f64 * change / sum;
        }
        if slope >= 0. {
            if t == limit {
                break;
            }
            lo = t;
        } else {
            hi = t;
        }
        t = (lo + hi) / 2.;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interior_maximum_preserves_ties_on_both_sides() {
        let shared: [WeightedClass; 1] = [(&mut [(0, 1.), (1, 1.), (2, 0.5), (3, 0.5)], 80)];
        let fixed = [0., 0., 10., 10.];
        let first = [10., 10., 40., 40.];
        let second = [40. / 3., 40. / 3., 110. / 3., 110. / 3.];
        let mut x = [0.; 4];
        transfer(&shared, &fixed, &first, &second, &mut x);
        // For y fragments on the last pair, maximize
        // 20 log(y/2) + 80 log(100 - y/2), giving y = 40.
        let ll = |y: f64| 20. * (y / 2.).ln() + 80. * (100. - y / 2.).ln();
        assert!(ll(x[2] + x[3]) > ll(second[2] + second[3]));
        assert_eq!(x[0], x[1]);
        assert_eq!(x[2], x[3]);
        assert!((x[2] - 20.).abs() < 1e-9);
        assert!((x.iter().sum::<f64>() - 100.).abs() < 1e-12);
    }
}
