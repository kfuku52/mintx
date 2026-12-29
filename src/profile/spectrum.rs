//! Conditional likelihoods for the retained **expressed** frequency spectrum.
//! The hypotheses describe count shapes. No metadata, truth labels or genome
//! copy numbers enter this calculation.
use serde_json::{json, Value};

#[path = "conditional.rs"]
mod dosage;

const MIN_DEPTH: usize = 20;
const MIN_WINDOWS: usize = 24;
const BACKGROUND: f64 = 0.02;
const NAMES: [&str; 6] = ["1/2", "1/3", "1/4", "1/6", "quarters", "sixths"];

#[derive(Clone, Copy)]
struct Count {
    n: usize,
    minor: usize,
    cutoff: usize,
}

#[derive(Default)]
pub(super) struct Spectrum {
    counts: Vec<Count>,
    deep_enough: usize,
    pub multi: usize,
    pub excess_haplotypes: usize,
}

impl Spectrum {
    pub fn biallelic(&mut self, n: usize, minor: usize, cutoff: usize, multiple: bool) {
        self.deep_enough += usize::from(n >= MIN_DEPTH);
        if multiple {
            self.counts.push(Count { n, minor, cutoff });
        }
    }

    #[cfg(test)]
    fn report(self) -> Value {
        self.reports().0
    }

    pub fn reports(mut self) -> (Value, Value) {
        self.counts
            .sort_unstable_by_key(|c| (c.n, c.cutoff, c.minor));
        let first = self.counts.partition_point(|c| c.n < MIN_DEPTH);
        let main = &self.counts[first..];
        let windows = main.len();
        let mut bands = [0usize; 5];
        let (mut deep, mut low) = (0, 0);
        for c in main {
            bands[(10 * c.minor / c.n).min(4)] += 1;
            if c.n >= 50 {
                deep += 1;
                low += usize::from(c.minor * 5 < c.n);
            }
        }
        let mut report = json!({
            "min_depth": MIN_DEPTH, "min_windows": MIN_WINDOWS,
            "depth_qualified_biallelic": self.deep_enough,
            "multiple_template_windows": windows,
            "all_depth_multiple_template_windows": self.counts.len(),
            "all_depth_fits": [],
            "maf_deciles_folded": bands, "depth_ge_50": deep, "low_maf_depth_ge_50": low,
            "multiple_template_multiallelic": self.multi,
            "multiple_template_excess_haplotype_windows": self.excess_haplotypes,
            "dosage_pattern": null, "heterogeneous_excess": null, "fits": [],
        });
        // Shallow sites are informative after conditioning but heavily
        // ascertained. Show the all-depth comparison, never name a shape
        // without a separate floor and a stable fit at greater depth.
        let estimates = |counts: &[Count]| [0., 0.015].map(|rho| fit(counts, rho));
        let all = (self.counts.len() >= MIN_WINDOWS).then(|| estimates(&self.counts));
        let finish = |report: Value| {
            let extra = self.multi > 0 || self.excess_haplotypes > 0;
            let conditional = dosage::report(all.as_ref(), first, windows, extra, &report);
            (report, conditional)
        };
        if let Some(ref fits) = all {
            report["all_depth_fits"] = json!(fits.each_ref().map(Fit::report));
        }
        if windows < MIN_WINDOWS {
            report["dosage_abstention"] = json!(if self.deep_enough < MIN_WINDOWS {
                "too_few_deep_biallelic_contexts"
            } else {
                "too_few_multiple_template_contexts"
            });
            report["heterogeneity_abstention"] = report["dosage_abstention"].clone();
            return finish(report);
        }
        let all = all.as_ref().unwrap();
        let deeper = (first > 0).then(|| estimates(main));
        let fits = deeper.as_ref().unwrap_or(all);
        report["fits"] = json!(fits.each_ref().map(Fit::report));

        // Insist on separation both per context and in aggregate, and on
        // stability to extra-binomial variation. These are sensitivity checks,
        // not calibrated thresholds for posterior or sampling probabilities.
        let margin = |n| (3. / n as f64).max(0.03);
        let stable = |predicate: &dyn Fn(&Fit, f64) -> bool| {
            fits.iter().all(|f| predicate(f, margin(windows)))
                && all.iter().all(|f| predicate(f, margin(self.counts.len())))
        };
        let spread = bands.iter().filter(|&&n| n >= 2).count() >= 3;
        let extra = self.multi >= 3 || self.excess_haplotypes >= 3;
        let tail = low >= 3 && low * 10 >= deep;
        let excess = stable(&|f, m| f.mixture_gain() >= m);
        let narrow = stable(&|f, m| f.mixture_gain() <= -m);
        if spread && (tail || extra) && excess {
            report["heterogeneous_excess"] = json!(true);
            report["dosage_abstention"] = json!("heterogeneous_spectrum");
        } else if stable(&|f, m| f.winner() == fits[0].winner() && f.separated(m)) {
            report["dosage_pattern"] = json!(NAMES[fits[0].winner()]);
            if narrow && !extra {
                report["heterogeneous_excess"] = json!(false);
            }
            report["dosage_abstention"] = Value::Null;
        } else {
            report["dosage_abstention"] = json!("skew_ambiguity_or_inconsistent_fit");
        }
        report["heterogeneity_abstention"] = if !report["heterogeneous_excess"].is_null() {
            Value::Null
        } else if excess {
            json!("insufficient_spread_or_corroboration")
        } else {
            json!("ambiguous_or_inconsistent_fit")
        };
        finish(report)
    }
}

// P(k | c <= k <= n-c). Start at a mode inside the retained interval
// and recurse in both directions to avoid factorials, cancellation in
// near-zero tails and underflow of the normalizing constant at high depth.
fn conditional(n: usize, c: usize, p: f64, rho: f64, pmf: &mut Vec<f64>) {
    let concentration = if rho == 0. { 0. } else { 1. / rho - 1. };
    let a = p * concentration;
    let b = (1. - p) * concentration;
    let mode = if rho == 0. {
        (n + 1) as f64 * p
    } else {
        (n + 1) as f64 * (a - 1.) / (a + b - 2.)
    };
    let mode = (mode as usize).clamp(c, n - c);
    let ratio = |k: usize| {
        let odds = if rho == 0. {
            p / (1. - p)
        } else {
            (k as f64 + a) / ((n - k - 1) as f64 + b)
        };
        (n - k) as f64 / (k + 1) as f64 * odds
    };
    pmf.resize(n + 1, 0.);
    pmf[mode] = 1.;
    for k in (c..mode).rev() {
        pmf[k] = pmf[k + 1] / ratio(k);
    }
    for k in mode..n - c {
        pmf[k + 1] = pmf[k] * ratio(k);
    }
    let total: f64 = pmf[c..=n - c].iter().sum();
    for k in c..=n / 2 {
        if 2 * k < n {
            pmf[k] += pmf[n - k];
        }
        pmf[k] /= total;
    }
}

struct Fit {
    rho: f64,
    scores: [f64; 6],
    diffuse: f64,
    free: (f64, f64),
    mixture: (f64, f64),
    profile: dosage::Profile,
}

impl Fit {
    fn winner(&self) -> usize {
        (0..6)
            .max_by(|&i, &j| self.scores[i].total_cmp(&self.scores[j]))
            .unwrap()
    }

    fn mixture_gain(&self) -> f64 {
        self.mixture.0 - self.scores[self.winner()].max(self.free.0)
    }

    fn separated(&self, margin: f64) -> bool {
        let winner = self.winner();
        let score = self.scores[winner];
        self.scores
            .iter()
            .enumerate()
            .all(|(i, &other)| i == winner || score - other >= margin)
            && score - self.diffuse >= margin
            && self.free.0 - score < margin
            && self.mixture.0 - score < margin
    }

    fn report(&self) -> Value {
        let scores: serde_json::Map<_, _> = NAMES
            .iter()
            .zip(self.scores)
            .map(|(&name, score)| (name.to_owned(), json!(score)))
            .collect();
        json!({
            "rho": self.rho, "dosage_mean_log_likelihood": scores,
            "diffuse_mean_log_likelihood": self.diffuse,
            "single_mode_maf": self.free.1, "single_mode_mean_log_likelihood": self.free.0,
            "heterogeneous_mean_log_likelihood": self.mixture.0,
            "heterogeneous_diffuse_weight": self.mixture.1,
            "heterogeneous_gain_per_window": self.mixture_gain(),
        })
    }
}

fn fit(counts: &[Count], rho: f64) -> Fit {
    let denominator = counts.len() as f64;
    // A uniform latent frequency and binomial sampling give equal weight
    // to every unfolded count. A central tie occurs only once after folding.
    let diffuse: Vec<_> = counts
        .iter()
        .map(|c| {
            let copies = if 2 * c.minor == c.n { 1. } else { 2. };
            copies / (c.n + 1 - 2 * c.cutoff) as f64
        })
        .collect();
    let split = counts.partition_point(|c| c.n < MIN_DEPTH);
    let uniform = dosage::totals(diffuse.iter().map(|p| p.ln()), split);
    let diffuse_score = uniform[0] / denominator;
    let mut result = Fit {
        rho,
        scores: [0.; 6],
        diffuse: diffuse_score,
        free: (f64::NEG_INFINITY, 0.),
        mixture: (diffuse_score, 1.),
        profile: dosage::Profile::new(uniform),
    };
    let mut pmf = Vec::new();
    let weights = [BACKGROUND, 0.25, 0.5, 0.75];
    let log_scores = |probs: &[f64]| {
        weights.map(|w| {
            let logs = probs
                .iter()
                .zip(&diffuse)
                .map(|(&q, &d)| ((1. - w) * q + w * d).ln());
            dosage::totals(logs, split)
        })
    };
    let evaluate = |result: &mut Fit, probs: &[f64], mode: Option<f64>| {
        let scores = log_scores(probs);
        result.profile.record(mode, scores);
        let ordinary = scores[0][0] / denominator;
        if let Some(p) = mode {
            if ordinary > result.free.0 {
                result.free = (ordinary, p);
            }
        }
        for (weight, score) in weights.into_iter().zip(scores).skip(1) {
            let mixed = score[0] / denominator;
            if mixed > result.mixture.0 {
                result.mixture = (mixed, weight);
            }
        }
        ordinary
    };
    let mut probs = vec![0.; counts.len()];
    let mut quarters = vec![0.; counts.len()];
    let mut sixths = vec![0.; counts.len()];
    // Grids have equal component weights *among retained sites*.
    let modes = [0.5, 1. / 3., 0.25, 1. / 6.];
    for (i, p) in modes
        .into_iter()
        .chain((5..=50).map(|k| k as f64 / 100.))
        .enumerate()
    {
        let mut offset = 0;
        for group in counts.chunk_by(|a, b| a.n == b.n && a.cutoff == b.cutoff) {
            conditional(group[0].n, group[0].cutoff, p, rho, &mut pmf);
            for c in group {
                let q = pmf[c.minor];
                probs[offset] = q;
                if matches!(i, 0 | 2) {
                    quarters[offset] += q / 2.;
                }
                if matches!(i, 0 | 1 | 3) {
                    sixths[offset] += q / 3.;
                }
                offset += 1;
            }
        }
        let ordinary = evaluate(&mut result, &probs, Some(p));
        if i < modes.len() {
            result.scores[i] = ordinary;
        }
        if i == 1 {
            // At this step quarters holds half of the p=1/2 mass. Reuse
            // the scratch space for a 1/2 + 1/3 blend only in the new test.
            for (q, half) in probs.iter_mut().zip(&quarters) {
                *q = *q / 2. + half;
            }
            result.profile.record(None, log_scores(&probs));
        }
    }
    result.scores[4] = evaluate(&mut result, &quarters, None);
    result.scores[5] = evaluate(&mut result, &sixths, None);
    result
}

#[cfg(test)]
#[path = "spectrum_tests.rs"]
mod tests;
