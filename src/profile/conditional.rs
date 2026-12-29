//! A conditional comparison of expressed contributions from two parental
//! sequences. Only the optional report sees these likelihoods.
use super::{Fit, MIN_WINDOWS, NAMES};
use serde_json::{json, Value};

const GAP: f64 = 3.; // total nats, descriptive even with a large denominator

// Counts are depth-sorted. Carry on summing in the original order so the
// existing scores keep the exact same rounding. No second PMF calculation.
pub(super) fn totals(mut logs: impl Iterator<Item = f64>, split: usize) -> [f64; 3] {
    let shallow: f64 = logs.by_ref().take(split).sum();
    let all = logs.fold(shallow, |sum, x| sum + x);
    [all, all - shallow, shallow]
}

struct Curve {
    // The first four entries are the exact fractions in the spectrum grid.
    modes: Vec<(f64, f64)>,
    best: f64,
    mixed: f64,
    background: f64,
}

impl Curve {
    fn score(&self, i: usize) -> f64 {
        self.modes[i].1
    }

    fn contrast(&self) -> f64 {
        self.score(0) - self.score(1)
    }

    fn supported(&self, score: f64) -> bool {
        score - self.mixed >= GAP && score > self.background
    }

    fn contradicts(&self, i: usize) -> bool {
        self.best - self.score(i) > GAP || self.mixed.max(self.background) - self.best > GAP
    }
}

pub(super) struct Profile {
    all: Curve,
    deep: Curve,
    shallow: Curve,
}

impl Profile {
    pub(super) fn new(uniform: [f64; 3]) -> Self {
        let [all, deep, shallow] = uniform.map(|score| Curve {
            modes: Vec::with_capacity(50),
            best: f64::NEG_INFINITY,
            mixed: score,
            background: score,
        });
        Self { all, deep, shallow }
    }

    pub(super) fn record(&mut self, mode: Option<f64>, scores: [[f64; 3]; 4]) {
        for (i, curve) in [&mut self.all, &mut self.deep, &mut self.shallow]
            .into_iter()
            .enumerate()
        {
            // Profile a common nuisance weight across sites, never a
            // separate choice per observation. Keep high weights as rivals.
            let [ordinary, quarter, half, three_quarters] = scores.map(|s| s[i]);
            let core = ordinary.max(quarter);
            let broad = half.max(three_quarters);
            curve.background = curve.background.max(broad);
            if let Some(p) = mode {
                curve.modes.push((p, core));
                curve.best = curve.best.max(core);
            } else {
                curve.mixed = curve.mixed.max(core).max(broad);
            }
        }
    }

    fn compatible(&self, i: usize) -> bool {
        self.all.best - self.all.score(i) <= GAP
            && !self.deep.contradicts(i)
            && !self.shallow.contradicts(i)
    }
}

fn compare(fits: &[Fit; 2], extra: bool, old: &Value) -> Result<&'static str, &'static str> {
    if extra {
        return Err("extra_alleles_or_haplotypes");
    }
    let existing = old["dosage_pattern"].as_str();
    if old["heterogeneous_excess"] == true || matches!(existing, Some("quarters" | "sixths")) {
        return Err("conflicting_spectrum");
    }
    let i = usize::from(fits[0].profile.all.contrast() < 0.);
    for fit in fits {
        let p = &fit.profile;
        let c = &p.all;
        if !c.supported(c.best) {
            return Err("diffuse_or_mixed");
        }
        if c.best - c.score(i) > GAP {
            return Err("off_ratio_or_skew");
        }
        if (0..4).any(|j| j != i && c.score(i) - c.score(j) < GAP) {
            return Err("competing_ratios");
        }
        if !c.supported(c.score(i)) {
            return Err("diffuse_or_mixed");
        }
        if p.deep.score(i) - p.deep.score(1 - i) < GAP || !p.compatible(i) {
            return Err("weak_or_conflicting_depth_evidence");
        }
    }
    if existing.is_some_and(|label| label != NAMES[i]) {
        return Err("conflicting_spectrum");
    }
    Ok(["1:1", "2:1"][i])
}

pub(super) fn report(
    fits: Option<&[Fit; 2]>,
    shallow: usize,
    deep: usize,
    extra: bool,
    old: &Value,
) -> Value {
    let mut result = json!({
        "replicated_by_depth": [shallow, deep], "fits": [],
        "minor_fraction_support": null, "compatible_fractions": null,
        "two_parent_ratio": null, "abstention": null,
    });
    let Some(fits) = fits.filter(|_| deep >= MIN_WINDOWS / 2) else {
        result["abstention"] = json!("too_few_replicated_contexts");
        return result;
    };
    result["fits"] = json!(fits.each_ref().map(|fit| {
        let c = &fit.profile.all;
        json!({
            "rho": fit.rho, "equal_minus_two_to_one": c.contrast(),
            "mode_minus_mixed_or_uniform": c.best - c.mixed,
            "mode_minus_high_background": c.best - c.background,
        })
    }));
    // A hull of all-depth likelihood support across dispersion assumptions,
    // not a confidence interval. Test the exact fractions separately.
    if fits
        .iter()
        .all(|f| f.profile.all.supported(f.profile.all.best))
    {
        let (mut lo, mut hi) = (0.5_f64, 0_f64);
        for fit in fits {
            let c = &fit.profile.all;
            for &(p, score) in &c.modes {
                if c.best - score <= GAP {
                    lo = lo.min(p);
                    hi = hi.max(p);
                }
            }
        }
        result["minor_fraction_support"] = json!([lo, hi]);
        let fractions: Vec<_> = (0..4)
            .filter(|&i| fits.iter().all(|f| f.profile.compatible(i)))
            .map(|i| NAMES[i])
            .collect();
        result["compatible_fractions"] = json!(fractions);
    }
    match compare(fits, extra, old) {
        Ok(ratio) => result["two_parent_ratio"] = json!(ratio),
        Err(reason) => result["abstention"] = json!(reason),
    }
    result
}

#[cfg(test)]
#[path = "conditional_tests.rs"]
mod tests;
