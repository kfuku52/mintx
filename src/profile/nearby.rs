//! Substitutions that would disrupt each other's exact single-site flanks.
use super::{Allele, Metrics, FLANK, PHASE_WIDTH};
use mintx_kmer::bit_mask;
use serde_json::{json, Value};

const CENTRAL: usize = PHASE_WIDTH - 2 * FLANK;

fn positions(differences: u64) -> usize {
    // Slide a 12+1+12 mask across the XOR from the low end. Test the
    // two center bits together, then all other bits in the same span.
    const CENTER: u64 = 3 << (2 * FLANK);
    let mask = bit_mask(2 * FLANK + 1) as u64;
    (0..CENTRAL)
        .filter(|&start| {
            let span = (differences >> (2 * start)) & mask;
            span & CENTER != 0 && span & !CENTER != 0
        })
        .count()
}

#[derive(Default)]
pub(super) struct Nearby {
    window_count: usize,
    variable_positions: usize,
    pair_difference_sum: f64,
}

impl Nearby {
    pub fn observe(&mut self, n: usize, words: &[Allele]) {
        let [a, b] = words else { return };
        if a.first_copies.min(b.first_copies) < 2 {
            return;
        }
        let m = positions(a.word ^ b.word);
        if m > 0 {
            self.window_count += 1;
            self.variable_positions += m;
            self.pair_difference_sum +=
                m as f64 * 2. * a.count as f64 * b.count as f64 / (n as f64 * (n - 1) as f64);
        }
    }

    pub fn report(self, callable: usize, metrics: &Metrics) -> Value {
        let central_positions = CENTRAL * callable;
        let rate = |sum: f64| (central_positions > 0).then(|| sum / central_positions as f64);
        let variable_fraction = rate(self.variable_positions as f64);
        let pi_contribution = rate(self.pair_difference_sum);
        let plus = |name: &str, extra: Option<f64>| {
            let sum = metrics.get(name)?.value? + extra?;
            (sum <= 1.).then_some(sum)
        };
        json!({
            "window_count": self.window_count,
            "variable_positions": self.variable_positions,
            "pair_difference_sum": self.pair_difference_sum,
            "central_positions": central_positions,
            "variable_fraction": variable_fraction,
            "pi_contribution": pi_contribution,
            "biallelic_plus_nearby": plus("biallelic_site_fraction", variable_fraction),
            "pi_plus_nearby": plus("expressed_pi", pi_contribution),
        })
    }
}
