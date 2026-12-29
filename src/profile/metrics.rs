//! A zero needs an observed denominator. A missing result needs a reason.
use anyhow::{ensure, Result};
use serde::Serialize;
use std::collections::BTreeMap;

pub(super) type Metrics = BTreeMap<&'static str, Metric>;

#[derive(Serialize)]
pub(super) struct Metric {
    pub value: Option<f64>,
    unit: &'static str,
    scope: &'static str,
    pub numerator: Option<usize>,
    pub denominator: usize,
    denominator_unit: &'static str,
    uncertainty: &'static str,
    pub missing_reason: Option<&'static str>,
}

#[derive(Clone, Copy)]
pub(super) struct Support {
    pub scope: &'static str,
    pub n: usize,
    pub unit: &'static str,
    pub empty: &'static str,
}

impl Support {
    pub fn estimate(self, value: f64, unit: &'static str) -> Metric {
        if self.n == 0 {
            return self.missing(unit, self.empty);
        }
        Metric {
            value: Some(value),
            unit,
            scope: self.scope,
            numerator: None,
            denominator: self.n,
            denominator_unit: self.unit,
            uncertainty: if self.n < 30 {
                "limited_support"
            } else {
                "descriptive_only"
            },
            missing_reason: None,
        }
    }

    pub fn mean(self, total: f64, unit: &'static str) -> Metric {
        self.estimate(total / self.n.max(1) as f64, unit)
    }

    pub fn fraction(self, count: usize) -> Metric {
        let mut metric = self.mean(count as f64, "fraction");
        metric.numerator = Some(count);
        metric
    }

    pub fn missing(self, unit: &'static str, reason: &'static str) -> Metric {
        Metric {
            value: None,
            unit,
            scope: self.scope,
            numerator: None,
            denominator: self.n,
            denominator_unit: self.unit,
            uncertainty: if self.n == 0 {
                "no_evidence"
            } else {
                "unidentified"
            },
            missing_reason: Some(reason),
        }
    }
}

// serde_json would otherwise serialize a non-finite result as an unexplained null.
pub(super) fn validate(metrics: &Metrics) -> Result<()> {
    for (name, m) in metrics {
        let valid = match m.value {
            Some(v) => {
                m.missing_reason.is_none()
                    && m.denominator > 0
                    && v.is_finite()
                    && v >= 0.
                    && match m.unit {
                        "fraction" | "differences_per_site" | "errors_per_base" => v <= 1.,
                        "absolute_deviation_from_half" => v <= 0.5,
                        _ => true,
                    }
            }
            None => m.missing_reason.is_some(),
        };
        ensure!(
            valid && m.numerator.is_none_or(|n| n <= m.denominator),
            "invalid profile metric {name}"
        );
    }
    Ok(())
}

/// Nearest rank for a sorted series. The support emits null for an empty series.
pub(super) fn percentile(sorted: &[f64], p: usize) -> f64 {
    let rank = (p * sorted.len()).div_ceil(100);
    sorted.get(rank.saturating_sub(1)).copied().unwrap_or(0.)
}
