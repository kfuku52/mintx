//! One raw reader and quality policy for both opt-in analyses.
use super::{
    catalog, metrics, spectrum, Metrics, Prefix, Run, Survey, MAX_BASES, MAX_FRAGMENTS, MIN_PHRED,
};
use anyhow::{ensure, Result};
use mintx_io::{
    reads::{Fragment, ReadLimit, Reads},
    Record,
};

pub(crate) struct Replay {
    reads: Reads,
    lite: bool,
}

impl Run<'_> {
    pub(crate) fn open(self, limit: Option<ReadLimit>) -> Result<Replay> {
        let mut reads =
            Reads::short(self.left, self.right, self.interleaved, None)?.with_limit(limit);
        reads.check_mate_order();
        reads.omit_sra_spot_ids();
        let lite = self
            .left
            .extension()
            .is_some_and(|s| s.eq_ignore_ascii_case("sralite"));
        Ok(Replay { reads, lite })
    }
}

impl Replay {
    pub fn next(&mut self, fragment: &mut Fragment) -> Result<bool> {
        if self.lite {
            self.reads.next_sra_bases_into(fragment)
        } else {
            self.reads.next_fragment_into(fragment)
        }
    }
}

pub(super) fn quality(r: &mut Record, p: &mut Prefix, scores: &mut [usize; 94]) -> Result<()> {
    let Some(q) = &r.qual else {
        p.unscored_bases += r.seq.len();
        return Ok(());
    };
    ensure!(q.len() == r.seq.len(), "profile quality length mismatch");
    if matches!(q.first(), Some(36 | 63)) && q.iter().all(|&v| v == q[0]) {
        p.constant_q3_or_q30_reads += 1;
        p.unscored_bases += q.len();
        // Avoid interpreting possible per-read scores as calibrated
        // probabilities. A uniformly poor read cannot support calls.
        if q[0] == 36 {
            p.masked_constant_q3_bases += q.len();
            r.seq.fill(b'N');
        }
        return Ok(());
    }
    for (base, &byte) in r.seq.iter_mut().zip(q) {
        ensure!((33..=126).contains(&byte), "invalid profile Phred+33 score");
        let score = byte - 33;
        scores[score as usize] += 1;
        p.scored_bases += 1;
        if score < MIN_PHRED {
            p.low_quality_bases += 1;
            *base = b'N';
        }
    }
    Ok(())
}

pub(crate) fn mask(f: &mut Fragment) -> Result<()> {
    for r in std::iter::once(&mut f.left).chain(&mut f.right) {
        quality(r, &mut Prefix::default(), &mut [0; 94])?;
    }
    Ok(())
}

// The same fixed raw prefix even when the optional JSON uses another limit.
// No catalog parameters, supplied labels, fitted spectra or corrected reads.
pub(crate) struct PhaseSurvey(Survey);

impl Default for PhaseSurvey {
    fn default() -> Self {
        Self(Survey::new(catalog::Catalog::default()))
    }
}

#[derive(Default, Debug)]
pub(crate) struct Signals {
    pub error: Option<f64>,
    pub pi: Option<f64>,
    pub replicated: usize,
    pub biallelic: usize,
    pub unflagged_min: usize,
    pub fragments: usize,
}

impl PhaseSurvey {
    // Return true when this fragment was handled by the shared prefix.
    pub fn observe(&mut self, f: &mut Fragment, bases: usize) -> Result<bool> {
        let p = &mut self.0.prefix;
        if p.fragments == MAX_FRAGMENTS as usize
            || p.base_limit_reached
            || bases > MAX_BASES - p.bases
        {
            p.base_limit_reached |= bases > MAX_BASES - p.bases;
            return Ok(false);
        }
        p.bases += bases;
        p.base_limit_reached = p.bases == MAX_BASES;
        self.0.observe_sites(f)?;
        Ok(true)
    }

    pub fn finish(self) -> Result<Signals> {
        let mut m = Metrics::new();
        self.0.raw_metrics(&mut m);
        self.0.sites.summarize_sites(
            &mut m,
            &Default::default(),
            &mut spectrum::Spectrum::default(),
        );
        metrics::validate(&m)?;
        Ok(Signals::from_metrics(&m))
    }
}

impl Signals {
    pub(super) fn from_metrics(m: &Metrics) -> Self {
        let supported =
            |name: &str, minimum| m[name].value.filter(|_| m[name].denominator >= minimum);
        let error = [
            supported("phred_expected_error_q20", 10_000),
            supported("mate_error_proxy", 1_000),
            supported("singleton_disagreement", 1_000),
        ]
        .into_iter()
        .flatten()
        .reduce(f64::max);
        let templates = &m["biallelic_multiple_template_fraction"];
        // Adapter hits may themselves be duplicates. Subtract both for
        // a lower bound on distinct, unflagged fragment strings.
        let duplicates = &m["duplicate_fragment_fraction"];
        let fragments = duplicates.denominator;
        let unflagged_min = fragments
            .saturating_sub(duplicates.numerator.unwrap_or(fragments))
            .saturating_sub(
                m["adapter_contamination_fraction"]
                    .numerator
                    .unwrap_or(fragments),
            );
        Self {
            error,
            pi: supported("expressed_pi", 512),
            replicated: templates.numerator.unwrap_or(0),
            biallelic: templates.denominator,
            unflagged_min,
            fragments,
        }
    }
}
