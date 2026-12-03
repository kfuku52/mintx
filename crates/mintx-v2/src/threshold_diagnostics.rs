use std::collections::BTreeMap;
use std::io::Write;

use anyhow::Result;
use mintx_evidence::{FragmentSpanAudit, CALIBRATION_WINDOWS};
use mintx_infer::Transcript;

pub(super) fn support_histogram(transcripts: &[Transcript]) -> BTreeMap<u32, u64> {
    let mut histogram = BTreeMap::new();
    for transcript in transcripts {
        *histogram.entry(transcript.pair_support).or_default() += 1;
    }
    histogram
}

pub(super) fn write_rows(
    writer: &mut impl Write,
    fragment_spans: Option<&FragmentSpanAudit>,
    fixed_span: usize,
    fixed_accepted_pairs: u64,
    boundary_support: Option<&BTreeMap<u32, u64>>,
    fixed_support: u32,
) -> Result<()> {
    writeln!(writer, "threshold_audit_schema\t1")?;
    writeln!(writer, "fragment_span_configured_bp\t{fixed_span}")?;
    if let Some(spans) = fragment_spans {
        let proposed = spans.proposed_cutoff();
        let recommended = proposed.unwrap_or(fixed_span);
        writeln!(writer, "fragment_span_recommended_bp\t{recommended}")?;
        writeln!(writer, "fragment_span_calibrated\t{}", proposed.is_some())?;
        writeln!(
            writer,
            "fragment_span_fixed_accepted_pairs\t{fixed_accepted_pairs}"
        )?;
        let recommended_accepted_pairs = proposed
            .and_then(|cutoff| spans.bridges_within(cutoff))
            .unwrap_or(fixed_accepted_pairs);
        writeln!(
            writer,
            "fragment_span_would_add_pairs\t{}",
            recommended_accepted_pairs.saturating_sub(fixed_accepted_pairs)
        )?;
        writeln!(
            writer,
            "fragment_span_would_remove_pairs\t{}",
            fixed_accepted_pairs.saturating_sub(recommended_accepted_pairs)
        )?;
        for (cohort, runway) in CALIBRATION_WINDOWS.into_iter().enumerate() {
            writeln!(
                writer,
                "fragment_span_runway_{runway}_pairs\t{}",
                spans.calibration_pairs(cohort)
            )?;
            for (label, permille) in [("p50", 500), ("p99", 990), ("p995", 995)] {
                let estimate = spans.quantile(cohort, permille);
                writeln!(
                    writer,
                    "fragment_span_runway_{runway}_{label}_bp\t{}",
                    estimate.map_or_else(|| "NA".to_owned(), |span| span.to_string())
                )?;
            }
        }
    }
    writeln!(
        writer,
        "low_k_boundary_configured_pair_support\t{fixed_support}"
    )?;
    if let Some(histogram) = boundary_support {
        let candidates: u64 = histogram.values().sum();
        let early = if fixed_support > 0 {
            histogram
                .range(fixed_support..)
                .map(|(_, count)| count)
                .sum()
        } else {
            0
        };
        writeln!(writer, "low_k_boundary_prefilter_candidates\t{candidates}")?;
        writeln!(writer, "low_k_boundary_early_candidates\t{early}")?;
        writeln!(writer, "low_k_boundary_pair_support\tcandidates")?;
        for (support, count) in histogram {
            writeln!(writer, "{support}\t{count}")?;
        }
    }
    Ok(())
}
