# Cycle856 positive selector generalization scan

## Objective

Extend the Cycle855 no-target drift check into a real positive generalization
test. Cycle855 showed that the Cycle854 pair-bridge selector does not overfire
on two no-target seeds, but it did not prove that the selector finds new
bridge-needed genes. This cycle searches a broader existing validation panel
for near-below positive cases and evaluates the fixed Cycle854 rules without
retuning.

## Implementation

Added `bench/scan_near_below_positive_cases.py`.

The scanner reads one or more `mintx_readext.report.tsv` files, parses the
recorded MinTx command to recover:

- raw component-path FASTA from `--component-paths`
- left/right FASTQ paths from `-1` and `-2`
- truth FASTA next to the reads, such as `sim.transcripts.fa`

For each run it generates:

- `bench/evaluate_gene_isoform_calls.py` coverage-hit diagnostics
- `bench/summarize_coverage_hit_stitch_targets.py` near-below target labels
- a compact run-level summary with target counts and paths

Added `bench/test_scan_near_below_positive_cases.py` for command parsing,
truth inference, and stable case naming.

## Verification

```text
python3 -m unittest bench.test_scan_near_below_positive_cases
python3 -m py_compile bench/scan_near_below_positive_cases.py bench/test_scan_near_below_positive_cases.py
```

Both passed.

## Positive Panel

The scanner was run on the 24-run Cycle809 conservative terminal-pair panel:

```text
work/cycle809_conservative_sequence_terminal_pair_validation/*/*/mintx_readext.report.tsv
```

Output:

```text
work/cycle856_positive_case_scan/cycle809_conservative_near_below_summary.tsv
work/cycle856_positive_case_scan/cases/*/gene_isoform.coverage_hit.tsv
work/cycle856_positive_case_scan/cases/*/near_below_targets.tsv
work/cycle856_positive_case_scan/pair_features/*.term40.gene.tsv
work/cycle856_positive_case_scan/cycle809_conservative.term40.panel.tsv
work/cycle856_positive_case_scan/cycle809_conservative.term40.rules.tsv
work/cycle856_positive_case_scan/cycle809_conservative.term40.ranking_summary.tsv
```

Near-below positive counts:

| cycle | panel | runs | positive runs | target genes | target transcripts |
|---:|---|---:|---:|---:|---:|
| 856 | main_degraded_s6 | 6 | 5 | 5 | 9 |
| 856 | main_uniform_s6 | 6 | 5 | 10 | 21 |
| 856 | val_skew64_s6 | 6 | 3 | 3 | 4 |
| 856 | val_soft_degraded_s6 | 6 | 5 | 5 | 9 |
| 856 | all Cycle809 conservative | 24 | 18 | 23 | 43 |

## Cycle-numbered comparison

The Cycle856 rows use the fixed Cycle854 thresholds. No threshold was retuned
on the new panel.

| cycle | panel | selector | selected genes | target genes selected / total | precision | recall | F1 |
|---:|---|---|---:|---:|---:|---:|---:|
| 854 | seed773+seed7 | observed_bridge_pairs >= 7 | 7 | 6 / 6 | 0.857 | 1.000 | 0.923 |
| 854 | seed773+seed7 | observed_bridge_pairs >= 7 AND max_pair_coverage_ratio >= 2.82176 | 6 | 6 / 6 | 1.000 | 1.000 | 1.000 |
| 854 | seed773+seed7 | observed_bridge_pairs >= 7 AND effective_pair_bridge_score >= 1184 | 6 | 6 / 6 | 1.000 | 1.000 | 1.000 |
| 855 | seed773+seed7+seed11_no_target+seed13_no_target | observed_bridge_pairs >= 7 AND max_pair_coverage_ratio >= 2.82176 | 6 | 6 / 6 | 1.000 | 1.000 | 1.000 |
| 856 | Cycle809 conservative 24-run positive panel | observed_bridge_pairs >= 7 | 79 | 7 / 23 | 0.089 | 0.304 | 0.137 |
| 856 | Cycle809 conservative 24-run positive panel | observed_bridge_pairs >= 7 AND max_pair_coverage_ratio >= 2.82176 | 26 | 3 / 23 | 0.115 | 0.130 | 0.122 |
| 856 | Cycle809 conservative 24-run positive panel | observed_bridge_pairs >= 7 AND effective_pair_bridge_score >= 1184 | 73 | 7 / 23 | 0.096 | 0.304 | 0.146 |

Breakdown for fixed Cycle854 rules:

| cycle | selector | main_degraded_s6 selected / targets | main_uniform_s6 selected / targets | val_skew64_s6 selected / targets | val_soft_degraded_s6 selected / targets |
|---:|---|---:|---:|---:|---:|
| 856 | observed_bridge_pairs >= 7 | 1 / 5 | 4 / 10 | 1 / 3 | 1 / 5 |
| 856 | observed_bridge_pairs >= 7 AND max_pair_coverage_ratio >= 2.82176 | 1 / 5 | 1 / 10 | 0 / 3 | 1 / 5 |
| 856 | observed_bridge_pairs >= 7 AND effective_pair_bridge_score >= 1184 | 1 / 5 | 4 / 10 | 1 / 3 | 1 / 5 |

Best single-feature rule on the Cycle856 panel:

| cycle | selector | selected genes | target genes selected / total | precision | recall | F1 |
|---:|---|---:|---:|---:|---:|---:|
| 856 | max_record_bases >= 783 | 36 | 9 / 23 | 0.250 | 0.391 | 0.305 |
| 856 | record_pairs >= 28 | 78 | 13 / 23 | 0.167 | 0.565 | 0.257 |

Best ranking result was also weak: `coverage_divergent_pair_bridge_score_v2`
needed `top_k=218` to recover `22 / 23` target genes, with precision `0.101`
and F1 `0.183`.

## Interpretation

This falsifies the narrow Cycle854 selector as a general bridge-needed gene
detector. The rule that looked perfect on `seed773+seed7` and survived two
no-target controls does not transfer to the broader Cycle809 positive panel.

The failure mode is informative:

- many true near-below targets do not have high terminal-anchored pair-bridge
  counts under the Cycle853 feature definition;
- high pair-bridge counts are common in non-target genes on the broader panel;
- coverage divergence helps on the original two seeds but removes most positives
  in the larger panel.

The next implementation direction should not be another threshold tweak on the
same pair-count features. The selector needs features closer to the actual
coverage-hit deficit: transcript-union gap geometry, contributing-record
layout, terminal/internal missing-kmer spans, and whether a candidate bridge
would cover those specific missing spans. The Cycle856 scanner makes that
broader positive panel reusable for the next feature cycle.

The broad pair-rule sweep was intentionally not used for the final result. On
this larger panel, exhaustive two-feature rule search is slow and would invite
retuning to the validation set. The reported Cycle856 comparison uses fixed
Cycle854 thresholds plus single-feature diagnostics only.
