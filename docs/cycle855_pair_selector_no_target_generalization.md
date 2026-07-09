# Cycle855 pair selector no-target generalization check

## Objective

Check whether the Cycle854 pair-bridge selector candidates overfire on
additional seeds that do not have near-below bridge-need targets. This is a
negative-drift generalization check for the selector, not a full positive
validation of partial-to-full recovery.

## Implementation

Reused the Cycle850-Cycle854 diagnostics on two additional Cycle787 simulation
seeds:

- `seed11`
- `seed13`

For each seed, the cycle generated near-below labels, terminal-anchor
record-pair bridge features, and then combined those features with the existing
Cycle853 positive panel:

```text
work/cycle855_selector_generalization/seed11.raw_component_paths.gene_isoform.tsv
work/cycle855_selector_generalization/seed11.coverage_hit.tsv
work/cycle855_selector_generalization/seed11.near_below_labels.tsv
work/cycle855_selector_generalization/seed11.term40.gene.tsv
work/cycle855_selector_generalization/seed13.raw_component_paths.gene_isoform.tsv
work/cycle855_selector_generalization/seed13.coverage_hit.tsv
work/cycle855_selector_generalization/seed13.near_below_labels.tsv
work/cycle855_selector_generalization/seed13.term40.gene.tsv
work/cycle855_selector_generalization/term40.with_no_target.panel.tsv
work/cycle855_selector_generalization/term40.with_no_target.rules.tsv
work/cycle855_selector_generalization/term40.with_no_target.pair_rules.tsv
```

The `seed11` and `seed13` near-below proxy labels contained no targets, so they
were used as no-target controls. They are useful for detecting false-positive
selector drift, but they do not prove that the selector finds bridge-needed
genes under new positive conditions.

## Verification

```text
python3 -m unittest bench.test_summarize_pair_bridge_selector_panel
```

Passed.

## Cycle-numbered comparison

The Cycle855 expanded panel contains:

- positive labels from `seed773` and `seed7`
- no-target controls from `seed11_no_target` and `seed13_no_target`

| cycle | panel | selector | selected genes | target genes selected / total | precision | recall | F1 |
|---:|---|---|---:|---:|---:|---:|---:|
| 846 | seed773+seed7 | max_record_bases <= 266 | 5 | 5 / 6 | 1.000 | 0.833 | 0.909 |
| 854 | seed773+seed7 | observed_bridge_pairs >= 7 | 7 | 6 / 6 | 0.857 | 1.000 | 0.923 |
| 854 | seed773+seed7 | observed_bridge_pairs >= 7 AND max_pair_coverage_ratio >= 2.82176 | 6 | 6 / 6 | 1.000 | 1.000 | 1.000 |
| 854 | seed773+seed7 | observed_bridge_pairs >= 7 AND effective_pair_bridge_score >= 1184 | 6 | 6 / 6 | 1.000 | 1.000 | 1.000 |
| 855 | seed773+seed7+seed11_no_target+seed13_no_target | observed_bridge_pairs >= 7 | 7 | 6 / 6 | 0.857 | 1.000 | 0.923 |
| 855 | seed773+seed7+seed11_no_target+seed13_no_target | observed_bridge_pairs >= 7 AND max_pair_coverage_ratio >= 2.82176 | 6 | 6 / 6 | 1.000 | 1.000 | 1.000 |
| 855 | seed773+seed7+seed11_no_target+seed13_no_target | observed_bridge_pairs >= 7 AND effective_pair_bridge_score >= 1184 | 6 | 6 / 6 | 1.000 | 1.000 | 1.000 |

No-target seed breakdown for the fixed Cycle854 rules:

| cycle | seed | genes | near-below targets | observed >= 7 selected | observed >= 7 AND coverage-ratio selected | observed >= 7 AND effective-score selected |
|---:|---|---:|---:|---:|---:|---:|
| 855 | seed11_no_target | 15 | 0 | 0 | 0 | 0 |
| 855 | seed13_no_target | 20 | 0 | 0 | 0 | 0 |

Positive seed breakdown for the same fixed rules:

| cycle | selector | seed773 selected / targets | seed7 selected / targets | seed11_no_target selected / targets | seed13_no_target selected / targets |
|---:|---|---:|---:|---:|---:|
| 855 | observed_bridge_pairs >= 7 | 4 / 4 | 3 / 2 | 0 / 0 | 0 / 0 |
| 855 | observed_bridge_pairs >= 7 AND max_pair_coverage_ratio >= 2.82176 | 4 / 4 | 2 / 2 | 0 / 0 | 0 / 0 |
| 855 | observed_bridge_pairs >= 7 AND effective_pair_bridge_score >= 1184 | 4 / 4 | 2 / 2 | 0 / 0 | 0 / 0 |

## Interpretation

The Cycle854 two-feature gates survive this no-target drift check: they keep the
same 6/6 labeled positives from `seed773+seed7` and select zero genes in the
additional no-target `seed11` and `seed13` panels.

This reduces one overfitting concern, but only one. The added seeds do not
contain positive bridge-need labels under the current near-below proxy, so this
cycle does not show positive generalization to new bridge-needed cases. Before
using these rules to drive production bridge materialization, the next cycle
should add positive controls from more seeds, species, or simulation conditions
and check whether the same fixed thresholds still recover bridge-needed genes
without raising chimeric joins.
