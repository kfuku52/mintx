# Cycle854 combined pair-bridge selector panel

## Objective

Move the Cycle853 coverage-divergent pair signal from per-seed inspection to a
combined selector panel. The goal is to avoid choosing a rule that only looks
good on one seed and to identify candidate truth-free gates for broader
validation before any production bridge materialization.

## Implementation

Added `bench/summarize_pair_bridge_selector_panel.py`.

The script combines multiple per-gene TSVs from
`bench/summarize_record_pair_read_bridges.py` using `DATASET=path` inputs and
emits:

- combined feature table
- single-feature threshold rules
- two-feature AND threshold rules
- ranking rows
- ranking-summary rows

Added `bench/test_summarize_pair_bridge_selector_panel.py` to cover panel input
parsing, rule scoring, pair-rule scoring, and ranking-summary output.

## Verification

```text
python3 -m unittest bench.test_summarize_pair_bridge_selector_panel
python3 -m py_compile bench/summarize_pair_bridge_selector_panel.py bench/test_summarize_pair_bridge_selector_panel.py
```

Both passed.

## Cycle-numbered comparison

The combined panel uses the Cycle853 terminal-anchor feature tables:

```text
seed773=work/cycle853_pair_coverage_balance/seed773.term40.gene.tsv
seed7=work/cycle853_pair_coverage_balance/seed7.term40.gene.tsv
```

Best rows:

| cycle | panel | selector | selected genes | target genes selected / total | precision | recall | F1 |
|---:|---|---|---:|---:|---:|---:|---:|
| 846 | seed773+seed7 | max_record_bases <= 266 | 5 | 5 / 6 | 1.000 | 0.833 | 0.909 |
| 853 | seed773 | coverage_divergent_pair_bridge_score, terminal_anchor_bases=40 | 5 | 4 / 4 | 0.800 | 1.000 | 0.889 |
| 853 | seed7 | coverage_divergent_pair_bridge_score, terminal_anchor_bases=40 | 2 | 2 / 2 | 1.000 | 1.000 | 1.000 |
| 854 | seed773+seed7 | observed_bridge_pairs >= 7 | 7 | 6 / 6 | 0.857 | 1.000 | 0.923 |
| 854 | seed773+seed7 | observed_bridge_pairs >= 7 AND max_pair_coverage_ratio >= 2.82176 | 6 | 6 / 6 | 1.000 | 1.000 | 1.000 |
| 854 | seed773+seed7 | observed_bridge_pairs >= 7 AND effective_pair_bridge_score >= 1184 | 6 | 6 / 6 | 1.000 | 1.000 | 1.000 |

## Interpretation

This is the strongest bridge-target selector diagnostic so far on the
seed773+seed7 panel. The best two-feature rules select exactly the six labeled
bridge-need output genes across both seeds.

The likely biological/algorithmic signal is:

1. `observed_bridge_pairs >= 7`: the output gene has enough distinct
   terminal-anchored record-pair bridge structure to indicate unresolved isoform
   connectivity rather than a single accidental read.
2. `max_pair_coverage_ratio >= 2.82176` or
   `effective_pair_bridge_score >= 1184`: at least one bridge-supported pair has
   either strong coverage divergence or enough ambiguity-discounted read support
   to look like a real low-expression/dominant-isoform completion target.

This should still be treated as a selector candidate, not a default gate. The
panel has only two seeds, and a perfect two-feature rule can be overfit. The next
cycle should run the same panel script on more seeds/species/simulation settings
before promoting these features into bridge materialization.
