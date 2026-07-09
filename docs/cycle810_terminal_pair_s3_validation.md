# Cycle810: Terminal-pair regrouping s3 validation

## Change

Cycle810 adds a reusable panel aggregator:

```text
bench/aggregate_gene_isoform_panel.py
```

The script collects `evaluate_sim.py`, `evaluate_gene_isoform_calls.py`, and
post-regroup report metrics from multi-panel simulation runs. It emits both
per-run rows and cycle-level aggregate rows, including full+contained recall,
chimeric rate, gene-group purity, merge rate, split rate, isoform recall, and
terminal-pair link counts.

No MinTx default was changed in this cycle. The goal was to validate the
Cycle809 safer terminal-pair regrouping defaults on older s3 simulation panels
before doing another recall/chimera tradeoff change.

## Validation Panels

Cycle810 runs the current default read-extension plus post-regroup pipeline on:

- degraded_s3, seeds 7/13/19
- uniform_s3, seeds 7/13/19
- skew64_s3, seeds 7/13/19

Outputs:

```text
work/cycle810_terminal_pair_s3_validation/cycle810_terminal_pair_s3_validation_runs.tsv
work/cycle810_terminal_pair_s3_validation/cycle810_terminal_pair_s3_validation_aggregate.tsv
```

## Cycle-numbered comparison

| cycle | panel | runs | records | full+contained | partial/full | mean cov | k-mer recall | k-mer precision | chimeric | uncontained | output gene groups | gene purity | min purity | merge rate | max merge | truth gene split | isoform recall | complete multi-iso gene | same-gene pair recall | terminal-pair links |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle809 | degraded_s6 + uniform_s6 | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.849537 | n/a | 0.483355 | 519 | 144 | 1.000000 | 1.000000 | 0.000000 | 0.000000 | 0.000000 | n/a | 0.618056 | 1.000000 | n/a |
| Cycle809 | skew64_s6 + soft_degraded_s6 validation | 12 | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | 145 | n/a | 1.000000 | n/a | 0.000000 | 0.006944 | n/a | 0.604167 | 0.998737 | n/a |
| Cycle810 | degraded_s3 + uniform_s3 + skew64_s3 validation | 9 | 806 | 0.083333 | 0.901235 | 0.480189 | 0.793460 | 0.887129 | 0.530235 | 433 | 109 | 1.000000 | 1.000000 | 0.000000 | 0.000000 | 0.009259 | 0.851852 | 0.611111 | 0.998316 | 27 |

Cycle810 per-panel breakdown:

| cycle | panel | runs | records | full+contained | partial/full | chimeric | uncontained | output gene groups | min purity | max merge | truth gene split | isoform recall | complete multi-iso gene | same-gene pair recall | terminal-pair links |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle810 | degraded_s3 | 3 | 226 | 0.074074 | 0.888889 | 0.457839 | 104 | 36 | 1.000000 | 0.000000 | 0.000000 | 0.851852 | 0.583333 | 1.000000 | 11 |
| Cycle810 | uniform_s3 | 3 | 296 | 0.000000 | 0.916667 | 0.570027 | 169 | 36 | 1.000000 | 0.000000 | 0.000000 | 0.842593 | 0.611111 | 1.000000 | 2 |
| Cycle810 | skew64_s3 | 3 | 284 | 0.175926 | 0.898148 | 0.562840 | 160 | 37 | 1.000000 | 0.000000 | 0.027778 | 0.861111 | 0.638889 | 0.994949 | 14 |
| Cycle810 | combined_s3 | 9 | 806 | 0.083333 | 0.901235 | 0.530235 | 433 | 109 | 1.000000 | 0.000000 | 0.009259 | 0.851852 | 0.611111 | 0.998316 | 27 |

## Interpretation

The Cycle809 terminal-pair regrouping defaults generalize to the older s3
panels without introducing gene merges: Cycle810 combined validation has
minimum purity 1.0 and maximum merge rate 0.0.

The remaining issue is under-grouping, not over-merging. One skew64_s3 run keeps
a residual split, giving combined truth-gene split 0.009259 and same-gene pair
recall 0.998316. That is small, but it confirms the next productive target is
not looser gene regrouping; it is sequence-level full recovery while keeping the
current gene merge guardrails.

## Verification

```text
python3 bench/aggregate_gene_isoform_panel.py \
  --base-dir work/cycle810_terminal_pair_s3_validation \
  --panels degraded uniform skew64 \
  --seeds 7 13 19 \
  --runs-out work/cycle810_terminal_pair_s3_validation/cycle810_terminal_pair_s3_validation_runs.tsv \
  --aggregate-out work/cycle810_terminal_pair_s3_validation/cycle810_terminal_pair_s3_validation_aggregate.tsv
python3 -m py_compile bench/aggregate_gene_isoform_panel.py bench/run_mintx_readext.py bench/relabel_mintx_cross_component_gene_groups.py
```
