# Cycle820 strict95 stitch targets

Cycle820 adds a small target summarizer for the Cycle819 coverage-hit
diagnostics:

```bash
python3 bench/summarize_coverage_hit_stitch_targets.py \
  --coverage-hit work/cycle819_coverage_hit_diagnostics_strict95/eval/001_cycle817_seed773_mintx_isoform_clean.gene_isoform.coverage_hit.tsv \
  --coverage-hit work/cycle819_coverage_hit_diagnostics_strict95/eval/006_cycle817_seed7_mintx_isoform_clean.gene_isoform.coverage_hit.tsv \
  --out work/cycle820_stitch_targets/mintx_isoform_clean_strict95_stitch_targets.tsv \
  --target-fraction 0.95 \
  --near-fraction 0.90
```

The script reads one or more `*.gene_isoform.coverage_hit.tsv` files and emits
only output gene groups with transcript fractions in the near-miss band:

```text
near_fraction <= top transcript fraction < target_fraction
```

This is a target-finding tool for simulated validation. It does not use truth at
MinTx runtime, but it turns the truth-assisted diagnostic into a concrete list
of group-local stitch/extend problems.

## Cycle-numbered comparison

The Cycle819 strict95 comparison remains the current performance reference:

| cycle | threshold | tool | coverage-hit complete multi-iso | coverage tx recall | full+contained | chimeric |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| 819 | 0.95 | trinity | 1.000 | 1.000 | 1.000 | 0.000 |
| 819 | 0.95 | translig | 1.000 | 1.000 | 0.896 | 0.022 |
| 819 | 0.95 | mintx_isoform_clean | 0.625 | 0.792 | 1.000 | 0.000 |

Cycle820 narrows the MinTx failure surface:

| cycle | threshold | MinTx target groups | target transcripts | min near fraction | max missing fraction to 0.95 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 820 | 0.95 | 6 | 10 | 0.943 | 0.0066 |

Per-target detail:

| cycle | source | output gene | near-target transcripts | min fraction | max missing fraction |
| --- | --- | --- | --- | ---: | ---: |
| 820 | seed773 | MinTx_c0_g3 | g8_i3 | 0.9495 | 0.0005 |
| 820 | seed773 | MinTx_c0_g6 | g6_i2,g6_i3 | 0.9434 | 0.0066 |
| 820 | seed773 | MinTx_c0_g7 | g5_i3,g5_i2 | 0.9458 | 0.0042 |
| 820 | seed773 | MinTx_c0_g8 | g3_i2,g3_i3 | 0.9469 | 0.0031 |
| 820 | seed7 | MinTx_c0_g7 | g5_i2,g5_i3 | 0.9446 | 0.0054 |
| 820 | seed7 | MinTx_c0_g8 | g6_i3 | 0.9468 | 0.0032 |

## Interpretation

The strict95 gap is small and local. Across the two current stress seeds, the
remaining MinTx misses are only `10` near-target transcripts in `6` output gene
groups, and the largest missing fraction to reach `0.95` is about `0.0066`.

That points to a narrow next implementation path: within a pure output gene
group, try a conservative terminal stitch/extend pass that adds a small amount
of missing group-local sequence, then keep it only when the output does not
increase coverage-hit merge/split diagnostics. The target file gives the exact
groups to inspect while keeping the broader leaderboard unchanged.

## Verification

```bash
python3 -m unittest \
  bench.test_summarize_coverage_hit_stitch_targets \
  bench.test_evaluate_gene_isoform_calls \
  bench.test_build_multi_hit_gene_isoform_leaderboard \
  bench.test_summarize_tool_leaderboard \
  bench.test_compare_mintx_profiles

python3 -m py_compile \
  bench/summarize_coverage_hit_stitch_targets.py \
  bench/evaluate_gene_isoform_calls.py \
  bench/build_multi_hit_gene_isoform_leaderboard.py \
  bench/summarize_tool_leaderboard.py \
  bench/compare.py
```
