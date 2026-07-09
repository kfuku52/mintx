# Cycle823 internal bridge target classification

Cycle823 tightens the Cycle822 strict95 target table so it can drive the next
truth-free implementation step.

Two diagnostic additions:

- `top_transcript_contributing_records` in coverage-hit diagnostics, so
  near-target transcripts below the strict threshold still expose contributing
  MinTx records.
- `recommended_action` in `bench/summarize_coverage_hit_stitch_targets.py`,
  classifying near-target groups as `internal_bridge_or_patch`,
  `terminal_extend`, or `coverage_polish`.

## Cycle-numbered comparison

Strict coverage-hit threshold: `0.95`.

| cycle | threshold | tool | coverage-hit complete multi-iso | coverage tx recall | full+contained | chimeric |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| 823 | 0.95 | trinity | 1.000 | 1.000 | 1.000 | 0.000 |
| 823 | 0.95 | translig | 1.000 | 1.000 | 0.896 | 0.022 |
| 823 | 0.95 | mintx_isoform_clean | 0.625 | 0.792 | 1.000 | 0.000 |

## Target classification

| cycle | threshold | target groups | target transcripts | internal bridge groups | terminal-only groups |
| --- | ---: | ---: | ---: | ---: | ---: |
| 823 | 0.95 | 6 | 10 | 6 | 0 |

Per-target detail:

| cycle | source | output gene | near-target transcripts | action | internal missing k-mers |
| --- | --- | --- | --- | --- | --- |
| 823 | seed773 | MinTx_c0_g3 | g8_i3 | internal_bridge_or_patch | 24 |
| 823 | seed773 | MinTx_c0_g6 | g6_i2,g6_i3 | internal_bridge_or_patch | 23,23 |
| 823 | seed773 | MinTx_c0_g7 | g5_i3,g5_i2 | internal_bridge_or_patch | 23,24 |
| 823 | seed773 | MinTx_c0_g8 | g3_i2,g3_i3 | internal_bridge_or_patch | 24,24 |
| 823 | seed7 | MinTx_c0_g7 | g5_i2,g5_i3 | internal_bridge_or_patch | 23,23 |
| 823 | seed7 | MinTx_c0_g8 | g6_i3 | internal_bridge_or_patch | 24 |

## Interpretation

The strict95 gap is now routed to one action class: group-local internal
bridge/patch. All current MinTx near-target groups have two covered runs and a
23-24 k-mer internal gap; none are terminal-only extension cases.

This narrows the next implementation: generate candidate bridges inside a single
`MinTx_c*_g*` group, prefer candidates supported by the same group-local records,
and keep them only if coverage-hit merge/split stays at zero while strict95
complete recall improves.

## Verification

```bash
python3 -m unittest \
  bench.test_summarize_coverage_hit_stitch_targets \
  bench.test_evaluate_gene_isoform_calls \
  bench.test_build_multi_hit_gene_isoform_leaderboard \
  bench.test_materialize_group_local_overlap_stitches \
  bench.test_summarize_tool_leaderboard \
  bench.test_compare_mintx_profiles

python3 -m py_compile \
  bench/summarize_coverage_hit_stitch_targets.py \
  bench/evaluate_gene_isoform_calls.py \
  bench/build_multi_hit_gene_isoform_leaderboard.py \
  bench/materialize_group_local_overlap_stitches.py \
  bench/summarize_tool_leaderboard.py \
  bench/compare.py
```
