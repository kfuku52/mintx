# Cycle822 coverage gap diagnostics

Cycle822 extends coverage-hit diagnostics with per-transcript gap summaries for
the top transcript hits:

```text
top_transcript_gaps
```

Each entry reports:

```text
transcript:left=N:right=N:internal=N:covered_runs=N
```

`bench/summarize_coverage_hit_stitch_targets.py` now carries these values into
the strict95 target table as:

- `near_target_left_missing_kmers`
- `near_target_right_missing_kmers`
- `near_target_internal_missing_kmers`
- `near_target_covered_runs`

## Cycle-numbered comparison

Strict coverage-hit threshold remains `0.95`.

| cycle | threshold | tool | coverage-hit complete multi-iso | coverage tx recall | full+contained | chimeric |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| 822 | 0.95 | trinity | 1.000 | 1.000 | 1.000 | 0.000 |
| 822 | 0.95 | translig | 1.000 | 1.000 | 0.896 | 0.022 |
| 822 | 0.95 | mintx_isoform_clean | 0.625 | 0.792 | 1.000 | 0.000 |

The MinTx near-target set remains 6 groups / 10 transcripts, but the new gap
diagnostic changes the next-action hypothesis:

| cycle | source | output gene | near-target transcripts | left missing k-mers | right missing k-mers | internal missing k-mers | covered runs |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 822 | seed773 | MinTx_c0_g3 | g8_i3 | 1 | 3 | 24 | 2 |
| 822 | seed773 | MinTx_c0_g6 | g6_i2,g6_i3 | 3,3 | 1,1 | 23,23 | 2,2 |
| 822 | seed773 | MinTx_c0_g7 | g5_i3,g5_i2 | 2,2 | 2,2 | 23,24 | 2,2 |
| 822 | seed773 | MinTx_c0_g8 | g3_i2,g3_i3 | 0,0 | 1,1 | 24,24 | 2,2 |
| 822 | seed7 | MinTx_c0_g7 | g5_i2,g5_i3 | 1,1 | 1,1 | 23,23 | 2,2 |
| 822 | seed7 | MinTx_c0_g8 | g6_i3 | 1 | 1 | 24 | 2 |

## Interpretation

Cycle821 showed that exact-overlap group-local stitching does not improve
strict95. Cycle822 explains why: the remaining near-target transcripts are not
mostly missing terminal sequence. All 10 near-target transcripts have two
covered runs and a 23-24 k-mer internal gap, while terminal gaps are only 0-3
k-mers on each side.

The next implementation should therefore prioritize a group-local internal
bridge/patch pass, guarded by same output gene group and coverage-hit merge/split
diagnostics. Terminal extension may still help polish ends, but it is unlikely
to close the strict95 gap by itself on the current stress panel.

## Verification

```bash
python3 -m unittest \
  bench.test_evaluate_gene_isoform_calls \
  bench.test_summarize_coverage_hit_stitch_targets \
  bench.test_build_multi_hit_gene_isoform_leaderboard \
  bench.test_materialize_group_local_overlap_stitches \
  bench.test_summarize_tool_leaderboard \
  bench.test_compare_mintx_profiles

python3 -m py_compile \
  bench/evaluate_gene_isoform_calls.py \
  bench/summarize_coverage_hit_stitch_targets.py \
  bench/build_multi_hit_gene_isoform_leaderboard.py \
  bench/materialize_group_local_overlap_stitches.py \
  bench/summarize_tool_leaderboard.py \
  bench/compare.py
```
