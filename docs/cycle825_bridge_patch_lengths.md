# Cycle825 bridge patch lengths

Cycle825 extends `bench/summarize_coverage_hit_stitch_targets.py` so strict95
internal bridge targets include the main missing span and estimated bridge patch
length.

New columns:

- `near_target_main_internal_spans`
- `near_target_main_internal_kmers`
- `near_target_bridge_patch_bases`

`near_target_bridge_patch_bases` is computed as:

```text
main_internal_kmers + k - 1
```

For the current coverage-hit diagnostics, `k = 25`.

## Cycle-numbered comparison

Strict coverage-hit threshold: `0.95`.

| cycle | threshold | tool | coverage-hit complete multi-iso | coverage tx recall | full+contained | chimeric |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| 825 | 0.95 | trinity | 1.000 | 1.000 | 1.000 | 0.000 |
| 825 | 0.95 | translig | 1.000 | 1.000 | 0.896 | 0.022 |
| 825 | 0.95 | mintx_isoform_clean | 0.625 | 0.792 | 1.000 | 0.000 |

## Bridge Patch Targets

| cycle | source | output gene | near-target transcripts | main internal spans | patch bases |
| --- | --- | --- | --- | --- | --- |
| 825 | seed773 | MinTx_c0_g3 | g8_i3 | g8_i3:246-269 | 48 |
| 825 | seed773 | MinTx_c0_g6 | g6_i2,g6_i3 | g6_i2:79-101; g6_i3:211-233 | 47,47 |
| 825 | seed773 | MinTx_c0_g7 | g5_i3,g5_i2 | g5_i3:263-285; g5_i2:106-129 | 47,48 |
| 825 | seed773 | MinTx_c0_g8 | g3_i2,g3_i3 | g3_i2:116-139; g3_i3:261-284 | 48,48 |
| 825 | seed7 | MinTx_c0_g7 | g5_i2,g5_i3 | g5_i2:121-143; g5_i3:225-247 | 47,47 |
| 825 | seed7 | MinTx_c0_g8 | g6_i3 | g6_i3:263-286 | 48 |

Patch length distribution:

| cycle | patch bases | target transcripts |
| --- | ---: | ---: |
| 825 | 47 | 5 |
| 825 | 48 | 5 |

## Interpretation

The strict95 gap is now reduced to short, group-local internal patches. Every
near-target transcript needs a main bridge of only `47-48` bases. This is a much
smaller and more actionable target than whole-transcript reconstruction.

The next cycle should try to find or infer these short bridge sequences without
truth. A practical first probe is to search same-group reads or same-group path
records for a sequence that connects the left and right covered runs, then
materialize it only inside the existing `MinTx_c*_g*` group and recheck
coverage-hit merge/split.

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
