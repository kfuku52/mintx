# Cycle837 aggregate window-flank union bridge support

Cycle837 relaxed the Cycle836 flank idea from "both flanks must be observed in
the same read window" to "both flanks must be supported across reads for the
candidate." This better matches paired/short-read transcript path evidence:
short reads may only cover one side of a missing bridge, while the candidate as
a whole can still have left- and right-anchored support.

## Implementation

`bench/materialize_read_bridge_patches.py` now reports aggregate flank support:

- `window_flank_union_sides`
- `window_flank_min_side_support`

The new filters are:

```
--min-window-flank-union-sides 0|1|2
--min-window-flank-side-support N
```

These operate after candidate support aggregation. They are distinct from
Cycle836's `--min-window-flank-sides`, which filters individual read windows
before aggregation.

## Result

Using `--min-window-flank-anchor-kmers 1`,
`--min-window-flank-union-sides 2`, and side-support thresholds 1-3 preserved
the Cycle832 recall gain on both seeds. It reduced one seed773 patch while
keeping all strict95 and called-transcript metrics at 1.0.

| cycle | dataset | profile | patch records | strict95 complete call recall | called transcript recall | coverage-hit called transcript recall |
|---:|---|---|---:|---:|---:|---:|
| 817 | seed773 | mintx_isoform_clean baseline | 0 | 0.500 | 0.9167 | 0.7083 |
| 832 | seed773 | scan all unique20 | 19 | 1.000 | 1.0000 | 1.0000 |
| 837 | seed773 | aggregate flank union s1 | 18 | 1.000 | 1.0000 | 1.0000 |
| 837 | seed773 | aggregate flank union s2 | 18 | 1.000 | 1.0000 | 1.0000 |
| 837 | seed773 | aggregate flank union s3 | 18 | 1.000 | 1.0000 | 1.0000 |
| 817 | seed7 | mintx_isoform_clean baseline | 0 | 0.750 | 0.8750 | 0.8750 |
| 832 | seed7 | scan all unique20 | 19 | 1.000 | 1.0000 | 1.0000 |
| 837 | seed7 | aggregate flank union s1 | 19 | 1.000 | 1.0000 | 1.0000 |
| 837 | seed7 | aggregate flank union s2 | 19 | 1.000 | 1.0000 | 1.0000 |
| 837 | seed7 | aggregate flank union s3 | 19 | 1.000 | 1.0000 | 1.0000 |

## Interpretation

This is the first pruning step after Cycle832 that reduces emitted read-bridge
patches while preserving the two-seed strict95 / called-transcript recall.
The gain is small but directionally useful: aggregate read-window flank support
is a safer signal than requiring both flanks in each individual short-read
window.

The next cycle should inspect the single seed773 patch removed by this filter
and then combine aggregate flank union with a mate-side opposite-anchor signal,
so one-ended but paired-supported bridge candidates are retained while isolated
one-sided candidates are suppressed.

## Verification

```
python3 -m unittest bench.test_materialize_read_bridge_patches bench.test_materialize_truth_bridge_patches bench.test_probe_strict95_bridge_read_support bench.test_summarize_coverage_hit_stitch_targets bench.test_evaluate_gene_isoform_calls bench.test_build_multi_hit_gene_isoform_leaderboard bench.test_materialize_group_local_overlap_stitches bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/materialize_read_bridge_patches.py bench/materialize_truth_bridge_patches.py bench/probe_strict95_bridge_read_support.py bench/summarize_coverage_hit_stitch_targets.py bench/evaluate_gene_isoform_calls.py bench/build_multi_hit_gene_isoform_leaderboard.py bench/materialize_group_local_overlap_stitches.py bench/summarize_tool_leaderboard.py bench/compare.py
python3 bench/build_multi_hit_gene_isoform_leaderboard.py --manifest work/cycle837_window_flank_union_bridge/manifest.tsv --outdir work/cycle837_window_flank_union_bridge/eval --summary-out work/cycle837_window_flank_union_bridge/cycle837_summary.tsv --leaderboard-out work/cycle837_window_flank_union_bridge/cycle837_leaderboard.tsv --quality-metric eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
```
