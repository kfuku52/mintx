# Cycle838 mate-rescued aggregate flank bridge filter

Cycle838 tested a stricter aggregate flank gate while rescuing one-ended
candidates that have strong paired-mate anchoring. This follows the same
principle as transcript path assemblers that allow paired reads to support a
path when a single short read cannot span both sides of a bridge.

## Implementation

`bench/materialize_read_bridge_patches.py` now supports:

```
--rescue-window-flank-side-support N
--rescue-window-flank-pair-mate-support N
```

When `--min-window-flank-side-support` is set, candidates normally need at
least that much support on both aggregate flank sides. A candidate below that
threshold can now pass if:

- `window_flank_min_side_support >= rescue-window-flank-side-support`
- `pair_mate_anchor_support >= rescue-window-flank-pair-mate-support`

This keeps weak one-sided candidates filtered while retaining candidates whose
weaker flank is compensated by paired-end evidence.

## Result

The tested profile was:

```
--min-window-flank-anchor-kmers 1
--min-window-flank-union-sides 2
--min-window-flank-side-support 5
--rescue-window-flank-side-support 3
--rescue-window-flank-pair-mate-support 10
```

| cycle | dataset | profile | patch records | strict95 complete call recall | called transcript recall | coverage-hit called transcript recall |
|---:|---|---|---:|---:|---:|---:|
| 832 | seed773 | scan all unique20 | 19 | 1.000 | 1.0000 | 1.0000 |
| 837 | seed773 | aggregate flank union s3 | 18 | 1.000 | 1.0000 | 1.0000 |
| 838 | seed773 | flank s5 + mate rescue10 | 18 | 1.000 | 1.0000 | 1.0000 |
| 838 | seed773 | hard flank s5 | 18 | 1.000 | 1.0000 | 1.0000 |
| 832 | seed7 | scan all unique20 | 19 | 1.000 | 1.0000 | 1.0000 |
| 837 | seed7 | aggregate flank union s3 | 19 | 1.000 | 1.0000 | 1.0000 |
| 838 | seed7 | flank s5 + mate rescue10 | 19 | 1.000 | 1.0000 | 1.0000 |
| 838 | seed7 | hard flank s5 | 18 | 0.875 | 1.0000 | 0.9583 |

## Interpretation

The stricter hard flank filter loses one seed7 strict95-complete call. Mate
rescue restores that call while preserving the Cycle837 patch count
improvement: seed773 remains at 18 patches, and seed7 remains at 19.

This does not further reduce patch count compared with Cycle837, but it makes
the pruning rule less brittle. The next useful step is to make the rescue
diagnostic more explicit in candidate TSV output, then search for a second
safe reduction signal among candidates that pass aggregate flank support but
lack either same-read both-flank support or strong mate support.

## Verification

```
python3 -m unittest bench.test_materialize_read_bridge_patches bench.test_materialize_truth_bridge_patches bench.test_probe_strict95_bridge_read_support bench.test_summarize_coverage_hit_stitch_targets bench.test_evaluate_gene_isoform_calls bench.test_build_multi_hit_gene_isoform_leaderboard bench.test_materialize_group_local_overlap_stitches bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/materialize_read_bridge_patches.py bench/materialize_truth_bridge_patches.py bench/probe_strict95_bridge_read_support.py bench/summarize_coverage_hit_stitch_targets.py bench/evaluate_gene_isoform_calls.py bench/build_multi_hit_gene_isoform_leaderboard.py bench/materialize_group_local_overlap_stitches.py bench/summarize_tool_leaderboard.py bench/compare.py
python3 bench/build_multi_hit_gene_isoform_leaderboard.py --manifest work/cycle838_mate_rescue_flank_bridge/manifest.tsv --outdir work/cycle838_mate_rescue_flank_bridge/eval --summary-out work/cycle838_mate_rescue_flank_bridge/cycle838_summary.tsv --leaderboard-out work/cycle838_mate_rescue_flank_bridge/cycle838_leaderboard.tsv --quality-metric eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
```
