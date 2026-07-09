# Cycle836 window-flank bridge support

Cycle836 added truth-free read-window flank support to the read-derived bridge
patch materializer. This was motivated by transcript assemblers such as Trinity,
where candidate paths are supported by reads that connect graph/path context
rather than by novel sequence alone.

## Implementation

`bench/materialize_read_bridge_patches.py` now records whether the read context
around each candidate window anchors back to the same output gene. The new CLI
options are:

```
--min-window-flank-anchor-kmers N
--min-window-flank-sides 0|1|2
--min-window-flank-support N
```

Candidate TSV rows now include:

- `window_left_flank_support`
- `window_right_flank_support`
- `window_both_flank_support`

When `--min-window-flank-anchor-kmers` is set without the hard filter options,
the flank counts are used as a ranking signal. This keeps recall-critical
candidates available while preferring candidates whose read windows have
gene-anchored context on both sides.

## Result

Hard filtering by both flank sides was too strict on the current two-seed
panel. A one-k-mer flank threshold reduced extra patches but lost recall.
Thresholds of five or ten flank k-mers removed all patches and reverted to the
baseline.

| cycle | dataset | profile | patch records | strict95 complete call recall | called transcript recall | coverage-hit called transcript recall |
|---:|---|---|---:|---:|---:|---:|
| 817 | seed773 | mintx_isoform_clean baseline | 0 | 0.500 | 0.9167 | 0.7083 |
| 832 | seed773 | scan all unique20 | 19 | 1.000 | 1.0000 | 1.0000 |
| 836 | seed773 | flank-aware ranking | 19 | 1.000 | 1.0000 | 1.0000 |
| 836 | seed773 | hard flank1 both sides | 13 | 0.750 | 0.9583 | 0.9167 |
| 836 | seed773 | hard flank5 both sides | 0 | 0.500 | 0.9167 | 0.7083 |
| 817 | seed7 | mintx_isoform_clean baseline | 0 | 0.750 | 0.8750 | 0.8750 |
| 832 | seed7 | scan all unique20 | 19 | 1.000 | 1.0000 | 1.0000 |
| 836 | seed7 | flank-aware ranking | 19 | 1.000 | 1.0000 | 1.0000 |
| 836 | seed7 | hard flank1 both sides | 14 | 0.875 | 0.9167 | 0.9583 |
| 836 | seed7 | hard flank5 both sides | 0 | 0.750 | 0.8750 | 0.8750 |

For the flank-aware ranking runs, selected candidates with nonzero
`window_both_flank_support` were:

| cycle | dataset | selected candidates | both-flank-supported candidates | summed both-flank support |
|---:|---|---:|---:|---:|
| 836 | seed773 | 19 | 17 | 47 |
| 836 | seed7 | 19 | 15 | 50 |

## Interpretation

This cycle found that many successful read-bridge patches do have local
read-window flank support, but a small number of recall-critical patches do not.
Therefore, hard flank filtering is not safe yet. The useful artifact is the
truth-free flank-support feature: it can guide ranking, diagnostics, and future
safe gates without erasing the Cycle832 recall gain.

The next step should diagnose the recall-critical candidates that lack both
flanks. They may represent one-ended extension events, reads whose mate supplies
the opposite anchor, or patches whose required flank lies just outside the
short-read window.

## Verification

```
python3 -m unittest bench.test_materialize_read_bridge_patches bench.test_materialize_truth_bridge_patches bench.test_probe_strict95_bridge_read_support bench.test_summarize_coverage_hit_stitch_targets bench.test_evaluate_gene_isoform_calls bench.test_build_multi_hit_gene_isoform_leaderboard bench.test_materialize_group_local_overlap_stitches bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/materialize_read_bridge_patches.py bench/materialize_truth_bridge_patches.py bench/probe_strict95_bridge_read_support.py bench/summarize_coverage_hit_stitch_targets.py bench/evaluate_gene_isoform_calls.py bench/build_multi_hit_gene_isoform_leaderboard.py bench/materialize_group_local_overlap_stitches.py bench/summarize_tool_leaderboard.py bench/compare.py
python3 bench/build_multi_hit_gene_isoform_leaderboard.py --manifest work/cycle836_window_flank_bridge/manifest.tsv --outdir work/cycle836_window_flank_bridge/eval --summary-out work/cycle836_window_flank_bridge/cycle836_summary.tsv --leaderboard-out work/cycle836_window_flank_bridge/cycle836_leaderboard.tsv --quality-metric eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
```
