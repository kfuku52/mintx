# Cycle833 mate-side bridge diagnostics

Cycle833 added mate-side support diagnostics to the read-derived bridge patch
prototype. The goal was to test whether paired-end context can reduce
over-emitted all-gene scan patches without losing recall.

## Implementation

`bench/materialize_read_bridge_patches.py` now parses FASTQ headers ending in
`/1` or `/2` and records candidate support by mate side:

- `mate_sides`
- `mate1_support`
- `mate2_support`

The CLI also supports:

```
--min-mate-sides N
```

where `N=2` requires the exact same candidate patch sequence to be observed in
both mate sides.

## Result

The exact same 47/48 bp patch windows were always observed from only one mate
side in this simulated panel.

| cycle | dataset | profile | patch records | mate-side requirement | strict95 complete call recall | called transcript recall |
|---:|---|---|---:|---|---:|---:|
| 817 | seed773 | mintx_isoform_clean baseline | 0 | none | 0.500 | 0.9167 |
| 832 | seed773 | scan all unique20 | 19 | none | 1.000 | 1.0000 |
| 833 | seed773 | mate diagnostic | 19 | none | 1.000 | 1.0000 |
| 833 | seed773 | mate2 filter | 0 | both exact sides | 0.500 | 0.9167 |
| 817 | seed7 | mintx_isoform_clean baseline | 0 | none | 0.750 | 0.8750 |
| 832 | seed7 | scan all unique20 | 19 | none | 1.000 | 1.0000 |
| 833 | seed7 | mate diagnostic | 19 | none | 1.000 | 1.0000 |
| 833 | seed7 | mate2 filter | 0 | both exact sides | 0.750 | 0.8750 |

## Interpretation

Requiring the identical short patch window on both read mates is too strict.
It eliminates every bridge patch and returns performance to baseline. The
useful paired-end signal is likely not exact same-window support; it should be
modeled as local context instead:

- one mate contains the bridge patch,
- the paired mate anchors to the same output gene or same component,
- the pair does not anchor better to another output gene,
- multiple read pairs support compatible bridge neighborhoods.

This matches the intuition from graph assemblers: mate-pair evidence should
connect local graph neighborhoods, not require both ends to contain the same
short path.

## Verification

```
python3 -m unittest bench.test_materialize_read_bridge_patches bench.test_materialize_truth_bridge_patches bench.test_probe_strict95_bridge_read_support bench.test_summarize_coverage_hit_stitch_targets bench.test_evaluate_gene_isoform_calls bench.test_build_multi_hit_gene_isoform_leaderboard bench.test_materialize_group_local_overlap_stitches bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/materialize_read_bridge_patches.py bench/materialize_truth_bridge_patches.py bench/probe_strict95_bridge_read_support.py bench/summarize_coverage_hit_stitch_targets.py bench/evaluate_gene_isoform_calls.py bench/build_multi_hit_gene_isoform_leaderboard.py bench/materialize_group_local_overlap_stitches.py bench/summarize_tool_leaderboard.py bench/compare.py
python3 bench/build_multi_hit_gene_isoform_leaderboard.py --manifest work/cycle833_mate_side_bridge/manifest.tsv --outdir work/cycle833_mate_side_bridge/eval --summary-out work/cycle833_mate_side_bridge/cycle833_summary.tsv --leaderboard-out work/cycle833_mate_side_bridge/cycle833_leaderboard.tsv --quality-metric eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
```
