# Cycle835 novel-family bridge collapse

Cycle835 added a candidate-family coverage filter to the read-derived bridge
patch materializer. The goal was to reduce redundant all-gene scan patches
without losing the strict95 / called-transcript recall gained in Cycle830-832.

## Implementation

`bench/materialize_read_bridge_patches.py` now supports:

```
--collapse-novel-jaccard FLOAT
```

For each selected candidate, the script records the set of canonical k-mers
that are novel relative to the current output gene. Later candidates are
suppressed when their gene-novel k-mer set has Jaccard similarity greater than
or equal to the configured threshold against an already selected candidate.

This is intentionally different from terminal-overlap collapse: it can catch
near-duplicate candidates even when they are not simple sequence containments
or suffix/prefix shifted windows.

## Result

On the current two-seed isoform panel, this filter did not reduce the selected
patches. Both tested thresholds, 0.5 and 0.25, kept the same 19 patches per
seed as Cycle832. Recall was preserved.

| cycle | dataset | profile | patch records | strict95 complete call recall | called transcript recall |
|---:|---|---|---:|---:|---:|
| 817 | seed773 | mintx_isoform_clean baseline | 0 | 0.500 | 0.9167 |
| 832 | seed773 | scan all unique20 | 19 | 1.000 | 1.0000 |
| 835 | seed773 | novel-family jaccard 0.50 | 19 | 1.000 | 1.0000 |
| 835 | seed773 | novel-family jaccard 0.25 | 19 | 1.000 | 1.0000 |
| 817 | seed7 | mintx_isoform_clean baseline | 0 | 0.750 | 0.8750 |
| 832 | seed7 | scan all unique20 | 19 | 1.000 | 1.0000 |
| 835 | seed7 | novel-family jaccard 0.50 | 19 | 1.000 | 1.0000 |
| 835 | seed7 | novel-family jaccard 0.25 | 19 | 1.000 | 1.0000 |

## Interpretation

The current over-emission is not mainly caused by highly overlapping novel
k-mer families among selected candidates. Shifted near-duplicates were already
handled by the existing containment and terminal-overlap collapse from
Cycle829. The remaining candidates appear to represent distinct novel k-mer
families under this read-window model.

This means the next pruning step should use a stronger biological or graph
constraint, for example requiring patches to improve a specific component path,
requiring read-pair span consistency across both flanks of the same gap, or
scoring whether a candidate actually increases truth-free transcript-path
continuity rather than merely adding novel sequence.

## Verification

```
python3 -m unittest bench.test_materialize_read_bridge_patches bench.test_materialize_truth_bridge_patches bench.test_probe_strict95_bridge_read_support bench.test_summarize_coverage_hit_stitch_targets bench.test_evaluate_gene_isoform_calls bench.test_build_multi_hit_gene_isoform_leaderboard bench.test_materialize_group_local_overlap_stitches bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/materialize_read_bridge_patches.py bench/materialize_truth_bridge_patches.py bench/probe_strict95_bridge_read_support.py bench/summarize_coverage_hit_stitch_targets.py bench/evaluate_gene_isoform_calls.py bench/build_multi_hit_gene_isoform_leaderboard.py bench/materialize_group_local_overlap_stitches.py bench/summarize_tool_leaderboard.py bench/compare.py
python3 bench/build_multi_hit_gene_isoform_leaderboard.py --manifest work/cycle835_novel_family_bridge/manifest.tsv --outdir work/cycle835_novel_family_bridge/eval --summary-out work/cycle835_novel_family_bridge/cycle835_summary.tsv --leaderboard-out work/cycle835_novel_family_bridge/cycle835_leaderboard.tsv --quality-metric eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
```
