# Cycle839 flank-rescue annotation

Cycle839 made the Cycle838 mate-rescue decision explicit in read-bridge patch
outputs. This does not change the selected sequences; it makes the rescue
dependency auditable for future pruning and overfit checks.

## Implementation

`bench/materialize_read_bridge_patches.py` now adds:

- candidate TSV field `flank_side_support_rescued`
- FASTA header tag `flank_side_support_rescued=0|1`
- gene summary field `flank_side_support_rescued_candidates`

The annotation is true only when a candidate is below
`--min-window-flank-side-support` but passes the rescue thresholds:

```
--rescue-window-flank-side-support
--rescue-window-flank-pair-mate-support
```

## Result

The Cycle838 s5 + mate-rescue profile was rerun with annotations:

| cycle | dataset | profile | patch records | rescued candidates | strict95 complete call recall | called transcript recall |
|---:|---|---|---:|---:|---:|---:|
| 832 | seed773 | scan all unique20 | 19 | n/a | 1.000 | 1.000 |
| 837 | seed773 | aggregate flank union s3 | 18 | n/a | 1.000 | 1.000 |
| 839 | seed773 | flank s5 + mate rescue10 annotated | 18 | 0 | 1.000 | 1.000 |
| 832 | seed7 | scan all unique20 | 19 | n/a | 1.000 | 1.000 |
| 837 | seed7 | aggregate flank union s3 | 19 | n/a | 1.000 | 1.000 |
| 839 | seed7 | flank s5 + mate rescue10 annotated | 19 | 2 | 1.000 | 1.000 |

The rescued seed7 candidates were:

| cycle | dataset | output gene | support | min side flank support | pair-mate anchor support | same-read both-flank support |
|---:|---|---|---:|---:|---:|---:|
| 839 | seed7 | MinTx_c0_g3 | 10 | 3 | 10 | 1 |
| 839 | seed7 | MinTx_c0_g8 | 10 | 3 | 10 | 0 |

## Interpretation

The annotation confirms that the strict s5 flank gate depends on paired-mate
rescue only on seed7. The rescued candidates have moderate aggregate flank
support and strong paired-mate support, so they are not good candidates for
simple pruning.

Remaining non-rescued candidates without same-read both-flank support still
have strong aggregate flank and mate support:

| cycle | dataset | output gene | support | min side flank support | pair-mate anchor support |
|---:|---|---|---:|---:|---:|
| 839 | seed773 | MinTx_c0_g8 | 21 | 9 | 21 |
| 839 | seed7 | MinTx_c0_g2 | 12 | 5 | 12 |
| 839 | seed7 | MinTx_c0_g5 | 24 | 11 | 24 |

The next useful reduction signal should probably not be another generic flank
support threshold. A better direction is candidate contribution: whether the
patch adds a new supported transcript path or is an alternative orientation /
near-equivalent of another selected candidate in the same gene.

## Verification

```
python3 -m unittest bench.test_materialize_read_bridge_patches bench.test_materialize_truth_bridge_patches bench.test_probe_strict95_bridge_read_support bench.test_summarize_coverage_hit_stitch_targets bench.test_evaluate_gene_isoform_calls bench.test_build_multi_hit_gene_isoform_leaderboard bench.test_materialize_group_local_overlap_stitches bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/materialize_read_bridge_patches.py bench/materialize_truth_bridge_patches.py bench/probe_strict95_bridge_read_support.py bench/summarize_coverage_hit_stitch_targets.py bench/evaluate_gene_isoform_calls.py bench/build_multi_hit_gene_isoform_leaderboard.py bench/materialize_group_local_overlap_stitches.py bench/summarize_tool_leaderboard.py bench/compare.py
python3 bench/build_multi_hit_gene_isoform_leaderboard.py --manifest work/cycle839_rescue_annotation_bridge/manifest.tsv --outdir work/cycle839_rescue_annotation_bridge/eval --summary-out work/cycle839_rescue_annotation_bridge/cycle839_summary.tsv --leaderboard-out work/cycle839_rescue_annotation_bridge/cycle839_leaderboard.tsv --quality-metric eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
```
