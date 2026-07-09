# Cycle834 pair-mate anchor bridge diagnostics

Cycle834 implemented a weaker and more realistic paired-end bridge diagnostic
than Cycle833. Instead of requiring the exact same patch window in both mate
sides, it counts whether a read containing the candidate patch has a paired
mate that anchors back to the same output gene.

## Implementation

`bench/materialize_read_bridge_patches.py` now parses read pair IDs from
FASTQ headers such as `read123/1` and `read123/2`. Candidate rows include:

- `pair_mate_anchor_support`

The CLI supports:

```
--min-pair-mate-anchor-kmers N
--min-pair-mate-anchor-support N
```

In Cycle834, a paired mate was considered anchored when it shared at least 25
canonical k-mers with the same output gene.

## Result

The pair-mate anchor signal did not reduce patch count on this panel. Every
selected bridge candidate already had paired-mate support when using the
Cycle832 successful settings plus:

```
--min-pair-mate-anchor-kmers 25
--min-pair-mate-anchor-support 1
```

| cycle | dataset | profile | patch records | strict95 complete call recall | called transcript recall |
|---:|---|---|---:|---:|---:|
| 817 | seed773 | mintx_isoform_clean baseline | 0 | 0.500 | 0.9167 |
| 832 | seed773 | scan all unique20 | 19 | 1.000 | 1.0000 |
| 834 | seed773 | pair-mate anchor25 | 19 | 1.000 | 1.0000 |
| 817 | seed7 | mintx_isoform_clean baseline | 0 | 0.750 | 0.8750 |
| 832 | seed7 | scan all unique20 | 19 | 1.000 | 1.0000 |
| 834 | seed7 | pair-mate anchor25 | 19 | 1.000 | 1.0000 |

## Interpretation

This is useful as a safety check rather than a pruning rule on the current
panel. Unlike Cycle833's exact same-window mate filter, pair-mate anchoring
does not destroy recall. But it also does not distinguish extra all-gene scan
candidates, because the successful candidates are already well supported by
paired mates anchored to the same gene.

The next pruning signal should likely be candidate-family coverage rather than
generic paired-end anchoring: keep candidates that add non-overlapping novel
k-mer families, and suppress candidates whose novel k-mers are already covered
by another selected candidate for the same output gene.

## Verification

```
python3 -m unittest bench.test_materialize_read_bridge_patches bench.test_materialize_truth_bridge_patches bench.test_probe_strict95_bridge_read_support bench.test_summarize_coverage_hit_stitch_targets bench.test_evaluate_gene_isoform_calls bench.test_build_multi_hit_gene_isoform_leaderboard bench.test_materialize_group_local_overlap_stitches bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/materialize_read_bridge_patches.py bench/materialize_truth_bridge_patches.py bench/probe_strict95_bridge_read_support.py bench/summarize_coverage_hit_stitch_targets.py bench/evaluate_gene_isoform_calls.py bench/build_multi_hit_gene_isoform_leaderboard.py bench/materialize_group_local_overlap_stitches.py bench/summarize_tool_leaderboard.py bench/compare.py
python3 bench/build_multi_hit_gene_isoform_leaderboard.py --manifest work/cycle834_pair_mate_anchor_bridge/manifest.tsv --outdir work/cycle834_pair_mate_anchor_bridge/eval --summary-out work/cycle834_pair_mate_anchor_bridge/cycle834_summary.tsv --leaderboard-out work/cycle834_pair_mate_anchor_bridge/cycle834_leaderboard.tsv --quality-metric eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
```
