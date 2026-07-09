# Cycle840 marginal novel-kmer contribution

Cycle840 added a candidate contribution diagnostic to the read-derived bridge
patch materializer. The goal was to test whether remaining extra patches are
near-equivalent alternatives that add little new sequence after earlier selected
candidates.

## Implementation

`bench/materialize_read_bridge_patches.py` now reports:

- `selection_ordinal`
- `marginal_novel_kmers`

It also supports:

```
--min-marginal-novel-kmers N
```

During candidate selection, each candidate's gene-novel k-mer set is compared
with the union of already selected candidate novel k-mers. Candidates below the
configured marginal contribution threshold are skipped.

## Result

The Cycle839 s5 + mate-rescue profile was rerun with marginal thresholds 0, 1,
and 5.

| cycle | dataset | profile | patch records | min marginal novel k-mers | strict95 complete call recall | called transcript recall |
|---:|---|---|---:|---:|---:|---:|
| 840 | seed773 | marginal0 | 18 | 22 | 1.000 | 1.000 |
| 840 | seed773 | marginal1 | 18 | 22 | 1.000 | 1.000 |
| 840 | seed773 | marginal5 | 18 | 22 | 1.000 | 1.000 |
| 840 | seed7 | marginal0 | 19 | 21 | 1.000 | 1.000 |
| 840 | seed7 | marginal1 | 19 | 21 | 1.000 | 1.000 |
| 840 | seed7 | marginal5 | 19 | 21 | 1.000 | 1.000 |

Marginal novel-kmer ranges:

| cycle | dataset | selected candidates | min | max |
|---:|---|---:|---:|---:|
| 840 | seed773 | 18 | 22 | 24 |
| 840 | seed7 | 19 | 21 | 24 |

## Interpretation

The remaining selected patches are not low-contribution near-duplicates under
canonical 25-mer contribution. Every selected candidate adds at least 21-22 new
gene-novel k-mers after earlier candidates.

This is an important negative result. Further reduction should not focus on
same-k novel sequence redundancy. The next promising direction is structural
contribution: whether a patch creates a supported component path / isoform call,
not merely whether it contributes unique short sequence.

## Verification

```
python3 -m unittest bench.test_materialize_read_bridge_patches bench.test_materialize_truth_bridge_patches bench.test_probe_strict95_bridge_read_support bench.test_summarize_coverage_hit_stitch_targets bench.test_evaluate_gene_isoform_calls bench.test_build_multi_hit_gene_isoform_leaderboard bench.test_materialize_group_local_overlap_stitches bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/materialize_read_bridge_patches.py bench/materialize_truth_bridge_patches.py bench/probe_strict95_bridge_read_support.py bench/summarize_coverage_hit_stitch_targets.py bench/evaluate_gene_isoform_calls.py bench/build_multi_hit_gene_isoform_leaderboard.py bench/materialize_group_local_overlap_stitches.py bench/summarize_tool_leaderboard.py bench/compare.py
python3 bench/build_multi_hit_gene_isoform_leaderboard.py --manifest work/cycle840_marginal_novel_bridge/manifest.tsv --outdir work/cycle840_marginal_novel_bridge/eval --summary-out work/cycle840_marginal_novel_bridge/cycle840_summary.tsv --leaderboard-out work/cycle840_marginal_novel_bridge/cycle840_leaderboard.tsv --quality-metric eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
```
