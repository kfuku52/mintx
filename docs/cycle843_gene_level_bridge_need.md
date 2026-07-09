# Cycle843 gene-level bridge-need summary

Cycle843 added a gene-level summary over the Cycle842 patch leave-one-out
diagnostics. The aim is to move from candidate-local signals toward a
truth-free predictor of which output genes actually need bridge patches.

## Implementation

Added `bench/summarize_patch_leave_one_out_genes.py`.

Inputs:

```
--leave-one-out PATH
--gene-summary PATH
--out PATH
```

The output contains per-gene counts of:

- selected patch records
- primary / secondary / any essential patches
- max/min candidate support
- max/min aggregate flank side support
- max same-read both-flank support
- rescue-dependent patch count
- joined gene-summary fields such as input record count and selected lengths

## Result

The Cycle842 leave-one-out feature tables were summarized by output gene.

| cycle | dataset | output gene | patches | essential patches | max support | min side flank | input records | selected lengths |
|---:|---|---|---:|---:|---:|---:|---:|---|
| 843 | seed773 | MinTx_c0_g1 | 2 | 0 | 40 | 20 | 6 | 48:2 |
| 843 | seed773 | MinTx_c0_g2 | 3 | 0 | 21 | 5 | 7 | 47:2,48:1 |
| 843 | seed773 | MinTx_c0_g3 | 2 | 1 | 17 | 6 | 7 | 48:2 |
| 843 | seed773 | MinTx_c0_g4 | 2 | 0 | 63 | 20 | 7 | 48:2 |
| 843 | seed773 | MinTx_c0_g5 | 3 | 0 | 93 | 21 | 7 | 47:1,48:2 |
| 843 | seed773 | MinTx_c0_g6 | 2 | 2 | 47 | 12 | 6 | 47:2 |
| 843 | seed773 | MinTx_c0_g7 | 2 | 2 | 83 | 7 | 7 | 47:1,48:1 |
| 843 | seed773 | MinTx_c0_g8 | 2 | 2 | 133 | 9 | 6 | 48:2 |
| 843 | seed7 | MinTx_c0_g1 | 2 | 0 | 58 | 15 | 7 | 47:1,48:1 |
| 843 | seed7 | MinTx_c0_g2 | 3 | 0 | 54 | 5 | 7 | 47:2,48:1 |
| 843 | seed7 | MinTx_c0_g3 | 2 | 0 | 43 | 3 | 7 | 47:1,48:1 |
| 843 | seed7 | MinTx_c0_g4 | 3 | 0 | 53 | 10 | 7 | 47:1,48:2 |
| 843 | seed7 | MinTx_c0_g5 | 2 | 0 | 24 | 6 | 7 | 48:2 |
| 843 | seed7 | MinTx_c0_g6 | 2 | 0 | 115 | 17 | 7 | 47:1,48:1 |
| 843 | seed7 | MinTx_c0_g7 | 2 | 2 | 58 | 19 | 6 | 47:2 |
| 843 | seed7 | MinTx_c0_g8 | 3 | 1 | 130 | 3 | 6 | 47:2,48:1 |

## Interpretation

Gene-level grouping is more informative than candidate-local thresholds, but
still not enough as a standalone rule. For seed7, essential patches concentrate
in genes with six input records, but seed773 has essential patches in both six-
and seven-record genes. Support and flank strength also overlap between
essential and non-essential genes.

The next step should bring in a more structural truth-free feature: baseline
output-gene coverage-hit deficit or component-path terminal gap evidence before
patching. The leave-one-out upper bound suggests many genes do not need bridge
patches at all, so predicting patch-needed genes is the right pressure point.

## Verification

```
python3 -m unittest bench.test_summarize_patch_leave_one_out_genes bench.test_evaluate_patch_leave_one_out bench.test_materialize_read_bridge_patches bench.test_materialize_truth_bridge_patches bench.test_probe_strict95_bridge_read_support bench.test_summarize_coverage_hit_stitch_targets bench.test_evaluate_gene_isoform_calls bench.test_build_multi_hit_gene_isoform_leaderboard bench.test_materialize_group_local_overlap_stitches bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/summarize_patch_leave_one_out_genes.py bench/evaluate_patch_leave_one_out.py bench/materialize_read_bridge_patches.py bench/materialize_truth_bridge_patches.py bench/probe_strict95_bridge_read_support.py bench/summarize_coverage_hit_stitch_targets.py bench/evaluate_gene_isoform_calls.py bench/build_multi_hit_gene_isoform_leaderboard.py bench/materialize_group_local_overlap_stitches.py bench/summarize_tool_leaderboard.py bench/compare.py
python3 bench/summarize_patch_leave_one_out_genes.py --leave-one-out work/cycle842_leave_one_out_features/seed773.leave_one_out.features.tsv --gene-summary work/cycle840_marginal_novel_bridge/seed773.marginal0.gene_summary.tsv --out work/cycle843_gene_level_bridge_need/seed773.gene_leave_one_out.tsv
python3 bench/summarize_patch_leave_one_out_genes.py --leave-one-out work/cycle842_leave_one_out_features/seed7.leave_one_out.features.tsv --gene-summary work/cycle840_marginal_novel_bridge/seed7.marginal0.gene_summary.tsv --out work/cycle843_gene_level_bridge_need/seed7.gene_leave_one_out.tsv
```
