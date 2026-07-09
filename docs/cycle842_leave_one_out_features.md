# Cycle842 leave-one-out feature enrichment

Cycle842 enriched the Cycle841 leave-one-out diagnostic with truth-free
candidate features. The goal was to see whether bridge-patch essentiality can
be approximated from support, flank, mate, and novelty signals.

## Implementation

`bench/evaluate_patch_leave_one_out.py` now accepts:

```
--candidate-tsv PATH
```

When provided, each leave-one-out row includes:

- `gene_patch_ordinal`
- `gene_patch_count`
- `patch_bases`
- `candidate_support`
- `candidate_pair_mate_anchor_support`
- `candidate_window_both_flank_support`
- `candidate_window_flank_min_side_support`
- `candidate_marginal_novel_kmers`
- `candidate_flank_side_support_rescued`

## Result

The Cycle840 assemblies were rerun with candidate feature joins.

| cycle | dataset | patches | essential patches |
|---:|---|---:|---:|
| 842 | seed773 | 18 | 7 |
| 842 | seed7 | 19 | 3 |

Essential patches by output gene:

| cycle | dataset | output gene | essential patches |
|---:|---|---|---:|
| 842 | seed773 | MinTx_c0_g3 | 1 |
| 842 | seed773 | MinTx_c0_g6 | 2 |
| 842 | seed773 | MinTx_c0_g7 | 2 |
| 842 | seed773 | MinTx_c0_g8 | 2 |
| 842 | seed7 | MinTx_c0_g7 | 2 |
| 842 | seed7 | MinTx_c0_g8 | 1 |

Feature means did not cleanly separate essential from non-essential patches.

| cycle | dataset | class | n | mean support | mean min-side flank | mean both-flank | mean marginal novel |
|---:|---|---|---:|---:|---:|---:|---:|
| 842 | seed773 | essential | 7 | 47.857 | 20.571 | 2.714 | 23.571 |
| 842 | seed773 | non-essential | 11 | 39.364 | 19.182 | 2.545 | 23.545 |
| 842 | seed7 | essential | 3 | 35.667 | 14.000 | 2.000 | 23.333 |
| 842 | seed7 | non-essential | 16 | 41.562 | 19.812 | 2.812 | 23.250 |

## Interpretation

Simple per-candidate support, flank, mate, or marginal-kmer thresholds do not
explain leave-one-out essentiality. The signal appears more gene/path-level
than candidate-local: some output genes need two bridge patches, many need
none, and candidate-local support can be high in both essential and
non-essential classes.

The next cycle should build a gene-level truth-free predictor: identify output
genes that actually need bridge patches before selecting per-gene candidates.
Possible inputs are baseline gene coverage-hit deficits, number of missing
isoform calls inferred from component-path structure, or read-supported
terminal gap counts.

## Verification

```
python3 -m unittest bench.test_evaluate_patch_leave_one_out bench.test_materialize_read_bridge_patches bench.test_materialize_truth_bridge_patches bench.test_probe_strict95_bridge_read_support bench.test_summarize_coverage_hit_stitch_targets bench.test_evaluate_gene_isoform_calls bench.test_build_multi_hit_gene_isoform_leaderboard bench.test_materialize_group_local_overlap_stitches bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/evaluate_patch_leave_one_out.py bench/materialize_read_bridge_patches.py bench/materialize_truth_bridge_patches.py bench/probe_strict95_bridge_read_support.py bench/summarize_coverage_hit_stitch_targets.py bench/evaluate_gene_isoform_calls.py bench/build_multi_hit_gene_isoform_leaderboard.py bench/materialize_group_local_overlap_stitches.py bench/summarize_tool_leaderboard.py bench/compare.py
python3 bench/evaluate_patch_leave_one_out.py --truth work/cycle775_gene_isoform_split_sota/data/isoform.transcripts.fa --assembly work/cycle840_marginal_novel_bridge/seed773.marginal0.fa --candidate-tsv work/cycle840_marginal_novel_bridge/seed773.marginal0.candidates.tsv --out work/cycle842_leave_one_out_features/seed773.leave_one_out.features.tsv --workdir work/cycle842_leave_one_out_features/seed773_eval2 --tool mintx -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
python3 bench/evaluate_patch_leave_one_out.py --truth work/cycle775_gene_isoform_split_sota/seed7_data/isoform.transcripts.fa --assembly work/cycle840_marginal_novel_bridge/seed7.marginal0.fa --candidate-tsv work/cycle840_marginal_novel_bridge/seed7.marginal0.candidates.tsv --out work/cycle842_leave_one_out_features/seed7.leave_one_out.features.tsv --workdir work/cycle842_leave_one_out_features/seed7_eval2 --tool mintx -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
```
