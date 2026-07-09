# Cycle841 patch leave-one-out structural contribution

Cycle841 added a truth-assisted leave-one-out diagnostic for read-bridge
patches. The goal is to move beyond k-mer novelty and measure whether each
patch actually contributes to the gene/isoform call metrics.

## Implementation

Added `bench/evaluate_patch_leave_one_out.py`.

For every `read_bridge_patch=1` record, it:

1. evaluates the full assembly with `bench/evaluate_gene_isoform_calls.py`;
2. removes one patch record;
3. reevaluates the assembly;
4. writes metric deltas and essential flags.

Primary metric:

```
coverage_hit_multi_isoform_gene_complete_call_recall
```

Secondary metric:

```
coverage_hit_called_truth_transcript_recall
```

## Result

The Cycle840 `marginal0` assemblies were evaluated.

| cycle | dataset | patch records | leave-one-out essential primary | leave-one-out essential secondary |
|---:|---|---:|---:|---:|
| 841 | seed773 | 18 | 7 | 7 |
| 841 | seed7 | 19 | 3 | 3 |

As a truth-assisted upper bound, keeping only patches essential by either
primary or secondary leave-one-out flag still preserved the major metrics:

| cycle | dataset | kept patches | assembly records | strict95 complete call recall | called transcript recall |
|---:|---|---:|---:|---:|---:|
| 841 | seed773 | 7 | 60 | 1.000 | 1.000 |
| 841 | seed7 | 3 | 57 | 1.000 | 1.000 |

## Interpretation

This is a strong diagnostic result. The current truth-free filters reduce the
read-bridge set to 18-19 patches, but the truth-assisted structural upper bound
suggests only 7 and 3 patches are required for the current strict95 / called
transcript metrics on these two seeds.

Cycle840 showed that the extra patches are not low marginal k-mer contributors.
Cycle841 shows many are low structural contributors. The next useful direction
is to approximate leave-one-out essentiality without truth, for example by
building a read/path-supported transcript-call contribution score per patch.

## Verification

```
python3 -m unittest bench.test_evaluate_patch_leave_one_out bench.test_materialize_read_bridge_patches bench.test_materialize_truth_bridge_patches bench.test_probe_strict95_bridge_read_support bench.test_summarize_coverage_hit_stitch_targets bench.test_evaluate_gene_isoform_calls bench.test_build_multi_hit_gene_isoform_leaderboard bench.test_materialize_group_local_overlap_stitches bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/evaluate_patch_leave_one_out.py bench/materialize_read_bridge_patches.py bench/materialize_truth_bridge_patches.py bench/probe_strict95_bridge_read_support.py bench/summarize_coverage_hit_stitch_targets.py bench/evaluate_gene_isoform_calls.py bench/build_multi_hit_gene_isoform_leaderboard.py bench/materialize_group_local_overlap_stitches.py bench/summarize_tool_leaderboard.py bench/compare.py
python3 bench/evaluate_patch_leave_one_out.py --truth work/cycle775_gene_isoform_split_sota/data/isoform.transcripts.fa --assembly work/cycle840_marginal_novel_bridge/seed773.marginal0.fa --out work/cycle841_patch_leave_one_out/seed773.leave_one_out.tsv --workdir work/cycle841_patch_leave_one_out/seed773_eval --tool mintx -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
python3 bench/evaluate_patch_leave_one_out.py --truth work/cycle775_gene_isoform_split_sota/seed7_data/isoform.transcripts.fa --assembly work/cycle840_marginal_novel_bridge/seed7.marginal0.fa --out work/cycle841_patch_leave_one_out/seed7.leave_one_out.tsv --workdir work/cycle841_patch_leave_one_out/seed7_eval --tool mintx -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
```
