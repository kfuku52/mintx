# Cycle828 read-derived bridge patch prototype

Cycle828 replaced the Cycle827 truth-assisted bridge sequence with a
read-derived prototype. The target TSV is still used as a diagnostic harness
to identify output genes that need short internal bridge patches, but the
patch sequences are selected from reads, not from truth transcripts.

## Method

`bench/materialize_read_bridge_patches.py` appends `read_bridge_patch=1`
records to the target output gene. For each target gene it:

1. builds the current output-gene k-mer set,
2. scans reads that share at least two canonical k-mers with that gene,
3. counts 47/48 bp read windows that contain novel k-mers absent from the
   current gene,
4. ranks candidates by novel k-mer count first, then read support,
5. optionally over-emits nearby candidates with `--candidate-multiplier`.

The key lesson from this cycle is that support-first ranking is wrong for this
problem. It chooses high-support windows that are mostly already represented by
the assembly. Novelty-first ranking recovers the missing strict95 bridge
patches.

## Patch summary

Settings for the successful run:

```
--min-anchor-kmers 2
--min-support 2
--min-novel-kmers 20
--candidate-multiplier 3
```

| cycle | dataset | input records | patch records | output records | reads | skipped no candidates |
|---:|---|---:|---:|---:|---:|---:|
| 828 | seed773 | 53 | 21 | 74 | 12000 | 0 |
| 828 | seed7 | 54 | 9 | 63 | 12000 | 0 |

## Strict95 comparison

Quality metric:
`eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall`
with `--coverage-hit-min-transcript-kmer-fraction 0.95`.

| cycle | dataset | profile | strict95 complete call recall | mean best isoform fraction | mean supported transcript fraction | group purity | merge rate |
|---:|---|---|---:|---:|---:|---:|---:|
| 817 | seed773 | mintx_isoform_clean baseline | 0.500 | 0.708 | 0.9707 | 1.000 | 0.000 |
| 827 | seed773 | truth bridge patch upper bound | 1.000 | 1.000 | 0.9775 | 1.000 | 0.000 |
| 828 | seed773 | read bridge patch novelty-first | 1.000 | 1.000 | 0.9775 | 1.000 | 0.000 |
| 817 | seed7 | mintx_isoform_clean baseline | 0.750 | 0.875 | 0.9653 | 1.000 | 0.000 |
| 827 | seed7 | truth bridge patch upper bound | 1.000 | 1.000 | 0.9691 | 1.000 | 0.000 |
| 828 | seed7 | read bridge patch novelty-first | 1.000 | 1.000 | 0.9691 | 1.000 | 0.000 |

This reaches the Cycle827 upper bound on the two strict95 seeds without using
truth sequence for patch materialization.

## Caveat

The successful run over-emits candidates, including low-support high-novelty
windows. The benchmark purity and merge-rate checks stay clean here, but this
is not yet ready as a default assembler behavior. The next cycle should move
the idea toward MinTx proper with guards:

- require local graph/read-pair consistency around the target component,
- reject candidates that introduce cross-gene hits,
- collapse reverse-complement/shifted near-duplicates,
- prefer candidates that explain multiple missing k-mers for an existing
  near-complete isoform.

## Verification

```
python3 -m unittest bench.test_materialize_read_bridge_patches bench.test_materialize_truth_bridge_patches bench.test_probe_strict95_bridge_read_support bench.test_summarize_coverage_hit_stitch_targets bench.test_evaluate_gene_isoform_calls bench.test_build_multi_hit_gene_isoform_leaderboard bench.test_materialize_group_local_overlap_stitches bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/materialize_read_bridge_patches.py bench/materialize_truth_bridge_patches.py bench/probe_strict95_bridge_read_support.py bench/summarize_coverage_hit_stitch_targets.py bench/evaluate_gene_isoform_calls.py bench/build_multi_hit_gene_isoform_leaderboard.py bench/materialize_group_local_overlap_stitches.py bench/summarize_tool_leaderboard.py bench/compare.py
python3 bench/build_multi_hit_gene_isoform_leaderboard.py --manifest work/cycle828_read_bridge_patch/manifest_novel_first.tsv --outdir work/cycle828_read_bridge_patch/eval_novel_first --summary-out work/cycle828_read_bridge_patch/cycle828_novel_first_summary.tsv --leaderboard-out work/cycle828_read_bridge_patch/cycle828_novel_first_leaderboard.tsv --quality-metric eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
```
