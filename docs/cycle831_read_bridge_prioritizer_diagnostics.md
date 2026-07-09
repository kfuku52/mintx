# Cycle831 read bridge prioritizer diagnostics

Cycle831 tested whether the Cycle830 truth-free all-gene read bridge scan can
be reduced with simple per-gene caps, and added per-output-gene candidate
summary output for the next prioritizer cycle.

## Implementation

`bench/materialize_read_bridge_patches.py` now accepts:

```
--gene-summary-out PATH
```

The TSV reports per output gene:

- input record count and min/max record length,
- selected candidate count,
- selected candidate counts by patch length,
- min/max support,
- min/max novel k-mers,
- min/max anchor k-mers.

This is intended as a truth-free diagnostic surface for deciding which output
genes should receive bridge patches in MinTx proper.

## Cap experiments

Baseline Cycle830 settings:

```
--scan-all-output-genes
--min-anchor-kmers 2
--min-support 3
--min-novel-kmers 20
--candidate-multiplier 3
--collapse-overlap-bases 25
--min-relative-support 0.05
```

Cycle831 tried two simpler reductions:

- `rel05_cap2`: keep at most two candidates per output gene.
- `rel05_x1`: use `--candidate-multiplier 1`, effectively one candidate per
  requested patch length.

## Performance

Quality metric:
`eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall`
with `--coverage-hit-min-transcript-kmer-fraction 0.95`.

| cycle | dataset | profile | patch records | strict95 complete call recall | mean supported transcript fraction | called transcript recall | overcall rate |
|---:|---|---|---:|---:|---:|---:|---:|
| 817 | seed773 | mintx_isoform_clean baseline | 0 | 0.500 | 0.9707 | 0.9167 | 0.5000 |
| 830 | seed773 | scan all rel05 | 19 | 1.000 | 0.9957 | 1.0000 | 0.6667 |
| 831 | seed773 | scan all rel05 cap2 | 16 | 1.000 | 0.9926 | 1.0000 | 0.6667 |
| 831 | seed773 | scan all rel05 x1 | 16 | 1.000 | 0.9923 | 1.0000 | 0.6667 |
| 817 | seed7 | mintx_isoform_clean baseline | 0 | 0.750 | 0.9653 | 0.8750 | 0.6667 |
| 830 | seed7 | scan all rel05 | 19 | 1.000 | 0.9956 | 1.0000 | 0.6667 |
| 831 | seed7 | scan all rel05 cap2 | 16 | 1.000 | 0.9908 | 0.9583 | 0.6957 |
| 831 | seed7 | scan all rel05 x1 | 16 | 1.000 | 0.9907 | 0.9583 | 0.6957 |

The simple caps preserve strict95 complete-call recall, but they reduce the
standard called transcript recall on seed7. That makes them too aggressive for
the current SOTA direction.

## Gene Summary Snapshot

Cycle830 rel05 selected candidates:

| cycle | dataset | output gene | selected candidates | selected lengths | support range | novel k-mer range |
|---:|---|---|---:|---|---|---|
| 831 | seed773 | MinTx_c0_g1 | 3 | 48:3 | 3-40 | 24-24 |
| 831 | seed773 | MinTx_c0_g2 | 3 | 47:2,48:1 | 10-21 | 22-24 |
| 831 | seed773 | MinTx_c0_g3 | 2 | 48:2 | 11-17 | 23-24 |
| 831 | seed773 | MinTx_c0_g4 | 2 | 48:2 | 45-63 | 24-24 |
| 831 | seed773 | MinTx_c0_g5 | 3 | 47:1,48:2 | 42-93 | 23-24 |
| 831 | seed773 | MinTx_c0_g6 | 2 | 47:2 | 26-47 | 23-23 |
| 831 | seed773 | MinTx_c0_g7 | 2 | 48:2 | 14-83 | 23-24 |
| 831 | seed773 | MinTx_c0_g8 | 2 | 48:2 | 21-133 | 24-24 |
| 831 | seed7 | MinTx_c0_g1 | 2 | 47:1,48:1 | 30-58 | 23-24 |
| 831 | seed7 | MinTx_c0_g2 | 3 | 47:2,48:1 | 12-54 | 22-24 |
| 831 | seed7 | MinTx_c0_g3 | 2 | 47:1,48:1 | 10-43 | 23-24 |
| 831 | seed7 | MinTx_c0_g4 | 3 | 47:1,48:2 | 24-53 | 23-24 |
| 831 | seed7 | MinTx_c0_g5 | 2 | 48:2 | 14-24 | 24-24 |
| 831 | seed7 | MinTx_c0_g6 | 2 | 47:1,48:1 | 39-115 | 23-24 |
| 831 | seed7 | MinTx_c0_g7 | 2 | 47:2 | 39-58 | 23-23 |
| 831 | seed7 | MinTx_c0_g8 | 3 | 47:1,48:2 | 10-130 | 21-24 |

## Interpretation

The failed cap experiments are informative: the candidate signal that recovers
all called transcripts is not separable by a simple count cap, support
threshold, or fixed one-per-length rule. A better target prioritizer needs a
local explanation score, for example:

- whether a candidate closes a read-supported gap between existing same-gene
  records,
- whether it adds k-mers that are absent from all other output genes,
- whether multiple candidates in the same gene cover distinct novel k-mer
  families rather than shifted windows,
- whether the candidate is supported by both mate directions or paired-end
  context.

## Verification

```
python3 -m unittest bench.test_materialize_read_bridge_patches bench.test_materialize_truth_bridge_patches bench.test_probe_strict95_bridge_read_support bench.test_summarize_coverage_hit_stitch_targets bench.test_evaluate_gene_isoform_calls bench.test_build_multi_hit_gene_isoform_leaderboard bench.test_materialize_group_local_overlap_stitches bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/materialize_read_bridge_patches.py bench/materialize_truth_bridge_patches.py bench/probe_strict95_bridge_read_support.py bench/summarize_coverage_hit_stitch_targets.py bench/evaluate_gene_isoform_calls.py bench/build_multi_hit_gene_isoform_leaderboard.py bench/materialize_group_local_overlap_stitches.py bench/summarize_tool_leaderboard.py bench/compare.py
python3 bench/build_multi_hit_gene_isoform_leaderboard.py --manifest work/cycle830_scan_all_read_bridge/manifest_rel05_x1.tsv --outdir work/cycle830_scan_all_read_bridge/eval_rel05_x1 --summary-out work/cycle830_scan_all_read_bridge/cycle831_rel05_x1_summary.tsv --leaderboard-out work/cycle830_scan_all_read_bridge/cycle831_rel05_x1_leaderboard.tsv --quality-metric eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
```
