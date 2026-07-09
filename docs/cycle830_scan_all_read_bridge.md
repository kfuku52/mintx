# Cycle830 truth-free all-gene read bridge scan

Cycle830 removed the truth-derived target TSV dependency from the read bridge
patch prototype. `bench/materialize_read_bridge_patches.py` can now scan every
MinTx output gene directly from the assembly plus reads:

```
--scan-all-output-genes
```

This is still a benchmark/prototype path rather than MinTx default behavior,
but it is the first version of the bridge-patch idea that does not need
truth-derived target spans or target gene lists.

## Method

For each output gene, the scanner builds that gene's canonical k-mer set and
searches reads for short 47/48 bp windows that:

- are anchored by existing output-gene k-mers,
- contain many k-mers absent from the current output gene,
- pass minimum absolute and relative read support,
- are collapsed against already selected shifted/reverse-complement nearby
  candidates.

This follows the same broad principle as path-retaining transcript graph
assemblers: retain plausible alternative isoform-specific paths, but prune
near-duplicate path windows before emitting them.

## Settings

The best Cycle830 run used:

```
--scan-all-output-genes
--min-anchor-kmers 2
--min-support 3
--min-novel-kmers 20
--candidate-multiplier 3
--collapse-overlap-bases 25
--min-relative-support 0.05
```

## Patch summary

| cycle | dataset | profile | target mode | target rows | patch records | output records |
|---:|---|---|---|---:|---:|---:|
| 829 | seed773 | targeted read bridge guard | target TSV | 4 | 10 | 63 |
| 830 | seed773 | all-gene scan rel05 | scan all output genes | 8 | 19 | 72 |
| 829 | seed7 | targeted read bridge guard | target TSV | 2 | 5 | 59 |
| 830 | seed7 | all-gene scan rel05 | scan all output genes | 8 | 19 | 73 |

## Performance

Quality metric:
`eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall`
with `--coverage-hit-min-transcript-kmer-fraction 0.95`.

| cycle | dataset | profile | strict95 complete call recall | mean best isoform fraction | mean supported transcript fraction | called transcript recall | overcall rate | group purity | merge rate |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|
| 817 | seed773 | mintx_isoform_clean baseline | 0.500 | 0.708 | 0.9707 | 0.9167 | 0.5000 | 1.000 | 0.000 |
| 829 | seed773 | targeted read bridge guard | 1.000 | 1.000 | 0.9791 | 0.9167 | 0.6818 | 1.000 | 0.000 |
| 830 | seed773 | all-gene scan rel05 | 1.000 | 1.000 | 0.9957 | 1.0000 | 0.6667 | 1.000 | 0.000 |
| 817 | seed7 | mintx_isoform_clean baseline | 0.750 | 0.875 | 0.9653 | 0.8750 | 0.6667 | 1.000 | 0.000 |
| 829 | seed7 | targeted read bridge guard | 1.000 | 1.000 | 0.9708 | 0.8750 | 0.7143 | 1.000 | 0.000 |
| 830 | seed7 | all-gene scan rel05 | 1.000 | 1.000 | 0.9956 | 1.0000 | 0.6667 | 1.000 | 0.000 |

The all-gene scan keeps the strict95 recovery from Cycle829 and also raises
standard called transcript recall to 1.0 on both seeds without increasing the
gene-group merge rate.

## Interpretation

Cycle830 is a meaningful step toward a default MinTx implementation because
it no longer needs truth-derived target rows. The cost is extra output records:
the scanner emits 38 patch records across the two seeds versus 15 for the
truth-targeted Cycle829 harness. The next cycle should add a self-contained
target prioritizer so MinTx scans all genes for evidence, but only emits
patches for output genes that have a near-complete isoform deficit signal.

## Verification

```
python3 -m unittest bench.test_materialize_read_bridge_patches bench.test_materialize_truth_bridge_patches bench.test_probe_strict95_bridge_read_support bench.test_summarize_coverage_hit_stitch_targets bench.test_evaluate_gene_isoform_calls bench.test_build_multi_hit_gene_isoform_leaderboard bench.test_materialize_group_local_overlap_stitches bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/materialize_read_bridge_patches.py bench/materialize_truth_bridge_patches.py bench/probe_strict95_bridge_read_support.py bench/summarize_coverage_hit_stitch_targets.py bench/evaluate_gene_isoform_calls.py bench/build_multi_hit_gene_isoform_leaderboard.py bench/materialize_group_local_overlap_stitches.py bench/summarize_tool_leaderboard.py bench/compare.py
python3 bench/build_multi_hit_gene_isoform_leaderboard.py --manifest work/cycle830_scan_all_read_bridge/manifest_rel05.tsv --outdir work/cycle830_scan_all_read_bridge/eval_rel05 --summary-out work/cycle830_scan_all_read_bridge/cycle830_rel05_summary.tsv --leaderboard-out work/cycle830_scan_all_read_bridge/cycle830_rel05_leaderboard.tsv --quality-metric eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
```
