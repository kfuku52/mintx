# Cycle818 coverage-hit gene/isoform metrics

Cycle818 adds output-gene union coverage metrics to
`bench/evaluate_gene_isoform_calls.py`.

The previous best-hit metric assigns each output record to exactly one truth
transcript. That works well for Trinity-like full-transcript records, but it
under-counts MinTx component-path output when one gene group contains multiple
short records that collectively cover an isoform. The new `coverage_hit_*`
metrics ask whether the union of all records in an output gene group covers each
truth transcript by k-mer fraction.

New default threshold:

```text
--coverage-hit-min-transcript-kmer-fraction 0.90
```

New metrics include:

- `coverage_hit_called_truth_gene_recall`
- `coverage_hit_called_truth_transcript_recall`
- `coverage_hit_output_gene_group_purity`
- `coverage_hit_output_gene_group_merge_rate`
- `coverage_hit_truth_gene_split_rate`
- `coverage_hit_multi_isoform_gene_complete_call_recall`
- `coverage_hit_multi_isoform_gene_mean_best_isoform_fraction`
- `coverage_hit_mean_supported_transcript_fraction`

`bench/summarize_tool_leaderboard.py` now includes these metrics by default, and
`bench/build_multi_hit_gene_isoform_leaderboard.py` forwards the new threshold.

## Cycle-numbered comparison

Primary rank:
`eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall`.

| cycle | tool | groups | coverage-hit complete multi-iso | rank | coverage purity | coverage merge | coverage split | coverage tx recall | mean supported tx fraction | multi-hit complete | best-hit complete | full+contained | chimeric | seconds | peak RSS |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 818 | mintx_isoform_clean | 2 | 1.000 | 1 | 1.000 | 0.000 | 0.000 | 1.000 | 0.963 | 1.000 | 0.688 | 1.000 | 0.000 | 0.106 | 10,848,256 |
| 818 | translig | 2 | 1.000 | 1 | 1.000 | 0.000 | 0.000 | 1.000 | 0.996 | 0.875 | 0.688 | 0.896 | 0.022 | 0.769 | 30,949,376 |
| 818 | trinity | 2 | 1.000 | 1 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 | 44.862 | 659,087,360 |
| 818 | rnaspades | 2 | 0.688 | 4 | 0.967 | 0.000 | 0.625 | 0.854 | 0.975 | 0.000 | 0.000 | 0.542 | 0.033 | 1.499 | 81,264,640 |
| 818 | rnabloom | 2 | 0.000 | 5 | 0.167 | 0.667 | 0.500 | 1.000 | 0.464 | 0.000 | 0.000 | 0.875 | 0.043 | 5.378 | 887,169,024 |

## Interpretation

Under coverage-hit gene/isoform evaluation, `mintx_isoform_clean` matches
Trinity and TransLiG on complete multi-isoform gene calls across the two current
shared-isoform stress seeds. MinTx also keeps the best runtime and RAM profile
in this table, and unlike TransLiG it keeps `full+contained = 1.0` and chimeric
rate `0.0`.

This does not erase the best-hit gap: Trinity still emits full transcript-like
records and scores `1.0` under the older best-hit complete metric, while MinTx
scores `0.688`. The more precise statement after Cycle818 is that MinTx has the
gene-group coverage evidence needed for SOTA-like classification on this panel,
but the sequence-level output is still more fragmented than Trinity's.

## Verification

```bash
python3 -m unittest \
  bench.test_evaluate_gene_isoform_calls \
  bench.test_summarize_tool_leaderboard \
  bench.test_build_multi_hit_gene_isoform_leaderboard \
  bench.test_compare_mintx_profiles

python3 -m py_compile \
  bench/evaluate_gene_isoform_calls.py \
  bench/summarize_tool_leaderboard.py \
  bench/build_multi_hit_gene_isoform_leaderboard.py \
  bench/compare.py

python3 bench/build_multi_hit_gene_isoform_leaderboard.py \
  --manifest work/cycle818_coverage_hit_gene_isoform/manifest.tsv \
  --outdir work/cycle818_coverage_hit_gene_isoform/eval \
  --summary-out work/cycle818_coverage_hit_gene_isoform/cycle818_two_seed_summary.tsv \
  --leaderboard-out work/cycle818_coverage_hit_gene_isoform/cycle818_two_seed_coverage_hit_leaderboard.tsv \
  --quality-metric eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall \
  -k 25 \
  --coverage-hit-min-transcript-kmer-fraction 0.90
```
