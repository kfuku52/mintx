# Cycle817 multi-hit gene/isoform leaderboard builder

Cycle817 adds a reusable manifest-driven runner for the gene/isoform
leaderboard:

```bash
python3 bench/build_multi_hit_gene_isoform_leaderboard.py \
  --manifest work/cycle817_multi_hit_leaderboard_builder/manifest.tsv \
  --outdir work/cycle817_multi_hit_leaderboard_builder/eval \
  --summary-out work/cycle817_multi_hit_leaderboard_builder/cycle817_two_seed_summary.tsv \
  --leaderboard-out work/cycle817_multi_hit_leaderboard_builder/cycle817_two_seed_multi_hit_leaderboard.tsv \
  -k 25
```

The manifest columns are `dataset`, `tool`, `truth`, `assembly`, and optional
`summary` / `id_parser`. Each row runs
`bench/evaluate_gene_isoform_calls.py`, prefixes the output metrics with
`eval_gene_isoform_`, merges matching timing/RAM/assembly columns from the
optional summary TSV, and then calls `bench/summarize_tool_leaderboard.py`.

This fixes a reproducibility gap from Cycle816: the two-seed multi-hit
leaderboard is now produced by one command rather than an ad hoc aggregation
snippet. It also makes larger shared-exon panels easier to add because truth and
assembly paths are explicit instead of inferred from historical compare outputs.

## Cycle-numbered comparison

Quality metric:
`eval_gene_isoform_multi_hit_multi_isoform_gene_complete_call_recall`.

| cycle | tool | groups | multi-hit complete multi-iso | multi-hit purity | multi-hit merge | multi-hit split | multi-hit tx recall | best-hit complete multi-iso | full+contained | chimeric | seconds | peak RSS |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 817 | mintx_isoform_clean | 2 | 1.000 | 1.000 | 0.000 | 0.000 | 1.000 | 0.688 | 1.000 | 0.000 | 0.106 | 10,848,256 |
| 817 | trinity | 2 | 1.000 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 0.000 | 44.862 | 659,087,360 |
| 817 | translig | 2 | 0.875 | 1.000 | 0.000 | 0.000 | 0.958 | 0.688 | 0.896 | 0.022 | 0.769 | 30,949,376 |
| 817 | rnaspades | 2 | 0.000 | 1.000 | 0.000 | 0.688 | 0.667 | 0.000 | 0.542 | 0.033 | 1.499 | 81,264,640 |
| 817 | rnabloom | 2 | 0.000 | 0.167 | 0.833 | 0.562 | 1.000 | 0.000 | 0.875 | 0.043 | 5.378 | 887,169,024 |

## Interpretation

On the two existing shared-isoform stress seeds, `mintx_isoform_clean` remains
competitive with Trinity under the multi-hit isoform evidence metric while
keeping much lower runtime and RAM. The same result also shows the remaining
weakness: under best-hit-only evaluation Trinity still calls every multi-isoform
gene completely, while MinTx averages `0.688`. That points to a real output
structure/evidence assignment gap rather than a speed/RAM issue.

The attempted large192 reuse check found that historical large compare summaries
preserve assemblies and resource metrics, but not enough truth-path metadata to
build a gene/isoform leaderboard automatically. The new manifest format is the
intended bridge for the next broad validation cycle.

## Verification

```bash
python3 -m unittest \
  bench.test_build_multi_hit_gene_isoform_leaderboard \
  bench.test_evaluate_gene_isoform_calls \
  bench.test_summarize_tool_leaderboard \
  bench.test_compare_mintx_profiles

python3 -m py_compile \
  bench/build_multi_hit_gene_isoform_leaderboard.py \
  bench/evaluate_gene_isoform_calls.py \
  bench/summarize_tool_leaderboard.py \
  bench/compare.py
```
