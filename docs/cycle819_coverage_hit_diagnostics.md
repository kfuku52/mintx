# Cycle819 coverage-hit diagnostics

Cycle819 adds a per-output-gene diagnostic for the Cycle818 coverage-hit
gene/isoform metric.

New evaluator option:

```bash
--coverage-hit-diagnostics-out PATH
```

`bench/build_multi_hit_gene_isoform_leaderboard.py` now writes this file for
each manifest row as:

```text
*.gene_isoform.coverage_hit.tsv
```

The diagnostic reports, per output gene group:

- record IDs in the group
- supported truth transcripts and genes
- whether the group is pure or merged
- supported transcript fractions
- top transcript fractions below or above the threshold
- contributing records for each supported transcript

This is still a simulated-truth diagnostic, not a runtime MinTx decision rule.
Its purpose is to locate which groups already have isoform-level evidence and
which groups need more extension/stitching before they become robust full
transcript calls.

## Cycle-numbered comparison

Coverage threshold `0.90`; primary rank:
`eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall`.

| cycle | threshold | tool | groups | coverage-hit complete multi-iso | coverage purity | coverage merge | coverage split | coverage tx recall | full+contained | chimeric | seconds | peak RSS |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 819 | 0.90 | mintx_isoform_clean | 2 | 1.000 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 0.000 | 0.106 | 10,848,256 |
| 819 | 0.90 | translig | 2 | 1.000 | 1.000 | 0.000 | 0.000 | 1.000 | 0.896 | 0.022 | 0.769 | 30,949,376 |
| 819 | 0.90 | trinity | 2 | 1.000 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 0.000 | 44.862 | 659,087,360 |
| 819 | 0.90 | rnaspades | 2 | 0.688 | 0.967 | 0.000 | 0.625 | 0.854 | 0.542 | 0.033 | 1.499 | 81,264,640 |
| 819 | 0.90 | rnabloom | 2 | 0.000 | 0.167 | 0.667 | 0.500 | 1.000 | 0.875 | 0.043 | 5.378 | 887,169,024 |

## MinTx diagnostic summary

At threshold `0.90`, both MinTx seeds have 8 pure output gene groups, zero
coverage-hit merges, and every group supports exactly the 3 truth isoforms for
one truth gene:

| cycle | threshold | dataset | output gene groups | merged groups | groups with 3 supported isoforms | mean supported transcript fraction range |
| --- | ---: | --- | ---: | ---: | ---: | --- |
| 819 | 0.90 | seed773 | 8 | 0 | 8 | 0.959-0.969 |
| 819 | 0.90 | seed7 | 8 | 0 | 8 | 0.952-0.973 |

The stricter `0.95` threshold exposes the remaining weakness:

| cycle | threshold | tool | coverage-hit complete multi-iso | coverage tx recall | mean supported transcript fraction |
| --- | ---: | --- | ---: | ---: | ---: |
| 819 | 0.95 | trinity | 1.000 | 1.000 | 1.000 |
| 819 | 0.95 | translig | 1.000 | 1.000 | 0.996 |
| 819 | 0.95 | mintx_isoform_clean | 0.625 | 0.792 | 0.968 |

## Interpretation

The 0.90 coverage-hit result supports the current SOTA-like claim for
gene/isoform classification evidence on these two stress seeds: MinTx matches
Trinity and TransLiG while using much less time and memory. The 0.95 result
shows why this is not yet a finished assembler-level win. MinTx's grouped
fragments usually cover each isoform in the low-to-mid 90% range, while Trinity
and TransLiG emit records that cross the stricter threshold.

The next implementation target should use the new diagnostic files to identify
per-group terminal gaps and promote a truth-free stitch/extend pass that raises
the MinTx group-union coverage from roughly `0.95` to near-complete without
introducing coverage-hit merges.

## Verification

```bash
python3 -m unittest \
  bench.test_evaluate_gene_isoform_calls \
  bench.test_build_multi_hit_gene_isoform_leaderboard \
  bench.test_summarize_tool_leaderboard \
  bench.test_compare_mintx_profiles

python3 -m py_compile \
  bench/evaluate_gene_isoform_calls.py \
  bench/build_multi_hit_gene_isoform_leaderboard.py \
  bench/summarize_tool_leaderboard.py \
  bench/compare.py
```
