# Cycle821 group-local overlap stitch prototype

Cycle821 adds a truth-free exact-overlap materializer:

```bash
python3 bench/materialize_group_local_overlap_stitches.py \
  --assembly INPUT.fa \
  --out OUTPUT.fa \
  --summary-out SUMMARY.tsv \
  --min-overlap 25 \
  --max-overlap 80 \
  --max-path-records 4
```

The prototype only stitches records within the same parsed `MinTx_c*_g*` output
gene group. It materializes simple suffix/prefix exact-overlap paths and keeps
the original records. This mirrors a conservative Trinity/TransLiG-inspired
idea: use graph/path consistency inside an already pure gene-like group before
trying broader joins.

## Cycle-numbered comparison

Strict coverage-hit threshold: `0.95`.

| cycle | dataset | tool | records | stitched records | coverage-hit complete multi-iso | coverage tx recall | coverage merge |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 821 | seed773 | mintx_isoform_clean | 53 | 0 | 0.500 | 0.708 | 0.000 |
| 821 | seed773 | mintx_group_overlap_stitch | 84 | 31 | 0.500 | 0.708 | 0.000 |
| 821 | seed7 | mintx_isoform_clean | 54 | 0 | 0.750 | 0.875 | 0.000 |
| 821 | seed7 | mintx_group_overlap_stitch | 86 | 32 | 0.750 | 0.875 | 0.000 |

Aggregate:

| cycle | tool | groups | coverage-hit complete multi-iso | coverage tx recall | coverage merge |
| --- | --- | ---: | ---: | ---: | ---: |
| 821 | mintx_isoform_clean | 2 | 0.625 | 0.792 | 0.000 |
| 821 | mintx_group_overlap_stitch | 2 | 0.625 | 0.792 | 0.000 |

## Interpretation

The exact-overlap stitch prototype is safe on this panel, but it does not
improve strict95 coverage-hit performance. It added `31` and `32` group-local
stitched records, yet the coverage-hit complete multi-isoform score stayed
unchanged.

This suggests that the strict95 gap from Cycle820 is not primarily missing
junction k-mers between already overlapping fragments. The remaining gap is more
consistent with terminal missing sequence at the edges of isoform-specific
paths. The next implementation should therefore focus on group-local terminal
extension, not broader exact-overlap path materialization.

## Verification

```bash
python3 -m unittest \
  bench.test_materialize_group_local_overlap_stitches \
  bench.test_summarize_coverage_hit_stitch_targets \
  bench.test_evaluate_gene_isoform_calls \
  bench.test_build_multi_hit_gene_isoform_leaderboard \
  bench.test_summarize_tool_leaderboard \
  bench.test_compare_mintx_profiles

python3 -m py_compile \
  bench/materialize_group_local_overlap_stitches.py \
  bench/summarize_coverage_hit_stitch_targets.py \
  bench/evaluate_gene_isoform_calls.py \
  bench/build_multi_hit_gene_isoform_leaderboard.py \
  bench/summarize_tool_leaderboard.py \
  bench/compare.py
```
