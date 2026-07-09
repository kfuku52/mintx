# Cycle844 bridge-need structural features

Cycle844 adds a truth-free bridge-need diagnostic that joins baseline
coverage-hit gap structure with the Cycle843 leave-one-out patch necessity
labels.

The new script is:

```bash
bench/summarize_bridge_need_features.py
```

It reads:

- `*.gene_isoform.coverage_hit.tsv`
- Cycle843 `*.gene_leave_one_out.tsv`

and writes per-output-gene structural features plus rule summaries. The main
feature is whether an output gene has transcript coverage that is already near
the target threshold but still below it. This is a better pre-patch signal than
looking at patched coverage-hit output, because the patched assembly has already
closed the gap.

## Baseline bridge-need rule result

The rule below is truth-free at runtime:

```text
near_below_target_count > 0
```

with `near_fraction=0.90` and `target_fraction=0.95`.

| cycle | dataset | input assembly | selected genes | essential selected | all essential | precision | recall |
|---:|---|---|---:|---:|---:|---:|---:|
| 844 | seed773 | Cycle817 mintx_isoform_clean baseline | 4 | 4 | 4 | 1.000 | 1.000 |
| 844 | seed7 | Cycle817 mintx_isoform_clean baseline | 2 | 2 | 2 | 1.000 | 1.000 |

The selected genes were:

| cycle | dataset | selected genes |
|---:|---|---|
| 844 | seed773 | `MinTx_c0_g3`, `MinTx_c0_g6`, `MinTx_c0_g7`, `MinTx_c0_g8` |
| 844 | seed7 | `MinTx_c0_g7`, `MinTx_c0_g8` |

The same genes are also flagged by terminal, internal, and fragmented coverage
gap features in these two seeds. After patch application the near-gap signal
disappears, as expected, because Cycle840 marginal0 closes the relevant
coverage-hit gaps.

## Performance Context

| cycle | dataset | profile | records | coverage-hit transcript recall | coverage-hit multi-iso complete | coverage-hit merge rate | coverage-hit split rate |
|---:|---|---|---:|---:|---:|---:|---:|
| 817 | seed773 | mintx_isoform_clean baseline | 53 | 0.7083 | 0.5000 | 0.0000 | 0.0000 |
| 840 | seed773 | mintx_marginal0 patched | 71 | 1.0000 | 1.0000 | 0.0000 | 0.0000 |
| 817 | seed7 | mintx_isoform_clean baseline | 54 | 0.8750 | 0.7500 | 0.0000 | 0.0000 |
| 840 | seed7 | mintx_marginal0 patched | 73 | 1.0000 | 1.0000 | 0.0000 | 0.0000 |

## Interpretation

Cycle843 showed that candidate-local support features alone did not separate
essential from non-essential patches. Cycle844 shows that the missing signal is
mostly at the output-gene structural level before patching: output genes with a
near-threshold coverage-hit deficit are exactly the genes where read-bridge
patches are essential in these two seeds.

This points to a cleaner next implementation path:

1. compute baseline output-gene coverage-gap deficits before bridge promotion;
2. prioritize or enable read-bridge patches only for deficit genes;
3. keep existing flank/mate support gates for candidate-level safety.

This should preserve the Cycle840 recall gain while reducing unnecessary patch
records on genes that already have complete coverage-hit support.

## Commands

```bash
python3 -m unittest \
  bench.test_summarize_bridge_need_features \
  bench.test_summarize_patch_leave_one_out_genes \
  bench.test_evaluate_gene_isoform_calls

python3 -m py_compile \
  bench/summarize_bridge_need_features.py \
  bench/summarize_patch_leave_one_out_genes.py \
  bench/evaluate_gene_isoform_calls.py

mkdir -p work/cycle844_bridge_need_features

python3 bench/summarize_bridge_need_features.py \
  --coverage-hit work/cycle829_read_bridge_guard/eval/001_cycle817_seed773_mintx_isoform_clean.gene_isoform.coverage_hit.tsv \
  --gene-leave-one-out work/cycle843_gene_level_bridge_need/seed773.gene_leave_one_out.tsv \
  --out work/cycle844_bridge_need_features/seed773.baseline_bridge_need_features.tsv \
  --summary-out work/cycle844_bridge_need_features/seed773.baseline_bridge_need_feature_rules.tsv

python3 bench/summarize_bridge_need_features.py \
  --coverage-hit work/cycle829_read_bridge_guard/eval/005_cycle817_seed7_mintx_isoform_clean.gene_isoform.coverage_hit.tsv \
  --gene-leave-one-out work/cycle843_gene_level_bridge_need/seed7.gene_leave_one_out.tsv \
  --out work/cycle844_bridge_need_features/seed7.baseline_bridge_need_features.tsv \
  --summary-out work/cycle844_bridge_need_features/seed7.baseline_bridge_need_feature_rules.tsv
```
