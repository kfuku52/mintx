# Cycle846 bridge-target proxy diagnostics

Cycle846 adds a truth-free proxy diagnostic for the Cycle845 bridge-deficit
target gate.

Cycle845 used a strong but benchmark-side signal: baseline coverage-hit deficit
against truth. That is not available inside MinTx. Cycle846 asks whether
assembly-visible or candidate-visible features can reproduce the same target
genes well enough to become a native gate.

The new diagnostic is:

```bash
bench/summarize_bridge_target_proxy.py
```

It summarizes per-output-gene features from:

- baseline MinTx FASTA records;
- optional read-bridge candidate TSV;
- target labels from Cycle844/Cycle845 diagnostics.

It then sweeps single-feature threshold rules and reports precision, recall,
and F1.

## Per-seed Best Rules

| cycle | dataset | feature source | best rule | selected | targets selected | all targets | precision | recall | F1 |
|---:|---|---|---|---:|---:|---:|---:|---:|---:|
| 846 | seed773 | assembly-only | `min_record_bases <= 106` | 4 | 4 | 4 | 1.000 | 1.000 | 1.000 |
| 846 | seed773 | candidate-aware | `min_record_bases <= 106` | 4 | 4 | 4 | 1.000 | 1.000 | 1.000 |
| 846 | seed7 | assembly-only | `max_record_bases <= 226` | 2 | 2 | 2 | 1.000 | 1.000 | 1.000 |
| 846 | seed7 | candidate-aware | `max_record_bases <= 226` | 2 | 2 | 2 | 1.000 | 1.000 | 1.000 |

The per-seed results show that assembly-visible structure does contain signal.
However, the best threshold differs by seed, so per-seed perfect separation is
not enough to justify a default native gate.

## Cross-seed Best Rules

The same rule was swept over both seeds together.

| cycle | feature source | best rule | selected | targets selected | all targets | precision | recall | F1 |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 846 | assembly-only | `max_record_bases <= 266` | 5 | 5 | 6 | 1.000 | 0.833 | 0.909 |
| 846 | candidate-aware | `max_record_bases <= 266` | 5 | 5 | 6 | 1.000 | 0.833 | 0.909 |
| 846 | assembly-only | `min_record_bases <= 122` | 10 | 6 | 6 | 0.600 | 1.000 | 0.750 |
| 846 | candidate-aware | `min_record_bases <= 122` | 10 | 6 | 6 | 0.600 | 1.000 | 0.750 |

The highest-F1 cross-seed rule is conservative and misses one target gene:
`seed773:MinTx_c0_g3`. A high-recall rule exists, but it selects many extra
genes and would partially undo the Cycle845 record reduction.

## Interpretation

Cycle846 is a useful negative/guardrail result:

- assembly-visible record structure is enriched for Cycle845 bridge-needed
  genes;
- candidate features did not improve the cross-seed proxy in this small panel;
- a single native threshold is not strong enough yet to replace the Cycle845
  coverage-deficit target gate.

The next step should combine this proxy with a read-coverage proxy rather than
using length thresholds alone. A more Trinity/Butterfly-like native signal would
look for unresolved high-support read paths inside a compact output gene:

1. candidate support exists for a short missing segment;
2. the output gene has compact/short terminal record structure;
3. the candidate is anchored on both sides or rescued by mate support;
4. bridge promotion is limited to genes satisfying both structural and read
   evidence.

## Commands

```bash
python3 -m unittest bench.test_summarize_bridge_target_proxy
python3 -m py_compile bench/summarize_bridge_target_proxy.py

mkdir -p work/cycle846_bridge_target_proxy

python3 bench/summarize_bridge_target_proxy.py \
  --assembly work/cycle814_mintx_isoform_clean_compare/mintx_isoform_clean.fa \
  --labels work/cycle844_bridge_need_features/seed773.baseline_bridge_need_features.tsv \
  --candidates work/cycle840_marginal_novel_bridge/seed773.marginal0.candidates.tsv \
  --out work/cycle846_bridge_target_proxy/seed773.proxy_features.tsv \
  --rules-out work/cycle846_bridge_target_proxy/seed773.proxy_rules.tsv

python3 bench/summarize_bridge_target_proxy.py \
  --assembly work/cycle816_seed7_mintx_isoform_clean/mintx_isoform_clean.fa \
  --labels work/cycle844_bridge_need_features/seed7.baseline_bridge_need_features.tsv \
  --candidates work/cycle840_marginal_novel_bridge/seed7.marginal0.candidates.tsv \
  --out work/cycle846_bridge_target_proxy/seed7.proxy_features.tsv \
  --rules-out work/cycle846_bridge_target_proxy/seed7.proxy_rules.tsv

python3 bench/summarize_bridge_target_proxy.py \
  --assembly work/cycle814_mintx_isoform_clean_compare/mintx_isoform_clean.fa \
  --labels work/cycle844_bridge_need_features/seed773.baseline_bridge_need_features.tsv \
  --out work/cycle846_bridge_target_proxy/seed773.assembly_only_proxy_features.tsv \
  --rules-out work/cycle846_bridge_target_proxy/seed773.assembly_only_proxy_rules.tsv

python3 bench/summarize_bridge_target_proxy.py \
  --assembly work/cycle816_seed7_mintx_isoform_clean/mintx_isoform_clean.fa \
  --labels work/cycle844_bridge_need_features/seed7.baseline_bridge_need_features.tsv \
  --out work/cycle846_bridge_target_proxy/seed7.assembly_only_proxy_features.tsv \
  --rules-out work/cycle846_bridge_target_proxy/seed7.assembly_only_proxy_rules.tsv
```
