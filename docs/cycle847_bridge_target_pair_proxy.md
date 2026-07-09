# Cycle847 bridge-target pair-rule proxy

Cycle847 extends the Cycle846 bridge-target proxy diagnostic with pairwise
two-condition AND rules:

```bash
bench/summarize_bridge_target_proxy.py --pair-rules-out ...
```

The goal was to test whether combining assembly-visible structure with
read-candidate evidence can reproduce the Cycle845 coverage-deficit target
genes better than a single threshold.

## Result

Per-seed pair rules can perfectly separate the target genes, but cross-seed
pair rules still do not beat the best Cycle846 single rule.

| cycle | dataset scope | rule type | best rule | selected | targets selected | all targets | precision | recall | F1 |
|---:|---|---|---|---:|---:|---:|---:|---:|---:|
| 846 | combined seed773+seed7 | single | `max_record_bases <= 266` | 5 | 5 | 6 | 1.000 | 0.833 | 0.909 |
| 847 | seed773 | pair AND | `candidate_records <= 2 AND min_candidate_flank_min_side <= 12` | 4 | 4 | 4 | 1.000 | 1.000 | 1.000 |
| 847 | seed7 | pair AND | `candidate_len47 >= 2 AND max_candidate_both_flank >= 5` | 2 | 2 | 2 | 1.000 | 1.000 | 1.000 |
| 847 | combined seed773+seed7 | pair AND | `max_record_bases <= 266 AND candidate_records <= 3` | 5 | 5 | 6 | 1.000 | 0.833 | 0.909 |

The best combined pair rules mostly reduce to the same `max_record_bases <= 266`
structural proxy. Candidate features did not rescue the one missed target gene
(`seed773:MinTx_c0_g3`) without adding false positives.

## Interpretation

Cycle847 is a useful stopping point for simple threshold gates:

- Cycle845 coverage-deficit gating is still the strongest target selector.
- Cycle846/847 assembly and candidate proxies contain signal, but simple
  single-threshold or pair-threshold rules are not enough to replace it.
- Pairwise candidate evidence separates individual seeds but does not generalize
  across the two-seed panel.

This suggests the next native approximation should be score/rank based rather
than hard-threshold based. A plausible next step is to compute a bridge-need
score per output gene from:

1. compact/short record structure;
2. number and strength of read bridge candidates;
3. flank/mate support balance;
4. candidate diversity or marginal novel signal.

Then select the top-scoring genes under a small budget instead of requiring a
single universal threshold.

## Commands

```bash
python3 -m unittest bench.test_summarize_bridge_target_proxy
python3 -m py_compile bench/summarize_bridge_target_proxy.py

python3 bench/summarize_bridge_target_proxy.py \
  --assembly work/cycle814_mintx_isoform_clean_compare/mintx_isoform_clean.fa \
  --labels work/cycle844_bridge_need_features/seed773.baseline_bridge_need_features.tsv \
  --candidates work/cycle840_marginal_novel_bridge/seed773.marginal0.candidates.tsv \
  --out work/cycle847_bridge_target_pair_proxy/seed773.proxy_features.tsv \
  --rules-out work/cycle847_bridge_target_pair_proxy/seed773.proxy_rules.tsv \
  --pair-rules-out work/cycle847_bridge_target_pair_proxy/seed773.proxy_pair_rules.tsv

python3 bench/summarize_bridge_target_proxy.py \
  --assembly work/cycle816_seed7_mintx_isoform_clean/mintx_isoform_clean.fa \
  --labels work/cycle844_bridge_need_features/seed7.baseline_bridge_need_features.tsv \
  --candidates work/cycle840_marginal_novel_bridge/seed7.marginal0.candidates.tsv \
  --out work/cycle847_bridge_target_pair_proxy/seed7.proxy_features.tsv \
  --rules-out work/cycle847_bridge_target_pair_proxy/seed7.proxy_rules.tsv \
  --pair-rules-out work/cycle847_bridge_target_pair_proxy/seed7.proxy_pair_rules.tsv
```
