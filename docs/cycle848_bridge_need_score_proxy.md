# Cycle848 bridge-need score proxy

Cycle848 adds score/ranking diagnostics to
`bench/summarize_bridge_target_proxy.py`:

```bash
--ranking-out
--ranking-summary-out
```

The intent is to move beyond hard thresholds. Cycle847 showed that single and
pairwise threshold rules do not generalize well enough to replace the Cycle845
coverage-deficit gate. Cycle848 tests whether a small top-k budget over a
bridge-need score can recover the target genes more gracefully.

## Scoring Profiles

Three fixed, interpretable scores were added:

| score | intuition |
|---|---|
| `compact_short_candidate` | compact/short output-gene structure plus candidate diversity/support |
| `short_or_candidate_diverse` | short record structure plus candidate support span and 47 bp candidates |
| `bridge_need_score_v1` | compact structure, candidate support span, flank evidence, and low minimum candidate support |

All scores are percentile-normalized within the analyzed panel. This is a
diagnostic, not a native MinTx default.

## Per-seed Ranking Result

| cycle | dataset | best score | top_k | targets selected | all targets | precision | recall | F1 |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 848 | seed773 | `bridge_need_score_v1` | 5 | 4 | 4 | 0.800 | 1.000 | 0.889 |
| 848 | seed773 | `compact_short_candidate` | 3 | 3 | 4 | 1.000 | 0.750 | 0.857 |
| 848 | seed7 | `bridge_need_score_v1` | 3 | 2 | 2 | 0.667 | 1.000 | 0.800 |
| 848 | seed7 | `compact_short_candidate` | 1 | 1 | 2 | 1.000 | 0.500 | 0.667 |

Per-seed, a small budget can recover all targets, but with false positives:
seed773 needs top 5 for 4 target genes; seed7 needs top 3 for 2 target genes.

## Combined Ranking Result

| cycle | scope | score | top_k | targets selected | all targets | precision | recall | F1 |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 846 | combined | best single threshold `max_record_bases <= 266` | 5 | 5 | 6 | 1.000 | 0.833 | 0.909 |
| 848 | combined | `bridge_need_score_v1` | 6 | 5 | 6 | 0.833 | 0.833 | 0.833 |
| 848 | combined | `compact_short_candidate` | 9 | 6 | 6 | 0.667 | 1.000 | 0.800 |
| 848 | combined | `short_or_candidate_diverse` | 9 | 6 | 6 | 0.667 | 1.000 | 0.800 |

The ranking scores do not beat the best Cycle846 single threshold on the
combined two-seed panel. They can reach full recall, but only by selecting more
non-target genes than the Cycle845 truth-assisted gate.

## Interpretation

Cycle848 confirms that simple truth-free proxies are still weaker than the
Cycle845 coverage-deficit signal:

- hard thresholds: good precision, miss one target;
- pair thresholds: no cross-seed improvement;
- rank scores: can recover all targets, but require extra genes.

This suggests the missing native signal is not just output-gene shape or bridge
candidate presence. The next useful direction is to derive a read-coverage-like
deficit proxy directly from reads and output records, for example:

1. assign reads or read k-mers to each output gene;
2. detect high-support read sequence not covered by that gene's current records;
3. score bridge candidates by how much they reduce that uncovered read support;
4. use that as the native analogue of Cycle845 coverage-hit deficit.

That is closer to Trinity/Butterfly-style path support than more thresholding
over record lengths.

## Commands

```bash
python3 -m unittest bench.test_summarize_bridge_target_proxy
python3 -m py_compile bench/summarize_bridge_target_proxy.py

mkdir -p work/cycle848_bridge_need_score_proxy

python3 bench/summarize_bridge_target_proxy.py \
  --assembly work/cycle814_mintx_isoform_clean_compare/mintx_isoform_clean.fa \
  --labels work/cycle844_bridge_need_features/seed773.baseline_bridge_need_features.tsv \
  --candidates work/cycle840_marginal_novel_bridge/seed773.marginal0.candidates.tsv \
  --out work/cycle848_bridge_need_score_proxy/seed773.proxy_features.tsv \
  --rules-out work/cycle848_bridge_need_score_proxy/seed773.proxy_rules.tsv \
  --pair-rules-out work/cycle848_bridge_need_score_proxy/seed773.proxy_pair_rules.tsv \
  --ranking-out work/cycle848_bridge_need_score_proxy/seed773.proxy_ranking.tsv \
  --ranking-summary-out work/cycle848_bridge_need_score_proxy/seed773.proxy_ranking_summary.tsv

python3 bench/summarize_bridge_target_proxy.py \
  --assembly work/cycle816_seed7_mintx_isoform_clean/mintx_isoform_clean.fa \
  --labels work/cycle844_bridge_need_features/seed7.baseline_bridge_need_features.tsv \
  --candidates work/cycle840_marginal_novel_bridge/seed7.marginal0.candidates.tsv \
  --out work/cycle848_bridge_need_score_proxy/seed7.proxy_features.tsv \
  --rules-out work/cycle848_bridge_need_score_proxy/seed7.proxy_rules.tsv \
  --pair-rules-out work/cycle848_bridge_need_score_proxy/seed7.proxy_pair_rules.tsv \
  --ranking-out work/cycle848_bridge_need_score_proxy/seed7.proxy_ranking.tsv \
  --ranking-summary-out work/cycle848_bridge_need_score_proxy/seed7.proxy_ranking_summary.tsv
```
