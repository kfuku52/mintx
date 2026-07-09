# Cycle851 pair ambiguity discount diagnostic

## Objective

Reduce false-positive record-pair bridge evidence from Cycle850. The main
failure mode was that a single read could support many record pairs inside the
same output gene, causing isoform-shared or repeat-like evidence to be counted
as strong bridge support for every pair.

## Implementation

Updated `bench/summarize_record_pair_read_bridges.py`.

New per-pair fields:

- `effective_support_reads`: each read contributes `1 / candidate_pair_count`
  instead of 1 when it supports multiple pairs in the same gene.
- `mean_read_pair_ambiguity`
- `max_read_pair_ambiguity`
- `effective_selected_pair`

New per-gene/ranking fields:

- `effective_selected_bridge_pairs`
- `max_pair_effective_support_reads`
- `max_pair_mean_read_pair_ambiguity`
- `effective_pair_bridge_score`

The script remains benchmark-only and does not change MinTx assembly output.

## Verification

```text
python3 -m unittest bench.test_summarize_record_pair_read_bridges
python3 -m py_compile bench/summarize_record_pair_read_bridges.py bench/test_summarize_record_pair_read_bridges.py
```

Both passed. The unit test now includes a multi-pair read case and verifies that
effective support is discounted.

## Cycle-numbered comparison

Best F1 rows on the bridge-need target panel:

| cycle | dataset | proxy / setting | selected genes | target genes selected / total | precision | recall | F1 |
|---:|---|---|---:|---:|---:|---:|---:|
| 846 | seed773+seed7 combined | max_record_bases <= 266 | 5 | 5 / 6 | 1.000 | 0.833 | 0.909 |
| 849 | seed773 | read_deficit_score top7 | 7 | 4 / 4 | 0.571 | 1.000 | 0.727 |
| 850 | seed773 | compact_pair_bridge_score top7 | 7 | 4 / 4 | 0.571 | 1.000 | 0.727 |
| 850 | seed7 | compact_pair_bridge_score top2, max_anchored_records=3 | 2 | 2 / 2 | 1.000 | 1.000 | 1.000 |
| 851 | seed773 | pair_bridge_score top6, max_anchored_records=3, min_pair_support=3 | 6 | 4 / 4 | 0.667 | 1.000 | 0.800 |
| 851 | seed7 | compact_pair_bridge_score top2, max_anchored_records=3, min_pair_support=3 | 2 | 2 / 2 | 1.000 | 1.000 | 1.000 |

## Interpretation

This cycle gives a modest specificity improvement on seed773 and preserves the
strong seed7 result. The improvement is not from `effective_pair_bridge_score`
being a better ranker by itself; the useful change is exposing ambiguity-aware
support so stricter thresholds can remove some weak false-positive pairs.

The result is still below Cycle846's compactness proxy and is not ready as a
default production gate. It does, however, identify a concrete feature that
should be carried into the next graph-native version: bridge support should be
discounted when the same read supports many possible record pairs.

Next step: stop enumerating all record pairs. Generate candidate pairs from the
component path/overlap graph first, then apply ambiguity-discounted read support
only to graph-compatible pairs. That should reduce the seed773 false positives
that still have high read support but likely do not represent safe adjacent
isoform bridges.
