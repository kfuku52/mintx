# Cycle853 pair coverage-divergence diagnostic

## Objective

Continue improving the record-pair bridge target selector for gene/isoform
classification. Cycle852 showed that terminal anchoring alone reduced candidate
pairs but did not improve recall-preserving F1 on seed773. This cycle joins
FASTA header metadata into the pair diagnostic and tests whether coverage
relationships between paired records help separate useful bridge targets from
false positives.

## Implementation

Updated `bench/summarize_record_pair_read_bridges.py`.

New per-pair fields parsed from FASTA headers:

- `left_mean_cov`
- `right_mean_cov`
- `pair_coverage_ratio`
- `pair_length_ratio`

New per-gene/ranking fields:

- `min_pair_coverage_ratio`
- `max_pair_coverage_ratio`
- `min_pair_length_ratio`

New ranking scores:

- `coverage_balanced_pair_bridge_score`
- `coverage_divergent_pair_bridge_score`

The initial hypothesis was that coverage-balanced pairs would be cleaner. The
data showed the opposite: bridge-need targets tend to include at least one
highly coverage-divergent pair, consistent with low-expression isoform fragments
being the missing partial-to-full cases.

The implementation remains benchmark-only and does not change MinTx assembly
output.

## Verification

```text
python3 -m unittest bench.test_summarize_record_pair_read_bridges
python3 -m py_compile bench/summarize_record_pair_read_bridges.py bench/test_summarize_record_pair_read_bridges.py
```

Both passed. The tests now verify that coverage ratios are parsed from FASTA
headers and emitted in the pair/gene diagnostics.

## Cycle-numbered comparison

Best F1 rows on the bridge-need target panel:

| cycle | dataset | proxy / setting | selected genes | target genes selected / total | precision | recall | F1 |
|---:|---|---|---:|---:|---:|---:|---:|
| 846 | seed773+seed7 combined | max_record_bases <= 266 | 5 | 5 / 6 | 1.000 | 0.833 | 0.909 |
| 851 | seed773 | max_anchored_records=3, min_pair_support=3 | 6 | 4 / 4 | 0.667 | 1.000 | 0.800 |
| 852 | seed773 | terminal_anchor_bases=40, max_anchored_records=3, min_pair_support=3 | 6 | 4 / 4 | 0.667 | 1.000 | 0.800 |
| 853 | seed773 | coverage_divergent_pair_bridge_score, terminal_anchor_bases=40 | 5 | 4 / 4 | 0.800 | 1.000 | 0.889 |
| 853 | seed773 | coverage_divergent_pair_bridge_score, no terminal anchor | 3 | 3 / 4 | 1.000 | 0.750 | 0.857 |
| 851 | seed7 | max_anchored_records=3, min_pair_support=3 | 2 | 2 / 2 | 1.000 | 1.000 | 1.000 |
| 853 | seed7 | coverage_divergent_pair_bridge_score, terminal_anchor_bases=40 | 2 | 2 / 2 | 1.000 | 1.000 | 1.000 |

## Interpretation

This is the strongest record-pair diagnostic so far. On seed773, combining
terminal anchoring with coverage-divergent pair ranking removes one additional
false-positive gene while retaining all four bridge-need targets. On seed7, the
selector keeps the exact target set.

The useful signal is not coverage balance. The useful signal is the presence of
strong bridge evidence between records with divergent coverage. That matches the
partial-to-full failure mode: high-coverage shared or dominant isoform pieces can
coexist with lower-coverage missing isoform-specific pieces, and the recovery
target is often the gene where those pieces are connected by terminal read
evidence.

This is still a benchmark diagnostic, not a production gate. The next step is to
turn this into a calibrated candidate selector against broader seeds/species:
carry `max_pair_coverage_ratio`, terminal anchoring, and ambiguity-discounted
support into a combined rule/ranking sweep, then test whether it generalizes
beyond seed773/seed7 before using it to drive actual bridge materialization.
