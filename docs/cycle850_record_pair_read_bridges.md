# Cycle850 record-pair read bridge diagnostic

## Objective

Follow up Cycle849 by making the read-uncovered signal more specific. Instead
of counting uncovered read k-mers per output gene, this cycle asks whether a read
bridges two existing records in the same output gene with an internal run of
k-mers not already explained by the gene's record union.

This is closer to the conservative graph/path behavior used by mature
assemblers: a read-supported bridge is more useful when it connects concrete
paths, and less useful when the read anchors to many alternative records.

## Implementation

Added `bench/summarize_record_pair_read_bridges.py`.

For each output gene, the script:

1. Builds canonical k-mer sets for every record.
2. Finds reads that anchor to at least two records in the same output gene.
3. Counts record pairs where the read has an internal uncovered k-mer run
   between the two record anchors.
4. Optionally skips ambiguous reads anchoring to too many records in that gene
   via `--max-anchored-records`.
5. Emits per-gene, per-pair, ranking, and ranking-summary TSVs.

The script is benchmark-only and does not change MinTx assembly output.

## Verification

```text
python3 -m unittest bench.test_summarize_record_pair_read_bridges
python3 -m py_compile bench/summarize_record_pair_read_bridges.py bench/test_summarize_record_pair_read_bridges.py
```

Both passed.

## Cycle-numbered comparison

Best F1 rows on the bridge-need target panel:

| cycle | dataset | proxy / setting | selected genes | target genes selected / total | precision | recall | F1 |
|---:|---|---|---:|---:|---:|---:|---:|
| 846 | seed773+seed7 combined | max_record_bases <= 266 | 5 | 5 / 6 | 1.000 | 0.833 | 0.909 |
| 849 | seed773 | read_deficit_score top7 | 7 | 4 / 4 | 0.571 | 1.000 | 0.727 |
| 849 | seed7 | read_deficit_score top4, anchor_fraction 0.4 | 4 | 2 / 2 | 0.500 | 1.000 | 0.667 |
| 850 | seed773 | compact_pair_bridge_score top7 | 7 | 4 / 4 | 0.571 | 1.000 | 0.727 |
| 850 | seed7 | compact_pair_bridge_score top1 | 1 | 1 / 2 | 1.000 | 0.500 | 0.667 |
| 850 | seed7 | compact_pair_bridge_score top2, max_anchored_records=3 | 2 | 2 / 2 | 1.000 | 1.000 | 1.000 |

## Interpretation

Record-pair context alone did not fix the specificity problem on seed773:
non-target genes still have strong bridge-like pair support. However,
`--max-anchored-records=3` sharply improved seed7, selecting exactly the two
bridge-need target genes. That suggests a real signal: reads that anchor to many
records in one output gene are often ambiguous isoform-shared evidence and
should not drive risky bridge decisions.

This is not yet a defaultable gate because the improvement is seed-dependent.
The next productive step is to make the pair bridge evidence graph-native:
require a candidate bridge to connect adjacent/compatible component paths, and
penalize pair support when the same read or novel k-mers support multiple
alternative record pairs. That should preserve the seed7 gain while reducing
seed773 false positives.

## Performance note

The prototype is intentionally simple and slow because it scans reads against
every gene/record. If this signal is promoted toward production, it should reuse
a read-to-record anchor index instead of recomputing record positions for every
gene.
