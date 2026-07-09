# Cycle849 read-uncovered bridge deficit diagnostic

## Objective

Test a truth-free read evidence proxy for partial-to-full conversion targets.
The diagnostic asks whether an output gene has many anchored reads whose internal
k-mer windows are not explained by the existing MinTx records. This is intended
to mimic the useful part of read/paired-read logic used by other assemblers
without using reference truth during target selection.

## Implementation

Added `bench/summarize_read_uncovered_gene_deficit.py`.

For each output gene, the script:

1. Builds canonical k-mer sets from the current records.
2. Anchors reads to a gene when read k-mers overlap the gene k-mer set.
3. Scans each anchored read for uncovered k-mer runs.
4. Counts internal uncovered runs flanked by covered k-mers on both sides.
5. Ranks genes by read-deficit features and compares to bridge-need labels only
   for evaluation.

The implementation is benchmark-only and does not change MinTx assembly output.

## Verification

```text
python3 -m unittest bench.test_summarize_read_uncovered_gene_deficit
python3 -m py_compile bench/summarize_read_uncovered_gene_deficit.py bench/test_summarize_read_uncovered_gene_deficit.py
```

Both passed.

## Cycle-numbered comparison

Best F1 rows for the two simulated seeds:

| cycle | dataset | proxy | anchor fraction | selected genes | target genes selected / total | precision | recall | F1 | selected gene ids |
|---:|---|---|---:|---:|---:|---:|---:|---:|---|
| 846 | seed773+seed7 combined | max_record_bases <= 266 | n/a | 5 | 5 / 6 | 1.000 | 0.833 | 0.909 | from compactness proxy |
| 848 | seed773+seed7 combined | bridge_need_score_v1 top6 | n/a | 6 | 5 / 6 | 0.833 | 0.833 | 0.833 | from ranking proxy |
| 849 | seed773 | read_deficit_score top7 | 0.0 | 7 | 4 / 4 | 0.571 | 1.000 | 0.727 | MinTx_c0_g5,MinTx_c0_g1,MinTx_c0_g4,MinTx_c0_g7,MinTx_c0_g8,MinTx_c0_g6,MinTx_c0_g3 |
| 849 | seed7 | bridge_deficit_reads top5 | 0.0 | 5 | 2 / 2 | 0.400 | 1.000 | 0.571 | MinTx_c0_g6,MinTx_c0_g8,MinTx_c0_g4,MinTx_c0_g1,MinTx_c0_g7 |
| 849 | seed7 | read_deficit_score top4 | 0.4 | 4 | 2 / 2 | 0.500 | 1.000 | 0.667 | MinTx_c0_g6,MinTx_c0_g4,MinTx_c0_g8,MinTx_c0_g7 |

## Interpretation

The read-uncovered signal is sensitive enough to include all labeled bridge-need
genes, but it is not specific. Several non-target genes have similar or stronger
internal uncovered-read counts than the true targets. This is consistent with
read evidence being necessary but insufficient: polymorphic/low-complexity
windows, isoform-shared exons, and local repeat-like sequence can all produce
internal uncovered k-mer runs without being safe bridge targets.

This cycle is therefore a negative/diagnostic result. It should not replace the
Cycle846 compactness proxy as a bridge target selector. The useful next step is
to combine this signal with stricter graph/path context: require an uncovered
read run to map between two existing records in the same component and reject it
when the novel k-mers are also compatible with another output gene or with a
known contained/chimeric-prone record family.
