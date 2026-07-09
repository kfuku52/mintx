# Cycle881 selected-pack shared-record decomposition

## Objective

Cycle880 showed that scoring candidate packs by inferred core/branch structure
still worsens gene/isoform recovery. Cycle881 tests a different intervention:
after selecting the usual Cycle874 pair-graph packs, decompose selected packs by
dropping records already assigned to earlier selected packs in the same output
gene.

This directly probes whether redundant shared records across selected packs are
the reason `single-record supported transcript` remains below Trinity and the
Cycle871 upper-bound.

## Implementation

Updated `bench/materialize_pair_graph_isoform_packs.py`.

New detail TSV diagnostics:

- `effective_pack_record_count`
- `effective_pack_records`
- `dropped_shared_records`

New options:

```text
--drop-selected-shared-records
--min-effective-pack-records N
```

When enabled, selected packs are processed in selection order. Records already
assigned to earlier selected packs in the same output gene are dropped from
later packs before materialization. If all records would be dropped, the first
original record is retained so the effective pack is never empty. Packs with
fewer than `--min-effective-pack-records` retained records are marked
`effective_records_filtered`.

Defaults preserve Cycle874/Cycle880 behavior.

Updated `bench/test_materialize_pair_graph_isoform_packs.py` with a regression
covering effective-pack materialization and shared-record drop diagnostics.

## Verification

```bash
python3 -m py_compile \
  bench/materialize_pair_graph_isoform_packs.py \
  bench/test_materialize_pair_graph_isoform_packs.py

python3 -m unittest bench.test_materialize_pair_graph_isoform_packs
```

## Cycle881 run

Two-seed shared-isoform panel. Primary probes:

```bash
python3 bench/materialize_pair_graph_isoform_packs.py \
  --assembly <mintx_isoform_clean.fa> \
  --left <isoform_1.fq> \
  --right <isoform_2.fq> \
  --out <cycle881.fa> \
  --detail-out <cycle881.tsv> \
  --summary-out <cycle881.summary.tsv> \
  -k 25 \
  --min-anchor-kmers 3 \
  --min-pack-records 3 \
  --max-pack-records 4 \
  --max-packs-per-group 3 \
  --min-linked-pair-fraction 0.5 \
  --min-total-pair-link-reads 1 \
  --max-selected-jaccard 0.8 \
  --max-selected-union-records 5 \
  --drop-selected-shared-records \
  --min-effective-pack-records <1|2> \
  --spacer-bases 100
```

Evaluation used:

```bash
python3 bench/build_multi_hit_gene_isoform_leaderboard.py \
  --manifest work/cycle881_pair_graph_decompose_selected/manifest_drop_shared_min1.tsv \
  --outdir work/cycle881_pair_graph_decompose_selected/eval_drop_shared_min1 \
  --summary-out work/cycle881_pair_graph_decompose_selected/cycle881_drop_shared_min1_summary.tsv \
  --leaderboard-out work/cycle881_pair_graph_decompose_selected/cycle881_drop_shared_min1_leaderboard.tsv \
  --quality-metric eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction \
  -k 25 \
  --coverage-hit-min-transcript-kmer-fraction 0.90
```

## Pack diagnostics

| Cycle | mode | seed | selected packs materialized | duplicate packs | effective-filtered packs | dropped shared records | output records |
|---:|---|---|---:|---:|---:|---:|---:|
| 881 | drop shared min1 | seed773 | 8 | 16 | 0 | 48 | 61 |
| 881 | drop shared min1 | seed7 | 8 | 16 | 0 | 48 | 62 |
| 881 | drop shared min2 | seed773 | 8 | 0 | 16 | 48 | 61 |
| 881 | drop shared min2 | seed7 | 8 | 0 | 16 | 48 | 62 |

Only the first selected pack per output gene was effectively materialized. Later
packs became either single-record duplicates of original records (`min1`) or
were filtered after dropping shared records (`min2`).

## Cycle-numbered comparison

Two-seed shared-isoform panel, averaged by MinTx mode.

| Cycle | mode | coverage-hit complete multi-iso | mean supported tx coverage | mean records / supported tx | single-record supported tx | extra records / supported tx | coverage purity | coverage split |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 870/871 | MinTx default | 1.000 | 0.963 | 3.333 | 0.000 | 2.333 | 1.000 | 0.000 |
| 873 | pair-graph pack | 1.000 | 0.963 | 1.500 | 0.542 | 0.500 | 1.000 | 0.000 |
| 874 | pair-graph union5 | 1.000 | 0.963 | 1.458 | 0.583 | 0.458 | 1.000 | 0.000 |
| 880 | candcore2 f0.5 var2 | 1.000 | 0.963 | 1.938 | 0.292 | 0.938 | 1.000 | 0.000 |
| 881 | drop selected shared min1 | 1.000 | 0.963 | 1.729 | 0.354 | 0.729 | 1.000 | 0.000 |
| 881 | drop selected shared min2 | 1.000 | 0.963 | 1.729 | 0.354 | 0.729 | 1.000 | 0.000 |
| 871 | isoform-pack upper bound | 1.000 | 0.963 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 |
| 870/871 | Trinity | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 |
| 870/871 | TransLiG | 1.000 | 0.996 | 1.062 | 0.938 | 0.062 | 1.000 | 0.000 |
| 870/871 | rnaSPAdes | 0.688 | 0.975 | 1.000 | 1.000 | 0.000 | 0.967 | 0.625 |
| 870/871 | RNA-Bloom | 0.000 | 0.464 | 0.500 | 0.500 | 0.000 | 0.167 | 0.500 |

## Interpretation

Dropping shared records after selection is too destructive. It removes the
redundant shared sequence, but it also removes the sequence needed for later
isoform packs to become full single-record transcript supports. The result is
effectively one materialized pack per gene, lowering single-record supported
transcript recovery from Cycle874's `0.583` to `0.354`.

Do not enable `--drop-selected-shared-records` by default.

The useful lesson is sharper than the previous core-scoring cycles: shared
records cannot simply be assigned to one isoform and removed from the others.
They need to be reused as sequence while still preventing redundant support
counts. The next step should therefore move from record dropping to record
partitioning at the evaluation/materialization level: emit isoform paths that
reuse shared sequence, but annotate or structure the path so the gene/isoform
caller treats shared sequence as part of the same isoform path rather than as
extra independent records.
