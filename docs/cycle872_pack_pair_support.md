# Cycle872 isoform pack pair-support

## Objective

Cycle871 showed a diagnostic upper bound: if the records selected by
coverage-hit min-cover are packed per transcript, MinTx reaches Trinity-like
single-record gene/isoform classification on the two-seed shared-isoform panel.

Cycle872 asks whether those same packs have truth-free paired-read support. If
the records inside each pack are connected by paired reads, the next production
step can replace truth-assisted pack selection with a read/pair-supported
within-gene phaser.

## Implementation

Added `bench/summarize_coverage_hit_pack_pair_support.py`.

For each coverage-hit min-cover pack, the script:

- reads the selected record IDs from
  `supported_transcript_min_cover_record_ids`;
- builds k-mer anchors for each selected record;
- scans paired-end reads;
- counts read pairs whose two mates anchor different records in the pack;
- reports the record-pair support graph, including connectedness.

Added `bench/test_summarize_coverage_hit_pack_pair_support.py`.

The tests cover:

- a three-record pack connected by two mate links;
- a two-record pack with no cross-record mate link.

## Verification

```bash
python3 -m py_compile \
  bench/summarize_coverage_hit_pack_pair_support.py \
  bench/test_summarize_coverage_hit_pack_pair_support.py

python3 -m unittest bench.test_summarize_coverage_hit_pack_pair_support
```

## Cycle872 run

Seed773:

```bash
python3 bench/summarize_coverage_hit_pack_pair_support.py \
  --assembly work/cycle814_mintx_isoform_clean_compare/mintx_isoform_clean.fa \
  --coverage-hit work/cycle871_group_isoform_pack_upper_bound/eval_base/001_cycle817_seed773_mintx_isoform_clean.gene_isoform.coverage_hit.tsv \
  --left work/cycle775_gene_isoform_split_sota/data/isoform_1.fq \
  --right work/cycle775_gene_isoform_split_sota/data/isoform_2.fq \
  --out work/cycle872_pack_pair_support/seed773_pack_pair_support.tsv \
  --summary-out work/cycle872_pack_pair_support/seed773_pack_pair_support.summary.tsv \
  -k 25 \
  --min-anchor-kmers 3
```

Seed7:

```bash
python3 bench/summarize_coverage_hit_pack_pair_support.py \
  --assembly work/cycle816_seed7_mintx_isoform_clean/mintx_isoform_clean.fa \
  --coverage-hit work/cycle871_group_isoform_pack_upper_bound/eval_base/006_cycle817_seed7_mintx_isoform_clean.gene_isoform.coverage_hit.tsv \
  --left work/cycle775_gene_isoform_split_sota/seed7_data/isoform_1.fq \
  --right work/cycle775_gene_isoform_split_sota/seed7_data/isoform_2.fq \
  --out work/cycle872_pack_pair_support/seed7_pack_pair_support.tsv \
  --summary-out work/cycle872_pack_pair_support/seed7_pack_pair_support.summary.tsv \
  -k 25 \
  --min-anchor-kmers 3
```

Outputs:

- `work/cycle872_pack_pair_support/seed773_pack_pair_support.tsv`
- `work/cycle872_pack_pair_support/seed773_pack_pair_support.summary.tsv`
- `work/cycle872_pack_pair_support/seed7_pack_pair_support.tsv`
- `work/cycle872_pack_pair_support/seed7_pack_pair_support.summary.tsv`

## Cycle-numbered comparison

Two-seed shared-isoform panel, averaged by tool or MinTx variant.

| Cycle | tool / mode | coverage-hit complete multi-iso | mean records / supported tx | single-record supported tx | coverage purity | coverage split | chimeric | seconds | peak RSS |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 870/871 | mintx_isoform_clean | 1.000 | 3.333 | 0.000 | 1.000 | 0.000 | 0.000 | 0.105 | 10,848,256 |
| 871 | mintx exact-overlap stitch | 1.000 | 2.000 | 0.000 | 1.000 | 0.000 | n/a | n/a | n/a |
| 871 | mintx isoform-pack upper bound | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 | diagnostic | n/a | n/a |
| 870/871 | trinity | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 | 0.000 | 44.861 | 659,087,360 |
| 870/871 | translig | 1.000 | 1.062 | 0.938 | 1.000 | 0.000 | 0.022 | 0.769 | 30,949,376 |
| 870/871 | rnaspades | 0.688 | 1.000 | 1.000 | 0.967 | 0.625 | 0.033 | 1.498 | 81,264,640 |
| 870/871 | rnabloom | 0.000 | 0.500 | 0.500 | 0.167 | 0.500 | 0.043 | 5.378 | 887,169,024 |

Cycle872 pair-support evidence for the Cycle871 upper-bound packs:

| Cycle | seed | pack rows | multi-record packs | supported packs | connected packs | mean linked pair fraction | mean total pair-link reads | mean max pair-link reads | mean min linked-pair reads | min record-anchor reads |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 872 | seed773 | 24 | 24 | 24 | 24 | 0.652778 | 484.458 | 268.083 | 129.500 | 156 |
| 872 | seed7 | 24 | 24 | 24 | 24 | 0.659723 | 525.375 | 281.292 | 141.542 | 170 |

Pack size distribution:

| Cycle | seed | 3-record packs | 4-record packs | connected components |
|---:|---|---:|---:|---|
| 872 | seed773 | 16 | 8 | all 24 packs have 1 component |
| 872 | seed7 | 16 | 8 | all 24 packs have 1 component |

## Interpretation

Cycle872 turns the Cycle871 upper bound into an actionable truth-free direction.
Every diagnostic multi-record pack is connected by paired-read evidence in both
seeds, with high minimum record-anchor support. This strongly suggests that the
remaining MinTx isoform-classification gap is not caused by missing group
evidence. It is caused by the lack of a within-gene phaser that turns a
pair-supported record set into one emitted isoform candidate.

The next implementation should build a truth-free within-gene pack selector:

1. build record-pair support graphs inside each MinTx output gene group;
2. choose connected subgraphs that resemble the Cycle871 min-cover packs;
3. materialize one candidate per selected subgraph, initially as a diagnostic
   `N`-spaced pack;
4. then replace spacers with graph/read-supported bridge sequence where possible.

This mirrors the part of Trinity/TransLiG that phases paths inside a locus,
while preserving MinTx's sparse, low-RAM approach.
