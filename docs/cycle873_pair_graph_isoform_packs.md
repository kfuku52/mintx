# Cycle873 pair-graph isoform pack selector

## Objective

Cycle872 showed that the Cycle871 truth-assisted isoform packs are all connected
by paired-read evidence. Cycle873 starts turning that upper bound into a
truth-free phaser: select connected record subgraphs inside each MinTx output
gene group and materialize them as diagnostic isoform-pack records.

The goal is to move toward the Trinity/TransLiG-style locus-local path phasing
step while preserving MinTx's sparse record-level evidence model.

## Implementation

Added `bench/materialize_pair_graph_isoform_packs.py`.

The selector:

1. groups MinTx records by `MinTx_c*_g*`;
2. scans paired reads for record-to-record mate support using record k-mer
   anchors;
3. enumerates connected subgraphs of configurable size;
4. ranks candidates by pack size, minimum pair-link support, total pair-link
   support, and linked-pair fraction;
5. selects a bounded number of diverse packs per output gene;
6. emits diagnostic `N`-spaced pack FASTA records.

Added `bench/test_materialize_pair_graph_isoform_packs.py`.

The tests cover:

- selecting a connected within-gene pack;
- filtering a disconnected candidate.

## Verification

```bash
python3 -m py_compile \
  bench/materialize_pair_graph_isoform_packs.py \
  bench/test_materialize_pair_graph_isoform_packs.py

python3 -m unittest bench.test_materialize_pair_graph_isoform_packs
```

## Cycle873 run

Seed773 and seed7 were run with:

```bash
python3 bench/materialize_pair_graph_isoform_packs.py \
  --assembly <mintx_isoform_clean.fa> \
  --left <isoform_1.fq> \
  --right <isoform_2.fq> \
  --out <pair_graph_packs.fa> \
  --detail-out <pair_graph_packs.tsv> \
  --summary-out <pair_graph_packs.summary.tsv> \
  -k 25 \
  --min-anchor-kmers 3 \
  --min-pack-records 3 \
  --max-pack-records 4 \
  --max-packs-per-group 3 \
  --min-linked-pair-fraction 0.5 \
  --min-total-pair-link-reads 1 \
  --max-selected-jaccard 0.8 \
  --spacer-bases 100
```

Outputs:

- `work/cycle873_pair_graph_isoform_packs/seed773_pair_graph_packs.fa`
- `work/cycle873_pair_graph_isoform_packs/seed773_pair_graph_packs.tsv`
- `work/cycle873_pair_graph_isoform_packs/seed773_pair_graph_packs.summary.tsv`
- `work/cycle873_pair_graph_isoform_packs/seed7_pair_graph_packs.fa`
- `work/cycle873_pair_graph_isoform_packs/seed7_pair_graph_packs.tsv`
- `work/cycle873_pair_graph_isoform_packs/seed7_pair_graph_packs.summary.tsv`
- `work/cycle873_pair_graph_isoform_packs/cycle873_pair_graph_pack_summary.tsv`

## Pack selection summary

| Cycle | seed | input records | output records | groups | candidate packs | selected packs | groups with selected packs | mean selected records | mean total pair-link reads | mean min pair-link reads |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 873 | seed773 | 53 | 77 | 8 | 413 | 24 | 8 | 4.000 | 771.208 | 155.333 |
| 873 | seed7 | 54 | 78 | 8 | 450 | 24 | 8 | 4.000 | 751.500 | 151.792 |

The selector emitted exactly three packs per output gene in both seeds. All
selected packs were 4-record connected subgraphs.

## Cycle-numbered comparison

Two-seed shared-isoform panel, averaged by tool or MinTx mode.

| Cycle | tool / mode | coverage-hit complete multi-iso | mean supported tx coverage | mean records / supported tx | single-record supported tx | extra records / supported tx | coverage purity | coverage split | multi-hit complete | chimeric | seconds | peak RSS |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 870/871 | mintx_isoform_clean | 1.000 | 0.963 | 3.333 | 0.000 | 2.333 | 1.000 | 0.000 | 1.000 | 0.000 | 0.105 | 10,848,256 |
| 871 | mintx exact-overlap stitch | 1.000 | 0.963 | 2.000 | 0.000 | 1.000 | 1.000 | 0.000 | 1.000 | n/a | n/a | n/a |
| 871 | mintx isoform-pack upper bound | 1.000 | 0.963 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 | 1.000 | diagnostic | n/a | n/a |
| 873 | mintx pair-graph pack | 1.000 | 0.963 | 1.500 | 0.542 | 0.500 | 1.000 | 0.000 | 1.000 | diagnostic | n/a | n/a |
| 870/871 | trinity | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 | 1.000 | 0.000 | 44.861 | 659,087,360 |
| 870/871 | translig | 1.000 | 0.996 | 1.062 | 0.938 | 0.062 | 1.000 | 0.000 | 0.875 | 0.022 | 0.769 | 30,949,376 |
| 870/871 | rnaspades | 0.688 | 0.975 | 1.000 | 1.000 | 0.000 | 0.967 | 0.625 | 0.000 | 0.033 | 1.498 | 81,264,640 |
| 870/871 | rnabloom | 0.000 | 0.464 | 0.500 | 0.500 | 0.000 | 0.167 | 0.500 | 0.000 | 0.043 | 5.378 | 887,169,024 |

Size-3-only probe:

| Cycle | mode | single-record supported tx | mean records / supported tx | mean selected records |
|---:|---|---:|---:|---:|
| 873 | pair graph size 3-4 | 0.542 | 1.500 | 4.000 |
| 873 | pair graph size 3 only | 0.292 | 1.958 | 3.000 |

## Upper-bound overlap audit

The selected pair-graph packs are pair-supported but still coarse relative to
the Cycle871 truth-assisted upper-bound packs.

| Cycle | seed | upper-bound packs | selected pair-graph packs | exact matches | upper-bound packs contained by selected pack | mean best Jaccard |
|---:|---|---:|---:|---:|---:|---:|
| 873 | seed773 | 24 | 24 | 1 | 13 | 0.658 |
| 873 | seed7 | 24 | 24 | 2 | 12 | 0.635 |

## Interpretation

Cycle873 is a real movement toward truth-free isoform phasing. The pair-graph
selector raises `single-record supported transcript fraction` from `0.000` to
`0.542` while keeping coverage-hit complete multi-isoform recall, purity, and
split rate unchanged on this panel.

It is not yet SOTA. The selector over-prefers high-support 4-record packs. That
helps some transcripts become single-record supported, but it often emits a
superset of the tighter Cycle871 upper-bound pack. The next cycle should add
isoform-shape constraints to the pair graph:

- penalize extra records that do not add transcript-distinguishing k-mers;
- use exact overlap/contained-edge relations to order or prune pack records;
- add a diversity objective across the three packs in each gene, so one shared
  constitutive record can appear in multiple isoforms but cassette-like records
  are partitioned more cleanly.

This is the missing phasing layer between MinTx's current correct gene grouping
and Trinity-like one-record isoform calls.
