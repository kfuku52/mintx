# Cycle874 pair-graph selected-union cap

## Objective

Cycle873 introduced a truth-free pair-graph isoform-pack selector. It improved
single-record gene/isoform support, but the selector over-preferred high-support
4-record packs and sometimes used too many distinct records across the three
selected packs in one output gene.

Cycle874 adds a simple locus-local shape constraint: limit the union of records
used by selected packs in each output gene. On the Cycle871 upper-bound packs,
each gene uses two shared records plus one or two variable records, giving a
selected-pack union of four or five records. This cycle tests whether that
truth-free shape prior improves phasing.

## Implementation

Updated `bench/materialize_pair_graph_isoform_packs.py`.

New option:

```text
--max-selected-union-records N
```

When `N > 0`, candidate packs that would make the total distinct record set for
one output gene exceed `N` are filtered during selection. The summary now records
the active cap as `max_selected_union_records`.

Updated `bench/test_materialize_pair_graph_isoform_packs.py` with a regression
test for union-cap filtering.

## Verification

```bash
python3 -m py_compile \
  bench/materialize_pair_graph_isoform_packs.py \
  bench/test_materialize_pair_graph_isoform_packs.py

python3 -m unittest bench.test_materialize_pair_graph_isoform_packs
```

## Cycle874 run

Primary replay, union cap 5:

```bash
python3 bench/materialize_pair_graph_isoform_packs.py \
  --assembly <mintx_isoform_clean.fa> \
  --left <isoform_1.fq> \
  --right <isoform_2.fq> \
  --out <pair_graph_union5.fa> \
  --detail-out <pair_graph_union5.tsv> \
  --summary-out <pair_graph_union5.summary.tsv> \
  -k 25 \
  --min-anchor-kmers 3 \
  --min-pack-records 3 \
  --max-pack-records 4 \
  --max-packs-per-group 3 \
  --min-linked-pair-fraction 0.5 \
  --min-total-pair-link-reads 1 \
  --max-selected-jaccard 0.8 \
  --max-selected-union-records 5 \
  --spacer-bases 100
```

Outputs:

- `work/cycle874_pair_graph_union_cap/seed773_pair_graph_union5.fa`
- `work/cycle874_pair_graph_union_cap/seed773_pair_graph_union5.tsv`
- `work/cycle874_pair_graph_union_cap/seed773_pair_graph_union5.summary.tsv`
- `work/cycle874_pair_graph_union_cap/seed7_pair_graph_union5.fa`
- `work/cycle874_pair_graph_union_cap/seed7_pair_graph_union5.tsv`
- `work/cycle874_pair_graph_union_cap/seed7_pair_graph_union5.summary.tsv`
- `work/cycle874_pair_graph_union_cap/cycle874_union5_summary.tsv`

## Pack selection summary

| Cycle | seed | input records | output records | groups | candidate packs | selected packs | groups with selected packs | mean selected records | mean total pair-link reads | mean min pair-link reads | union cap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 874 | seed773 | 53 | 77 | 8 | 413 | 24 | 8 | 4.000 | 789.708 | 150.875 | 5 |
| 874 | seed7 | 54 | 78 | 8 | 450 | 24 | 8 | 4.000 | 768.917 | 139.500 | 5 |

## Cycle-numbered comparison

Two-seed shared-isoform panel, averaged by tool or MinTx mode.

| Cycle | tool / mode | coverage-hit complete multi-iso | mean supported tx coverage | mean records / supported tx | single-record supported tx | extra records / supported tx | coverage purity | coverage split | multi-hit complete | chimeric | seconds | peak RSS |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 870/871 | mintx_isoform_clean | 1.000 | 0.963 | 3.333 | 0.000 | 2.333 | 1.000 | 0.000 | 1.000 | 0.000 | 0.105 | 10,848,256 |
| 871 | mintx exact-overlap stitch | 1.000 | 0.963 | 2.000 | 0.000 | 1.000 | 1.000 | 0.000 | 1.000 | n/a | n/a | n/a |
| 871 | mintx isoform-pack upper bound | 1.000 | 0.963 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 | 1.000 | diagnostic | n/a | n/a |
| 873 | mintx pair-graph pack | 1.000 | 0.963 | 1.500 | 0.542 | 0.500 | 1.000 | 0.000 | 1.000 | diagnostic | n/a | n/a |
| 874 | mintx pair-graph union5 | 1.000 | 0.963 | 1.458 | 0.583 | 0.458 | 1.000 | 0.000 | 1.000 | diagnostic | n/a | n/a |
| 870/871 | trinity | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 | 1.000 | 0.000 | 44.861 | 659,087,360 |
| 870/871 | translig | 1.000 | 0.996 | 1.062 | 0.938 | 0.062 | 1.000 | 0.000 | 0.875 | 0.022 | 0.769 | 30,949,376 |
| 870/871 | rnaspades | 0.688 | 0.975 | 1.000 | 1.000 | 0.000 | 0.967 | 0.625 | 0.000 | 0.033 | 1.498 | 81,264,640 |
| 870/871 | rnabloom | 0.000 | 0.464 | 0.500 | 0.500 | 0.000 | 0.167 | 0.500 | 0.000 | 0.043 | 5.378 | 887,169,024 |

Union-cap sensitivity:

| Cycle | mode | single-record supported tx | mean records / supported tx | complete multi-iso | mean selected records |
|---:|---|---:|---:|---:|---:|
| 873 | no union cap | 0.542 | 1.500 | 1.000 | 4.000 |
| 874 | union cap 5 | 0.583 | 1.458 | 1.000 | 4.000 |
| 874 | union cap 4 | 0.354 | 1.729 | 1.000 | 3.333 |

## Upper-bound overlap audit

| Cycle | seed | exact matches | upper-bound packs contained by selected pack | mean best Jaccard |
|---:|---|---:|---:|---:|
| 873 | seed773 | 1 | 13 | 0.658 |
| 873 | seed7 | 2 | 12 | 0.635 |
| 874 | seed773 union5 | 1 | 12 | 0.644 |
| 874 | seed7 union5 | 3 | 14 | 0.666 |

## Interpretation

The union cap is a small but real improvement. It raises
`single-record supported transcript fraction` from `0.542` to `0.583` while
preserving complete multi-isoform coverage-hit recall, purity, and split rate.

The cap is not sufficient for SOTA. A stricter union cap of four records
under-selects and worsens the metric, while cap five still leaves many selected
packs as loose supersets of the upper-bound packs. The next useful signal should
look inside each selected pack and penalize records that do not add unique,
isoform-distinguishing k-mers after the shared constitutive core is accounted
for. That should separate shared-core records from cassette-like records more
cleanly than a scalar union cap.
