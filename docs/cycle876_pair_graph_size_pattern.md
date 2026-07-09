# Cycle876 pair-graph size-pattern cap

## Objective

Cycle874 improved the pair-graph isoform-pack selector with a selected-record
union cap. Cycle875 showed that penalizing group-unique k-mers is the wrong
direction. Cycle876 tests a different shape prior from the Cycle871 upper-bound:
each gene's best truth-assisted packs have a stable `[4,3,3]` record-count
pattern, while Cycle874 selected `[4,4,4]` for every gene.

This cycle asks whether limiting the number of max-size packs per gene improves
truth-free phasing.

## Implementation

Updated `bench/materialize_pair_graph_isoform_packs.py`.

New option:

```text
--max-selected-max-size-packs N
```

When `N > 0`, only `N` selected packs per output gene may have
`pack_record_count >= --max-pack-records`. The default `0` preserves previous
behavior.

Updated `bench/test_materialize_pair_graph_isoform_packs.py` with a regression
test that caps selected max-size packs.

## Verification

```bash
python3 -m py_compile \
  bench/materialize_pair_graph_isoform_packs.py \
  bench/test_materialize_pair_graph_isoform_packs.py

python3 -m unittest bench.test_materialize_pair_graph_isoform_packs
```

## Cycle876 run

Primary max-size cap 1:

```bash
python3 bench/materialize_pair_graph_isoform_packs.py \
  --assembly <mintx_isoform_clean.fa> \
  --left <isoform_1.fq> \
  --right <isoform_2.fq> \
  --out <maxsize1.fa> \
  --detail-out <maxsize1.tsv> \
  --summary-out <maxsize1.summary.tsv> \
  -k 25 \
  --min-anchor-kmers 3 \
  --min-pack-records 3 \
  --max-pack-records 4 \
  --max-packs-per-group 3 \
  --min-linked-pair-fraction 0.5 \
  --min-total-pair-link-reads 1 \
  --max-selected-jaccard 0.8 \
  --max-selected-union-records 5 \
  --max-selected-max-size-packs 1 \
  --spacer-bases 100
```

Outputs:

- `work/cycle876_pair_graph_size_pattern/seed773_maxsize1.fa`
- `work/cycle876_pair_graph_size_pattern/seed773_maxsize1.tsv`
- `work/cycle876_pair_graph_size_pattern/seed773_maxsize1.summary.tsv`
- `work/cycle876_pair_graph_size_pattern/seed7_maxsize1.fa`
- `work/cycle876_pair_graph_size_pattern/seed7_maxsize1.tsv`
- `work/cycle876_pair_graph_size_pattern/seed7_maxsize1.summary.tsv`
- `work/cycle876_pair_graph_size_pattern/cycle876_maxsize1_summary.tsv`

## Pack selection summary

| Cycle | seed | selected packs | pack-size pattern per gene | mean selected records | mean total pair-link reads | mean min pair-link reads | union cap | max-size cap |
|---:|---|---:|---|---:|---:|---:|---:|---:|
| 876 | seed773 | 24 | `[3,3,4]` | 3.333 | 644.417 | 211.792 | 5 | 1 |
| 876 | seed7 | 24 | `[3,3,4]` | 3.333 | 623.750 | 223.667 | 5 | 1 |

## Cycle-numbered comparison

Two-seed shared-isoform panel, averaged by MinTx mode.

| Cycle | mode | coverage-hit complete multi-iso | mean records / supported tx | single-record supported tx | extra records / supported tx | coverage purity | coverage split |
|---:|---|---:|---:|---:|---:|---:|---:|
| 870/871 | MinTx default | 1.000 | 3.333 | 0.000 | 2.333 | 1.000 | 0.000 |
| 873 | pair-graph pack | 1.000 | 1.500 | 0.542 | 0.500 | 1.000 | 0.000 |
| 874 | pair-graph union5 | 1.000 | 1.458 | 0.583 | 0.458 | 1.000 | 0.000 |
| 876 | union5 + max-size cap 1 | 1.000 | 1.729 | 0.354 | 0.729 | 1.000 | 0.000 |
| 876 | union5 + max-size cap 2 | 1.000 | 1.563 | 0.500 | 0.563 | 1.000 | 0.000 |
| 871 | isoform-pack upper bound | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 |

## Upper-bound overlap audit

Max-size cap 1 increased exact pack matches but worsened the actual
coverage-hit single-record metric.

| Cycle | seed | exact matches | upper-bound packs contained by selected pack | mean best Jaccard |
|---:|---|---:|---:|---:|
| 874 | seed773 union5 | 1 | 12 | 0.644 |
| 874 | seed7 union5 | 3 | 14 | 0.666 |
| 876 | seed773 max-size cap 1 | 4 | 8 | 0.619 |
| 876 | seed7 max-size cap 1 | 4 | 7 | 0.617 |

## Interpretation

This was another useful negative result. The size-pattern prior successfully
forces the selected pack sizes to `[3,3,4]`, matching the Cycle871 upper-bound
shape, but it lowers `single-record supported transcript fraction` from `0.583`
to `0.354`. A softer cap of two max-size packs also underperforms Cycle874.

The lesson is that pack size is not enough. Some 4-record pair-supported packs
that look over-contained by the upper-bound audit still help the coverage-hit
metric, likely because the current `N`-spaced diagnostic pack needs redundant
sequence to cover transcript k-mers until real bridge/path sequence is inferred.

Do not adopt a nonzero `--max-selected-max-size-packs` as the default. The next
step should compare candidate packs by the actual incremental coverage they add
to the output gene's supported transcript set, but without truth labels. A good
truth-free proxy may be read-thread consistency plus overlap/contained-edge
ordering, rather than pack size alone.
