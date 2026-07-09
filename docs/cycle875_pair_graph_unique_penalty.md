# Cycle875 pair-graph unique-kmer penalty

## Objective

Cycle874 improved the truth-free pair-graph pack selector by limiting the union
of records selected inside each output gene. The remaining failure mode was that
selected packs still often included loose supersets of the Cycle871 upper-bound
packs.

Cycle875 tests a tempting hypothesis: extra records might be identifiable as
records with too many group-unique k-mers, so penalizing the sum of group-unique
k-mers inside a candidate pack might prune over-contained packs.

## Implementation

Updated `bench/materialize_pair_graph_isoform_packs.py`.

New diagnostic fields in the detail TSV:

- `group_unique_kmers_sum`
- `group_unique_kmers_min`
- `selection_score`

New option:

```text
--unique-kmer-sum-penalty FLOAT
```

When this value is greater than zero, candidate selection uses:

```text
selection_score = pair_graph_score - penalty * group_unique_kmers_sum
```

The default is `0.0`, preserving Cycle874 behavior. The summary now records
`unique_kmer_sum_penalty`.

## Verification

```bash
python3 -m py_compile \
  bench/materialize_pair_graph_isoform_packs.py \
  bench/test_materialize_pair_graph_isoform_packs.py

python3 -m unittest bench.test_materialize_pair_graph_isoform_packs
```

## Cycle875 run

The two-seed panel was evaluated with union cap 5 and three penalty settings:

```bash
--max-selected-union-records 5 --unique-kmer-sum-penalty 0.5
--max-selected-union-records 5 --unique-kmer-sum-penalty 1.0
--max-selected-union-records 5 --unique-kmer-sum-penalty 2.0
```

Primary output for penalty `0.5`:

- `work/cycle875_pair_graph_unique_penalty/seed773_unique0p5.fa`
- `work/cycle875_pair_graph_unique_penalty/seed773_unique0p5.tsv`
- `work/cycle875_pair_graph_unique_penalty/seed773_unique0p5.summary.tsv`
- `work/cycle875_pair_graph_unique_penalty/seed7_unique0p5.fa`
- `work/cycle875_pair_graph_unique_penalty/seed7_unique0p5.tsv`
- `work/cycle875_pair_graph_unique_penalty/seed7_unique0p5.summary.tsv`
- `work/cycle875_pair_graph_unique_penalty/summary_unique0p5.tsv`

## Cycle-numbered comparison

Two-seed shared-isoform panel, averaged by MinTx mode.

| Cycle | mode | coverage-hit complete multi-iso | mean records / supported tx | single-record supported tx | extra records / supported tx | coverage purity | coverage split |
|---:|---|---:|---:|---:|---:|---:|---:|
| 870/871 | MinTx default | 1.000 | 3.333 | 0.000 | 2.333 | 1.000 | 0.000 |
| 873 | pair-graph pack | 1.000 | 1.500 | 0.542 | 0.500 | 1.000 | 0.000 |
| 874 | pair-graph union5 | 1.000 | 1.458 | 0.583 | 0.458 | 1.000 | 0.000 |
| 875 | union5 + unique penalty 0.5 | 1.000 | 1.750 | 0.396 | 0.750 | 1.000 | 0.000 |
| 875 | union5 + unique penalty 1.0 | 1.000 | 1.750 | 0.396 | 0.750 | 1.000 | 0.000 |
| 875 | union5 + unique penalty 2.0 | 1.000 | 1.792 | 0.354 | 0.792 | 1.000 | 0.000 |
| 871 | isoform-pack upper bound | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 |

Selection summary for penalty `0.5`:

| Cycle | seed | selected packs | mean selected records | mean total pair-link reads | mean min pair-link reads | union cap | unique penalty |
|---:|---|---:|---:|---:|---:|---:|---:|
| 875 | seed773 | 24 | 3.292 | 621.417 | 212.667 | 5 | 0.5 |
| 875 | seed7 | 24 | 3.292 | 624.333 | 226.083 | 5 | 0.5 |

## Interpretation

The hypothesis failed. Penalizing group-unique k-mer sum pushes the selector
toward smaller packs, but it worsens the gene/isoform classification metric:
`single-record supported transcript fraction` drops from `0.583` in Cycle874 to
`0.396` at penalty `0.5`.

This is useful negative evidence. The records with many group-unique k-mers are
often not noise; they are likely the cassette-like or isoform-distinguishing
pieces needed for transcript support. The next selector should not penalize
unique sequence globally. A better direction is to reward complementary
isoform-distinguishing records across the three selected packs while avoiding
redundant extra records that do not improve per-transcript coverage.

In short: keep the diagnostic fields, but do not adopt a nonzero
`--unique-kmer-sum-penalty` as the default.
