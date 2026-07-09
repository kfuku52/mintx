# Cycle877 pair-graph overlap-shape score

## Objective

Cycle876 showed that forcing the selected pack size pattern toward the
truth-assisted upper-bound makes gene/isoform phasing worse. Cycle877 instead
tests a more transcript-graph-like signal: whether records inside a candidate
pack can be ordered by exact suffix-prefix overlap or containment.

This mirrors the broad idea used by transcript assemblers that resolve locus
paths from graph/link consistency, but keeps this cycle truth-free and local to
the current pair-graph pack selector.

## Implementation

Updated `bench/materialize_pair_graph_isoform_packs.py`.

New detail TSV diagnostics:

- `contained_record_pairs`
- `terminal_overlap_edges`
- `max_terminal_overlap_bases`
- `max_overlap_path_records`
- `overlap_path_fraction`

New options:

```text
--min-pack-overlap-bases N
--overlap-path-score-bonus X
--containment-score-bonus X
```

The default bonuses are `0`, so existing selection behavior is preserved.
When a bonus is set, `selection_score` includes the overlap-path or containment
term and the selector sorts by that score.

Updated `bench/test_materialize_pair_graph_isoform_packs.py` with regressions
for overlap-path diagnostics and bonus-driven selection.

## Verification

```bash
python3 -m py_compile \
  bench/materialize_pair_graph_isoform_packs.py \
  bench/test_materialize_pair_graph_isoform_packs.py

python3 -m unittest bench.test_materialize_pair_graph_isoform_packs
```

## Cycle877 run

Two-seed shared-isoform panel. All Cycle877 variants used:

```bash
python3 bench/materialize_pair_graph_isoform_packs.py \
  --assembly <mintx_isoform_clean.fa> \
  --left <isoform_1.fq> \
  --right <isoform_2.fq> \
  --out <cycle877.fa> \
  --detail-out <cycle877.tsv> \
  --summary-out <cycle877.summary.tsv> \
  -k 25 \
  --min-anchor-kmers 3 \
  --min-pack-records 3 \
  --max-pack-records 4 \
  --max-packs-per-group 3 \
  --min-linked-pair-fraction 0.5 \
  --min-total-pair-link-reads 1 \
  --max-selected-jaccard 0.8 \
  --max-selected-union-records 5 \
  --min-pack-overlap-bases 25 \
  --overlap-path-score-bonus <0|500|2000> \
  --spacer-bases 100
```

Evaluation:

```bash
python3 bench/build_multi_hit_gene_isoform_leaderboard.py \
  --manifest work/cycle877_pair_graph_overlap_shape/manifest_overlap500.tsv \
  --outdir work/cycle877_pair_graph_overlap_shape/eval_overlap500 \
  --summary-out work/cycle877_pair_graph_overlap_shape/cycle877_overlap500_summary.tsv \
  --leaderboard-out work/cycle877_pair_graph_overlap_shape/cycle877_overlap500_leaderboard.tsv \
  --quality-metric eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction \
  -k 25 \
  --coverage-hit-min-transcript-kmer-fraction 0.90
```

## Pack shape diagnostics

| Cycle | mode | seed | selected packs | mean selected records | mean overlap path records | mean overlap path fraction | overlap edges | contained pairs |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 877 | union5 diagnostic, bonus 0 | seed773 | 24 | 4.000 | 2.000 | 0.500 | 26 | 0 |
| 877 | union5 diagnostic, bonus 0 | seed7 | 24 | 4.000 | 1.958 | 0.490 | 26 | 0 |
| 877 | overlap bonus 500 | seed773 | 24 | 3.333 | 1.750 | 0.528 | 18 | 0 |
| 877 | overlap bonus 500 | seed7 | 24 | 3.292 | 1.667 | 0.507 | 16 | 0 |
| 877 | overlap bonus 2000 | seed773 | 24 | 3.375 | 1.792 | 0.535 | 19 | 0 |
| 877 | overlap bonus 2000 | seed7 | 24 | 3.292 | 1.667 | 0.507 | 16 | 0 |

## Cycle-numbered comparison

Two-seed shared-isoform panel, averaged by MinTx mode.

| Cycle | mode | coverage-hit complete multi-iso | mean supported tx coverage | mean records / supported tx | single-record supported tx | extra records / supported tx | coverage purity | coverage split |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 870/871 | MinTx default | 1.000 | 0.963 | 3.333 | 0.000 | 2.333 | 1.000 | 0.000 |
| 873 | pair-graph pack | 1.000 | 0.963 | 1.500 | 0.542 | 0.500 | 1.000 | 0.000 |
| 874 | pair-graph union5 | 1.000 | 0.963 | 1.458 | 0.583 | 0.458 | 1.000 | 0.000 |
| 876 | union5 + max-size cap 1 | 1.000 | 0.963 | 1.729 | 0.354 | 0.729 | 1.000 | 0.000 |
| 877 | union5 + overlap bonus 500 | 1.000 | 0.963 | 1.750 | 0.396 | 0.750 | 1.000 | 0.000 |
| 877 | union5 + overlap bonus 2000 | 1.000 | 0.963 | 1.750 | 0.396 | 0.750 | 1.000 | 0.000 |
| 871 | isoform-pack upper bound | 1.000 | 0.963 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 |
| 870/871 | Trinity | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 |
| 870/871 | TransLiG | 1.000 | 0.996 | 1.062 | 0.938 | 0.062 | 1.000 | 0.000 |
| 870/871 | rnaSPAdes | 0.688 | 0.975 | 1.000 | 1.000 | 0.000 | 0.967 | 0.625 |
| 870/871 | RNA-Bloom | 0.000 | 0.464 | 0.500 | 0.500 | 0.000 | 0.167 | 0.500 |

## Interpretation

Exact overlap shape is useful as a diagnostic, but not yet a useful selection
bonus on this panel. The selected MinTx records are fragmented in a way that
rarely gives exact overlap paths longer than two records, and no selected pack
showed exact containment pairs at the 25 bp threshold. Rewarding the weak
overlap signal caused the selector to choose smaller packs while losing
single-record supported transcript recovery (`0.583 -> 0.396`).

Do not enable `--overlap-path-score-bonus` or `--containment-score-bonus` by
default. Keep the new diagnostics. The next productive direction is likely not
exact record overlap, but read-thread or splice/junction-like path consistency:
infer which records co-occur across an ordered chain even when the fragmented
records have no exact terminal overlap.
