# Cycle878 pair-graph link-leakage score

## Objective

Cycle877 showed that exact record overlap is too sparse to drive isoform-pack
selection. Cycle878 tests a graph-path consistency signal closer to how other
transcript assemblers use locus graphs: a candidate path should have strong
internal read-pair links and fewer links from its records to outside same-gene
records.

The goal is to reduce over-contained packs without using truth labels.

## Implementation

Updated `bench/materialize_pair_graph_isoform_packs.py`.

New detail TSV diagnostics:

- `external_pair_link_reads`
- `internal_pair_link_fraction`

New options:

```text
--external-link-penalty X
--internal-link-fraction-bonus X
```

Defaults are `0`, preserving the Cycle874/Cycle877 selection behavior unless
the new scoring terms are explicitly enabled.

Updated `bench/test_materialize_pair_graph_isoform_packs.py` with regressions
for candidate leakage diagnostics and penalty-driven selection on a small
synthetic locus.

## Verification

```bash
python3 -m py_compile \
  bench/materialize_pair_graph_isoform_packs.py \
  bench/test_materialize_pair_graph_isoform_packs.py

python3 -m unittest bench.test_materialize_pair_graph_isoform_packs
```

## Cycle878 run

Two-seed shared-isoform panel. Primary leakage sweep:

```bash
python3 bench/materialize_pair_graph_isoform_packs.py \
  --assembly <mintx_isoform_clean.fa> \
  --left <isoform_1.fq> \
  --right <isoform_2.fq> \
  --out <cycle878.fa> \
  --detail-out <cycle878.tsv> \
  --summary-out <cycle878.summary.tsv> \
  -k 25 \
  --min-anchor-kmers 3 \
  --min-pack-records 3 \
  --max-pack-records 4 \
  --max-packs-per-group 3 \
  --min-linked-pair-fraction 0.5 \
  --min-total-pair-link-reads 1 \
  --max-selected-jaccard 0.8 \
  --max-selected-union-records 5 \
  --external-link-penalty <0.5|1|2> \
  --spacer-bases 100
```

One internal-fraction bonus probe was also run:

```text
--internal-link-fraction-bonus 1000
```

Evaluation used:

```bash
python3 bench/build_multi_hit_gene_isoform_leaderboard.py \
  --manifest work/cycle878_pair_graph_link_leakage/manifest_ext0p5.tsv \
  --outdir work/cycle878_pair_graph_link_leakage/eval_ext0p5 \
  --summary-out work/cycle878_pair_graph_link_leakage/cycle878_ext0p5_summary.tsv \
  --leaderboard-out work/cycle878_pair_graph_link_leakage/cycle878_ext0p5_leaderboard.tsv \
  --quality-metric eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction \
  -k 25 \
  --coverage-hit-min-transcript-kmer-fraction 0.90
```

## Pack diagnostics

Selected-pack means.

| Cycle | mode | seed | selected packs | mean records | mean total pair links | mean external pair links | mean internal link fraction |
|---:|---|---|---:|---:|---:|---:|---:|
| 878 | external penalty 0.5 | seed773 | 24 | 3.333 | 626.792 | 721.542 | 0.468 |
| 878 | external penalty 0.5 | seed7 | 24 | 3.292 | 624.042 | 694.292 | 0.472 |
| 878 | external penalty 1 | seed773 | 24 | 3.333 | 626.792 | 721.542 | 0.468 |
| 878 | external penalty 1 | seed7 | 24 | 3.292 | 624.042 | 694.292 | 0.472 |
| 878 | external penalty 2 | seed773 | 24 | 3.333 | 631.833 | 712.333 | 0.472 |
| 878 | external penalty 2 | seed7 | 24 | 3.292 | 624.042 | 694.292 | 0.472 |

## Cycle-numbered comparison

Two-seed shared-isoform panel, averaged by MinTx mode.

| Cycle | mode | coverage-hit complete multi-iso | mean supported tx coverage | mean records / supported tx | single-record supported tx | extra records / supported tx | coverage purity | coverage split |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 870/871 | MinTx default | 1.000 | 0.963 | 3.333 | 0.000 | 2.333 | 1.000 | 0.000 |
| 873 | pair-graph pack | 1.000 | 0.963 | 1.500 | 0.542 | 0.500 | 1.000 | 0.000 |
| 874 | pair-graph union5 | 1.000 | 0.963 | 1.458 | 0.583 | 0.458 | 1.000 | 0.000 |
| 877 | union5 + overlap bonus 500 | 1.000 | 0.963 | 1.750 | 0.396 | 0.750 | 1.000 | 0.000 |
| 878 | union5 + external penalty 0.5 | 1.000 | 0.963 | 1.750 | 0.396 | 0.750 | 1.000 | 0.000 |
| 878 | union5 + external penalty 1 | 1.000 | 0.963 | 1.750 | 0.396 | 0.750 | 1.000 | 0.000 |
| 878 | union5 + external penalty 2 | 1.000 | 0.963 | 1.750 | 0.396 | 0.750 | 1.000 | 0.000 |
| 878 | union5 + internal-fraction bonus 1000 | 1.000 | 0.963 | 1.750 | 0.396 | 0.750 | 1.000 | 0.000 |
| 871 | isoform-pack upper bound | 1.000 | 0.963 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 |
| 870/871 | Trinity | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 |
| 870/871 | TransLiG | 1.000 | 0.996 | 1.062 | 0.938 | 0.062 | 1.000 | 0.000 |
| 870/871 | rnaSPAdes | 0.688 | 0.975 | 1.000 | 1.000 | 0.000 | 0.967 | 0.625 |
| 870/871 | RNA-Bloom | 0.000 | 0.464 | 0.500 | 0.500 | 0.000 | 0.167 | 0.500 |

## Interpretation

The new diagnostics are useful, but the simple leakage score is not a good
selector. External links are not pure noise in this isoform panel: shared-core
records naturally link to alternative isoform-specific records. Penalizing those
links pushes the selector toward smaller, more isolated packs and lowers
single-record supported transcript recovery from Cycle874's `0.583` to `0.396`.

Do not enable `--external-link-penalty` or `--internal-link-fraction-bonus` by
default.

The next step should keep shared-core records rather than penalizing them. A
more promising direction is to identify a per-gene shared-core set and then
select isoform packs as `shared core + one compatible variable branch`, using
read-pair links to cluster branch records instead of scoring every record in the
pack as equally specific.
