# Cycle880 pair-graph candidate-consensus core

## Objective

Cycle879 showed that selecting shared-core records by raw anchor/read-pair
degree over-constrains isoform packs. Cycle880 tests a more path-cover-like
signal: infer shared-core records from co-occurrence across high-quality
candidate packs, then score candidates as `consensus core + variable branch`.

The goal is to move closer to transcript-assembler locus decomposition without
using truth labels.

## Implementation

Updated `bench/materialize_pair_graph_isoform_packs.py`.

New options:

```text
--candidate-core-records-per-group N
--candidate-core-min-fraction F
```

When `--candidate-core-records-per-group > 0`, the selector first builds the
usual read-pair-supported candidate packs. It then counts how often each record
appears across the passing candidate set, chooses up to `N` records with
occurrence fraction at least `F`, and rewrites each candidate's
`core_records` / `variable_records` diagnostics before selection. Existing
`--core-record-score-bonus`, `--target-variable-records`, and
`--variable-target-penalty` can then score these consensus-core features.

Defaults preserve previous behavior.

Updated `bench/test_materialize_pair_graph_isoform_packs.py` with regressions
for candidate-consensus core inference and consensus-core scoring.

## Verification

```bash
python3 -m py_compile \
  bench/materialize_pair_graph_isoform_packs.py \
  bench/test_materialize_pair_graph_isoform_packs.py

python3 -m unittest bench.test_materialize_pair_graph_isoform_packs
```

## Cycle880 run

Two-seed shared-isoform panel. Primary probes:

```bash
python3 bench/materialize_pair_graph_isoform_packs.py \
  --assembly <mintx_isoform_clean.fa> \
  --left <isoform_1.fq> \
  --right <isoform_2.fq> \
  --out <cycle880.fa> \
  --detail-out <cycle880.tsv> \
  --summary-out <cycle880.summary.tsv> \
  -k 25 \
  --min-anchor-kmers 3 \
  --min-pack-records 3 \
  --max-pack-records 4 \
  --max-packs-per-group 3 \
  --min-linked-pair-fraction 0.5 \
  --min-total-pair-link-reads 1 \
  --max-selected-jaccard 0.8 \
  --max-selected-union-records 5 \
  --candidate-core-records-per-group 2 \
  --candidate-core-min-fraction <0.5|0.7> \
  --core-record-score-bonus 1000 \
  --target-variable-records <1|2> \
  --variable-target-penalty 1000 \
  --spacer-bases 100
```

Evaluation used:

```bash
python3 bench/build_multi_hit_gene_isoform_leaderboard.py \
  --manifest work/cycle880_pair_graph_candidate_core/manifest_candcore2_f05_bonus1000_var1_pen1000.tsv \
  --outdir work/cycle880_pair_graph_candidate_core/eval_candcore2_f05_bonus1000_var1_pen1000 \
  --summary-out work/cycle880_pair_graph_candidate_core/cycle880_candcore2_f05_bonus1000_var1_pen1000_summary.tsv \
  --leaderboard-out work/cycle880_pair_graph_candidate_core/cycle880_candcore2_f05_bonus1000_var1_pen1000_leaderboard.tsv \
  --quality-metric eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction \
  -k 25 \
  --coverage-hit-min-transcript-kmer-fraction 0.90
```

## Pack diagnostics

Selected-pack means.

| Cycle | mode | seed | selected packs | mean records | mean core records | mean variable records | mean total pair links |
|---:|---|---|---:|---:|---:|---:|---:|
| 880 | candcore2 f0.5 var1 | seed773 | 24 | 3.042 | 1.417 | 1.625 | 535.500 |
| 880 | candcore2 f0.5 var1 | seed7 | 24 | 3.042 | 1.333 | 1.708 | 541.333 |
| 880 | candcore2 f0.5 var2 | seed773 | 24 | 3.125 | 1.208 | 1.917 | 582.250 |
| 880 | candcore2 f0.5 var2 | seed7 | 24 | 3.083 | 1.292 | 1.792 | 557.500 |
| 880 | candcore2 f0.7 var2 | seed773 | 24 | 3.000 | 0.000 | 3.000 | 519.458 |
| 880 | candcore2 f0.7 var2 | seed7 | 24 | 3.000 | 0.000 | 3.000 | 530.792 |

## Cycle-numbered comparison

Two-seed shared-isoform panel, averaged by MinTx mode.

| Cycle | mode | coverage-hit complete multi-iso | mean supported tx coverage | mean records / supported tx | single-record supported tx | extra records / supported tx | coverage purity | coverage split |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 870/871 | MinTx default | 1.000 | 0.963 | 3.333 | 0.000 | 2.333 | 1.000 | 0.000 |
| 873 | pair-graph pack | 1.000 | 0.963 | 1.500 | 0.542 | 0.500 | 1.000 | 0.000 |
| 874 | pair-graph union5 | 1.000 | 0.963 | 1.458 | 0.583 | 0.458 | 1.000 | 0.000 |
| 879 | top-anchor core2 var2 | 1.000 | 0.963 | 1.833 | 0.333 | 0.833 | 1.000 | 0.000 |
| 880 | candcore2 f0.5 var1 | 1.000 | 0.963 | 2.000 | 0.250 | 1.000 | 1.000 | 0.000 |
| 880 | candcore2 f0.5 var2 | 1.000 | 0.963 | 1.938 | 0.292 | 0.938 | 1.000 | 0.000 |
| 880 | candcore2 f0.7 var2 | 1.000 | 0.963 | 1.958 | 0.292 | 0.958 | 1.000 | 0.000 |
| 871 | isoform-pack upper bound | 1.000 | 0.963 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 |
| 870/871 | Trinity | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 |
| 870/871 | TransLiG | 1.000 | 0.996 | 1.062 | 0.938 | 0.062 | 1.000 | 0.000 |
| 870/871 | rnaSPAdes | 0.688 | 0.975 | 1.000 | 1.000 | 0.000 | 0.967 | 0.625 |
| 870/871 | RNA-Bloom | 0.000 | 0.464 | 0.500 | 0.500 | 0.000 | 0.167 | 0.500 |

## Interpretation

Candidate-consensus core did not improve the two-seed panel. It is slightly
different from the top-anchor core prior, but it still shrinks packs and lowers
single-record supported transcript recovery relative to Cycle874. At
`candidate_core_min_fraction = 0.7`, no selected pack retained consensus-core
records, showing that candidate co-occurrence is not stable enough under the
current candidate generator.

Do not enable candidate-core scoring by default. Keep the diagnostics and
options for future probes.

The next promising move is to stop treating the selected diagnostic pack itself
as the isoform unit. Instead, use the overlapping selected packs to build a
small per-gene set cover/path cover problem: preserve high-coverage shared
records, but emit isoform records by subtracting or partitioning redundant
records across selected packs. That targets the observed failure more directly:
the right sequence evidence is present, but the current materialized pack
duplicates too much shared sequence into each isoform call.
