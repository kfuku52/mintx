# Cycle879 pair-graph shared-core branch score

## Objective

Cycle878 showed that penalizing read-pair links to outside same-gene records is
too blunt: shared-core records naturally link to multiple alternative
isoform-specific records. Cycle879 tests the next structural idea directly:
identify a small shared-core record set per output gene, then score candidate
packs by how well they look like `shared core + variable branch`.

This follows the broad locus-decomposition strategy used by transcript
assemblers that separate constitutive path sequence from alternative branches,
while keeping this cycle truth-free.

## Implementation

Updated `bench/materialize_pair_graph_isoform_packs.py`.

New detail TSV diagnostics:

- `core_record_count`
- `core_records`
- `variable_record_count`
- `variable_records`

New options:

```text
--core-records-per-group N
--core-record-score-bonus X
--target-variable-records N
--variable-target-penalty X
```

Core records are selected per output gene by high read-anchor count, then
read-pair degree, then record id. Defaults are `0`, so Cycle874/Cycle877/Cycle878
selection behavior is preserved unless scoring is explicitly enabled.

Updated `bench/test_materialize_pair_graph_isoform_packs.py` with regressions
for core/variable diagnostics and target-variable scoring.

## Verification

```bash
python3 -m py_compile \
  bench/materialize_pair_graph_isoform_packs.py \
  bench/test_materialize_pair_graph_isoform_packs.py

python3 -m unittest bench.test_materialize_pair_graph_isoform_packs
```

## Cycle879 run

Two-seed shared-isoform panel. Primary probes:

```bash
python3 bench/materialize_pair_graph_isoform_packs.py \
  --assembly <mintx_isoform_clean.fa> \
  --left <isoform_1.fq> \
  --right <isoform_2.fq> \
  --out <cycle879.fa> \
  --detail-out <cycle879.tsv> \
  --summary-out <cycle879.summary.tsv> \
  -k 25 \
  --min-anchor-kmers 3 \
  --min-pack-records 3 \
  --max-pack-records 4 \
  --max-packs-per-group 3 \
  --min-linked-pair-fraction 0.5 \
  --min-total-pair-link-reads 1 \
  --max-selected-jaccard 0.8 \
  --max-selected-union-records 5 \
  --core-records-per-group 2 \
  --core-record-score-bonus <1000|2000> \
  --target-variable-records <1|2> \
  --variable-target-penalty <500|1000> \
  --spacer-bases 100
```

Evaluation used:

```bash
python3 bench/build_multi_hit_gene_isoform_leaderboard.py \
  --manifest work/cycle879_pair_graph_core_branch/manifest_core2_bonus1000_var1_pen1000.tsv \
  --outdir work/cycle879_pair_graph_core_branch/eval_core2_bonus1000_var1_pen1000 \
  --summary-out work/cycle879_pair_graph_core_branch/cycle879_core2_bonus1000_var1_pen1000_summary.tsv \
  --leaderboard-out work/cycle879_pair_graph_core_branch/cycle879_core2_bonus1000_var1_pen1000_leaderboard.tsv \
  --quality-metric eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction \
  -k 25 \
  --coverage-hit-min-transcript-kmer-fraction 0.90
```

## Pack diagnostics

Selected-pack means.

| Cycle | mode | seed | selected packs | mean records | mean core records | mean variable records | mean total pair links |
|---:|---|---|---:|---:|---:|---:|---:|
| 879 | core2 bonus1000 var1 penalty1000 | seed773 | 24 | 3.042 | 1.583 | 1.458 | 541.583 |
| 879 | core2 bonus1000 var1 penalty1000 | seed7 | 24 | 3.083 | 1.625 | 1.458 | 550.208 |
| 879 | core2 bonus1000 var2 penalty1000 | seed773 | 24 | 3.292 | 1.583 | 1.708 | 601.542 |
| 879 | core2 bonus1000 var2 penalty1000 | seed7 | 24 | 3.292 | 1.583 | 1.708 | 619.292 |
| 879 | core2 bonus2000 var1 penalty500 | seed773 | 24 | 3.042 | 1.750 | 1.292 | 535.167 |
| 879 | core2 bonus2000 var1 penalty500 | seed7 | 24 | 3.083 | 1.708 | 1.375 | 550.042 |

## Cycle-numbered comparison

Two-seed shared-isoform panel, averaged by MinTx mode.

| Cycle | mode | coverage-hit complete multi-iso | mean supported tx coverage | mean records / supported tx | single-record supported tx | extra records / supported tx | coverage purity | coverage split |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 870/871 | MinTx default | 1.000 | 0.963 | 3.333 | 0.000 | 2.333 | 1.000 | 0.000 |
| 873 | pair-graph pack | 1.000 | 0.963 | 1.500 | 0.542 | 0.500 | 1.000 | 0.000 |
| 874 | pair-graph union5 | 1.000 | 0.963 | 1.458 | 0.583 | 0.458 | 1.000 | 0.000 |
| 878 | union5 + external penalty 1 | 1.000 | 0.963 | 1.750 | 0.396 | 0.750 | 1.000 | 0.000 |
| 879 | core2 bonus1000 var1 penalty1000 | 1.000 | 0.963 | 2.000 | 0.208 | 1.000 | 1.000 | 0.000 |
| 879 | core2 bonus1000 var2 penalty1000 | 1.000 | 0.963 | 1.833 | 0.333 | 0.833 | 1.000 | 0.000 |
| 879 | core2 bonus2000 var1 penalty500 | 1.000 | 0.963 | 2.021 | 0.188 | 1.021 | 1.000 | 0.000 |
| 871 | isoform-pack upper bound | 1.000 | 0.963 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 |
| 870/871 | Trinity | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 |
| 870/871 | TransLiG | 1.000 | 0.996 | 1.062 | 0.938 | 0.062 | 1.000 | 0.000 |
| 870/871 | rnaSPAdes | 0.688 | 0.975 | 1.000 | 1.000 | 0.000 | 0.967 | 0.625 |
| 870/871 | RNA-Bloom | 0.000 | 0.464 | 0.500 | 0.500 | 0.000 | 0.167 | 0.500 |

## Interpretation

The shared-core/variable diagnostics are useful, but the simple top-anchor core
selector is not sufficient. Scoring toward `core + one variable branch` shrinks
selected packs and worsens single-record supported transcript recovery
(`0.583 -> 0.208` in the strongest variable-1 setting).

The likely issue is that high-anchor records are not always the biological
constitutive core needed for full isoform reconstruction. Some records with
high anchor count are central because they are long or over-merged, and some
true shared sequence may be split across multiple lower-anchor records. Counting
top records as core therefore over-constrains the pack.

Do not enable core/variable scoring by default. Keep the diagnostics.

The next step should infer core and branches from selected-pack co-occurrence
rather than raw anchor count: find records that appear in many high-quality
candidate packs, then form branch clusters from records that co-occur with that
consensus core but conflict with each other. That is closer to path cover
decomposition than a scalar top-anchor prior.
