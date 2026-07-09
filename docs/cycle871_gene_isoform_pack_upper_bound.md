# Cycle871 gene/isoform pack upper bound

## Objective

Cycle871 follows the Cycle870 fragmentation finding. MinTx already groups the
right records into the right gene-like groups on the two-seed isoform panel, but
each supported transcript needs multiple records. This cycle asks whether those
records can be identified as a per-isoform pack, and how much of the remaining
gap is grouping/ID-level versus true missing bridge sequence.

## Implementation

Updated `bench/evaluate_gene_isoform_calls.py`.

Coverage-hit diagnostics now report:

- `supported_transcript_min_cover_record_ids`

This field lists the greedy set-cover record IDs used to explain each
coverage-hit truth transcript inside an output gene group. It complements the
Cycle870 count metric:

- `supported_transcript_min_cover_records`

Added `bench/materialize_coverage_hit_isoform_packs.py`.

The materializer reads a MinTx assembly plus coverage-hit diagnostics and emits
diagnostic isoform-pack records. Each pack joins the greedy min-cover records
with an `N` spacer, so it does not create artificial cross-boundary k-mers. This
is truth-assisted and diagnostic-only: it establishes the classification/packing
upper bound, not a production transcript sequence.

Added `bench/test_materialize_coverage_hit_isoform_packs.py`.

## Verification

```bash
python3 -m py_compile \
  bench/evaluate_gene_isoform_calls.py \
  bench/materialize_coverage_hit_isoform_packs.py \
  bench/test_materialize_coverage_hit_isoform_packs.py \
  bench/test_evaluate_gene_isoform_calls.py

python3 -m unittest \
  bench.test_evaluate_gene_isoform_calls \
  bench.test_materialize_coverage_hit_isoform_packs
```

## Cycle871 runs

Regenerated the Cycle818/Cycle870 two-seed all-tool gene/isoform table with the
new diagnostic column:

```bash
python3 bench/build_multi_hit_gene_isoform_leaderboard.py \
  --manifest work/cycle818_coverage_hit_gene_isoform/manifest.tsv \
  --outdir work/cycle871_group_isoform_pack_upper_bound/eval_base \
  --summary-out work/cycle871_group_isoform_pack_upper_bound/cycle871_base_summary.tsv \
  --leaderboard-out work/cycle871_group_isoform_pack_upper_bound/cycle871_base_leaderboard.tsv \
  --quality-metric eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction \
  -k 25 \
  --coverage-hit-min-transcript-kmer-fraction 0.90
```

Materialized diagnostic MinTx packs:

```bash
python3 bench/materialize_coverage_hit_isoform_packs.py \
  --assembly work/cycle814_mintx_isoform_clean_compare/mintx_isoform_clean.fa \
  --coverage-hit work/cycle871_group_isoform_pack_upper_bound/eval_base/001_cycle817_seed773_mintx_isoform_clean.gene_isoform.coverage_hit.tsv \
  --out work/cycle871_group_isoform_pack_upper_bound/seed773_mintx_isoform_packs.fa \
  --summary-out work/cycle871_group_isoform_pack_upper_bound/seed773_mintx_isoform_packs.summary.tsv \
  --spacer-bases 100

python3 bench/materialize_coverage_hit_isoform_packs.py \
  --assembly work/cycle816_seed7_mintx_isoform_clean/mintx_isoform_clean.fa \
  --coverage-hit work/cycle871_group_isoform_pack_upper_bound/eval_base/006_cycle817_seed7_mintx_isoform_clean.gene_isoform.coverage_hit.tsv \
  --out work/cycle871_group_isoform_pack_upper_bound/seed7_mintx_isoform_packs.fa \
  --summary-out work/cycle871_group_isoform_pack_upper_bound/seed7_mintx_isoform_packs.summary.tsv \
  --spacer-bases 100
```

Pack summaries:

| Cycle | seed | input records | output records | packed records | supported transcript rows | multi-record pack rows | missing record rows |
|---:|---|---:|---:|---:|---:|---:|---:|
| 871 | seed773 | 53 | 77 | 24 | 24 | 24 | 0 |
| 871 | seed7 | 54 | 78 | 24 | 24 | 24 | 0 |

## Cycle-numbered comparison

Two-seed shared-isoform panel, averaged by tool or MinTx variant.

| Cycle | tool / mode | groups | records | coverage-hit complete multi-iso | mean supported tx coverage | mean records / supported tx | single-record supported tx | extra records / supported tx | coverage purity | coverage split | multi-hit complete | chimeric | seconds | peak RSS |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 870/871 | mintx_isoform_clean | 2 | 53.5 | 1.000 | 0.963 | 3.333 | 0.000 | 2.333 | 1.000 | 0.000 | 1.000 | 0.000 | 0.105 | 10,848,256 |
| 871 | mintx exact-overlap stitch | 2 | n/a | 1.000 | 0.963 | 2.000 | 0.000 | 1.000 | 1.000 | 0.000 | 1.000 | n/a | n/a | n/a |
| 871 | mintx isoform-pack upper bound | 2 | n/a | 1.000 | 0.963 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 | 1.000 | diagnostic | n/a | n/a |
| 870/871 | trinity | 2 | 24.0 | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 | 1.000 | 0.000 | 44.861 | 659,087,360 |
| 870/871 | translig | 2 | 22.0 | 1.000 | 0.996 | 1.062 | 0.938 | 0.062 | 1.000 | 0.000 | 0.875 | 0.022 | 0.769 | 30,949,376 |
| 870/871 | rnaspades | 2 | 13.5 | 0.688 | 0.975 | 1.000 | 1.000 | 0.000 | 0.967 | 0.625 | 0.000 | 0.033 | 1.498 | 81,264,640 |
| 870/871 | rnabloom | 2 | 23.5 | 0.000 | 0.464 | 0.500 | 0.500 | 0.000 | 0.167 | 0.500 | 0.000 | 0.043 | 5.378 | 887,169,024 |

The exact-overlap stitch is truth-free and reduces fragmentation from `3.333`
to `2.000` records per supported transcript, but it still cannot produce a
single record per transcript. The diagnostic pack upper bound reaches Trinity's
single-record classification score, proving the coverage-hit records are
identifiable as transcript-specific packs.

Sequence-level evaluation of the pack FASTA is intentionally not used as a
production claim. The `N` spacer packs raise mean transcript coverage to about
`0.996`, but also produce high uncontained/path-chimeric rates because the
spacer is not real bridge sequence.

## Interpretation

Cycle871 narrows the remaining SOTA gap:

1. The output gene groups are already pure and unsplit on this panel.
2. Exact-overlap consolidation helps but is insufficient.
3. A per-transcript pack exists for every supported transcript.
4. The missing production feature is to replace the diagnostic `N` spacers with
   real, read/pair-supported bridge paths.

The next implementation should therefore move from truth-assisted pack IDs to a
truth-free within-gene path phaser. The target signal is the same set of records
identified here, but selected by read-thread/pair-link compatibility and then
bridged by existing component graph paths or mate-supported terminal segments.
