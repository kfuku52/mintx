# Cycle882 suppress source records used by packs

## Objective

Cycle881 showed that dropping shared records from later selected packs is too
destructive. Cycle882 tests a different hypothesis: perhaps
`mean records / supported transcript` remains high because original component
records stay in the output alongside the materialized pair-graph packs. If so,
omitting source records that are already represented by selected packs should
improve the coverage-hit single-record metric without removing shared sequence
from the packs themselves.

## Implementation

Updated `bench/materialize_pair_graph_isoform_packs.py`.

New option:

```text
--suppress-packed-source-records
```

When enabled, original assembly records used by selected materialized packs are
omitted from the output FASTA. The pack sequence is unchanged, so shared
sequence can still be reused inside each materialized pack. The summary now
reports:

- `suppress_packed_source_records`
- `suppressed_source_records`

The summary `output_records` field now reflects the actual FASTA output after
source suppression.

Updated `bench/test_materialize_pair_graph_isoform_packs.py` with a regression
that verifies source records used by a selected pack are omitted while unrelated
source records remain.

## Verification

```bash
python3 -m py_compile \
  bench/materialize_pair_graph_isoform_packs.py \
  bench/test_materialize_pair_graph_isoform_packs.py

python3 -m unittest bench.test_materialize_pair_graph_isoform_packs
```

## Cycle882 run

Two-seed shared-isoform panel:

```bash
python3 bench/materialize_pair_graph_isoform_packs.py \
  --assembly <mintx_isoform_clean.fa> \
  --left <isoform_1.fq> \
  --right <isoform_2.fq> \
  --out <cycle882.fa> \
  --detail-out <cycle882.tsv> \
  --summary-out <cycle882.summary.tsv> \
  -k 25 \
  --min-anchor-kmers 3 \
  --min-pack-records 3 \
  --max-pack-records 4 \
  --max-packs-per-group 3 \
  --min-linked-pair-fraction 0.5 \
  --min-total-pair-link-reads 1 \
  --max-selected-jaccard 0.8 \
  --max-selected-union-records 5 \
  --suppress-packed-source-records \
  --spacer-bases 100
```

Evaluation:

```bash
python3 bench/build_multi_hit_gene_isoform_leaderboard.py \
  --manifest work/cycle882_pair_graph_suppress_sources/manifest_suppress_sources.tsv \
  --outdir work/cycle882_pair_graph_suppress_sources/eval_suppress_sources \
  --summary-out work/cycle882_pair_graph_suppress_sources/cycle882_suppress_sources_summary.tsv \
  --leaderboard-out work/cycle882_pair_graph_suppress_sources/cycle882_suppress_sources_leaderboard.tsv \
  --quality-metric eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction \
  -k 25 \
  --coverage-hit-min-transcript-kmer-fraction 0.90
```

## Output diagnostics

| Cycle | mode | seed | input records | selected packs | suppressed source records | actual output records |
|---:|---|---|---:|---:|---:|---:|
| 882 | suppress packed source records | seed773 | 53 | 24 | 40 | 37 |
| 882 | suppress packed source records | seed7 | 54 | 24 | 40 | 38 |

## Cycle-numbered comparison

Two-seed shared-isoform panel, averaged by MinTx mode.

| Cycle | mode | coverage-hit complete multi-iso | mean supported tx coverage | mean records / supported tx | single-record supported tx | extra records / supported tx | coverage purity | coverage split |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 870/871 | MinTx default | 1.000 | 0.963 | 3.333 | 0.000 | 2.333 | 1.000 | 0.000 |
| 873 | pair-graph pack | 1.000 | 0.963 | 1.500 | 0.542 | 0.500 | 1.000 | 0.000 |
| 874 | pair-graph union5 | 1.000 | 0.963 | 1.458 | 0.583 | 0.458 | 1.000 | 0.000 |
| 881 | drop selected shared min1 | 1.000 | 0.963 | 1.729 | 0.354 | 0.729 | 1.000 | 0.000 |
| 882 | suppress packed source records | 1.000 | 0.963 | 1.458 | 0.583 | 0.458 | 1.000 | 0.000 |
| 871 | isoform-pack upper bound | 1.000 | 0.963 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 |
| 870/871 | Trinity | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 |
| 870/871 | TransLiG | 1.000 | 0.996 | 1.062 | 0.938 | 0.062 | 1.000 | 0.000 |
| 870/871 | rnaSPAdes | 0.688 | 0.975 | 1.000 | 1.000 | 0.000 | 0.967 | 0.625 |
| 870/871 | RNA-Bloom | 0.000 | 0.464 | 0.500 | 0.500 | 0.000 | 0.167 | 0.500 |

## Interpretation

Suppressing original source records did not improve the coverage-hit
single-record metric. It removed 40 source records per seed and reduced the
FASTA size from 77/78 records to 37/38 records, but the mean records per
supported transcript stayed exactly at Cycle874's `1.458` and single-record
supported transcript fraction stayed `0.583`.

This rules out the simple explanation that original component records are
inflating the metric. The remaining extra records are caused by overlap among
the materialized pair-graph packs themselves. In other words, the output is
already compact enough at the source-record level; the hard problem is that the
selected packs are not one-to-one with transcript isoforms.

Do not enable `--suppress-packed-source-records` by default for quality. It may
still be useful as an output compaction option, but it is not a path to SOTA
isoform recall.

The next step should directly reduce pack-to-pack isoform redundancy: select a
set of materialized packs that are mutually transcript-specific, or split pack
content into path-level isoform objects where shared sequence is reused without
creating multiple records that cover the same transcript.
