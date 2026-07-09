# Cycle870 gene/isoform fragmentation metrics

## Objective

Cycle870 adds a stricter gene/isoform evaluation axis for the current SOTA push:
when an output gene group covers a truth transcript, how many output records are
needed to explain that coverage?

The existing Cycle818 coverage-hit metric correctly recognizes that MinTx often
places the right partial records in the right gene group. It does not, however,
distinguish a Trinity-like single isoform record from a fragmented MinTx group
that needs several records to cover the same isoform. This cycle makes that gap
explicit.

## External implementation context

The competing tools mostly aim to emit transcript/isoform paths, not just
correct gene-level bins:

- Trinity partitions RNA-seq data into de Bruijn graph components and processes
  each component to extract full-length splicing isoforms.
- rnaSPAdes builds on SPAdes graph simplification for transcriptome assembly.
- TransLiG phases transcript paths with weighted line-graph iteration.

References:

- Trinity paper: https://pmc.ncbi.nlm.nih.gov/articles/PMC3571712/
- Trinity wiki overview: https://github.com/trinityrnaseq/trinityrnaseq/wiki
- rnaSPAdes paper: https://academic.oup.com/gigascience/article/8/9/giz100/5559527
- rnaSPAdes docs: https://ablab.github.io/spades/rna.html
- TransLiG paper: https://pmc.ncbi.nlm.nih.gov/articles/PMC6480747/

## Implementation

Updated `bench/evaluate_gene_isoform_calls.py`.

For every output gene group and truth transcript:

1. compute the group-union covered transcript k-mers;
2. collect each output record's shared k-mers with that transcript;
3. greedily estimate the minimum number of records needed to cover the group's
   recovered transcript k-mers.

New metrics:

- `coverage_hit_mean_records_per_supported_transcript`
- `coverage_hit_single_record_supported_transcript_fraction`
- `coverage_hit_mean_extra_records_per_supported_transcript`

Updated `bench/summarize_tool_leaderboard.py` so these fields are ranked in
tool leaderboards.

Updated coverage-hit diagnostics with:

- `mean_min_cover_records_per_supported_transcript`
- `single_record_supported_transcript_fraction`
- `supported_transcript_min_cover_records`

## Verification

```bash
python3 -m py_compile \
  bench/evaluate_gene_isoform_calls.py \
  bench/summarize_tool_leaderboard.py \
  bench/build_multi_hit_gene_isoform_leaderboard.py \
  bench/test_evaluate_gene_isoform_calls.py

python3 -m unittest \
  bench.test_evaluate_gene_isoform_calls \
  bench.test_summarize_tool_leaderboard \
  bench.test_build_multi_hit_gene_isoform_leaderboard
```

## Cycle870 run

```bash
python3 bench/build_multi_hit_gene_isoform_leaderboard.py \
  --manifest work/cycle818_coverage_hit_gene_isoform/manifest.tsv \
  --outdir work/cycle870_gene_isoform_fragmentation/eval \
  --summary-out work/cycle870_gene_isoform_fragmentation/cycle870_two_seed_summary.tsv \
  --leaderboard-out work/cycle870_gene_isoform_fragmentation/cycle870_two_seed_leaderboard.tsv \
  --quality-metric eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction \
  -k 25 \
  --coverage-hit-min-transcript-kmer-fraction 0.90
```

Outputs:

- `work/cycle870_gene_isoform_fragmentation/cycle870_two_seed_summary.tsv`
- `work/cycle870_gene_isoform_fragmentation/cycle870_two_seed_leaderboard.tsv`
- `work/cycle870_gene_isoform_fragmentation/eval/*.gene_isoform.coverage_hit.tsv`

## Cycle-numbered comparison

Two-seed shared-isoform panel, averaged by tool.

| Cycle | tool | groups | records | coverage-hit complete multi-iso | mean supported tx coverage | mean records / supported tx | single-record supported tx | extra records / supported tx | coverage purity | coverage split | multi-hit complete | chimeric | seconds | peak RSS |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 870 | mintx_isoform_clean | 2 | 53.5 | 1.000 | 0.963 | 3.333 | 0.000 | 2.333 | 1.000 | 0.000 | 1.000 | 0.000 | 0.105 | 10,848,256 |
| 870 | trinity | 2 | 24.0 | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 | 1.000 | 0.000 | 44.861 | 659,087,360 |
| 870 | translig | 2 | 22.0 | 1.000 | 0.996 | 1.062 | 0.938 | 0.062 | 1.000 | 0.000 | 0.875 | 0.022 | 0.769 | 30,949,376 |
| 870 | rnaspades | 2 | 13.5 | 0.688 | 0.975 | 1.000 | 1.000 | 0.000 | 0.967 | 0.625 | 0.000 | 0.033 | 1.498 | 81,264,640 |
| 870 | rnabloom | 2 | 23.5 | 0.000 | 0.464 | 0.500 | 0.500 | 0.000 | 0.167 | 0.500 | 0.000 | 0.043 | 5.378 | 887,169,024 |

Leaderboard with
`eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction`:

| Cycle | tool | mean quality rank | quality-win groups | speed-win groups | RSS-win groups |
|---:|---|---:|---:|---:|---:|
| 870 | rnaspades | 1.0 | 2 | 0 | 0 |
| 870 | trinity | 1.0 | 2 | 0 | 0 |
| 870 | rnabloom | 2.5 | 1 | 0 | 0 |
| 870 | translig | 3.5 | 0 | 0 | 0 |
| 870 | mintx_isoform_clean | 4.5 | 0 | 2 | 2 |

## Interpretation

This cycle explains why MinTx can look SOTA-like under coverage-hit
gene/isoform metrics but still lag Trinity-like assemblers in isoform output
quality. MinTx places the right records into the right gene groups, but a
supported transcript currently needs about `3.333` records on average in this
panel, and no supported transcript is explained by a single record.

The next implementation target should therefore be a within-gene isoform-path
consolidator: for each pure output gene group, phase the existing records into
one record per supported transcript using pair/read-thread evidence and exact
overlap/contained-edge constraints. This is closer to Trinity Butterfly and
TransLiG path phasing than to another gene-regrouping rule.
