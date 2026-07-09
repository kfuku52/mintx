# Cycle779 Read-Extension Guard Diagnostics

Cycle779 shifts the gene/isoform work from ID grouping back toward sequence
completion. Cycle778 already grouped many partial isoforms into better gene
clusters, but full-length transcript recovery remains the main bottleneck.

## Implementation

This cycle adds per-record diagnostics to the external read-supported terminal
extension probe:

- `bench/extend_terminal_reads.py --record-report PATH` now writes one TSV row
  per input record.
- The TSV records original/final headers, original/final length,
  prefix/suffix added bases, total added bases, prefix/suffix step counts, and
  whether the record changed.
- `bench/run_mintx_readext.py` now always passes this record report path to the
  extension helper and records that path in `mintx_readext.report.tsv`.

This does not change MinTx default assemblies. It creates the measurement hook
needed to learn a truth-free guard for the support-1 extension cases that can
convert partial transcripts to fuller calls but currently risk unsafe output.

## Final All-Tool Benchmark

Dataset: the Cycle775 seed773 isoform simulation.

```bash
CONDA_PREFIX=/opt/benchmark/user/miniforge3/envs/mintx-bench \
PATH=/opt/benchmark/user/miniforge3/envs/mintx-bench/bin:$PATH \
python3 bench/compare.py \
  --tools mintx,mintx_precise,rnaspades,trinity,rnabloom,translig \
  --outdir work/cycle779_gene_isoform_completion/run_final \
  --left work/cycle775_gene_isoform_split_sota/data/isoform_1.fq \
  --right work/cycle775_gene_isoform_split_sota/data/isoform_2.fq \
  --truth work/cycle775_gene_isoform_split_sota/data/isoform.transcripts.fa \
  --mintx-bin ./target/debug/mintx \
  --translig-bin bench/run_translig_container.sh \
  --k 25 \
  --min-count 2 \
  --min-len 120 \
  --threads 2 \
  --per-record-details \
  --per-transcript-details
```

| Cycle/run | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Uncontained | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 779-seed773 | mintx | ok | 0.941 | 16.3 MB | 48 | 0.125 | 0.125 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.500 | 1.000 | 0.792 | 0.375 | 0.809 |
| 779-seed773 | mintx_precise | ok | 0.914 | 16.2 MB | 16 | 0.000 | 0.000 | 0.708 | 0.000 | 0 | 1.000 | 0.000 | 0.125 | 1.000 | 0.500 | 0.125 | 0.750 |
| 779-seed773 | rnaspades | ok | 1.335 | 75.6 MB | 12 | 0.500 | 0.500 | 0.500 | 0.000 | 0 | 1.000 | 0.000 | 0.500 | 1.000 | 0.500 | 0.000 | 0.000 |
| 779-seed773 | trinity | ok | 42.679 | 628.5 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 779-seed773 | rnabloom | ok | 5.521 | 876.5 MB | 24 | 0.917 | 0.917 | 0.958 | 0.042 | 1 | 1.000 | 0.000 | 1.000 | 1.000 | 1.000 | 0.000 | 0.000 |
| 779-seed773 | translig | ok | 0.718 | 29.6 MB | 21 | 0.875 | 0.875 | 0.875 | 0.000 | 0 | 1.000 | 0.000 | 1.000 | 1.000 | 0.875 | 0.000 | 0.000 |

## Extra-Seed Check

Dataset: the Cycle775 seed7 isoform simulation.

| Cycle/run | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Uncontained | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 779-seed7 | mintx | ok | 0.881 | 16.4 MB | 43 | 0.000 | 0.000 | 0.958 | 0.000 | 0 | 1.000 | 0.000 | 0.625 | 1.000 | 0.750 | 0.250 | 0.764 |
| 779-seed7 | mintx_precise | ok | 0.913 | 16.3 MB | 18 | 0.000 | 0.000 | 0.708 | 0.000 | 0 | 1.000 | 0.000 | 0.286 | 0.875 | 0.542 | 0.000 | 0.737 |
| 779-seed7 | rnaspades | ok | 1.256 | 78.1 MB | 15 | 0.583 | 0.583 | 0.583 | 0.067 | 1 | 1.000 | 0.000 | 0.875 | 1.000 | 0.625 | 0.000 | 0.000 |
| 779-seed7 | trinity | ok | 42.875 | 628.6 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 779-seed7 | rnabloom | ok | 5.444 | 822.9 MB | 23 | 0.875 | 0.875 | 0.917 | 0.043 | 1 | 1.000 | 0.000 | 1.000 | 1.000 | 0.958 | 0.000 | 0.000 |
| 779-seed7 | translig | ok | 0.681 | 29.5 MB | 23 | 0.917 | 0.917 | 0.917 | 0.043 | 1 | 1.000 | 0.000 | 1.000 | 1.000 | 0.917 | 0.000 | 0.000 |

## Extension Probe

The direct support-1, bidirectional terminal extension probe was rerun on the
Cycle778 seed773 MinTx default FASTA with the new record report:

```bash
python3 bench/extend_terminal_reads.py \
  --assembly work/cycle778_gene_isoform_classification/run_final/mintx.fa \
  --left work/cycle775_gene_isoform_split_sota/data/isoform_1.fq \
  --right work/cycle775_gene_isoform_split_sota/data/isoform_2.fq \
  --out work/cycle779_gene_isoform_completion/direct_s1_120_with_records_seed773/mintx_direct_extend.fa \
  --report work/cycle779_gene_isoform_completion/direct_s1_120_with_records_seed773/mintx_direct_extend.report.tsv \
  --record-report work/cycle779_gene_isoform_completion/direct_s1_120_with_records_seed773/mintx_direct_extend.records.tsv \
  --k 25 \
  --min-anchor 35 \
  --max-overlap 140 \
  --min-support 1 \
  --suffix-min-support 1 \
  --min-raw-kmer-count 2 \
  --max-iters 20 \
  --max-add-per-side 120 \
  --suffix-max-add-per-side 120 \
  --direction both
```

| Cycle/run | Full | Full+contained | Partial/full | Chimeric | Uncontained | Isoform recall | Complete multi-iso gene | Gene split | Same-gene pair recall | Changed records | Prefix bases | Suffix bases |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 778-default | 0.125 | 0.125 | 1.000 | 0.000 | 0 | 0.792 | 0.375 | 0.500 | 0.809 | n/a | n/a | n/a |
| 779-direct-s1-120 | 0.167 | 0.167 | 1.000 | 0.042 | 2 | 0.917 | 0.625 | 0.500 | 0.809 | 47 | 1532 | 1792 |

The opportunity is real: direct terminal extension improves full recall,
called isoform recall, and complete multi-isoform gene recall. The blocker is
also real: the same support-1 setting introduces two uncontained records and a
nonzero chimeric rate. This remains a diagnostic, not a default.

## Interpretation

MinTx default remains much faster and lower-memory than Trinity, RNA-Bloom, and
rnaSPAdes on these two small isoform simulations, and it keeps zero gene merges
and zero chimeric/uncontained records. It is not SOTA for gene/isoform split
yet because sequence completion is still weak: full recall and complete
multi-isoform gene recall trail Trinity, RNA-Bloom, and TransLiG.

Cycle779 therefore makes progress by exposing the missing safety signal rather
than by promoting an unsafe extension. The next cycle should join
`mintx_direct_extend.records.tsv` to per-record truth labels, then derive a
truth-free guard over added bases, step count, source support, same-component
containment, and terminal gap closure that keeps the full/isoform gains while
returning uncontained and chimeric output to zero.

## Verification

```bash
cargo build
python3 -m py_compile bench/extend_terminal_reads.py bench/run_mintx_readext.py
python3 -m unittest bench.test_extend_terminal_reads bench.test_run_mintx_readext
python3 bench/compare.py ... --tools mintx,mintx_precise,rnaspades,trinity,rnabloom,translig
```

All verification commands passed.
