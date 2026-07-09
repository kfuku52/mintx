# Cycle775 Gene/Isoform Split Shared-Seed Grouping

Cycle775 continues the gene/isoform split work from Cycle774. The target was to
move MinTx closer to SOTA gene/isoform calling without accepting gene merges or
chimeric records.

## Implementation

Cycle774 introduced conservative grouping for primary unitig FASTA IDs using
sequence blocks, terminal overlap, paired-read support, and coverage
compatibility. Cycle775 adds one more safe grouping signal:

- canonical shared-seed fraction between records
- at least 24 shared 24-mer seeds
- shared-seed fraction at least 0.60 against the shorter seed set
- coverage compatibility still required, with max mean-coverage ratio 4

This catches records that share many canonical k-mers, including
reverse-complement-oriented fragments, even when they do not have a long exact
same-orientation substring or terminal overlap. The emitted sequences are still
unchanged; only gene/isoform IDs are affected.

New Rust tests cover:

- grouping canonical-kmer-shared records as isoforms
- refusing to group coverage-discordant shared-seed records

## Main Benchmark

Dataset: the Cycle774 seed773 isoform simulation.

```bash
./target/debug/mintx simulate \
  -o work/cycle775_gene_isoform_split_sota/data/isoform \
  --model isoform \
  --genes 8 \
  --isoforms-per-gene 3 \
  --exons-per-gene 5 \
  --exon-len-min 100 \
  --exon-len-max 180 \
  --fragments 6000 \
  --read-len 100 \
  --frag-mean 240 \
  --expression-model geometric \
  --expression-dynamic-range 8 \
  --seed 773
```

Final all-tool comparison:

```bash
CONDA_PREFIX=/opt/benchmark/user/miniforge3/envs/mintx-bench \
PATH=/opt/benchmark/user/miniforge3/envs/mintx-bench/bin:$PATH \
python3 bench/compare.py \
  --tools mintx,mintx_precise,rnaspades,trinity,rnabloom,translig \
  --outdir work/cycle775_gene_isoform_split_sota/run_final \
  --left work/cycle775_gene_isoform_split_sota/data/isoform_1.fq \
  --right work/cycle775_gene_isoform_split_sota/data/isoform_2.fq \
  --truth work/cycle775_gene_isoform_split_sota/data/isoform.transcripts.fa \
  --mintx-bin ./target/debug/mintx \
  --translig-bin bench/run_translig_container.sh \
  --k 25 \
  --min-count 2 \
  --min-len 120 \
  --threads 2
```

Results:

| Cycle/run | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 775-seed773 | mintx | ok | 0.995 | 16.2 MB | 48 | 0.125 | 0.125 | 1.000 | 0.000 | 1.000 | 0.000 | 0.625 | 1.000 | 0.792 | 0.250 | 0.656 |
| 775-seed773 | mintx_precise | ok | 0.887 | 16.3 MB | 16 | 0.000 | 0.000 | 0.708 | 0.000 | 1.000 | 0.000 | 0.125 | 1.000 | 0.500 | 0.125 | 0.750 |
| 775-seed773 | rnaspades | ok | 1.656 | 75.6 MB | 12 | 0.500 | 0.500 | 0.500 | 0.000 | 1.000 | 0.000 | 0.500 | 1.000 | 0.500 | 0.000 | 0.000 |
| 775-seed773 | trinity | ok | 47.197 | 628.6 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 775-seed773 | rnabloom | ok | 5.751 | 837.9 MB | 24 | 0.917 | 0.917 | 0.958 | 0.042 | 1.000 | 0.000 | 1.000 | 1.000 | 1.000 | 0.000 | 0.000 |
| 775-seed773 | translig | ok | 0.720 | 29.5 MB | 21 | 0.875 | 0.875 | 0.875 | 0.000 | 1.000 | 0.000 | 1.000 | 1.000 | 0.875 | 0.000 | 0.000 |

## Cycle774 Delta

Against Cycle774 on the same seed773 benchmark:

| Tool | Metric | Cycle774 | Cycle775 |
| --- | --- | ---: | ---: |
| mintx | gene split | 0.625 | 0.625 |
| mintx | same-truth-gene pair recall | 0.611 | 0.656 |
| mintx | complete multi-isoform gene recall | 0.250 | 0.250 |
| mintx | gene merge | 0.000 | 0.000 |
| mintx | chimeric rate | 0.000 | 0.000 |
| mintx | partial/full recall | 1.000 | 1.000 |
| mintx_precise | gene split | 0.125 | 0.125 |
| mintx_precise | same-truth-gene pair recall | 0.438 | 0.750 |
| mintx_precise | gene merge | 0.000 | 0.000 |
| mintx_precise | chimeric rate | 0.000 | 0.000 |

## Extra-Seed Check

Cycle775 also ran the same all-tool comparison on isoform simulation seed7:

| Cycle/run | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 775-seed7 | mintx | ok | 0.893 | 16.2 MB | 43 | 0.000 | 0.000 | 0.958 | 0.000 | 1.000 | 0.000 | 0.875 | 1.000 | 0.750 | 0.250 | 0.618 |
| 775-seed7 | mintx_precise | ok | 0.899 | 16.3 MB | 18 | 0.000 | 0.000 | 0.708 | 0.000 | 1.000 | 0.000 | 0.286 | 0.875 | 0.542 | 0.000 | 0.737 |
| 775-seed7 | rnaspades | ok | 1.558 | 78.1 MB | 15 | 0.583 | 0.583 | 0.583 | 0.067 | 1.000 | 0.000 | 0.875 | 1.000 | 0.625 | 0.000 | 0.000 |
| 775-seed7 | trinity | ok | 47.043 | 628.6 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 775-seed7 | rnabloom | ok | 5.782 | 809.9 MB | 22 | 0.875 | 0.875 | 0.917 | 0.000 | 1.000 | 0.000 | 1.000 | 1.000 | 0.917 | 0.000 | 0.000 |
| 775-seed7 | translig | ok | 0.728 | 29.4 MB | 23 | 0.917 | 0.917 | 0.917 | 0.043 | 1.000 | 0.000 | 1.000 | 1.000 | 0.917 | 0.000 | 0.000 |

The extra-seed check did not reveal gene merges or chimeric increases in MinTx,
but it also shows that ID-only grouping is no longer enough to reach Trinity's
gene/isoform split performance.

## Interpretation

Cycle775 improves pair-level grouping sensitivity while preserving the core
safety invariants:

- MinTx gene merge remains `0.000`
- MinTx chimeric remains `0.000`
- MinTx default partial/full recall remains `1.000` on seed773

The binary `gene_split` metric does not improve on seed773 because the remaining
split genes have no strong direct shared-seed, terminal-overlap, or pair-link
evidence after Cycle775 grouping. On seed7, the lower shared-seed threshold
improves same-gene pair recall without causing merge/chimeric regressions, but
the remaining split genes again need sequence-level completion rather than only
ID relabeling.

The next SOTA-oriented step should move from pure grouping to group-constrained
partial-to-full stitching: use the gene-like groups built by Cycles 774-775 as
safe search neighborhoods, then bridge/extend/stitch partial records inside
those groups while preserving the existing gene-merge and chimeric guards.

## Verification

```bash
cargo fmt --check
cargo build
cargo test
python3 -m py_compile bench/evaluate_gene_isoform_calls.py bench/compare.py
python3 -m unittest bench.test_evaluate_gene_isoform_calls bench.test_compare_translig
```

All verification commands passed.
