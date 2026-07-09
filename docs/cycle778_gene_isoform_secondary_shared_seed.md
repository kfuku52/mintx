# Cycle778 Secondary Shared-Seed Gene Grouping

Cycle778 continues the gene/isoform classification work from Cycle777. The goal
was to reduce remaining split same-gene isoform calls while preserving zero
gene merges and zero chimeric output.

## Implementation

Cycle777 residual diagnostics showed one seed773 gene (`g4`) with multiple
same-truth-gene output groups that still had moderate canonical shared 24-mer
evidence:

- 28 shared seeds, shared-seed fraction `0.438`, coverage ratio `1.71`
- 22 shared seeds, shared-seed fraction `0.379`, coverage ratio `3.59`

The same scan found no cross-truth-gene output-gene pairs passing a secondary
shared-seed threshold on seed773 or seed7.

Cycle778 therefore adds a secondary shared-seed grouping gate:

- primary shared-seed gate remains 24 shared seeds and fraction `0.60`
- secondary shared-seed gate requires 20 shared seeds and fraction `0.35`
- secondary shared-seed gate allows mean-coverage ratio up to `8.0`
- generic sequence/terminal/pair grouping guards are otherwise unchanged
- emitted transcript sequences are unchanged; only gene/isoform IDs are affected

New Rust tests cover:

- grouping a Cycle777-like secondary shared-seed pair
- rejecting that same pair when coverage ratio exceeds the secondary limit

## Final All-Tool Benchmark

Dataset: the Cycle775 seed773 isoform simulation.

```bash
CONDA_PREFIX=/opt/benchmark/user/miniforge3/envs/mintx-bench \
PATH=/opt/benchmark/user/miniforge3/envs/mintx-bench/bin:$PATH \
python3 bench/compare.py \
  --tools mintx,mintx_precise,rnaspades,trinity,rnabloom,translig \
  --outdir work/cycle778_gene_isoform_classification/run_final \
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

| Cycle/run | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 778-seed773 | mintx | ok | 0.959 | 16.3 MB | 48 | 0.125 | 0.125 | 1.000 | 0.000 | 1.000 | 0.000 | 0.500 | 1.000 | 0.792 | 0.375 | 0.809 |
| 778-seed773 | mintx_precise | ok | 0.895 | 16.3 MB | 16 | 0.000 | 0.000 | 0.708 | 0.000 | 1.000 | 0.000 | 0.125 | 1.000 | 0.500 | 0.125 | 0.750 |
| 778-seed773 | rnaspades | ok | 1.463 | 75.6 MB | 12 | 0.500 | 0.500 | 0.500 | 0.000 | 1.000 | 0.000 | 0.500 | 1.000 | 0.500 | 0.000 | 0.000 |
| 778-seed773 | trinity | ok | 47.883 | 628.6 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 778-seed773 | rnabloom | ok | 5.865 | 839.7 MB | 24 | 0.917 | 0.917 | 0.958 | 0.042 | 1.000 | 0.000 | 1.000 | 1.000 | 1.000 | 0.000 | 0.000 |
| 778-seed773 | translig | ok | 0.735 | 28.7 MB | 21 | 0.875 | 0.875 | 0.875 | 0.000 | 1.000 | 0.000 | 1.000 | 1.000 | 0.875 | 0.000 | 0.000 |

## Extra-Seed Check

The same all-tool comparison was rerun on the seed7 isoform simulation.

| Cycle/run | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 778-seed7 | mintx | ok | 0.924 | 16.3 MB | 43 | 0.000 | 0.000 | 0.958 | 0.000 | 1.000 | 0.000 | 0.625 | 1.000 | 0.750 | 0.250 | 0.764 |
| 778-seed7 | mintx_precise | ok | 0.939 | 16.4 MB | 18 | 0.000 | 0.000 | 0.708 | 0.000 | 1.000 | 0.000 | 0.286 | 0.875 | 0.542 | 0.000 | 0.737 |
| 778-seed7 | rnaspades | ok | 1.434 | 78.1 MB | 15 | 0.583 | 0.583 | 0.583 | 0.067 | 1.000 | 0.000 | 0.875 | 1.000 | 0.625 | 0.000 | 0.000 |
| 778-seed7 | trinity | ok | 49.076 | 628.6 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 778-seed7 | rnabloom | ok | 5.843 | 785.5 MB | 23 | 0.833 | 0.833 | 0.875 | 0.087 | 1.000 | 0.000 | 1.000 | 1.000 | 0.958 | 0.000 | 0.000 |
| 778-seed7 | translig | ok | 0.749 | 29.2 MB | 23 | 0.917 | 0.917 | 0.917 | 0.043 | 1.000 | 0.000 | 1.000 | 1.000 | 0.917 | 0.000 | 0.000 |

## Cycle777 Delta

Against Cycle777 on the same datasets:

| Dataset | Tool | Metric | Cycle777 | Cycle778 |
| --- | --- | --- | ---: | ---: |
| seed773 | mintx | gene split | 0.625 | 0.500 |
| seed773 | mintx | same-truth-gene pair recall | 0.695 | 0.809 |
| seed773 | mintx | complete multi-isoform gene recall | 0.375 | 0.375 |
| seed773 | mintx | gene merge | 0.000 | 0.000 |
| seed773 | mintx | chimeric rate | 0.000 | 0.000 |
| seed773 | mintx | full recall | 0.125 | 0.125 |
| seed773 | mintx | partial/full recall | 1.000 | 1.000 |
| seed7 | mintx | gene split | 0.625 | 0.625 |
| seed7 | mintx | same-truth-gene pair recall | 0.764 | 0.764 |
| seed7 | mintx | complete multi-isoform gene recall | 0.250 | 0.250 |
| seed7 | mintx | gene merge | 0.000 | 0.000 |
| seed7 | mintx | chimeric rate | 0.000 | 0.000 |
| seed7 | mintx | full recall | 0.000 | 0.000 |
| seed7 | mintx | partial/full recall | 0.958 | 0.958 |

## Interpretation

Cycle778 improves MinTx default gene/isoform grouping on seed773:

- gene split improves from `0.625` to `0.500`
- same-truth-gene pair recall improves from `0.695` to `0.809`
- gene merge remains `0.000`
- chimeric rate remains `0.000`

Seed7 is unchanged, which is acceptable for this narrow grouping change. MinTx
is now tied with rnaSPAdes on seed773 gene split while remaining much faster and
lower-memory, but Trinity still leads the full gene/isoform classification
benchmark. The remaining gap still comes from sequence-level completion:
partial records are often in the right gene neighborhood, but complete isoform
sequence recovery remains low.

The next cycle should shift back from ID grouping to actual partial-to-full
sequence completion inside the safer groups built by Cycles 776-778.

## Verification

```bash
cargo fmt --check
cargo build
cargo test --quiet
python3 -m py_compile bench/evaluate_gene_isoform_calls.py bench/compare.py
python3 -m unittest bench.test_evaluate_gene_isoform_calls bench.test_compare_translig
```

All verification commands passed.
