# Cycle777 Shared-Seed Coverage-Relaxed Gene Grouping

Cycle777 continues the gene/isoform classification work from Cycle776. The goal
was to reduce split same-gene isoform calls while preserving the hard safety
invariants: no gene merges and no chimeric increase.

## Implementation

Cycle776 left two seed7 split cases where records had strong canonical shared
24-mer evidence but were blocked by the generic mean-coverage ratio guard:

- `g2`: 40 shared seeds, shared-seed fraction `0.690`, coverage ratio `4.88`
- `g3`: 49 shared seeds, shared-seed fraction `0.653`, coverage ratio `5.67`

No cross-truth-gene record pairs met the same shared-seed condition in the
seed773 or seed7 MinTx outputs.

Cycle777 therefore keeps the existing strict coverage ratio for unitig, exact
sequence, terminal-overlap, and pair-support grouping, but adds a narrower guard
for canonical shared-seed grouping:

- strict generic grouping mean-coverage ratio remains `4.0`
- shared-seed grouping may use mean-coverage ratio up to `6.0`
- shared-seed grouping still requires at least 24 shared canonical 24-mers
- shared-seed grouping still requires shared fraction at least `0.60`
- emitted transcript sequences are unchanged; only gene/isoform IDs are affected

New Rust coverage tests verify that shared-seed records are grouped between the
generic and shared-seed coverage limits, but remain split above the shared-seed
limit.

## Final All-Tool Benchmark

Dataset: the Cycle775 seed773 isoform simulation.

```bash
CONDA_PREFIX=/opt/benchmark/user/miniforge3/envs/mintx-bench \
PATH=/opt/benchmark/user/miniforge3/envs/mintx-bench/bin:$PATH \
python3 bench/compare.py \
  --tools mintx,mintx_precise,rnaspades,trinity,rnabloom,translig \
  --outdir work/cycle777_gene_isoform_classification/run_final \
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
| 777-seed773 | mintx | ok | 0.976 | 16.3 MB | 48 | 0.125 | 0.125 | 1.000 | 0.000 | 1.000 | 0.000 | 0.625 | 1.000 | 0.792 | 0.375 | 0.695 |
| 777-seed773 | mintx_precise | ok | 0.936 | 16.5 MB | 16 | 0.000 | 0.000 | 0.708 | 0.000 | 1.000 | 0.000 | 0.125 | 1.000 | 0.500 | 0.125 | 0.750 |
| 777-seed773 | rnaspades | ok | 1.433 | 75.6 MB | 12 | 0.500 | 0.500 | 0.500 | 0.000 | 1.000 | 0.000 | 0.500 | 1.000 | 0.500 | 0.000 | 0.000 |
| 777-seed773 | trinity | ok | 48.533 | 628.5 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 777-seed773 | rnabloom | ok | 5.851 | 837.2 MB | 24 | 0.917 | 0.917 | 0.958 | 0.042 | 1.000 | 0.000 | 1.000 | 1.000 | 1.000 | 0.000 | 0.000 |
| 777-seed773 | translig | ok | 0.752 | 28.7 MB | 21 | 0.875 | 0.875 | 0.875 | 0.000 | 1.000 | 0.000 | 1.000 | 1.000 | 0.875 | 0.000 | 0.000 |

## Extra-Seed Check

The same all-tool comparison was rerun on the seed7 isoform simulation.

```bash
CONDA_PREFIX=/opt/benchmark/user/miniforge3/envs/mintx-bench \
PATH=/opt/benchmark/user/miniforge3/envs/mintx-bench/bin:$PATH \
python3 bench/compare.py \
  --tools mintx,mintx_precise,rnaspades,trinity,rnabloom,translig \
  --outdir work/cycle777_gene_isoform_classification/seed7_final_rerun \
  --left work/cycle775_gene_isoform_split_sota/seed7_data/isoform_1.fq \
  --right work/cycle775_gene_isoform_split_sota/seed7_data/isoform_2.fq \
  --truth work/cycle775_gene_isoform_split_sota/seed7_data/isoform.transcripts.fa \
  --mintx-bin ./target/debug/mintx \
  --translig-bin bench/run_translig_container.sh \
  --k 25 \
  --min-count 2 \
  --min-len 120 \
  --threads 2
```

| Cycle/run | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 777-seed7 | mintx | ok | 0.899 | 16.2 MB | 43 | 0.000 | 0.000 | 0.958 | 0.000 | 1.000 | 0.000 | 0.625 | 1.000 | 0.750 | 0.250 | 0.764 |
| 777-seed7 | mintx_precise | ok | 0.879 | 16.3 MB | 18 | 0.000 | 0.000 | 0.708 | 0.000 | 1.000 | 0.000 | 0.286 | 0.875 | 0.542 | 0.000 | 0.737 |
| 777-seed7 | rnaspades | ok | 1.420 | 78.2 MB | 15 | 0.583 | 0.583 | 0.583 | 0.067 | 1.000 | 0.000 | 0.875 | 1.000 | 0.625 | 0.000 | 0.000 |
| 777-seed7 | trinity | ok | 48.299 | 628.6 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 777-seed7 | rnabloom | ok | 5.597 | 835.1 MB | 23 | 0.875 | 0.875 | 0.917 | 0.043 | 1.000 | 0.000 | 1.000 | 1.000 | 0.958 | 0.000 | 0.000 |
| 777-seed7 | translig | ok | 0.757 | 28.6 MB | 23 | 0.917 | 0.917 | 0.917 | 0.043 | 1.000 | 0.000 | 1.000 | 1.000 | 0.917 | 0.000 | 0.000 |

## Cycle776 Delta

Against Cycle776 on the same datasets:

| Dataset | Tool | Metric | Cycle776 | Cycle777 |
| --- | --- | --- | ---: | ---: |
| seed773 | mintx | gene split | 0.625 | 0.625 |
| seed773 | mintx | same-truth-gene pair recall | 0.695 | 0.695 |
| seed773 | mintx | complete multi-isoform gene recall | 0.375 | 0.375 |
| seed773 | mintx | gene merge | 0.000 | 0.000 |
| seed773 | mintx | chimeric rate | 0.000 | 0.000 |
| seed773 | mintx | full recall | 0.125 | 0.125 |
| seed773 | mintx | partial/full recall | 1.000 | 1.000 |
| seed7 | mintx | gene split | 0.750 | 0.625 |
| seed7 | mintx | same-truth-gene pair recall | 0.673 | 0.764 |
| seed7 | mintx | complete multi-isoform gene recall | 0.250 | 0.250 |
| seed7 | mintx | gene merge | 0.000 | 0.000 |
| seed7 | mintx | chimeric rate | 0.000 | 0.000 |
| seed7 | mintx | full recall | 0.000 | 0.000 |
| seed7 | mintx | partial/full recall | 0.958 | 0.958 |

## Interpretation

Cycle777 improves MinTx default gene/isoform classification on seed7 without
regressing seed773:

- seed7 gene split improves from `0.750` to `0.625`
- seed7 same-truth-gene pair recall improves from `0.673` to `0.764`
- seed773 is unchanged
- gene merge remains `0.000`
- chimeric rate remains `0.000`

This still does not reach SOTA. Trinity remains perfect on these simulations,
and TransLiG/RNA-Bloom still recover much higher full transcript recall. The
remaining MinTx gap is now mostly sequence-level completion rather than only
gene/isoform ID grouping: MinTx often has partial evidence assigned to the right
gene neighborhood, but not enough full transcript sequence to make complete
multi-isoform gene calls.

The next cycle should move back to group-constrained partial-to-full stitching:
use these safer gene-like groups as the search scope, then bridge/extend partial
records inside a group while rejecting candidates that increase gene merge,
chimeric rate, or uncontained output.

## Verification

```bash
cargo fmt --check
cargo build
cargo test --quiet
python3 -m py_compile bench/evaluate_gene_isoform_calls.py bench/compare.py
python3 -m unittest bench.test_evaluate_gene_isoform_calls bench.test_compare_translig
```

All verification commands passed.
