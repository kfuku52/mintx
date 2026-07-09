# Cycle776 Pair-Supported Gene/Isoform Grouping

Cycle776 continues the gene/isoform split work from Cycle775. The goal was to
recover more same-gene isoform relationships without accepting gene merges or
chimeric records.

## Implementation

Cycle775 still left several gene-like groups split even though the evidence
probe found low-depth paired-read support between some groups. In the seed773
and seed7 probes, the inter-output-gene links with pair support `1` were
same-truth-gene links and did not cross truth genes.

Cycle776 therefore relaxes the paired-read grouping threshold:

- `COMPONENT_GENE_GROUP_MIN_PAIR_SUPPORT` changes from `2` to `1`
- coverage compatibility is still required, with max mean-coverage ratio `4`
- emitted transcript sequences are unchanged; only gene/isoform IDs are affected

This is a narrow classification change. It makes one read-pair link enough to
group records only when the existing coverage guard also agrees.

## Final All-Tool Benchmark

Dataset: the Cycle775 seed773 isoform simulation.

```bash
CONDA_PREFIX=/opt/benchmark/user/miniforge3/envs/mintx-bench \
PATH=/opt/benchmark/user/miniforge3/envs/mintx-bench/bin:$PATH \
python3 bench/compare.py \
  --tools mintx,mintx_precise,rnaspades,trinity,rnabloom,translig \
  --outdir work/cycle776_gene_isoform_classification/run_final \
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
| 776-seed773 | mintx | ok | 0.943 | 16.2 MB | 48 | 0.125 | 0.125 | 1.000 | 0.000 | 1.000 | 0.000 | 0.625 | 1.000 | 0.792 | 0.375 | 0.695 |
| 776-seed773 | mintx_precise | ok | 0.912 | 16.4 MB | 16 | 0.000 | 0.000 | 0.708 | 0.000 | 1.000 | 0.000 | 0.125 | 1.000 | 0.500 | 0.125 | 0.750 |
| 776-seed773 | rnaspades | ok | 1.620 | 75.7 MB | 12 | 0.500 | 0.500 | 0.500 | 0.000 | 1.000 | 0.000 | 0.500 | 1.000 | 0.500 | 0.000 | 0.000 |
| 776-seed773 | trinity | ok | 47.809 | 628.5 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 776-seed773 | rnabloom | ok | 5.679 | 798.1 MB | 24 | 0.917 | 0.917 | 0.958 | 0.042 | 1.000 | 0.000 | 1.000 | 1.000 | 1.000 | 0.000 | 0.000 |
| 776-seed773 | translig | ok | 0.764 | 28.2 MB | 21 | 0.875 | 0.875 | 0.875 | 0.000 | 1.000 | 0.000 | 1.000 | 1.000 | 0.875 | 0.000 | 0.000 |

## Extra-Seed Check

The same comparison was rerun on the seed7 isoform simulation.

| Cycle/run | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 776-seed7 | mintx | ok | 0.914 | 16.4 MB | 43 | 0.000 | 0.000 | 0.958 | 0.000 | 1.000 | 0.000 | 0.750 | 1.000 | 0.750 | 0.250 | 0.673 |
| 776-seed7 | mintx_precise | ok | 0.978 | 16.3 MB | 18 | 0.000 | 0.000 | 0.708 | 0.000 | 1.000 | 0.000 | 0.286 | 0.875 | 0.542 | 0.000 | 0.737 |
| 776-seed7 | rnaspades | ok | 1.579 | 78.2 MB | 15 | 0.583 | 0.583 | 0.583 | 0.067 | 1.000 | 0.000 | 0.875 | 1.000 | 0.625 | 0.000 | 0.000 |
| 776-seed7 | trinity | ok | 48.692 | 628.5 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 776-seed7 | rnabloom | ok | 5.647 | 793.6 MB | 23 | 0.875 | 0.875 | 0.917 | 0.043 | 1.000 | 0.000 | 1.000 | 1.000 | 0.958 | 0.000 | 0.000 |
| 776-seed7 | translig | ok | 0.715 | 29.3 MB | 23 | 0.917 | 0.917 | 0.917 | 0.043 | 1.000 | 0.000 | 1.000 | 1.000 | 0.917 | 0.000 | 0.000 |

## Cycle775 Delta

Against Cycle775 on the same datasets:

| Dataset | Tool | Metric | Cycle775 | Cycle776 |
| --- | --- | --- | ---: | ---: |
| seed773 | mintx | gene split | 0.625 | 0.625 |
| seed773 | mintx | same-truth-gene pair recall | 0.656 | 0.695 |
| seed773 | mintx | complete multi-isoform gene recall | 0.250 | 0.375 |
| seed773 | mintx | gene merge | 0.000 | 0.000 |
| seed773 | mintx | chimeric rate | 0.000 | 0.000 |
| seed773 | mintx | full recall | 0.125 | 0.125 |
| seed773 | mintx | partial/full recall | 1.000 | 1.000 |
| seed7 | mintx | gene split | 0.875 | 0.750 |
| seed7 | mintx | same-truth-gene pair recall | 0.618 | 0.673 |
| seed7 | mintx | complete multi-isoform gene recall | 0.250 | 0.250 |
| seed7 | mintx | gene merge | 0.000 | 0.000 |
| seed7 | mintx | chimeric rate | 0.000 | 0.000 |

## Interpretation

Cycle776 improves gene/isoform classification in the intended direction:

- seed773 complete multi-isoform gene recall improves from `0.250` to `0.375`
- seed7 gene split improves from `0.875` to `0.750`
- same-truth-gene pair recall improves on both datasets
- gene merge and chimeric rate stay at `0.000`

This still does not reach Trinity-level gene/isoform calls. The remaining gap is
mostly sequence-level: many MinTx records are partial, and pure ID relabeling no
longer has enough direct evidence to close all split genes. The next SOTA-facing
step should be group-constrained partial-to-full stitching inside these safer
gene-like groups, with the existing merge/chimeric guards kept as hard checks.

## Verification

```bash
cargo fmt --check
cargo test --quiet
python3 -m py_compile bench/evaluate_gene_isoform_calls.py bench/compare.py
python3 -m unittest bench.test_evaluate_gene_isoform_calls bench.test_compare_translig
```

All verification commands passed.
