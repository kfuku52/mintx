# Cycle774 Gene/Isoform Grouping

Cycle774 targets the Cycle773 all-tool benchmark weakness where MinTx default
had `gene_split=1.000`: all called truth genes were split across multiple output
gene groups. The goal for this cycle was not full-sequence stitching yet. It was
to improve gene/isoform calls without changing emitted sequences or increasing
chimeric rate.

## Implementation

The cycle adds a truth-assisted split diagnostic to
`bench/evaluate_gene_isoform_calls.py`.

For each truth gene, the evaluator now writes
`*.gene_isoform.splits.tsv` with:

- truth transcript count and called transcript count
- output gene-group count
- component IDs parsed from MinTx-style IDs
- record count and split flag
- best output group transcript count/fraction
- mean record and transcript k-mer fractions
- maximum inter-group shared k-mers, shared k-mer fraction, and terminal overlap
- compact per-group record assignments

`bench/compare.py` now runs this diagnostic for every truth-backed gene/isoform
evaluation and records the path in `eval_gene_isoform_split_diagnostics`.

On the MinTx side, primary unitig FASTA records now keep their sequences exactly
as before but use Trinity-style MinTx IDs:

```text
MinTx_c0_gN_iM
```

The original unitig name is retained in the FASTA metadata as `unitig=MinTx_uN`.
This makes the default unitig output evaluable as gene/isoform calls without
changing the assembled sequences.

The conservative gene-like grouping evidence now includes:

- exact shared unitigs for component-path records
- exact shared sequence blocks, with the shared-exon threshold lowered to 50 bp
- terminal suffix/prefix overlap of at least 25 bp
- paired-read support between record unitig paths, minimum support 2
- coverage compatibility gate with max mean-coverage ratio 4

For the primary unitig FASTA, MinTx now computes pair links before writing the
unitig FASTA so paired-read support can be used for ID grouping. This adds a
small runtime/RSS cost but does not alter output sequences.

## Benchmark

Dataset:

```bash
./target/debug/mintx simulate \
  -o work/cycle774_gene_isoform_compare_all_tools/data/isoform \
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

Comparison:

```bash
CONDA_PREFIX=/opt/benchmark/user/miniforge3/envs/mintx-bench \
PATH=/opt/benchmark/user/miniforge3/envs/mintx-bench/bin:$PATH \
python3 bench/compare.py \
  --tools mintx,mintx_precise,rnaspades,trinity,rnabloom,translig \
  --outdir work/cycle774_gene_isoform_compare_all_tools/run \
  --left work/cycle774_gene_isoform_compare_all_tools/data/isoform_1.fq \
  --right work/cycle774_gene_isoform_compare_all_tools/data/isoform_2.fq \
  --truth work/cycle774_gene_isoform_compare_all_tools/data/isoform.transcripts.fa \
  --mintx-bin ./target/debug/mintx \
  --translig-bin bench/run_translig_container.sh \
  --k 25 \
  --min-count 2 \
  --min-len 120 \
  --threads 2
```

Results:

| Cycle | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | ID parser |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 774 | mintx | ok | 0.895 | 16.2 MB | 48 | 0.125 | 0.125 | 1.000 | 0.000 | 1.000 | 0.000 | 0.625 | 1.000 | 0.792 | 0.250 | mintx |
| 774 | mintx_precise | ok | 0.892 | 16.1 MB | 16 | 0.000 | 0.000 | 0.708 | 0.000 | 1.000 | 0.000 | 0.125 | 1.000 | 0.500 | 0.125 | mintx |
| 774 | rnaspades | ok | 1.361 | 75.6 MB | 12 | 0.500 | 0.500 | 0.500 | 0.000 | 1.000 | 0.000 | 0.500 | 1.000 | 0.500 | 0.000 | record |
| 774 | trinity | ok | 47.081 | 628.6 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | trinity |
| 774 | rnabloom | ok | 5.767 | 891.2 MB | 24 | 0.917 | 0.917 | 0.958 | 0.042 | 1.000 | 0.000 | 1.000 | 1.000 | 1.000 | 0.000 | record |
| 774 | translig | ok | 0.713 | 29.4 MB | 21 | 0.875 | 0.875 | 0.875 | 0.000 | 1.000 | 0.000 | 1.000 | 1.000 | 0.875 | 0.000 | record |

## Cycle773 Delta

Against Cycle773 on the same seed:

| Tool | Metric | Cycle773 | Cycle774 |
| --- | --- | ---: | ---: |
| mintx | gene split | 1.000 | 0.625 |
| mintx | same-truth-gene pair recall | 0.000 | 0.611 |
| mintx | complete multi-isoform gene recall | 0.000 | 0.250 |
| mintx | full recall | 0.125 | 0.125 |
| mintx | partial/full recall | 1.000 | 1.000 |
| mintx | chimeric rate | 0.000 | 0.000 |
| mintx | seconds | 0.663 | 0.895 |
| mintx | peak RSS | 15.5 MB | 16.2 MB |
| mintx_precise | gene split | 0.375 | 0.125 |
| mintx_precise | same-truth-gene pair recall | 0.000 | 0.438 |
| mintx_precise | complete multi-isoform gene recall | 0.000 | 0.125 |
| mintx_precise | chimeric rate | 0.000 | 0.000 |

## Interpretation

This cycle improves gene/isoform calling without changing sequence recovery.
MinTx default still trails Trinity, RNA-Bloom, and TransLiG on full transcript
recall, but it now groups a meaningful fraction of already recovered partial
records into gene-like isoform groups while preserving `partial/full=1.000` and
`chimeric=0.000`.

The remaining split genes in
`work/cycle774_gene_isoform_compare_all_tools/run/mintx.gene_isoform.splits.tsv`
mostly have no strong inter-group shared k-mer or terminal-overlap evidence left
after the conservative grouping pass. The next full-recall cycle should use this
diagnostic to target pair-supported partial-to-full stitching inside the newly
formed gene-like groups.

## Verification

```bash
cargo fmt --check
cargo build
cargo test
python3 -m py_compile bench/evaluate_gene_isoform_calls.py bench/compare.py
python3 -m unittest bench.test_evaluate_gene_isoform_calls bench.test_compare_translig
```

All verification commands passed.
