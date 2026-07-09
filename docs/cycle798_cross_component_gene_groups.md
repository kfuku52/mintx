# Cycle798: Cross-component gene grouping for MinTx IDs

## Change

Added an opt-in MinTx assembler output option:

```text
--component-cross-component-gene-groups
```

The option changes only `MinTx_c*_g*_i*` ID assignment for component-path output.
Sequences and record ordering are unchanged. Existing component-local gene
groups are preserved, then records from different components are allowed to
share a gene group when the existing sequence-seed grouping logic says they
are compatible.

This targets a recurring gene/isoform evaluation failure: MinTx often recovers
multiple partial isoform records from the same truth gene, but assigns them to
different component IDs. That makes same-gene pair recall and complete
multi-isoform gene recall artificially poor even when the sequence evidence is
already present.

## Native 12-run comparison

Panels: degraded_s6 and uniform_s6, seeds 7/11/13/17/19/23.
Both modes include Cycle797 guarded source/sink rescue Jaccard pruning:

```text
--component-prune-source-sink-rescue-jaccard-clusters 0.40
--component-prune-source-sink-rescue-jaccard-clusters-protect-prefix3
```

| cycle | mode | runs | records sum | full+contained mean | partial/full mean | mean transcript coverage | k-mer recall | k-mer precision | chimeric | uncontained sum | output gene groups sum | gene purity | gene merge rate | truth gene split rate | isoform recall | complete multi-iso gene | same-gene pair recall |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle797 | jaccard40_prefix3protect | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.779870 | 0.896395 | 0.483355 | 519 | 725 | 1.000000 | 0.000000 | 0.965278 | 0.849537 | 0.277778 | 0.132975 |
| Cycle798 | jaccard40_prefix3protect_crossgene | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.779870 | 0.896395 | 0.483355 | 519 | 495 | 1.000000 | 0.000000 | 0.840278 | 0.849537 | 0.437500 | 0.379200 |

## Interpretation

Cycle798 improves the gene/isoform classification layer without changing the
assembled sequences:

- records: unchanged (`1040`)
- full+contained: unchanged (`0.048611`)
- partial/full: unchanged (`0.918981`)
- mean transcript coverage: unchanged (`0.467521`)
- chimeric and uncontained: unchanged
- gene purity: unchanged (`1.000000`)
- gene merge rate: unchanged (`0.000000`)
- isoform recall: unchanged (`0.849537`)
- complete multi-isoform gene recall improves `0.277778 -> 0.437500`
- same-gene pair recall improves `0.132975 -> 0.379200`
- truth gene split rate improves `0.965278 -> 0.840278`

Worst seed-level deltas versus Cycle797 showed no regression in full,
partial/full, mean coverage, k-mer recall/precision, chimeric, uncontained,
gene purity, gene merge rate, isoform recall, or complete multi-isoform gene
recall. The smallest same-gene pair recall delta was still positive:
`+0.124236` on uniform_s6 seed13.

This is an important SOTA-adjacent step for gene/isoform classification, but it
does not solve full transcript recall. The next core reconstruction work still
needs to convert partial evidence into longer/full transcript paths.

## Verification

```text
python3 -m unittest bench.test_relabel_mintx_cross_component_gene_groups
python3 -m py_compile bench/relabel_mintx_cross_component_gene_groups.py bench/run_mintx_readext.py bench/compare.py
cargo test component_path_ids -- --nocapture
cargo build --release
```

Native 12-run validation output:

```text
work/cycle798_cross_component_gene_group_native/cycle798_native_comparison.tsv
work/cycle798_cross_component_gene_group_native/cycle798_native_aggregate.tsv
```

The posthoc probe that motivated native integration is also retained:

```text
bench/relabel_mintx_cross_component_gene_groups.py
work/cycle798_cross_component_gene_group_probe/cycle798_cross_component_relabel_gene_comparison.tsv
```
