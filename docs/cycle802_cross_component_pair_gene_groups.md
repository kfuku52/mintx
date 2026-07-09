# Cycle802: Cross-component pair-supported gene grouping

## Change

Cycle802 extends the native `MinTx_c*_g*_i*` gene grouping path with
cross-component paired-read support. When `--component-cross-component-gene-groups`
is enabled, records from different components can now share one gene group if:

- their mean coverage ratio passes the existing gene-group compatibility gate
- paired-read support connects the suffix side of one path to the prefix side of
  the other path

This mirrors the same pair-support evidence already used for within-component
gene grouping. The change is ID-only: sequences and record order are unchanged.

## Why

Cycle801 used exact terminal overlap to recover component-boundary gene splits.
The next Trinity/Butterfly-like signal is paired-read linkage: if read pairs
trace from one component path into another, the records are likely fragments of
the same transcriptional locus even when they do not share enough sequence
seeds or exact terminal overlap.

## Cycle-numbered functional comparison

Pair links are consumed during native path ID generation and were not persisted
in the existing Cycle798 FASTA outputs, so this cycle records a functional
comparison rather than a broad posthoc panel estimate.

| cycle | case | cross-component gene groups | pair support | output gene groups | same gene group |
|---|---|---|---:|---:|---|
| Cycle802 | cross_component_pair_supported | false | 1 | 2 | false |
| Cycle802 | cross_component_pair_supported | true | 1 | 1 | true |
| Cycle802 | cross_component_no_pair | true | 0 | 2 | false |

Output:

```text
work/cycle802_cross_component_pair_gene_groups/cycle802_pair_group_functional.tsv
```

## Interpretation

This is a native evidence-path improvement for gene/isoform classification. It
does not yet claim a broad panel metric increase because the existing posthoc
artifacts do not retain the pair-link graph. The next cycle should rerun the
Cycle798/Cycle801 12-run native panel with this pair-supported grouping active
and report the same metrics:

- gene purity
- gene merge rate
- truth gene split rate
- same-gene pair recall
- complete multi-isoform gene recall

## Verification

```text
cargo test component_path_ids -- --nocapture
cargo fmt --check
```
