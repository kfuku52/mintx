# Cycle801: Cross-component terminal-overlap gene grouping

## Change

Cycle801 extends MinTx `MinTx_c*_g*_i*` gene grouping with one more
truth-free evidence source:

```text
cross-component exact terminal overlap >= 25 bp
mean_cov ratio <= 4.0
```

This is active only when cross-component gene grouping is enabled. It does not
change assembled sequences or record ordering; it only changes the output gene
group IDs. The posthoc relabel probe now mirrors the same terminal-overlap and
mean-coverage guard so existing FASTA outputs can be evaluated without a full
rerun.

## Rationale

The remaining Cycle798 split diagnostics show many truth genes split across
multiple MinTx components even when inter-group terminal overlap is high. This
is the gene/isoform classification counterpart of the path-fragment problem:
MinTx often has the relevant records, but labels them as separate gene-like
groups. Trinity's Butterfly stage treats read/pair-supported paths inside a
locus graph as one transcriptional unit; this cycle adds a conservative version
of that idea at the ID layer for component-boundary fragments.

## Cycle-numbered comparison

Posthoc evaluation on the 12-run Cycle798 native panel:

| cycle | runs | records | output gene groups | gene purity | gene merge rate | truth gene split rate | same-gene pair recall | complete multi-iso gene |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle798 | 12 | 86.667 | 41.250 | 1.000 | 0.000 | 0.840278 | 0.379200 | 0.437500 |
| Cycle801 | 12 | 86.667 | 27.083 | 1.000 | 0.000 | 0.652778 | 0.667591 | 0.500000 |
| delta | 12 | 0.000 | -14.167 | 0.000 | 0.000 | -0.187500 | +0.288392 | +0.062500 |

Per-run probe output:

```text
work/cycle801_cross_terminal_gene_group_probe_covguard/cycle801_cross_terminal_gene_group_probe.tsv
work/cycle801_cross_terminal_gene_group_probe_covguard/cycle801_cross_terminal_gene_group_aggregate.tsv
```

The probe relabeled `379` records via `110` terminal-overlap links across the
12 runs. The important point is that the merge-sensitive metrics stayed flat:

- gene purity stayed `1.000`
- gene merge rate stayed `0.000`
- same-output-gene pair precision stayed `1.000`

## Interpretation

This is a real gene/isoform classification gain, not a sequence reconstruction
gain. It moves MinTx closer to Trinity-style locus grouping by recognizing
component-boundary path fragments that are exact terminal continuations of each
other. It also preserves the current high-precision invariant on this panel.

The next classification cycle should check whether pair-supported
cross-component grouping can safely recover the remaining split genes without
introducing merge rate, but terminal overlap is the safer first promotion.

## Verification

```text
cargo test component_path_ids -- --nocapture
python3 -m unittest bench.test_relabel_mintx_cross_component_gene_groups
python3 -m py_compile bench/relabel_mintx_cross_component_gene_groups.py
```
