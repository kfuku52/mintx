# Cycle803: Native pair-supported gene grouping panel

## Change under test

Cycle803 reruns the Cycle798/Cycle801 12-run simulated panel with the native
cross-component gene-group implementation now containing both:

- exact terminal-overlap grouping from Cycle801
- paired-read-supported cross-component grouping from Cycle802

This remains an ID-only gene/isoform classification change. It does not alter
the emitted sequences, record count, or read-extension behavior.

## Cycle-numbered comparison

Panel: degraded_s6 and uniform_s6, seeds 7/11/13/17/19/23.

| cycle | mode | runs | records | full+contained | partial/full | mean tx cov | chimeric | uncontained | output gene groups | gene purity | merge rate | truth gene split | isoform recall | complete multi-iso gene | same-gene pair recall |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle797 | jaccard40_prefix3protect | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 725 | 1.000000 | 0.000000 | 0.965278 | 0.849537 | 0.277778 | 0.132975 |
| Cycle798 | cross-component seed grouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 495 | 1.000000 | 0.000000 | 0.840278 | 0.849537 | 0.437500 | 0.379200 |
| Cycle801 | terminal-overlap posthoc grouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 325 | 1.000000 | 0.000000 | 0.652778 | 0.849537 | 0.500000 | 0.667591 |
| Cycle803 | native terminal-overlap + pair grouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 214 | 1.000000 | 0.000000 | 0.354167 | 0.849537 | 0.590278 | 0.849196 |

Outputs:

```text
work/cycle803_native_pair_gene_groups/cycle803_native_pair_gene_group_runs.tsv
work/cycle803_native_pair_gene_groups/cycle803_native_pair_gene_group_aggregate.tsv
work/cycle803_native_pair_gene_groups/cycle803_gene_isoform_cycle_comparison.tsv
```

## Interpretation

Cycle803 converts the Cycle802 functional pair-support change into a broad
native-panel gain. Compared with Cycle801, it keeps gene purity at 1.0 and merge
rate at 0.0 while reducing truth gene split rate from 0.652778 to 0.354167.
Same-gene pair recall rises from 0.667591 to 0.849196, and complete multi-isoform
gene recall rises from 0.500000 to 0.590278.

The assembly-level metrics are intentionally unchanged: records, full+contained
recall, partial/full recall, mean transcript coverage, chimeric rate, and
uncontained count match Cycle798/Cycle801. This confirms that the gain is in
gene/isoform labeling rather than sequence recovery.

## Verification

```text
cargo build --release
python3 bench/run_mintx_readext.py ... --component-cross-component-gene-groups
python3 bench/evaluate_sim.py ...
python3 bench/evaluate_gene_isoform_calls.py --tool mintx ...
```
