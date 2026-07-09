# Cycle804: Post-extension gene regrouping

## Change

Cycle804 adds a final truth-free gene regrouping pass to the read-extension
pipeline. After terminal read extension, MinTx relabels the final FASTA without
changing sequences. Existing gene groups are preserved, then cross-component
groups are merged when the extended records provide compatible evidence:

- record-level canonical sequence seed sharing
- exact terminal overlap
- group-level unioned seed sharing across already-called gene groups
- compatible mean coverage ratio

This is inspired by Trinity/Butterfly-style locus grouping: after path extension
adds terminal sequence, weakly separated isoform fragments can be reclassified
as one gene/locus group without changing the contigs themselves.

The native pre-extension Rust grouping was also extended with group-level seed
sharing, but the 12-run panel showed no metric change there. The gain below
comes from applying the same idea after read-extension has added the missing
terminal sequence.

## Cycle-numbered comparison

Panel: degraded_s6 and uniform_s6, seeds 7/11/13/17/19/23.

| cycle | mode | runs | records | full+contained | partial/full | mean tx cov | chimeric | uncontained | output gene groups | gene purity | merge rate | truth gene split | isoform recall | complete multi-iso gene | same-gene pair recall |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle797 | jaccard40_prefix3protect | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 725 | 1.000000 | 0.000000 | 0.965278 | 0.849537 | 0.277778 | 0.132975 |
| Cycle798 | cross-component seed grouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 495 | 1.000000 | 0.000000 | 0.840278 | 0.849537 | 0.437500 | 0.379200 |
| Cycle801 | terminal-overlap posthoc grouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 325 | 1.000000 | 0.000000 | 0.652778 | 0.849537 | 0.500000 | 0.667591 |
| Cycle803 | native terminal-overlap + pair grouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 214 | 1.000000 | 0.000000 | 0.354167 | 0.849537 | 0.590278 | 0.849196 |
| Cycle804 | post-extension gene regrouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 184 | 1.000000 | 0.000000 | 0.201389 | 0.849537 | 0.604167 | 0.917501 |

Outputs:

```text
work/cycle804_post_extension_gene_regroup/cycle804_post_extension_gene_regroup_runs.tsv
work/cycle804_post_extension_gene_regroup/cycle804_post_extension_gene_regroup_aggregate.tsv
work/cycle804_post_extension_gene_regroup/cycle804_gene_isoform_cycle_comparison.tsv
```

## Interpretation

Cycle804 is an ID/classification improvement, not an assembly-sequence
improvement. It keeps records, full+contained recall, partial/full recall,
mean transcript coverage, chimeric rate, and uncontained count unchanged.

Compared with Cycle803:

- truth gene split rate improves from 0.354167 to 0.201389
- same-gene pair recall improves from 0.849196 to 0.917501
- complete multi-isoform gene recall improves from 0.590278 to 0.604167
- gene purity remains 1.000000
- gene merge rate remains 0.000000 in every run

The strongest lesson is timing: the grouping evidence exists after terminal
extension, not reliably before it.

## Verification

```text
python3 -m py_compile bench/relabel_mintx_cross_component_gene_groups.py bench/run_mintx_readext.py
cargo fmt --check
cargo test component_path_ids -- --nocapture
cargo build --release
python3 bench/run_mintx_readext.py ... --component-cross-component-gene-groups
python3 bench/evaluate_sim.py ...
python3 bench/evaluate_gene_isoform_calls.py --tool mintx ...
```
