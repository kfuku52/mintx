# Cycle808: Terminal-pair-supported post-extension regrouping

## Change

Cycle808 adds read-pair evidence to the post-extension gene regrouping pass.
After read extension, MinTx now can merge cross-component gene groups when read
pairs connect terminal windows from different groups.

This follows the same idea used by transcript graph assemblers such as
Trinity/Butterfly: paired-end links can support grouping isoform fragments from
one locus even when short terminal overlap alone would be unsafe.

The feature is truth-free and ID-only. It does not alter FASTA sequences.

New post-regroup defaults:

- `--post-regroup-terminal-pair-anchor-bases 24`
- `--post-regroup-terminal-pair-max-offset 80`
- `--post-regroup-terminal-pair-min-support 2`

The terminal-pair pass is only used when paired reads are available. It is
guarded by the existing cross-component scope and mean-coverage ratio checks.

## Cycle-numbered comparison

Panel: degraded_s6 and uniform_s6, seeds 7/11/13/17/19/23.

| cycle | mode | runs | records | full+contained | partial/full | mean tx cov | chimeric | uncontained | output gene groups | gene purity | merge rate | truth gene split | isoform recall | complete multi-iso gene | same-gene pair recall |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle804 | post-extension gene regrouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 184 | 1.000000 | 0.000000 | 0.201389 | 0.849537 | 0.604167 | 0.917501 |
| Cycle805 | relaxed post-extension regrouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 172 | 1.000000 | 0.000000 | 0.145833 | 0.849537 | 0.611111 | 0.949574 |
| Cycle806 | aggressive post-extension regrouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 167 | 1.000000 | 0.000000 | 0.118056 | 0.849537 | 0.611111 | 0.958371 |
| Cycle808 | terminal-pair-supported regrouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 144 | 1.000000 | 0.000000 | 0.000000 | 0.849537 | 0.618056 | 1.000000 |

Cycle808 outputs:

```text
work/cycle808_terminal_pair_regroup_single/cycle808_terminal_pair_regroup_runs.tsv
work/cycle808_terminal_pair_regroup_single/cycle808_terminal_pair_regroup_aggregate.tsv
```

## Interpretation

Cycle808 resolves every residual truth-gene split in this 12-run panel while
keeping gene purity at 1.0 and merge rate at 0.0. Output gene groups drop from
167 to 144, matching the simulated 12 truth genes per run.

Compared with Cycle806:

- truth gene split rate improves from 0.118056 to 0.000000
- same-gene pair recall improves from 0.958371 to 1.000000
- complete multi-isoform gene recall improves from 0.611111 to 0.618056
- gene purity remains 1.000000
- gene merge rate remains 0.000000 in every run

Assembly-level metrics are unchanged because this pass only changes IDs.

## Verification

```text
python3 -m py_compile bench/relabel_mintx_cross_component_gene_groups.py bench/run_mintx_readext.py
python3 -m unittest bench/test_relabel_mintx_cross_component_gene_groups.py
python3 bench/relabel_mintx_cross_component_gene_groups.py ... --terminal-pair-left ... --terminal-pair-right ...
python3 bench/evaluate_gene_isoform_calls.py --tool mintx ...
python3 bench/run_mintx_readext.py ...  # smoke test with terminal-pair defaults
```
