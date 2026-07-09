# Cycle806: Aggressive post-extension regroup defaults

## Change

Cycle806 further tunes the post-extension gene regrouping defaults. The pass is
still truth-free and ID-only: final FASTA sequences are unchanged, but MinTx
relabels cross-component records after read extension when sequence evidence
supports one gene/locus group.

The tuned defaults are:

- `--post-regroup-min-shared-seeds`: 24 -> 12
- `--post-regroup-min-shared-seed-fraction`: 0.35 -> 0.15
- `--post-regroup-terminal-overlap-bases`: 12 -> 8

The group-level shared-seed gate remains 80 / 0.20 and the mean-coverage ratio
gate remains 4.0.

## Probe

Cycle806 first ran a more aggressive posthoc grid over the Cycle803 final FASTA
panel:

```text
work/cycle806_post_regroup_aggressive_probe/cycle806_post_regroup_aggressive_probe.tsv
```

The best safe settings all kept maximum merge rate at 0.0 and minimum purity at
1.0 over the 12-run panel. The selected setting avoids the most aggressive
`min_shared_seeds=8` option and uses `min_shared_seeds=12`.

## Cycle-numbered comparison

Panel: degraded_s6 and uniform_s6, seeds 7/11/13/17/19/23.

| cycle | mode | runs | records | full+contained | partial/full | mean tx cov | chimeric | uncontained | output gene groups | gene purity | merge rate | truth gene split | isoform recall | complete multi-iso gene | same-gene pair recall |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle803 | native terminal-overlap + pair grouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 214 | 1.000000 | 0.000000 | 0.354167 | 0.849537 | 0.590278 | 0.849196 |
| Cycle804 | post-extension gene regrouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 184 | 1.000000 | 0.000000 | 0.201389 | 0.849537 | 0.604167 | 0.917501 |
| Cycle805 | relaxed post-extension regrouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 172 | 1.000000 | 0.000000 | 0.145833 | 0.849537 | 0.611111 | 0.949574 |
| Cycle806 | aggressive post-extension regrouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 167 | 1.000000 | 0.000000 | 0.118056 | 0.849537 | 0.611111 | 0.958371 |

Outputs:

```text
work/cycle806_post_regroup_aggressive_defaults/cycle806_post_regroup_aggressive_default_runs.tsv
work/cycle806_post_regroup_aggressive_defaults/cycle806_post_regroup_aggressive_default_aggregate.tsv
work/cycle806_post_regroup_aggressive_defaults/cycle806_gene_isoform_cycle_comparison.tsv
```

## Interpretation

Cycle806 improves gene/isoform classification without changing assembly
sequences. Records, full+contained recall, partial/full recall, mean transcript
coverage, chimeric rate, and uncontained count are unchanged.

Compared with Cycle805:

- output gene groups decrease from 172 to 167
- truth gene split rate improves from 0.145833 to 0.118056
- same-gene pair recall improves from 0.949574 to 0.958371
- complete multi-isoform gene recall remains 0.611111
- gene purity remains 1.000000
- gene merge rate remains 0.000000 in every run

This setting is more aggressive than Cycle805 and should be a priority for
additional species/condition validation. Within the current 12-run panel it
continues to reduce under-splitting errors without creating truth-gene merges.

## Verification

```text
python3 -m py_compile bench/run_mintx_readext.py bench/relabel_mintx_cross_component_gene_groups.py
python3 bench/run_mintx_readext.py ... --component-cross-component-gene-groups
python3 bench/evaluate_sim.py ...
python3 bench/evaluate_gene_isoform_calls.py --tool mintx ...
```
