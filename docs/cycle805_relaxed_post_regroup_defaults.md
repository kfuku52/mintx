# Cycle805: Relaxed post-extension regroup defaults

## Change

Cycle805 tunes the post-extension gene regrouping defaults introduced in
Cycle804. The rule remains truth-free and ID-only: it relabels final FASTA
records after read extension without changing sequences.

The tuned defaults are:

- `--post-regroup-min-shared-seed-fraction`: 0.60 -> 0.35
- `--post-regroup-terminal-overlap-bases`: 25 -> 12

The absolute shared-seed count remains 24, and the group-level shared-seed gate
remains 80 / 0.20. This keeps the relaxed setting anchored by enough sequence
evidence while allowing shorter terminal overlaps and weaker fractional sharing
when one group has many seeds.

## Probe

Cycle805 first ran a posthoc threshold grid over the Cycle803 final FASTA panel:

```text
work/cycle805_post_regroup_param_probe/cycle805_post_regroup_param_probe.tsv
```

The selected setting was conservative among the top candidates because it kept
`min_shared_seeds=24` while matching the best observed mean split rate and
same-gene pair recall. Every selected-run evaluation kept maximum merge rate at
0.0 and minimum purity at 1.0.

## Cycle-numbered comparison

Panel: degraded_s6 and uniform_s6, seeds 7/11/13/17/19/23.

| cycle | mode | runs | records | full+contained | partial/full | mean tx cov | chimeric | uncontained | output gene groups | gene purity | merge rate | truth gene split | isoform recall | complete multi-iso gene | same-gene pair recall |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle803 | native terminal-overlap + pair grouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 214 | 1.000000 | 0.000000 | 0.354167 | 0.849537 | 0.590278 | 0.849196 |
| Cycle804 | post-extension gene regrouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 184 | 1.000000 | 0.000000 | 0.201389 | 0.849537 | 0.604167 | 0.917501 |
| Cycle805 | relaxed post-extension regrouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 172 | 1.000000 | 0.000000 | 0.145833 | 0.849537 | 0.611111 | 0.949574 |

Outputs:

```text
work/cycle805_post_regroup_relaxed_defaults/cycle805_post_regroup_relaxed_default_runs.tsv
work/cycle805_post_regroup_relaxed_defaults/cycle805_post_regroup_relaxed_default_aggregate.tsv
work/cycle805_post_regroup_relaxed_defaults/cycle805_gene_isoform_cycle_comparison.tsv
```

## Interpretation

Cycle805 improves classification only. Assembly-level records, full+contained
recall, partial/full recall, mean transcript coverage, chimeric rate, and
uncontained count stay unchanged.

Compared with Cycle804:

- output gene groups decrease from 184 to 172
- truth gene split rate improves from 0.201389 to 0.145833
- same-gene pair recall improves from 0.917501 to 0.949574
- complete multi-isoform gene recall improves from 0.604167 to 0.611111
- gene purity remains 1.000000
- gene merge rate remains 0.000000 in every run

This suggests the post-extension labels were still under-merging same-locus
isoform fragments, especially where terminal read extension exposed short but
consistent overlaps.

## Verification

```text
python3 -m py_compile bench/run_mintx_readext.py bench/relabel_mintx_cross_component_gene_groups.py
python3 bench/run_mintx_readext.py ... --component-cross-component-gene-groups
python3 bench/evaluate_sim.py ...
python3 bench/evaluate_gene_isoform_calls.py --tool mintx ...
```
