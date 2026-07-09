# Cycle809: Terminal-pair regroup validation and safer defaults

## Change

Cycle809 validates Cycle808 terminal-pair post-extension regrouping on additional
simulated conditions and adjusts the default sequence/terminal gates to avoid
overfitting the original 12-run panel.

Cycle808 used aggressive sequence/terminal regroup defaults plus terminal-pair
support. Additional validation showed one merge on `skew64_s6 seed7`. Follow-up
checks showed the merge was already present without terminal-pair support, so the
cause was the aggressive sequence/terminal thresholds from Cycle806, not paired
read evidence.

Cycle809 keeps terminal-pair support enabled, but returns sequence/terminal
defaults to the safer Cycle805-style values:

- `--post-regroup-min-shared-seeds`: 12 -> 24
- `--post-regroup-min-shared-seed-fraction`: 0.15 -> 0.35
- `--post-regroup-terminal-overlap-bases`: 8 -> 12
- terminal-pair support stays enabled at min support 2

## Validation Panels

Main panel:

- degraded_s6, seeds 7/11/13/17/19/23
- uniform_s6, seeds 7/11/13/17/19/23

Additional validation panel:

- skew64_s6, seeds 7/11/13/17/19/23
- soft_degraded_s6, seeds 7/11/13/17/19/23

Outputs:

```text
work/cycle809_conservative_sequence_terminal_pair_validation/cycle809_conservative_terminal_pair_runs.tsv
work/cycle809_conservative_sequence_terminal_pair_validation/cycle809_conservative_terminal_pair_aggregate.tsv
work/cycle809_terminal_pair_validation/cycle809_terminal_pair_validation_aggregate.tsv
work/cycle809_terminal_pair_threshold_probe/cycle809_terminal_pair_threshold_probe_aggregate.tsv
```

## Cycle-numbered main-panel comparison

| cycle | mode | runs | output gene groups | gene purity | merge rate | truth gene split | complete multi-iso gene | same-gene pair recall |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Cycle806 | aggressive post-extension regrouping | 12 | 167 | 1.000000 | 0.000000 | 0.118056 | 0.611111 | 0.958371 |
| Cycle808 | terminal-pair + aggressive sequence gates | 12 | 144 | 1.000000 | 0.000000 | 0.000000 | 0.618056 | 1.000000 |
| Cycle809 | terminal-pair + safer sequence gates | 12 | 144 | 1.000000 | 0.000000 | 0.000000 | 0.618056 | 1.000000 |

## Additional validation comparison

| cycle/config | validation runs | mean output gene groups | min purity | max merge rate | mean split rate | same-gene pair recall | complete multi-iso gene |
|---|---:|---:|---:|---:|---:|---:|---:|
| Cycle808 defaults | 12 | 12.000000 | 0.909091 | 0.090909 | 0.006944 | 0.998737 | 0.597222 |
| Cycle809 safer defaults | 12 | 12.083333 | 1.000000 | 0.000000 | 0.006944 | 0.998737 | 0.604167 |

Combined main + validation under Cycle809 safer defaults:

| runs | min purity | max merge rate | mean split rate | same-gene pair recall | complete multi-iso gene |
|---:|---:|---:|---:|---:|---:|
| 24 | 1.000000 | 0.000000 | 0.003472 | 0.999369 | 0.611111 |

## Interpretation

Cycle809 keeps the main-panel gain from Cycle808: truth-gene split remains 0.0
and same-gene pair recall remains 1.0. The safer defaults remove the skew64
validation merge while preserving terminal-pair regrouping.

The remaining validation split is not a merge regression; it is a residual
under-grouping case. This is a better failure mode than merging distinct truth
genes, and it gives the next cycle a cleaner target.

## Verification

```text
python3 -m py_compile bench/relabel_mintx_cross_component_gene_groups.py bench/run_mintx_readext.py
python3 -m unittest bench/test_relabel_mintx_cross_component_gene_groups.py
python3 bench/run_mintx_readext.py ... --post-regroup-min-shared-seeds 24 \
  --post-regroup-min-shared-seed-fraction 0.35 \
  --post-regroup-terminal-overlap-bases 12 \
  --post-regroup-terminal-pair-min-support 2
python3 bench/evaluate_gene_isoform_calls.py --tool mintx ...
```
