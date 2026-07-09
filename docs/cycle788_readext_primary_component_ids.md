# Cycle788 Readext Primary Component IDs

Cycle788 fixes a benchmark-wrapper inconsistency found while expanding the
guarded bridge panel. `bench/run_mintx_readext.py` used `--readext-input
primary` by default, but did not force MinTx primary output to component paths.
Fresh standalone runs therefore emitted `MinTx_u*` records, while earlier
compare-driven readext runs emitted `MinTx_c*_g*_i*` records.

That made gene/isoform evaluation fall back to record-level parsing on new
seeds, producing artificial same-gene pair recall `0.000`.

## Implementation

`bench/run_mintx_readext.py` now has:

```bash
--primary-output-mode {unitigs,component-paths}
```

with default:

```bash
--primary-output-mode component-paths
```

The wrapper forwards this to `mintx assemble`, so standalone readext runs now
match the grouped component-path ID surface used by the benchmark path.

## Seed11/Seed13 Recheck

Cycle787 generated two extra Cycle775-style isoform seeds. Re-running readext
after the wrapper fix changes the output IDs from `MinTx_u*` to
`MinTx_c*_g*_i*`.

| Run | Full | Full+contained | Partial/full | Chimeric | Uncontained | Isoform recall | Complete multi | Gene split | Same-gene pair |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| seed11 old unitig-primary | 0.125 | 0.125 | 0.958 | 0.049 | 2 | 0.792 | 0.000 | 1.000 | 0.000 |
| seed11 fixed component-primary | 0.125 | 0.125 | 0.750 | 0.355 | 11 | 0.750 | 0.250 | 0.750 | 0.516 |
| seed13 old unitig-primary | 0.125 | 0.125 | 1.000 | 0.022 | 1 | 1.000 | 0.000 | 1.000 | 0.000 |
| seed13 fixed component-primary | 0.167 | 0.167 | 0.875 | 0.212 | 7 | 0.875 | 0.250 | 0.875 | 0.364 |

The ID fix improves gene/isoform grouping metrics, but exposes a real quality
problem in component-path primary output on these seeds.

## Cycle788 Panel

The quality-gated four-run panel was re-run with fixed seed11/seed13
component-primary readext outputs.

| Cycle/run | Status | Targets | Applied | Guard | Quality | Full | Full+contained | Partial/full | Chimeric | Uncontained | Isoform recall | Complete multi-iso gene | Same-gene pair recall | Full gain | Full loss |
| --- | --- | ---: | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cycle788 seed7 | pass | 2 | 1 | pass | pass | 0.083 | 0.083 | 0.917 | 0.000 | 0 | 0.750 | 0.250 | 0.771 | 1 | 0 |
| Cycle788 seed773 | pass | 0 | 0 | pass | pass | 0.167 | 0.167 | 1.000 | 0.000 | 0 | 0.917 | 0.625 | 0.809 | 0 | 0 |
| Cycle788 seed11_fixed | fail | 0 | 0 | pass | fail | 0.125 | 0.125 | 0.750 | 0.355 | 11 | 0.750 | 0.250 | 0.516 | 0 | 0 |
| Cycle788 seed13_fixed | fail | 0 | 0 | pass | fail | 0.167 | 0.167 | 0.875 | 0.212 | 7 | 0.875 | 0.250 | 0.364 | 0 | 0 |

Aggregate:

| Cycle | Runs | Passed | Failed | Targets | Applied | Full gain | Full loss | Max chimeric | Total uncontained | Mean full | Mean same-gene pair recall |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cycle788 | 4 | 2 | 2 | 2 | 1 | 1 | 0 | 0.355 | 18 | 0.135 | 0.615 |

## Interpretation

This cycle fixes a measurement and wrapper consistency bug, not SOTA. The
important outcome is sharper diagnosis:

- the apparent `same_truth_gene_pair_recall=0.000` for fresh seed11/seed13 was
  partly an ID-surface bug
- after fixing IDs, grouping metrics improve substantially
- however, component-path primary output is too noisy on seed11/seed13
- the guarded bridge replay has no target on these seeds, so the next gain must
  come from component-path quality filtering or safer component-path selection,
  not internal bridge replay

The next cycle should attack the seed11/seed13 quality failure: reduce
chimeric/uncontained component-path records while preserving the recovered
same-gene grouping signal.

## Verification

```bash
python3 -m py_compile bench/run_mintx_readext.py
python3 -m unittest bench.test_run_mintx_readext

python3 bench/run_internal_bridge_replay_panel.py \
  --manifest work/cycle788_gene_isoform_readext_primary_ids/manifest.tsv \
  --outdir work/cycle788_gene_isoform_readext_primary_ids/runs_quality \
  --cycle 788 \
  --no-stop-on-failure
```

The Cycle788 panel intentionally exits non-zero because seed11/seed13 fail the
quality gate.
