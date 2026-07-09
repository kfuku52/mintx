# Cycle786 Guarded Internal Bridge Replay Panel

Cycle786 adds a small panel runner for the guarded internal-bridge replay path.
The goal is to make the Cycle785 promotion guard usable across multiple seeds
and later across broader species/simulation panels.

## Implementation

Added `bench/run_internal_bridge_replay_panel.py`.

The runner consumes a manifest TSV with:

- `label`
- `assembly`
- `per_transcript`
- `left`
- `right`
- `truth`
- optional per-run guard threshold overrides

For each row, it runs `bench/run_full_kmer_internal_bridge_replay.py` with
`--materialize-output-name-mode endpoint-gene-majority --guard-deltas`, then
writes:

- `panel_summary.tsv`
- `panel_aggregate.tsv`

Added `bench/test_run_internal_bridge_replay_panel.py` for command construction
and aggregate metric lifting.

## Cycle786 Panel

Manifest:

```text
work/cycle786_gene_isoform_bridge_guard_panel/manifest.tsv
```

Runs:

- `seed7`: strict guard, requiring at least one interval and k-mer improvement
- `seed773`: no-op candidate check, requiring zero improvements because no
  bridge target exists under the current filters

| Cycle/run | Status | Targets | Applied | Guard | Full | Full+contained | Partial/full | Chimeric | Uncontained | Isoform recall | Complete multi-iso gene | Same-gene pair recall | Interval improved | Interval worsened | Kmer improved | Kmer worsened | Full gain | Full loss |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cycle786 seed7 | pass | 2 | 1 | pass | 0.083 | 0.083 | 0.917 | 0.000 | 0 | 0.750 | 0.250 | 0.771 | 1 | 0 | 3 | 0 | 1 | 0 |
| Cycle786 seed773 | pass | 0 | 0 | pass | 0.167 | 0.167 | 1.000 | 0.000 | 0 | 0.917 | 0.625 | 0.809 | 0 | 0 | 0 | 0 | 0 | 0 |

Aggregate:

| Cycle | Runs | Passed | Failed | Targets | Applied | Full gain | Full loss | Interval worsened | Kmer worsened | Max chimeric | Total uncontained | Mean full | Mean same-gene pair recall |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cycle786 | 2 | 2 | 0 | 2 | 1 | 1 | 0 | 0 | 0 | 0.000 | 0 | 0.125 | 0.790 |

## Interpretation

This is not a new SOTA result yet. It is a reproducibility and promotion step:
the internal-bridge replay can now be run as a panel with one command, and the
panel fails if any guarded run fails. On the current two-seed smoke panel, the
only applied bridge remains beneficial and no regression is detected.

The next step is to expand the manifest beyond the original two Cycle775 seeds:

- additional isoform simulation seeds
- skewed-expression isoform simulations
- Arabidopsis and yeast panels where current MinTx output and truth files are
  already available

Only after the guarded panel keeps passing on broader data should the replay be
considered for default integration.

## Verification

```bash
python3 -m py_compile bench/run_internal_bridge_replay_panel.py
python3 -m unittest bench.test_run_internal_bridge_replay_panel

python3 bench/run_internal_bridge_replay_panel.py \
  --manifest work/cycle786_gene_isoform_bridge_guard_panel/manifest.tsv \
  --outdir work/cycle786_gene_isoform_bridge_guard_panel/runs \
  --cycle 786
```

The panel run completed with `2/2` passing runs.
