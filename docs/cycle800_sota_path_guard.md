# Cycle800: SOTA-style path guard for partial-to-full replay

## Change

Added an assembly-level replay guard inspired by the failure modes emphasized by
Trinity and rnaSPAdes:

- require actual full/contained assembly improvement when requested
- reject replay assemblies that increase chimeric rate
- reject replay assemblies that increase uncontained contigs
- keep the per-transcript full-gain guard from Cycle799 wired through the panel
  runner

New script:

```text
bench/guard_replay_assembly_deltas.py
```

New `bench/run_full_kmer_internal_bridge_replay.py` options:

```text
--guard-assembly-deltas
--guard-max-chimeric-rate-increase
--guard-max-uncontained-increase
--guard-min-full-contained-increase
--guard-assembly-fail-on-fail / --no-guard-assembly-fail-on-fail
```

The panel runner now forwards:

```text
--guard-min-full-gain-rows
--guard-assembly-deltas
--guard-max-chimeric-rate-increase
--guard-max-uncontained-increase
--guard-min-full-contained-increase
--target-partial-action
--target-full-kmer-only / --no-target-full-kmer-only
```

## Why

The recent failure pattern is not lack of partial evidence. MinTx already
recovers many partial transcripts, but full+contained recall remains low and
chimeric output is high. Trinity's Butterfly layer and rnaSPAdes' transcriptome
specific graph simplification both make path reconstruction conditional on read
or pair support and misassembly control. Cycle800 adds that control plane to the
existing replay path so broad partial-to-full candidates can be evaluated under
SOTA-like safety rules before being promoted into native reconstruction.

## Cycle-numbered comparison

The table below applies the Cycle800 strict guard to the broad Cycle799 relaxed
internal bridge replay results. A run passes only when it has at least one full
gain, no full loss, no chimeric-rate increase, no uncontained increase, and a
positive full+contained delta.

| cycle | source cycle | runs | passed runs | applied all | applied passed | full gains all | full gains passed | full losses passed | mean full+contained delta all | mean full+contained delta passed/all | mean chimeric delta passed/all | uncontained delta passed | mean same-gene pair delta passed/all |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle800 | Cycle799 | 12 | 5 | 49 | 29 | 8 | 8 | 0 | 0.018519 | 0.018519 | -0.011863 | 0 | 0.009183 |

Per-run strict gate:

| cycle | panel | seed | strict guard | applied | full+contained delta | chimeric delta | uncontained delta | full gain | full loss |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| Cycle800 | degraded_s6 | seed7 | fail | 1 | 0.000000 | -0.007120 | 0 | 0 | 0 |
| Cycle800 | degraded_s6 | seed11 | fail | 2 | 0.000000 | -0.012121 | 0 | 0 | 0 |
| Cycle800 | degraded_s6 | seed13 | pass | 3 | 0.027778 | -0.014610 | 0 | 1 | 0 |
| Cycle800 | degraded_s6 | seed17 | fail | 2 | 0.000000 | -0.009577 | 0 | 0 | 0 |
| Cycle800 | degraded_s6 | seed19 | fail | 2 | 0.000000 | -0.011508 | 0 | 0 | 0 |
| Cycle800 | degraded_s6 | seed23 | fail | 4 | 0.000000 | -0.022619 | 0 | 0 | 0 |
| Cycle800 | uniform_s6 | seed7 | pass | 7 | 0.027778 | -0.042764 | 0 | 1 | 0 |
| Cycle800 | uniform_s6 | seed11 | fail | 4 | 0.000000 | -0.012730 | 1 | 0 | 0 |
| Cycle800 | uniform_s6 | seed13 | pass | 7 | 0.027778 | -0.034204 | 0 | 1 | 0 |
| Cycle800 | uniform_s6 | seed17 | pass | 7 | 0.055556 | -0.025881 | 0 | 2 | 0 |
| Cycle800 | uniform_s6 | seed19 | fail | 5 | 0.000000 | -0.026900 | 0 | 0 | 0 |
| Cycle800 | uniform_s6 | seed23 | pass | 5 | 0.083333 | -0.024901 | 0 | 3 | 0 |

## Interpretation

Cycle800 does not claim a native default recall jump yet. It adds the missing
promotion guard that lets MinTx separate useful partial-to-full path
reconstruction from no-op or risky stitching:

- all observed full gains from Cycle799 are retained by the strict rule
- the one uncontained regression from Cycle799 is rejected
- all passed runs reduce chimeric rate
- passed runs retain a positive same-gene pair recall delta

This is the right gate for the next native resolver cycle: generate more
Trinity/Butterfly-like isoform path candidates, but only promote candidates that
clear this assembly-level non-regression check.

## Verification

```text
python3 -m unittest bench.test_guard_replay_assembly_deltas bench.test_run_full_kmer_internal_bridge_replay bench.test_guard_partial_internal_bridge_deltas bench.test_run_internal_bridge_replay_panel
python3 -m py_compile bench/guard_replay_assembly_deltas.py bench/run_full_kmer_internal_bridge_replay.py bench/guard_partial_internal_bridge_deltas.py bench/run_internal_bridge_replay_panel.py
python3 bench/guard_replay_assembly_deltas.py --baseline-eval work/cycle798_cross_component_gene_group_native/degraded_s6/seed13_crossgene/mintx_readext.eval.tsv --replay-eval work/cycle798_cross_component_gene_group_native/degraded_s6/seed13_crossgene/mintx_readext.eval.tsv --summary-out work/cycle800_sota_path_guard/smoke/assembly_delta.summary.tsv --fail-on-guard-fail
```

Generated outputs:

```text
work/cycle800_sota_path_guard/cycle800_strict_gate_from_cycle799.tsv
work/cycle800_sota_path_guard/cycle800_strict_gate_aggregate.tsv
work/cycle800_sota_path_guard/smoke/assembly_delta.summary.tsv
```
