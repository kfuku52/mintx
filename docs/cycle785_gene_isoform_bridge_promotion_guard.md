# Cycle785 Internal Bridge Promotion Guard

Cycle785 adds a fail-fast promotion guard around the Cycle784 grouping-aware
internal bridge replay. The assembly metrics are intentionally unchanged from
Cycle784; this cycle makes the candidate safer to promote by requiring explicit
non-regression checks before a replay can be accepted.

## Implementation

`bench/run_full_kmer_internal_bridge_replay.py` now supports:

```bash
--guard-deltas
--guard-all-transcripts / --no-guard-all-transcripts
--guard-min-interval-improved-rows
--guard-min-kmer-improved-rows
--guard-max-interval-worsened-rows
--guard-max-kmer-worsened-rows
--guard-max-status-worsened-rows
--guard-max-full-loss-rows
--guard-fail-on-fail / --no-guard-fail-on-fail
```

When `--guard-deltas` is used with truth evaluation, the runner calls
`bench/guard_partial_internal_bridge_deltas.py` after `evaluate_sim.py` and
adds `guard_*` metrics to `summary.tsv`.

`bench/guard_partial_internal_bridge_deltas.py` now supports
`--fail-on-guard-fail`, returning non-zero when `guard_status=fail`. This turns
the delta summary from a passive report into a pipeline gate.

## Guarded Replay Result

The replay was run on the Cycle781 guarded primary readext assemblies with
`--materialize-output-name-mode endpoint-gene-majority --guard-deltas`.

| Cycle/run | Targets | Applied | Guard | Full | Full+contained | Partial/full | Chimeric | Uncontained | Isoform recall | Complete multi-iso gene | Same-gene pair recall | Interval improved | Interval worsened | Kmer improved | Kmer worsened | Full gain | Full loss |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 785-seed7-guarded | 2 | 1 | pass | 0.083 | 0.083 | 0.917 | 0.000 | 0 | 0.750 | 0.250 | 0.771 | 1 | 0 | 3 | 0 | 1 | 0 |
| 785-seed773-guarded | 0 | 0 | pass | 0.167 | 0.167 | 1.000 | 0.000 | 0 | 0.917 | 0.625 | 0.809 | 0 | 0 | 0 | 0 | 0 | 0 |

Seed7 passes the strict all-transcript guard:

- interval-improved transcripts: 1
- interval-worsened transcripts: 0
- k-mer-improved transcripts: 3
- k-mer-worsened transcripts: 0
- status-improved transcripts: 1
- status-worsened transcripts: 0
- full-gain transcripts: 1
- full-loss transcripts: 0

The guarded bridge remains the Cycle784 positive case:

```text
MinTx_c0_g13_i1 + 128 bp bridge + MinTx_c0_g4_i4 -> MinTx_c0_g4_i8
```

It keeps the full-recall gain, chimeric rate `0`, uncontained contigs `0`, and
same-gene pair recall above the readext baseline.

## Tool Reference Table

The latest successful same-dataset external-tool baseline remains Cycle782
because this shell still cannot resolve rnaSPAdes, Trinity, or RNA-Bloom
executables. Cycle785 changes the diagnostic replay gate, not MinTx default
output.

Dataset: Cycle775 seed7 isoform simulation.

| Cycle/run | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Uncontained | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 782-seed7 | mintx | ok | 0.913 | 17.1 MB | 43 | 0.000 | 0.000 | 0.958 | 0.000 | 0 | 1.000 | 0.000 | 0.625 | 1.000 | 0.750 | 0.250 | 0.764 |
| 782-seed7 | mintx_readext | ok | 8.136 | 34.0 MB | 43 | 0.042 | 0.042 | 0.917 | 0.000 | 0 | 1.000 | 0.000 | 0.625 | 1.000 | 0.750 | 0.250 | 0.764 |
| 782-seed7 | rnaspades | ok | 1.279 | 82.1 MB | 15 | 0.583 | 0.583 | 0.583 | 0.067 | 1 | 1.000 | 0.000 | 0.875 | 1.000 | 0.625 | 0.000 | 0.000 |
| 782-seed7 | trinity | ok | 47.002 | 659.1 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 782-seed7 | rnabloom | ok | 5.486 | 885.2 MB | 23 | 0.875 | 0.875 | 0.917 | 0.043 | 1 | 1.000 | 0.000 | 1.000 | 1.000 | 0.958 | 0.000 | 0.000 |
| 782-seed7 | translig | ok | 0.690 | 31.1 MB | 23 | 0.917 | 0.917 | 0.917 | 0.043 | 1 | 1.000 | 0.000 | 1.000 | 1.000 | 0.917 | 0.000 | 0.000 |

## Interpretation

Cycle785 does not claim a new recall gain. Its value is that the promising
Cycle784 replay now has a promotion gate:

- fail if any transcript loses interval coverage
- fail if any transcript loses k-mer coverage
- fail if any transcript status regresses
- fail if any full transcript is lost
- require at least one interval and k-mer improvement for non-empty candidate
  runs

This makes the next step cleaner: broaden the guarded replay across more seeds,
species, and simulation settings, and only consider default integration if the
guard keeps passing while full/full-contained recall rises.

## Verification

```bash
python3 -m py_compile bench/run_full_kmer_internal_bridge_replay.py \
  bench/guard_partial_internal_bridge_deltas.py

python3 -m unittest \
  bench.test_run_full_kmer_internal_bridge_replay \
  bench.test_guard_partial_internal_bridge_deltas

python3 bench/run_full_kmer_internal_bridge_replay.py ... --label seed7 \
  --materialize-output-name-mode endpoint-gene-majority --guard-deltas

python3 bench/run_full_kmer_internal_bridge_replay.py ... --label seed773 \
  --materialize-output-name-mode endpoint-gene-majority --guard-deltas \
  --guard-min-interval-improved-rows 0 --guard-min-kmer-improved-rows 0
```

All listed checks passed.
