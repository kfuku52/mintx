# Cycle784 Gene-Aware Internal Bridge Naming

Cycle784 fixes the main regression observed in Cycle783: the internal bridge
sequence improved full recall, but adding it as `partial_internal_bridge_1`
created an extra output gene group and reduced same-gene pair recall.

## Implementation

`bench/materialize_partial_internal_bridges.py` now supports:

```bash
--output-name-mode endpoint-gene-majority
```

The legacy mode still emits `partial_internal_bridge_N`. The new mode chooses
the larger MinTx endpoint gene-like group and emits the next isoform ID in that
group, for example:

```text
MinTx_c0_g13_i1 + bridge + MinTx_c0_g4_i4 -> MinTx_c0_g4_i8
```

This is a truth-free proxy: it uses only existing MinTx endpoint IDs and group
sizes. `bench/run_full_kmer_internal_bridge_replay.py` forwards the option as
`--materialize-output-name-mode`.

## Focused Replay Result

The replay was run on the Cycle781 guarded primary readext assemblies.

| Cycle/run | Variant | Targets | Selected | Applied | Added name | Records | Full | Full+contained | Partial/full | Chimeric | Uncontained | Isoform recall | Complete multi-iso gene | Gene split | Same-gene pair recall |
| --- | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 783-seed7 | legacy internal bridge | 2 | 1 | 1 | partial_internal_bridge_1 | 44 | 0.083 | 0.083 | 0.917 | 0.000 | 0 | 0.750 | 0.250 | 0.625 | 0.712 |
| 784-seed7 | endpoint-gene-majority | 2 | 1 | 1 | MinTx_c0_g4_i8 | 44 | 0.083 | 0.083 | 0.917 | 0.000 | 0 | 0.750 | 0.250 | 0.625 | 0.771 |
| 783-seed773 | legacy internal bridge | 0 | 0 | 0 | n/a | 48 | 0.167 | 0.167 | 1.000 | 0.000 | 0 | 0.917 | 0.625 | 0.500 | 0.809 |
| 784-seed773 | endpoint-gene-majority | 0 | 0 | 0 | n/a | 48 | 0.167 | 0.167 | 1.000 | 0.000 | 0 | 0.917 | 0.625 | 0.500 | 0.809 |

For seed7, the full-recall gain from Cycle783 is preserved while the grouping
regression is removed:

- full recall stays `0.083`
- full+contained recall stays `0.083`
- chimeric rate stays `0.000`
- uncontained contigs stay `0`
- same-gene pair recall improves from `0.712` to `0.771`
- same-gene pair recall is now slightly above the readext baseline `0.764`

The selected bridge remains:

- left endpoint: `MinTx_c0_g13_i1`
- right endpoint: `MinTx_c0_g4_i4`
- emitted bridge record: `MinTx_c0_g4_i8`
- bridge bases: 128
- bridged output length: 435
- direct read support: 4
- pair support: 326
- novel bridge read k-mers: 0
- novel junction context read k-mers: 0

## Tool Reference Table

The latest successful same-dataset all-tool baseline remains Cycle782 because
the current shell cannot resolve rnaSPAdes, Trinity, or RNA-Bloom executables.
MinTx default output is not changed by Cycle784; this cycle advances the
diagnostic replay path that can later be promoted after broader guards.

Dataset: Cycle775 seed7 isoform simulation.

| Cycle/run | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Uncontained | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 782-seed7 | mintx | ok | 0.913 | 17.1 MB | 43 | 0.000 | 0.000 | 0.958 | 0.000 | 0 | 1.000 | 0.000 | 0.625 | 1.000 | 0.750 | 0.250 | 0.764 |
| 782-seed7 | mintx_precise | ok | 0.860 | 17.0 MB | 18 | 0.000 | 0.000 | 0.708 | 0.000 | 0 | 1.000 | 0.000 | 0.286 | 0.875 | 0.542 | 0.000 | 0.737 |
| 782-seed7 | mintx_readext | ok | 8.136 | 34.0 MB | 43 | 0.042 | 0.042 | 0.917 | 0.000 | 0 | 1.000 | 0.000 | 0.625 | 1.000 | 0.750 | 0.250 | 0.764 |
| 782-seed7 | rnaspades | ok | 1.279 | 82.1 MB | 15 | 0.583 | 0.583 | 0.583 | 0.067 | 1 | 1.000 | 0.000 | 0.875 | 1.000 | 0.625 | 0.000 | 0.000 |
| 782-seed7 | trinity | ok | 47.002 | 659.1 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 782-seed7 | rnabloom | ok | 5.486 | 885.2 MB | 23 | 0.875 | 0.875 | 0.917 | 0.043 | 1 | 1.000 | 0.000 | 1.000 | 1.000 | 0.958 | 0.000 | 0.000 |
| 782-seed7 | translig | ok | 0.690 | 31.1 MB | 23 | 0.917 | 0.917 | 0.917 | 0.043 | 1 | 1.000 | 0.000 | 1.000 | 1.000 | 0.917 | 0.000 | 0.000 |

## Interpretation

This cycle shows that the Cycle783 bridge failure was not intrinsic to the
sequence. The weak point was the output identity model. A bridge that looks
like a new anonymous record hurts gene/isoform grouping; a bridge emitted as a
member of the strongest endpoint gene-like group preserves the full-recall gain
and avoids the pair-recall regression.

This is still not default-ready:

- it has only one positive materialized bridge across the two focused seeds
- full recall is still far behind Trinity, RNA-Bloom, TransLiG, and rnaSPAdes
- endpoint-gene-majority should be tested on broader species and simulation
  panels before promotion

The next cycle should add a promotion guard around this replay: require no loss
in partial/full recall, chimeric rate, uncontained contigs, and grouping proxy
metrics, then run the broader overfit panel before considering integration into
MinTx default output.

## Verification

```bash
python3 -m py_compile bench/materialize_partial_internal_bridges.py \
  bench/run_full_kmer_internal_bridge_replay.py \
  bench/summarize_partial_bridge_targets.py \
  bench/probe_partial_internal_pair_windows.py \
  bench/validate_partial_internal_local_walks.py

python3 -m unittest \
  bench.test_materialize_partial_internal_bridges \
  bench.test_run_full_kmer_internal_bridge_replay \
  bench.test_summarize_partial_bridge_targets \
  bench.test_probe_partial_internal_pair_windows \
  bench.test_validate_partial_internal_local_walks

cargo fmt --check
cargo test --quiet
```

All listed checks passed.
