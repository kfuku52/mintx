# Cycle783 Full-Kmer Internal Bridge Replay

Cycle783 turns the Cycle782 full-kmer internal bridge target into a runnable
diagnostic replay pipeline. The goal is to test whether already-recovered
partial records can be safely bridged into a fuller transcript without adding
chimeric or uncontained sequence.

## Implementation

Added `bench/run_full_kmer_internal_bridge_replay.py`, a wrapper that runs:

1. `summarize_partial_bridge_targets.py`
2. `probe_partial_internal_pair_windows.py`
3. `validate_partial_internal_local_walks.py`
4. `materialize_partial_internal_bridges.py`
5. optional transcript and gene/isoform evaluation

The default diagnostic profile is deliberately narrow:

- full-kmer partial targets only
- `stitch_or_bridge_internal` residuals
- interval coverage >= 0.60
- k-mer coverage >= 0.90
- internal gap >= 20 bp
- pair-window anchors 8..16 bp
- local walk k = 21
- no novel bridge or junction read k-mers

Added `bench/test_run_full_kmer_internal_bridge_replay.py` to lock the runner
defaults and command wiring.

## Focused Replay Result

The replay was run on the Cycle781 guarded primary readext assemblies.

| Cycle/run | Variant | Targets | Selected | Applied | Records | Full | Full+contained | Partial/full | Chimeric | Uncontained | Isoform recall | Complete multi-iso gene | Gene split | Same-gene pair recall |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 783-seed773 | mintx_readext baseline | 0 | 0 | 0 | 48 | 0.167 | 0.167 | 1.000 | 0.000 | 0 | 0.917 | 0.625 | 0.500 | 0.809 |
| 783-seed773 | internal_bridge_replay | 0 | 0 | 0 | 48 | 0.167 | 0.167 | 1.000 | 0.000 | 0 | 0.917 | 0.625 | 0.500 | 0.809 |
| 783-seed7 | mintx_readext baseline | 0 | 0 | 0 | 43 | 0.042 | 0.042 | 0.917 | 0.000 | 0 | 0.750 | 0.250 | 0.625 | 0.764 |
| 783-seed7 | internal_bridge_replay | 2 | 1 | 1 | 44 | 0.083 | 0.083 | 0.917 | 0.000 | 0 | 0.750 | 0.250 | 0.625 | 0.712 |

Seed7 selected one same-orientation internal bridge for `g1_i2`:

- left record: `MinTx_c0_g13_i1`
- right record: `MinTx_c0_g4_i4`
- bridge length: 128 bp
- bridged output length: 435 bp
- direct read support: 4
- pair support: 326
- novel bridge read k-mers: 0
- novel junction context read k-mers: 0

This is a real full-recall gain: seed7 full recall improved from 0.042 to
0.083 while chimeric rate and uncontained contigs stayed at zero. However,
same-truth-gene pair recall dropped from 0.764 to 0.712 because the replay adds
a separate bridged record instead of integrating it into the existing
gene/isoform grouping model. That makes the replay useful as a positive target
but not default-ready.

## Tool Reference Table

The all-tool table below is the latest successful same-dataset all-tool
baseline, Cycle782. A Cycle783 rerun was attempted, but the current shell could
not resolve external tool executables for rnaSPAdes, Trinity, or RNA-Bloom.
MinTx itself was not changed by Cycle783; only the diagnostic replay wrapper was
added.

Dataset: Cycle775 seed773 isoform simulation.

| Cycle/run | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Uncontained | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 782-seed773 | mintx | ok | 0.944 | 17.3 MB | 48 | 0.125 | 0.125 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.500 | 1.000 | 0.792 | 0.375 | 0.809 |
| 782-seed773 | mintx_precise | ok | 0.962 | 17.4 MB | 16 | 0.000 | 0.000 | 0.708 | 0.000 | 0 | 1.000 | 0.000 | 0.125 | 1.000 | 0.500 | 0.125 | 0.750 |
| 782-seed773 | mintx_readext | ok | 7.355 | 34.2 MB | 48 | 0.167 | 0.167 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.500 | 1.000 | 0.917 | 0.625 | 0.809 |
| 782-seed773 | rnaspades | ok | 1.365 | 80.5 MB | 12 | 0.500 | 0.500 | 0.500 | 0.000 | 0 | 1.000 | 0.000 | 0.500 | 1.000 | 0.500 | 0.000 | 0.000 |
| 782-seed773 | trinity | ok | 46.091 | 659.1 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 782-seed773 | rnabloom | ok | 5.527 | 975.6 MB | 24 | 0.917 | 0.917 | 0.958 | 0.042 | 1 | 1.000 | 0.000 | 1.000 | 1.000 | 1.000 | 0.000 | 0.000 |
| 782-seed773 | translig | ok | 0.715 | 30.8 MB | 21 | 0.875 | 0.875 | 0.875 | 0.000 | 0 | 1.000 | 0.000 | 1.000 | 1.000 | 0.875 | 0.000 | 0.000 |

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

The bridge surface has a promising signal: it can convert a high-confidence
partial transcript to full without introducing uncontained sequence. The
problem is not the bridge sequence itself; it is how the added bridged record
interacts with gene/isoform grouping. SOTA for gene/isoform split will likely
require bridge materialization to be grouping-aware:

- replace or merge the bridged endpoints when the new sequence dominates the
  same truth-compatible component
- preserve `MinTx_cX_gY_iZ` grouping instead of appending an isolated record
- add a guard that rejects replay when same-gene pair recall or complete
  multi-isoform recall regresses
- calibrate the rule without truth by using component-local pair support,
  endpoint reuse, and read-kmer-safe junction evidence as proxies

## Verification

```bash
python3 -m py_compile bench/run_full_kmer_internal_bridge_replay.py \
  bench/summarize_partial_bridge_targets.py \
  bench/probe_partial_internal_pair_windows.py \
  bench/validate_partial_internal_local_walks.py \
  bench/materialize_partial_internal_bridges.py

python3 -m unittest bench.test_run_full_kmer_internal_bridge_replay

python3 bench/run_full_kmer_internal_bridge_replay.py ... --label seed7
python3 bench/run_full_kmer_internal_bridge_replay.py ... --label seed773
```

All listed checks passed. A Cycle783 all-tool rerun was attempted, but external
assembler binaries were not available in the current `PATH`; the latest
successful external-tool reference remains Cycle782.
