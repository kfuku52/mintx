# Proposal 04: reuse observed-edge node lookup results

Baseline: `beee8d98e0fc83807243b20e7345155dbfc2ebc1`.
Candidate: `/tmp/mintx-perf-20261023/candidate-04`.

## Scope and implementation

`ObservedEdgeIndex::ingest` originally performs two graph-index lookups per adjacent k-mer pair. The target of one pair is the source of the next pair. The candidate retains that lookup result, including misses, and reuses it for the next adjacent pair. At the first window of a new run it checks whether the next base permits another valid window before doing the initial lookup. Later windows reuse the cached source. A gap prevents cache reuse; a window without an adjacent partner incurs no lookup.

For every maximal valid-window run of length L, the exact lookup counts are:

| Run length | Baseline | Candidate |
| --- | ---: | ---: |
| 0 or 1 | 0 | 0 |
| L >= 2 | 2(L-1) | L |

The added state occupies constant stack/register space. Index slots and masks retain exactly the same allocations and sizes. The implementation does not change key encoding, node lookup behavior, orientation, mask updates, or sequence-boundary handling.

This affects the optional `--observed-edges` ingestion route. The standard balanced configuration does not enable this route; no default-mode speedup is claimed.

## Reproduction

```sh
python3 work/performance-ten-20261023/run_locked.py python3 work/performance-ten-20261023/04-observed/run_validation_micro.py
```

All cargo commands and timed runs execute under the common lock. The host is Apple M2 Max, 12 logical CPUs, 64 GiB, macOS arm64, Rust 1.99.1; see `../environment.json`. Other host activity is outside this lock, so process CPU time is reported separately from wall time.

The standalone release microbenchmark uses the production candidate and a frozen copy of the baseline `ObservedEdgeIndex` in the same binary. Both use identical graph nodes, hash function, allocation layout and inputs. The release profile matches the repository: thin LTO, one codegen unit, abort on panic. `raw/reads.txt` is the first 2,000 reads from each mate of the real RNA-seq 100k-pair fixture. Six workloads include dense/sparse/empty graphs, N-rich reads, k=63 and isolated-window reads. Construction, loading, warmup and final digest computation are excluded from measured ingestion wall and CPU time. CPU time uses macOS `CLOCK_PROCESS_CPUTIME_ID`, verified against the installed SDK constants.

Each process warms one full pass. Each workload additionally discards a warmup pair, then retains seven old/new pairs with alternating order, calibrated to about 0.25 CPU seconds per sample. The raw samples include host load, peak RSS, exact per-pass lookup counts, output-mask digest and index bytes. Lookup counts are derived from runtime valid-window offsets using the displayed run formulas; timed lookup functions are not instrumented. Peak RSS includes process setup and is not an allocation count.

## Correctness and checks

Four dedicated tests compare exact mask vectors against the frozen pre-change algorithm. They cover all supported k=3..63, forward/reverse orientations, even-k canonical ties, short/empty input, lowercase/U, invalid-byte gaps, singleton valid-window islands, record boundaries, dense/sparse/empty graphs, cached absent nodes, exhaustive 5-letter length-6 inputs at k=3, and a branching graph's retained outgoing/incoming masks and prune statistics. Fresh per-sequence comparisons avoid masking differences through accumulated edge bits; repeated ingestion additionally verifies cumulative behavior.

Affected crate tests: `cargo test --locked -p mintx-cdbg -p mintx-v2 --all-targets`.
Formatting: `cargo fmt --all -- --check`.
Production binary: `cargo build --locked --release -p mintx-v2 --bin mintx-v2`.

An initial implementation used a nested `Option` to distinguish an unqueried window from a cached miss. Its dense-k31 CPU median improved only 1.4%, with noise spanning regressions and gains. The first refinement replaces that per-edge state check with an anticipatory valid-base check only at run boundaries. The initial patch, exact results and logs remain in `pre-refinement/`.

## Final results and recommendation

All 140 affected tests passed, including the four new differential tests. Formatting, release build and `git apply --check` passed. All six workloads produced identical final mask digests and identical index-allocation bytes for both implementations. Raw logs are in `raw/`, complete results in `summary.json`, and build/source/input hashes in `metadata.json` and `tests.json`.

CPU values below are milliseconds per full pass over 4,000 reads, obtained from the seven-sample CPU median divided by the calibrated rounds. Positive reductions indicate improvement.

| Workload | Old CPU ms/pass | New CPU ms/pass | CPU reduction | Paired median reduction | Improved pairs |
| --- | ---: | ---: | ---: | ---: | ---: |

| rna-dense-k31 | 10.4750 | 9.8284 | 6.17% | 15.42% | 5/7 |
| rna-sparse-k31 | 8.8312 | 8.1767 | 7.41% | 10.89% | 5/7 |
| rna-empty-k31 | 1.8792 | 1.4384 | 23.46% | 23.07% | 7/7 |
| rna-n-rich-k31 | 3.3354 | 3.0610 | 8.23% | 15.49% | 5/7 |
| rna-dense-k63 | 6.5050 | 5.9317 | 8.81% | 12.24% | 7/7 |
| rna-singletons-k31 | 0.5045 | 0.4991 | 1.07% | 1.07% | 4/7 |

Dense k31 reduces lookups from 559,968 to 283,984 per pass (49.29%); N-rich k31 reduces them from 79,968 to 47,984 (40.00%); isolated windows remain at zero lookups. The dense-k31 CPU evidence is positive but modest: five of seven paired runs improve, with paired changes from -6.46% to +35.54%. The N-rich regression of the first implementation does not appear in the final median, but it also has two negative paired samples. Singleton CPU differences are too small and inconsistent to claim an effect.

Host load was extremely high (one-minute load average 308.6–324.6), despite serializing this task's own builds and measurements. Wall median reductions range from 8.6% to 30.0%, but sample variation is large (for dense k31, old 0.426–1.157 seconds and new 0.381–1.030 seconds). These wall results do not establish end-to-end gains. Peak RSS includes setup and varies by allocator/runtime conditions; no RSS reduction is claimed. The index allocation bytes are exactly unchanged by construction and measurement.

Recommendation: promising for the optional observed-edge stage, conditional on the parent's real 100k-pair E2E run with `--extra-arg=--observed-edges`. The simple cache guarantees fewer/equal lookups for every input and the final micro CPU medians improve on all workloads, but dense-k31 noise and the optional-only scope limit the practical performance claim. Do not claim a balanced-default speedup. No further refinement or E2E run was performed by this agent.

Frozen candidate patch: `candidate.patch`.
Patch SHA-256: `c9a0e7beae99d0948e4fbe811017c759d58008479f8ef94731624383623361be`.

Production binary: `/tmp/mintx-perf-20261023/candidate-04/target/release/mintx-v2`.
Binary SHA-256: `31f02126019e05cd26a3c82690b8c21ace0361e7a0bf207b77735012c0f0f749`.

Micro binary: `/tmp/mintx-perf-20261023/micro-04-target/release/observed_lookup_micro`.
