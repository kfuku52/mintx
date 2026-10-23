# Proposal 09: ExactKmerSet narrow sentinel occupancy

**Recommendation: reject for integration.** Removing the bitmap saves only 1.538% of narrow index allocation. In the primary 180,000-entry micro, sentinel misses and mixed lookups consume 10–11% more CPU, and construction consumes 9.1% more CPU. A combined exit-condition refinement did not repair the regression.

## Change and compatibility

- Added a private `NarrowSentinel` table variant initialized to `u64::MAX`. Construction scans all truncated narrow keys; the presence of the sentinel selects the unchanged bitmap representation. Wide keys keep the old representation.
- `contains` retains the original public behavior: when k <= 32 both spectrum entries and queries are truncated from u128 to u64. Sentinel queries on sentinel-free tables return false at an empty slot. The preexisting capacity rule keeps occupancy below 70%, so every miss terminates at an empty slot.
- Actual owned vector capacities are counted by `memory_bytes`. The only permitted non-time report field differences, if adopted, are `correction_index_bytes` and `low_k_evidence_correction_index_bytes`; all other non-time report fields and all outputs/edit counts must remain identical.
- Patch is frozen against `beee8d98e0fc83807243b20e7345155dbfc2ebc1`. `candidate.patch` contains only production change and two focused regression tests. `combined.rs` is an unadopted micro-only refinement. The main checkout was not edited and no commit was created.

## Measurements

Apple M2 Max, macOS 27.0.1 arm64; rustc 1.99.1; -C opt-level=3 -C lto=thin -C codegen-units=1 -C panic=abort. Original exact-table implementation extracted without algorithm changes from baseline and candidate source; extraction hashes in micro/sources.json. Error type and validation stub are changed only to remove external dependencies and are outside the measured hot path. Construction and lookup production code are otherwise unchanged.

All builds and measurements used run_locked.py, sharing the benchmark lock with the other proposals. External machine load was uncontrolled and recorded per process; CPU user+system is separated from wall time. Each workload has one warmup pair followed by seven measured pairs, with baseline/candidate order alternated. Each lookup run does 33,554,432 queries, 65,536 distinct query positions. Large narrow index has 180,000 unique 54-bit keys in capacity 262,144 (68.66% load); small has 4096 keys. Workloads cover hits, misses, 50/50 mixture, small hot hits, repeated construction (150 builds), sentinel fallback, and unchanged wide path. Narrow index bytes: 2,129,920 -> 2,097,152 (32,768 bytes); small index: 66,560 -> 65,536. RSS includes spectra/query setup and is not solely index memory.

| Workload | CPU baseline -> candidate (s) | Wall baseline -> candidate (s) | CPU reduction | Wall reduction |
|---|---:|---:|---:|---:|
| hit | 0.340 -> 0.330 | 0.3488 -> 0.3409 | 2.94% | 2.24% |
| miss | 0.620 -> 0.690 | 0.6373 -> 0.7036 | -11.29% | -10.39% |
| mixed | 0.480 -> 0.530 | 0.4952 -> 0.5472 | -10.42% | -10.52% |
| small | 0.050 -> 0.050 | 0.0650 -> 0.0576 | 0.00% | 11.44% |
| build | 0.220 -> 0.240 | 0.2367 -> 0.2563 | -9.09% | -8.31% |
| fallback | 0.480 -> 0.470 | 0.4898 -> 0.4888 | 2.08% | 0.21% |
| wide | 0.530 -> 0.530 | 0.5459 -> 0.5398 | 0.00% | 1.12% |

Negative reduction denotes regression. Lookup checksums matched for every measured workload; build checksum is allocation accounting and checked independently against memory_bytes. The small-case CPU timer has 0.01-second resolution, so its equal CPU medians cannot support a speedup claim. Repeated large misses/mixed/construction regressions exceed timing quantization.

An equivalent variant combined the stored-key-equals-query and stored-key-equals-sentinel exit conditions with bitwise booleans. It was tested only as a micro alternative, against fresh baseline timings (warmup + seven alternating pairs). Results:

- hit: CPU reduction 0.00%, wall reduction -0.76%; checksums matched.
- miss: CPU reduction -13.11%, wall reduction -13.01%; checksums matched.
- mixed: CPU reduction -12.50%, wall reduction -11.88%; checksums matched.

## Verification

- `cargo test --locked -p mintx-kmer -p mintx-v2 --all-targets`: 145 passed (26 kmer, 103 v2 lib, 5 v2 CLI, 11 audit CLI). `tests.log` has full commands/output.
- Focused oracle test compares the unchanged bitmap algorithms against the candidate for k = 3, 27, 31, 32, 33, 63; empty, zero, duplicate, high-bit alias, u64/u128 sentinel, hits/misses, table-size thresholds. A separate test forces a wraparound linear-probe cluster at the smallest capacity. Existing correction reference tests continue checking exact corrected sequences and edit counts.
- `cargo fmt --all -- --check`: pass.
- `cargo build --locked --release -p mintx-v2 --bin mintx-v2`: pass (17.19 s). Candidate binary is `/tmp/mintx-perf-20261023/candidate-09/target/release/mintx-v2`.
- Full CLI E2E/output/report comparison and full-workspace checks deliberately omitted for this rejected candidate; parent owns integrated/E2E validation for candidates worth adoption. The micro results provide no CPU case for adoption and the allocation reduction is small.

## Reproduction

From main workspace:

```sh
python3 work/performance-ten-20261023/09-exact-set/build_micro.py
python3 work/performance-ten-20261023/run_locked.py rustc -C opt-level=3 -C lto=thin -C codegen-units=1 -C panic=abort work/performance-ten-20261023/09-exact-set/micro/baseline.rs -o work/performance-ten-20261023/09-exact-set/micro/baseline
python3 work/performance-ten-20261023/run_locked.py rustc -C opt-level=3 -C lto=thin -C codegen-units=1 -C panic=abort work/performance-ten-20261023/09-exact-set/micro/candidate.rs -o work/performance-ten-20261023/09-exact-set/micro/candidate
python3 work/performance-ten-20261023/run_locked.py python3 work/performance-ten-20261023/09-exact-set/run_micro.py
```

Raw timing/RSS/load/command/stdout/stderr rows: `micro/raw.json`, `micro/combined-raw.json`. Summary: `micro/summary.json`, `micro/combined-summary.json`. Source: `micro/baseline.rs`, `micro/candidate.rs`, `micro/combined.rs`.
