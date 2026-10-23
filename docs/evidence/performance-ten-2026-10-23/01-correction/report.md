# Proposal 01: transpose correction scoring loops

Baseline: `beee8d98e0fc83807243b20e7345155dbfc2ebc1`.
Candidate: `/tmp/mintx-perf-20261023/candidate-01`.

## Change and intended benefit

`correct_isolated_substitutions` previously scans the overlapping windows once for each of the three alternative bases. The candidate scans each window once and accumulates all three scores. This shares window validity, forward/reverse masks, and shift calculations. It preserves alternative ordering, scoring, tie breaking, gain/threshold rules, and simultaneous correction publication. The membership lookup count is unchanged. Each score is a sum of at most k (≤63) booleans against an immutable membership table, so transposing the accumulation order cannot overflow or introduce lookup side effects. Allocation behavior is unchanged.

## Reproduction

Hardware: Apple M2 Max, 12 logical CPUs, 64 GiB RAM, macOS Darwin 27 arm64.
Build: repository release profile (`lto="thin"`, `codegen-units=1`, `panic="abort"`).

All builds and microbenchmarks are run under the shared `run_locked.py` lock, which sets the shared Rust toolchain and Cargo home. Host load from other work can still occur outside this repository lock; microbenchmarks record load and alternate implementation order.

The preserved `baseline_fn.rs` is the exact baseline implementation. `correction_bench.rs` compares it with the candidate function in the same release example. The example includes the candidate source as a private module, so both functions and the shared membership helpers are compiled in the same crate and release code generation unit; this avoids favoring the candidate through cross-crate inlining differences. The example excludes this module from test builds to avoid duplicating library tests. Its deterministic input has 256 independent 150-base truth reads, a solid spectrum built from their canonical k-mers, and substitutions at reproducibly sampled positions. The no-solid case uses an empty exact membership table. Each process performs a complete unmeasured read pass before timing; the Python harness discards the first paired iteration and keeps seven paired iterations, with order alternating each time. Loop counts are calibrated for approximately 0.4 seconds per process. Timed output includes sequence bytes and edit counts through a digest, whose equality is required for every workload. CPU and peak RSS are recorded from `/usr/bin/time -l`.

```sh
python3 work/performance-ten-20261023/run_locked.py python3 work/performance-ten-20261023/01-correction/run_validation_micro.py
```

The runner applies formatting, runs both affected crates' tests, builds the release example and performs validation/benchmarks. To recreate the example, copy `correction_bench.rs` into the candidate's `crates/mintx-kmer/examples/` directory after applying `candidate.patch`.

## Verification

A candidate unit test compares with the existing reference implementation over k=3,5,21,31,32,33,63, including narrow/wide membership representation boundaries, lengths 0/k−1/k/k+1/150, dense or empty solid sets, multiple substitutions, invalid bytes, lowercase and U/u, zero and maximal gain/threshold settings. The standalone differential run adds a larger randomized corpus and an explicit case with two separated corrections. k=1/2 are rejected by the existing public constructor and therefore are not valid correction inputs.

## Results and recommendation

**Promising local CPU optimization; defer adoption until an assembly A/B run.** Correction-heavy micro workloads show consistent CPU savings without an output difference. Wall-time measurements of ordinary reads are inconclusive under the host load. This report does not claim an end-to-end speedup.

All 80,640 standalone baseline/candidate comparisons passed, with 8,910 corrections accumulated across their threshold combinations. The explicit separated-edit fixture returned the exact original sequence and two corrections. All 112 benchmark runs (including warmup pairs) had identical per-workload output digests.

Affected tests passed: 25 mintx-kmer library tests; 103 mintx-v2 library tests, five CLI tests, and 11 audit CLI tests; doctests passed (zero cases). After reducing the permanent new randomized test to 40 cases per k/set to keep it fast, mintx-kmer's final 25-test run passed in 2.97 seconds. The broader standalone corpus still contains 80,640 comparisons. Formatting was applied with `cargo fmt --all`.

The first standalone validation attempt failed only on a benchmark-fixture assumption: a repeated 58-base, k=5 truth did not guarantee two uniquely supported corrections. Baseline and candidate matched, including all preceding randomized cases. The replacement deterministic k=21 fixture requires the exact expected sequence and two edits and passed. See `validation-first-failure.txt` for the observed assertion and `validation.json` for the corrected run. Production code was unchanged by the fixture repair.

Each row uses the same calibrated loop count for its baseline and candidate. Positive percentages mean reduction. Times are medians of seven process runs; timed wall values exclude construction and warmup, while process CPU includes them.

| k | Injected substitutions/read | Timed wall ms, baseline → candidate | Wall reduction | Process CPU s, baseline → candidate | CPU reduction |
|---|---|---:|---:|---:|---:|
| 21 | 0 | 660.0 → 678.1 | -2.7% | 0.45 → 0.43 | +4.4% |
| 21 | 1 | 314.6 → 295.0 | +6.2% | 0.27 → 0.25 | +7.4% |
| 21 | 3 | 648.2 → 590.8 | +8.9% | 0.30 → 0.27 | +10.0% |
| 31 | 1 | 955.2 → 924.0 | +3.3% | 0.44 → 0.41 | +6.8% |
| 33 | 1 | 805.1 → 834.5 | -3.6% | 0.36 → 0.34 | +5.6% |
| 63 | 1 | 936.1 → 952.2 | -1.7% | 0.42 → 0.42 | +0.0% |
| 31 | empty solid | 496.5 → 322.4 | +35.1% | 0.42 → 0.29 | +31.0% |

For k=21 with three substitutions, k=31 with one, and k=33 with one, all seven paired CPU comparisons improved. For k=21 with one substitution, six improved and one tied. The k=21 clean-read and k=63 one-substitution results do not establish a material improvement. CPU timing has 0.01-second granularity; these small sample durations limit the precision of percentage estimates.

The empty-solid workload is a targeted expensive rejection path: all bases require alternative scoring, while no key can match. Its seven wall and CPU pairs all improved. Its 35.1% median wall reduction and 31.0% CPU reduction apply to this case, not an ordinary assembly workload.

One-minute host load averages ranged from 296.7 to 337.1 on 12 CPUs, with external workloads outside this repository's lock. Ordinary-read wall pairs varied greatly and sometimes reversed sign. There is no reliable wall speedup estimate for those rows. RSS ranged around a few MiB with sub-MiB process variation; no RAM improvement is established, and the production change adds no allocation.

## Handoff

`candidate.patch` is frozen against the baseline and changes only the scoring loop plus the permanent boundary/randomized differential test. Main worktree sources and Git history were not changed. The release micro executable is `/tmp/mintx-perf-20261023/candidate-01/target/release/examples/correction_bench`. It compiles baseline and candidate into the same crate; symbol inspection confirmed both under `correction_bench::bench`. Hashes and cached Rust compiler information are recorded in `micro-raw.json` (toolchain metadata was appended after the run; the reusable runner now records it up front).

A formal mintx-v2 release binary and 100k assembly A/B were **not run** for this proposal; the parent will build and compare with the common harness before deciding on a commit. Suggested next command, once that binary is built under the shared lock:

```sh
python3 work/performance-ten-20261023/ab_benchmark.py --baseline /tmp/mintx-perf-20261023/baseline/target/release/mintx-v2 --candidate /tmp/mintx-perf-20261023/candidate-01/target/release/mintx-v2 --out work/performance-ten-20261023/01-correction/ab100k
```

The common harness locks itself, alternates order, discards a warmup pair, repeats three measured pairs, and checks output hashes plus non-timing report fields. Do not wrap that command in `run_locked.py`.

