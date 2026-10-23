# 06: singleton contains_path reverse fast path

**Recommendation: adopt the final three-line singleton fast path.** The general reverse-iterator proposal was narrowed after repeat-path adversarial regressions were detected. No end-to-end speed claim is made.

Baseline: `beee8d9`, immutable source `/tmp/mintx-perf-20261023/baseline`. Candidate: `/tmp/mintx-perf-20261023/candidate-06`. Production change: after the existing forward scan misses, a one-element needle uses `container.contains(&needle[0].reverse())`. Other lengths retain the original allocated reverse vector and slice equality. Forward/reverse scan order, public API, compatibility class order, and abundance arithmetic are preserved.

## Final measurement

Apple M2 Max, 12 physical/logical CPUs, 64 GiB RAM, macOS arm64 (Darwin 27.0.0), Rust 1.99.1 (58cf8f9c3, 2026-10-13). Independent host workloads were active. All builds and measurements used the shared `run_locked.py` wrapper. Binaries use `rustc -C opt-level=3 -C codegen-units=1`, an identical OrientedUnitig type, and the exact extracted production function with `#[inline(never)]` to isolate calls. This is a microbenchmark; production inlining and query distributions may alter the application-level effect.

Each workload has 64 prepared fixtures, per-process warmup, a full untimed warmup run, and seven alternating baseline/candidate pairs. CPU uses the process CPU clock; wall uses Instant. Allocation counts/bytes use separate counting-allocator binaries, so allocator instrumentation does not affect timing. Fixtures/setup are excluded from timing and counts. Output match counts are checked for equality. Peak RSS is not used because the removed 16-byte per-call allocation is transient.

For 32-element containers, singleton reverse hits improve from 80.76 to 50.37 ns CPU/call (37.6%), and singleton misses from 86.20 to 53.03 ns (38.5%). Across singleton workloads with 64- or 4,096-element containers, observed CPU reductions are 13.7–31.2%. Each singleton forward miss removes exactly one allocation of 16 requested bytes. Allocation counts for every other length remain unchanged.

Long-needle and long-container controls range from 0.966 to 1.027 CPU median ratios; the long middle-partial case is 1.027 with paired range 0.984–1.075, so it is not a speedup claim. Invalid oversize inputs measure 2.22 versus 2.40 ns/call (+0.18 ns), and this small return-path cost is disclosed rather than claiming universal improvement. Early forward hits remain on the original branch and measure ratio 0.972 in this run.

Ratios below 1 favor the candidate. Full pair ranges and raw samples are in `summary.json` and `raw/micro.json`.

| Case | CPU ns/call before | after | CPU ratio | Wall ratio | Allocations/call before → after |
|---|---:|---:|---:|---:|---:|
| empty | 2.30 | 2.31 | 1.000 | 1.029 | 0 → 0 |
| oversize | 2.22 | 2.40 | 1.078 | 1.136 | 0 → 0 |
| single_reverse | 80.76 | 50.37 | 0.624 | 0.610 | 1 → 0 |
| single_miss | 86.20 | 53.03 | 0.615 | 0.621 | 1 → 0 |
| forward_early | 5.25 | 5.10 | 0.972 | 0.919 | 0 → 0 |
| forward_late | 73.69 | 65.63 | 0.891 | 0.923 | 0 → 0 |
| reverse_short | 148.78 | 142.64 | 0.959 | 0.965 | 1 → 1 |
| miss_short | 149.65 | 148.08 | 0.990 | 0.994 | 1 → 1 |
| partial_short | 265.18 | 259.20 | 0.977 | 0.957 | 1 → 1 |
| forward_long | 246.59 | 223.38 | 0.906 | 0.879 | 0 → 0 |
| reverse_long | 1748.36 | 1771.63 | 1.013 | 1.071 | 1 → 1 |
| miss_long | 1719.97 | 1661.00 | 0.966 | 0.952 | 1 → 1 |
| partial_long | 118840.00 | 119638.50 | 1.007 | 1.004 | 1 → 1 |
| partial_first_long | 1700.71 | 1659.21 | 0.976 | 0.972 | 1 → 1 |
| partial_middle_long | 60863.76 | 62519.83 | 1.027 | 1.044 | 1 → 1 |
| reverse_long_container | 32141.93 | 32855.98 | 1.022 | 1.070 | 1 → 1 |
| miss_long_container | 30575.19 | 30643.50 | 1.002 | 0.994 | 1 → 1 |
| reverse_huge | 5977.73 | 6115.43 | 1.023 | 1.030 | 1 → 1 |
| miss_huge | 4852.88 | 4902.50 | 1.010 | 1.015 | 1 → 1 |
| boundary_reverse_1 | 142.87 | 98.28 | 0.688 | 0.690 | 1 → 0 |
| boundary_miss_1 | 142.43 | 99.62 | 0.699 | 0.696 | 1 → 0 |
| boundary_partial_1 | 139.96 | 97.01 | 0.693 | 0.696 | 1 → 0 |
| boundary_repeat_partial_1 | 7045.10 | 6082.37 | 0.863 | 0.861 | 1 → 0 |
| boundary_reverse_2 | 143.82 | 140.68 | 0.978 | 0.982 | 1 → 1 |
| boundary_miss_2 | 143.04 | 136.21 | 0.952 | 0.953 | 1 → 1 |
| boundary_partial_2 | 143.64 | 135.41 | 0.943 | 0.936 | 1 → 1 |
| boundary_repeat_partial_2 | 7400.26 | 7431.33 | 1.004 | 1.001 | 1 → 1 |

## Rejected broader forms

- Reverse zip/all without allocation: long repeated prefix/late mismatch CPU ratio 1.139 (seven paired ratios 1.022–1.236). Preserved under `raw/initial/`.
- Endpoint prefilter plus reverse zip/all: the original late-mismatch regression disappears, but a deliberately added middle-mismatch case regresses to 1.235. Preserved under `raw/endpoints/`.
- Three small safe scalar forms were probed against the endpoint form. Explicit equality and bitwise boolean equality did not remove the middle-mismatch regression (1.064 and 1.091). Iterator::eq reached 0.947 in that focused probe; it was not adopted as an all-length replacement. The final patch keeps the proven original loop for every length above one. Probe raw/summary are `raw/variants.json` and `variants-summary.json`.
- A len<=8 stack buffer preserves slice equality and removes short allocations, but long repeated containers regress at lengths 7/8 to 1.199/1.164. Length 9, which retains the old vector, is 0.978. Preserved under `raw/stack/`; this is why the final threshold is exactly one, and boundary lengths 0/1/2 were remeasured.

## Behavioral verification

- Final `cargo fmt --all -- --check`: passed.
- Final `cargo test --locked -p mintx-infer`: 88 passed, 0 failed.
- Final `cargo test --locked --release -p mintx-infer`: 88 passed, 0 failed.
- Independent frozen beee8d9 contains_path oracle: empty/oversize, both orientations, reverse palindromes, repeats, partial matches at both ends and in the middle, misses, maximal IDs, all slices of selected fixtures, and 12,000 generated containers plus matched/reversed/modified subpaths. Both compact and wide CandidatePath representations are compared with the same frozen oracle.
- Independent frozen fit_abundances oracle: 160 generated transcript/evidence fixtures at 0/1/2/10/100 iterations. Compatible class counts and every f64 abundance bit pattern match exactly, including empty transcripts/evidence.
- The pre-existing CandidatePath oracle test now calls the frozen original contains_path instead of the optimized function, preventing simultaneous oracle drift.
- `git apply --check candidate.patch` against the parent worktree passed; parent files were not modified. Workspace/Python tests and E2E were intentionally left to the parent integration pass. No standalone E2E or release binary build was run.

## Reproduction and handoff

```sh
python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/run_locked.py python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/06-contains/workflow.py
```

`make_candidate.py` reconstructs the final candidate from the fixed baseline; `micro/build_micro.py` extracts the actual function; `micro/run.py` records all 27 final workloads; `verify.py` writes test logs. The baseline-before-change sample is retained in `raw/baseline-before-change.json`. All final Rust test oracle source is copied to `tests/contains_path_tests.rs`.

Apply `candidate.patch` (two files: lib.rs and contains_path_tests.rs). Exact source digests are recorded in `source-hashes.json`. The patch contains no benchmark harness, dependencies, API changes, or version bump. It is ready for the parent integrated E2E/output comparison, workspace checks, and local commit. No parent source file was edited or committed by this agent.

Patch SHA-256: `2070f17022c0b444646b17806a828090910c5a621d5d813b6760b5578d7cd87d`.
