# Development tests

Run these commands from the repository root. Python 3.11 matches the bench CI
environment; the tests use only the standard library and local bench modules.

```bash
cargo fmt --all -- --check
cargo test --locked --workspace --all-targets
cargo build --locked --release
python -m compileall -q bench scripts
python -m unittest discover -s bench -p 'test_*.py'
```

## Test scope

Keep regressions tied to established behavior: input validation at the responsible
boundary, output correctness, and the assembler's memory requirements. Internal
helpers can rely on validated k values, matching selection masks, and graph-owned
ACGT sequences. Do not freeze historical panics for inputs that violate those
invariants; retain rejection and failure-atomicity checks where external input or
mutation can invalidate them.

Prefer small reference calculations of query results over copies of hash-table
construction or assertions about slot layout. Exercise the production API instead
of retaining obsolete APIs solely for tests. The legacy FASTX cases use
`next_sequence_into`; terminal and placement indexes retain supported-k, empty,
short, duplicate/ambiguous, and selection-mask coverage.

For changes to terminal sequence materialization, the focused check is:

```bash
python -m unittest \
  bench.test_materialize_partial_terminal_extensions \
  bench.test_materialize_terminal_read_overlap_extensions
```

For changes to path packing or witness transitions, use:

```bash
cargo test --locked -p mintx-infer
```

Rust CI runs `--workspace --all-targets`, including library and utility-binary
tests. Without `--workspace`, Cargo tests only the root package here and skips the other
workspace members.

## CI cadence and cache

Every main/master push and PR retains formatting, all Rust workspace/all-target
checks and the complete Python bench suite. Cargo downloads and `target` are
cached by OS, architecture, exact Rust version and dependency manifests/lockfile.
`checks` and `full` caches have distinct immutable keys, so the ordinary push cache
cannot prevent a later release build from saving its release artifacts. Full runs
prefer an earlier full cache and can seed from checks-only caches when absent.
A compiler-scoped restore prefix also reuses prior-version artifacts; Cargo still
checks every input and rebuilds changed packages, so version bumps retain value.
Release optimization builds run on version tags, manual dispatch and Sundays at
04:37 JST. The weekly Rust job checks the last successful scheduled/manual build
step and skips setup/build work if no relevant input changed. Failed/skipped
builds never advance qualification; unknown, divergent or truncated comparisons
retain the build, and API errors fail visibly. The activity check shares the Rust
job, avoiding an extra one-minute guard job. A daily idle poll was deliberately
avoided because this repository had only three pushes in the sampled 14 days.
No workflow publishes an artifact, tag or release.

2026-10-18 verification of 0.3.1 used Rust 1.99.0 on Linux arm64, limited to two CPUs
and 8 GiB. All 786 Rust tests and 1,191 Python tests passed; formatting and the
locked release build passed. Cargo reported 52.15 seconds for the initial test
compilation and 88 seconds for the initial release compilation. With the same
source/lockfile/toolchain and retained build artifacts, the complete Rust test
command took 6.09 seconds and the locked release build took 0.05 seconds. These
are local build-cache observations, excluding GitHub cache transfer/setup costs;
they are not a measured monthly Actions reduction.

## Keep behavioral checks, avoid repeated startup

The terminal materialization tests run most scenarios through
`bench.test_support.run_main`. This invokes the script's real argument parser and
`main()` in the test process. Each scenario still creates its own temporary input
files and checks the resulting FASTA, audit TSV, and summary values. The helper
restores `sys.argv` and `sys.path` on both success and failure.

Three representative subprocess invocations remain: partial-extension rejection
and acceptance, and read-overlap materialization. They exercise script imports,
the `__main__` entrypoint, and process exit status. Keep subprocess tests for
process-specific behavior, stderr/stdout contracts, or expected exit failures.
For additional file-output scenarios, reuse `run_main` to avoid paying for the
same interpreter startup and imports in every case.

Modules are cached between in-process invocations. A script that mutates module
state needs explicit state restoration or a subprocess test. Keep independent
positive, negative, and boundary cases for established behavior; remove a redundant
case only when another retained test checks the same behavior and failure condition.

The witness-transition test retains its independent complete-prefix oracle,
all generated paths, both orientations, and all four support floors. It computes
each oracle history/choice lookup once and reuses it across support floors.
History lengths that clamp to the same prefix are tested once. The removed
`minimizer_bucket_is_deterministic` test only compared identical calls to a pure
test helper; the rolling minimizer versus direct-scan comparisons remain.

## Measured effect

On macOS arm64 with Python 3.12.14, two full-suite measurements before this cleanup
were 40.74 and 37.43 seconds; two afterward were 30.34 and 28.83 seconds. Tests were
discovered with `unittest` using the command above and timed with per-test
`time.perf_counter` hooks. Both versions ran all 1,157 cases successfully.

| Scope | Before, mean seconds | After, mean seconds | Reduction |
|---|---:|---:|---:|
| Full Python suite | 39.09 | 29.59 | 24% |
| 136 terminal materialization tests | 9.33 | 0.69 | 93% |

The focused tests' 1,299 assertions were retained; 173 redundant Python process
launches were removed. Full discovery also passed under Python 3.11.15. The
focused tests passed twice in shuffled order to check for shared-state leakage.
These timings exclude Rust compilation and test execution and will vary with
the machine and Python version.

With Rust 1.99.0 on the same machine, two runs of
`cargo test --locked --workspace --all-targets` took 15.22 and 12.57 seconds before,
and 9.10 and 6.58 seconds afterward. The mean fell from 13.90 to 7.84 seconds
(44%). Compilation was completed before these measurements. The Rust suite
changed from 705 to 704 tests solely by removing the self-comparison above;
all retained tests passed, with no ignored or failed cases.

Formatting and the locked release build also passed. The CI YAML was parsed and
compared with its previous configuration: only the Rust test command changed;
events, job names, runners, and permissions were preserved.
