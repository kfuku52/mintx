# Development tests

Run these commands from the repository root. Python 3.11 matches the bench CI
environment; the tests use only the standard library and local bench modules.

```bash
cargo fmt --all -- --check
cargo test --locked --workspace --all-targets
cargo build --locked --release
python -m compileall -q bench
python -m unittest discover -s bench -p 'test_*.py'
```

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
tests. Without `--workspace`, Cargo tests only the root package here and misses
194 crate tests.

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
positive, negative, and boundary cases; remove a case only when another retained
test checks the same behavior and failure condition.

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
