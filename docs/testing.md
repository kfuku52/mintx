# Development tests

Use stable Rust with `rustfmt` and Python 3.11. Run all commands from the
repository root.

## Rust

Use `--workspace` to test every member. Without it, Cargo tests only the root
package. `--all-targets` includes tests in libraries and utility binaries.

```bash
cargo fmt --all -- --check
cargo test --locked --workspace --all-targets
cargo build --locked --release
```

## Python bench tests

Set `MINTX_TEST_MINIMAP2` to the absolute path of the minimap2 2.30 executable.
Replace the example path with your local path.

```bash
export MINTX_TEST_MINIMAP2=/absolute/path/to/minimap2
```

The Phase 1 tests use `git archive` to recreate a fixture. Run this command
only if your shallow clone lacks the fixture commit.

```bash
git fetch --no-tags --depth=1 origin b539291267ec5f771d1eb2b82a1002069af696c0
```

Fetch the locked Cargo dependencies before running tests that build offline.
Compile the Python files and run the full bench suite.

```bash
cargo fetch --locked
python -m compileall bench scripts/ci_release_activity.py
python -m unittest discover -s bench -p 'test_*.py'
```

## Regression coverage

Check input validation, output correctness and memory use through the public
API. Verify that failed updates leave data unchanged. Compare query results
with small, independent reference calculations. Use subprocess tests for CLI
exit codes and standard output or error messages.

Compare existing v3 short-read runs from the repository root. `--variant .`
reads `mintx.fa` and `mintx.report.tsv` directly from each run directory.
V3 reports use `total_ms`. Selecting it replaces the default timing keys,
which include `phase_total_ms` and can cause even identical runs to fail.

```bash
python bench/compare_mintx_runs.py \
  --base-pattern 'work/base-{seed}' --new-pattern 'work/new-{seed}' \
  --seeds 1,2 --variant . --principal-file mintx.fa \
  --counter-key output_records --counter-key output_bases \
  --phase-key total_ms --require-all --fail-on-mismatch
```

For each seed, the command compares the SHA-256 hash of `mintx.fa` and the
text of both counters. It checks each distinct `--principal-file` and
`--counter-key` once per seed in first-seen order. Differences and items
missing on just one side count as mismatches. Items missing on both sides
are ignored unless `--require-all` is set. Empty counters count as missing.
With `--fail-on-mismatch`, any mismatch causes exit 1.

Empty files and symlinks to readable regular files are valid. Directories,
FIFOs, broken symlinks, non-directory parents and file access errors stop
the comparison even without `--fail-on-mismatch`. The command reports the
offending path and leaves `--out` untouched.

The `phase_total` row sums `total_ms` across seeds for each side. `delta` is
`new - base` and `ratio` is `new / base` (blank if `base` is zero). Timing
differences alone do not fail the comparison. A missing, nonnumeric or
nonfinite `total_ms` in any report causes exit 1 and marks the row
`missing` even if it shows partial sums.

Run reports and evaluations in `compare_mintx_runs.py` and
`summarize_mintx_run_deltas.py` may be absent. Existing paths must resolve
to readable regular files. Quoted fields may span lines, and omitted
values in short rows count as missing. Malformed quoting or extra fields
beyond the header width (two fields for headerless data) stop the command
before it writes `--out`. The error gives the input path and line number.

## CI

For pushes and pull requests to `main` or `master`, CI checks formatting, tests
all Rust workspace targets and runs the full Python suite. Tags matching `v*`
and manual runs also build the release binary. CI uses separate cache keys for
checks and full builds.

The Sunday run at 04:37 JST skips Python tests. It runs the Rust checks and
release build unless CI confirms that relevant inputs are unchanged since the
last successful scheduled or manual build.
