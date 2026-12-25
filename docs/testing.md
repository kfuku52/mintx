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

## CI

For pushes and pull requests to `main` or `master`, CI checks formatting, tests
all Rust workspace targets and runs the full Python suite. Tags matching `v*`
and manual runs also build the release binary. CI uses separate cache keys for
checks and full builds.

The Sunday run at 04:37 JST skips Python tests. It runs the Rust checks and
release build unless CI confirms that relevant inputs are unchanged since the
last successful scheduled or manual build.
