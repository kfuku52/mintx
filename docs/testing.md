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

Without Matplotlib, the full bench suite can pass with two rendering tests
skipped. Look for `rendering requires matplotlib` in verbose output. One
skipped test checks the CLI summary and PNG, PDF and SVG files. The other
checks label placement in a crowded plot. The five tests for TSV validation,
percentages, paired metrics and label text still run.

For a headless rerun of all seven tests, use an environment with Matplotlib
and NumPy. Run this command from the repository root.

```bash
MPLBACKEND=Agg python -m unittest -v bench.test_plot_completeness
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
`--counter-key` once per seed in first-seen order. Metric names supplied to
`--counter-key` and `--phase-key` must be nonempty and match exactly.
Whitespace is significant even when it makes up the entire name. Empty
counter values count as missing. Differences and items missing on just one
side count as mismatches. Items missing on both sides are ignored unless
`--require-all` is set. With `--fail-on-mismatch`, any mismatch causes exit 1.

Empty files and symlinks to readable regular files are valid. Directories,
FIFOs, broken symlinks, non-directory parents and file access errors stop
the comparison even without `--fail-on-mismatch`. The command reports the
offending path and leaves `--out` untouched.

The `phase_total` row sums `total_ms` across seeds for each side. `delta` is
`new - base` and `ratio` is `new / base`. The ratio is blank if `base` is
zero or if either total or the quotient is nonfinite. Timing differences
alone do not fail the comparison. A missing, nonnumeric or
nonfinite `total_ms` in any report marks the row `missing` even if it shows
partial sums. This mismatch gives exit 0 without `--fail-on-mismatch` and
exit 1 with it.

Run reports and evaluations in `compare_mintx_runs.py` and
`summarize_mintx_run_deltas.py` may be absent. Existing paths must resolve
to readable regular files. Quoted fields may span lines, and omitted
values in short rows count as missing. Malformed quoting or extra fields
beyond the header width (two fields for headerless data) stop the command
before it writes `--out`. The error gives the input path and line number.

When comparing run directories, `--base-pattern` and `--new-pattern` must
be nonempty before and after seed formatting. Use `.` for the current directory.

By default, both commands write TSV to stdout. They check for encoding
errors before printing the header. If stdout cannot encode the data,
prefix the command with `PYTHONIOENCODING=utf-8`.

To save either report, use `--out results.tsv`. This writes the TSV as
UTF-8 to the named file and prints its path to stdout. Shell redirection
(`> results.tsv`) can truncate the file before the command checks paths.

Both commands reject `--out` paths that point to inputs, including symlinks
and hard links. If the run input `work/base-1/mintx.report.tsv` is missing,
they also reject `--out work/base-1/mintx.report.tsv/delta.tsv` because it
would create a directory where the input file belongs.

Input validation errors leave `--out` untouched. A mismatch with
`--fail-on-mismatch` or a failed delta requirement still produces a report
before the command exits 1.

Compare two local wide TSV files from the repository root. Use a fresh
temporary directory for the inputs and report.

```bash
tmp=$(mktemp -d) &&
printf 'id\tseconds\teval_score\treport_count\nA\t5\t7\t4\nB\t6\t8\t3\n' > "$tmp/base.tsv" &&
printf 'id\tseconds\teval_score\treport_count\nB\t5\t8\t5\nA\t4\t9\t4\n' > "$tmp/new.tsv" &&
python bench/summarize_mintx_run_deltas.py \
  --base-summary "$tmp/base.tsv" --new-summary "$tmp/new.tsv" \
  --summary-key id --summary-metric seconds \
  --eval-metric score --report-metric count \
  --require-aggregate-summary-sum-delta 'seconds<=0' \
  --require-aggregate-eval-sum-delta 'score>=0' \
  --require-new-report-sum 'count>=9' --out "$tmp/delta.tsv"
```

`--summary-key id` pairs rows by ID regardless of order. Each ID must occur
once in each file. The totals change from 11 to 9 for `seconds` (delta -2),
15 to 17 for `eval_score` (delta +2) and 7 to 9 for `report_count`. All
three requirements pass and the command exits 0.

With `count>=10` instead, the command writes `delta.tsv` with status
`failed` on the `new_report_sum_requirement` row and exits 1. A duplicate
key or malformed header stops the command before it creates or changes
`delta.tsv`.

Every occurrence of `--eval-metric`, `--report-metric`, `--summary-metric`,
`--require-eval-nonnegative`, `--require-eval-nonincreasing` or
`summarize_mintx_report_sum_groups.py`'s `--metric` needs a nonempty name.
An empty name (`--eval-metric ''` or `--metric=`) causes exit 2 without
writing to stdout or `--out`. Whitespace is significant, and `KEY=` still
matches an empty value.

Write TSV and Markdown cycle reports together.

```bash
tmp=$(mktemp -d "${TMPDIR:-/tmp}/cycle.XXXXXXXX") &&
printf 'tool\tseconds\nsample\t10\n' > "$tmp/base.tsv" &&
printf 'tool\tseconds\nsample\t8\n' > "$tmp/first.tsv" &&
printf 'tool\tseconds\nsample\t6\n' > "$tmp/second.tsv" &&
python bench/summarize_cycle_performance.py \
  --snapshot "0=$tmp/base.tsv" --snapshot "1=$tmp/first.tsv" --snapshot "2=$tmp/second.tsv" \
  --metric seconds --out "$tmp/report.tsv" --markdown-out "$tmp/report.md"
```

Stdout lists `report.tsv` then `report.md`, one path per line.
Current cycle 2 differs by -2 seconds from previous cycle 1 and -4 seconds
from baseline cycle 0.

The command rejects outputs that alias each other or any snapshot, including
symlinks and hard links. It renders and opens both reports and checks for
detectable destination changes before truncating either. Concurrent edits can
go undetected. In-place writes are not atomic as a pair. Write errors
trigger no rollback.

On failure, check stderr and both files before retrying. Use distinct fresh
destinations if prior files matter.

## CI

For pushes and pull requests to `main` or `master`, CI checks formatting, tests
all Rust workspace targets and runs the full Python suite. Tags matching `v*`
and manual runs also build the release binary. CI uses separate cache keys for
checks and full builds.

The Sunday run at 04:37 JST skips Python tests. It runs the Rust checks and
release build unless CI confirms that relevant inputs are unchanged since the
last successful scheduled or manual build.
