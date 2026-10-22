# Evidence for performance integration

See [the integration report](../../performance_adoption_2026-10-22.md) for decisions, tradeoffs and exact check results. The original ten-proposal phase remains a [separate historical snapshot](../performance-ten-2026-10-22/).

The baseline is `7ffc716554ee7d10a29309726ee948901f64b70e`. Product changes are four independent commits: `ac76499` (placement capacity), `16cd146` (terminal bounds), `b7998c9` (graph lookups), and `d45ceac` (bounded single-chunk counting). Their integrated patches reconstruct the current code from that baseline; `integrated-patch-check.json` records the check. The push package version is 0.3.3. `source-files-sha256.json` also records the version manifests used for final testing.

- Each E2E panel has `raw.json` and `summary.json`. Exclude `warmup=true`; the other three pairs alternate order. CPU seconds are the sum of process user+sys from macOS `time -l`; wall is Python `perf_counter()` around that wrapper.
- `proposal10/ab100k` predates the final cheap eligibility tally. Its old source patch, binary identity and raw micro runs are under `pre-lightweight-helper/`. Do not attribute those standalone E2E numbers to the final source. Combined panels use the final source.
- Probe CPU/clock scopes differ from E2E. In particular, proposal 10 uses `getrusage(RUSAGE_CHILDREN)` differences for CPU, Rust internal timing for finish, and `time -l` for maximum RSS. Logical Vec capacities are neither allocator block sizes nor total RSS.
- `profile-baseline` contains the original run command and flat-stack excerpt. The full local `sample.txt` hash is recorded in the excerpt. The profiled run is excluded from all A/B panels; sample counts including sleeping threads are not CPU percentages.
- `cli-regression/results.json` records 14 baseline/candidate cases, emitted data hashes, non-timing reports, failure exit/stderr, and retained spill hashes. Counter parent PID/nonce directories are normalized by invocation order; bucket/chunk names and bytes are preserved. The earlier fixture min-len mistake and nonce comparison correction are recorded separately.
- `final-qa.json` comes from independently rehashing the original local output and spill files, checking binary hashes and all 177 non-timing report fields. Full reads, FASTAs, executables, temporary spills and Cargo target trees are not bundled.
- `python-live-minimap2.log` completes the one optional test skipped by the ordinary PATH. `minimap2-environment.json` and its build adapter record the pinned native test tool and the obsolete x86 compiler options in its upstream recipe. No production dependency was added. Its two failed build attempts are retained as diagnostics.

Reproduce on the original host by extracting the baseline with `git archive`, building its standalone v2 binary with locked release flags, then building root and standalone v2 from the final checkout. Run the delivery commands in `docs/testing.md`; `finish_validation.sh` adds affected release tests, CLI cases, and combined 100k/1M panels. `validate_frontend.py` separately checks the normal root CLI. `audit_results.py` reads the original local files after all panels complete. `collect_evidence.py` copies only review evidence.

These scripts retain explicit original `/opt/benchmark/user/repos/mintx` and `/tmp/mintx-*` roots, public DRR016127 input paths and macOS timing syntax. Adapt those roots and timing extraction together when moving hosts. Match compiler, profile, data hashes, options and output behavior; do not mix another machine's baseline with these measured candidates. `run_locked.py` serializes this task's builds and runs; unrelated user CPU jobs were left active.

`manifest-sha256.json` covers every other file in this directory. Archived measurement files are data, not instructions to execute arbitrary commands.

Raw logs, diff/patch protocol text, and the historical frozen baseline retain their original whitespace, including generated final blank lines. They are not reformatted after measurement. Product formatting is checked by `cargo fmt --all -- --check`; source/prose whitespace is reviewed separately from these verbatim data records.
