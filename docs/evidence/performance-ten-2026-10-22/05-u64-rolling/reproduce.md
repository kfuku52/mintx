# Reproduction

This experiment uses isolated source copies under `/tmp/mintx-perf-20261022`. Recreate baseline and candidate-05 from commit `cdae89a3aa56bc2cda92ac84e33de74808d9d3a1` before running if those directories no longer exist. Do not reset or modify the user's checkout. Shared `run_locked.py` supplies the task-local native Rust toolchain and serializes CPU-heavy work with the benchmark flock.

```sh
python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261022/05-u64-rolling/prepare.py
python3 /tmp/mintx-perf-20261022/run_locked.py rustfmt /tmp/mintx-perf-20261022/candidate-05/crates/mintx-kmer/src/lib.rs
python3 /tmp/mintx-perf-20261022/run_locked.py cargo build --locked --release -p mintx-v2 --bin mintx-v2 --manifest-path /tmp/mintx-perf-20261022/candidate-05/Cargo.toml
python3 /tmp/mintx-perf-20261022/run_locked.py cargo test --locked -p mintx-kmer --manifest-path /tmp/mintx-perf-20261022/candidate-05/Cargo.toml
python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261022/05-u64-rolling/microbench.py
python3 /tmp/mintx-perf-20261022/ab_benchmark.py --baseline /tmp/mintx-perf-20261022/baseline/target/release/mintx-v2 --candidate /tmp/mintx-perf-20261022/candidate-05/target/release/mintx-v2 --out /opt/benchmark/user/repos/mintx/work/performance-ten-20261022/05-u64-rolling/ab100k
```

`prepare.py` restores the targeted file from the isolated baseline, adds the candidate and differential test, and emits the benchmark with exact old and proposed functions. `microbench.py` compiles with `rustc -O`, excludes warmup, alternates order, and verifies exact checksums before summarizing. `ab100k/raw.json` holds original binary hashes, commands, report values and output hashes; do not overwrite the original results when collecting a new run.
