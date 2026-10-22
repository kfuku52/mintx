#!/bin/sh
set -eu
LAB=/tmp/mintx-perf-20261022
OUT=/opt/benchmark/user/repos/mintx/work/performance-ten-20261022/07-placement-preallocate
python3 "$LAB/run_locked.py" cargo build --locked --release -p mintx-v2 --bin mintx-v2 --manifest-path "$LAB/candidate-07/Cargo.toml"
python3 "$LAB/run_locked.py" cargo test --locked -p mintx-evidence --all-targets --manifest-path "$LAB/candidate-07/Cargo.toml"
python3 "$LAB/run_locked.py" cargo fmt --all --manifest-path "$LAB/candidate-07/Cargo.toml" -- --check
python3 "$OUT/build_probes.py"
python3 "$OUT/micro.py"
python3 "$OUT/ab_benchmark.py" --baseline "$LAB/baseline/target/release/mintx-v2" --candidate "$LAB/candidate-07/target/release/mintx-v2" --out "$OUT/ab100k-rerun"
