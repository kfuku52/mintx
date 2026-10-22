#!/bin/sh
set -eu
LAB=/tmp/mintx-perf-20261022
RESULT=/opt/benchmark/user/repos/mintx/work/performance-ten-20261022/02-gzip-backend
python3 "$LAB/run_locked.py" cargo build --release --manifest-path "$LAB/reader02-baseline/Cargo.toml"
python3 "$RESULT/micro.py" --baseline "$LAB/reader02-baseline/target/release/io_probe" --out "$RESULT/micro-initial-baseline" --repeats 3
python3 "$LAB/run_locked.py" cargo build --release --manifest-path "$LAB/reader02-candidate/Cargo.toml"
python3 "$RESULT/micro.py" --baseline "$LAB/reader02-baseline/target/release/io_probe" --candidate "$LAB/reader02-candidate/target/release/io_probe" --out "$RESULT/micro-ab" --repeats 5
python3 "$LAB/run_locked.py" cargo test --locked -p mintx-io -p mintx-v2 --all-targets --manifest-path "$LAB/candidate-02/Cargo.toml"
python3 "$LAB/run_locked.py" cargo build --locked --release -p mintx-v2 --bin mintx-v2 --manifest-path "$LAB/candidate-02/Cargo.toml"
python3 "$LAB/ab_benchmark.py" --baseline "$LAB/baseline/target/release/mintx-v2" --candidate "$LAB/candidate-02/target/release/mintx-v2" --out "$RESULT/ab100k"
