#!/bin/sh
set -eu
LAB=/tmp/mintx-perf-20261022
OUT=/opt/benchmark/user/repos/mintx/work/performance-ten-20261022/08-terminal-bounds
# Expects the common native Rust toolchain and pristine baseline/candidate-08 copies.
# Only candidate-08 is changed; never apply the patch to the product checkout.
python3 "$OUT/prepare.py"
python3 "$LAB/run_locked.py" cargo fmt --all --manifest-path "$LAB/candidate-08/Cargo.toml"
python3 "$LAB/run_locked.py" cargo build --locked --release --manifest-path "$LAB/candidate-08/Cargo.toml" -p mintx-v2 --bin mintx-v2
python3 "$LAB/run_locked.py" cargo test --locked --manifest-path "$LAB/candidate-08/Cargo.toml" -p mintx-v2 --all-targets > "$OUT/tests.log" 2>&1
python3 "$LAB/run_locked.py" cargo fmt --all --manifest-path "$LAB/candidate-08/Cargo.toml" -- --check > "$OUT/fmt.log" 2>&1
python3 "$OUT/prepare_micro.py"
python3 "$LAB/run_locked.py" rustc -O "$OUT/micro.rs" -o "$OUT/micro"
python3 "$LAB/run_locked.py" "$OUT/micro" > "$OUT/micro-raw.csv"
python3 "$LAB/ab_benchmark.py" --baseline "$LAB/baseline/target/release/mintx-v2" --candidate "$LAB/candidate-08/target/release/mintx-v2" --out "$OUT/ab100k"
python3 "$OUT/finalize.py"
