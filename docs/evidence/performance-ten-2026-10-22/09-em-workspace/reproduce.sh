#!/bin/bash
set -euo pipefail
out_dir="$(cd "$(dirname "$0")" && pwd)"
lab_dir=/tmp/mintx-perf-20261022
candidate_dir="$lab_dir/candidate-09"
# The candidate source copy is baseline commit cdae89a3 plus candidate.patch.
# Toolchain: native aarch64-apple-darwin Rust 1.99.1, stored in lab_dir/tools.
python3 "$out_dir/run_locked.py" cargo build --locked --release --manifest-path "$candidate_dir/Cargo.toml" -p mintx-v2 --bin mintx-v2
python3 "$out_dir/run_locked.py" cargo test --locked --manifest-path "$candidate_dir/Cargo.toml" -p mintx-infer --all-targets
python3 "$out_dir/run_locked.py" cargo fmt --all --manifest-path "$candidate_dir/Cargo.toml" -- --check
python3 "$out_dir/run_locked.py" rustc -O --edition=2021 "$out_dir/em_micro.rs" -o "$out_dir/em_micro"
python3 "$out_dir/micro.py"
python3 "$out_dir/ab_benchmark.py" --baseline "$lab_dir/baseline/target/release/mintx-v2" --candidate "$candidate_dir/target/release/mintx-v2" --out "$out_dir/ab100k-rerun"
