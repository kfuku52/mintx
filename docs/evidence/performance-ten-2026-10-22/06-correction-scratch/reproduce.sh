#!/bin/sh
set -eu
# Source commit cdae89a3aa56bc2cda92ac84e33de74808d9d3a1; source copies created by parent.
HERE=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
LAB=/tmp/mintx-perf-20261022
SRC="$LAB/candidate-06"
# On a fresh copy: git apply "$HERE/candidate.patch"
mkdir -p "$SRC/crates/mintx-kmer/examples"
cp "$HERE/scratch_bench.rs" "$SRC/crates/mintx-kmer/examples/scratch_bench.rs"
python3 "$HERE/run_locked.py" cargo fmt --manifest-path "$SRC/Cargo.toml" --all -- --check
python3 "$HERE/run_locked.py" cargo test --locked --manifest-path "$SRC/Cargo.toml" -p mintx-kmer -p mintx-v2 --all-targets -- --nocapture
python3 "$HERE/run_locked.py" cargo build --locked --release --manifest-path "$SRC/Cargo.toml" -p mintx-v2 --bin mintx-v2
python3 "$HERE/run_locked.py" cargo build --locked --release --manifest-path "$SRC/Cargo.toml" -p mintx-kmer --example scratch_bench
python3 "$HERE/run_locked.py" "$SRC/target/release/examples/scratch_bench"
python3 "$HERE/ab_benchmark.py" --baseline "$LAB/baseline/target/release/mintx-v2" --candidate "$SRC/target/release/mintx-v2" --out "$HERE/reproduced-ab100k"
