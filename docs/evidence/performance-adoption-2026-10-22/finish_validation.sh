#!/bin/sh
set -eu
cd /opt/benchmark/user/repos/mintx
OUT=work/performance-adoption-20261022
python3 /tmp/mintx-perf-20261022/run_locked.py cargo test --locked --release -p mintx-kmer -p mintx-cdbg -p mintx-evidence -p mintx-v2 --all-targets > "$OUT/rust-affected-release-tests.log" 2>&1
python3 "$OUT/validate_cli.py" --baseline /tmp/mintx-adoption-20261022/baseline/target/release/mintx-v2 --candidate target/release/mintx-v2 --out "$OUT/cli-regression" > "$OUT/cli-regression.log" 2>&1
python3 "$OUT/ab_benchmark.py" --baseline /tmp/mintx-adoption-20261022/baseline/target/release/mintx-v2 --candidate target/release/mintx-v2 --out "$OUT/combined-ab100k" --repeats 3 > "$OUT/combined-ab100k.log" 2>&1
python3 "$OUT/ab_benchmark.py" --baseline /tmp/mintx-adoption-20261022/baseline/target/release/mintx-v2 --candidate target/release/mintx-v2 --out "$OUT/combined-ab1m" --pairs 1m --repeats 3 > "$OUT/combined-ab1m.log" 2>&1
