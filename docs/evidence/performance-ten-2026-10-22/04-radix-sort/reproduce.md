# Reproduction

Source revision: `cdae89a3aa56bc2cda92ac84e33de74808d9d3a1`; candidate source is an isolated copy at `/tmp/mintx-perf-20261022/candidate-04`. Apply `candidate.patch` at that revision. No production source was edited.

Shared tools and lock are configured by `run_locked.py` (Rust 1.99.1, aarch64-apple-darwin). Use the same release profile as the repository: opt-level 3, thin LTO, codegen-units 1, panic abort. No `target-cpu=native` flags were added.

```bash
python3 /tmp/mintx-perf-20261022/run_locked.py cargo build --locked --release --manifest-path /tmp/mintx-perf-20261022/candidate-04/Cargo.toml -p mintx-v2 --bin mintx-v2
python3 /tmp/mintx-perf-20261022/run_locked.py cargo test --locked --manifest-path /tmp/mintx-perf-20261022/candidate-04/Cargo.toml -p mintx-kmer
python3 /tmp/mintx-perf-20261022/run_locked.py cargo fmt --all --manifest-path /tmp/mintx-perf-20261022/candidate-04/Cargo.toml -- --check
python3 /tmp/mintx-perf-20261022/run_locked.py python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261022/04-radix-sort/microbench.py
python3 /tmp/mintx-perf-20261022/run_locked.py python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261022/04-radix-sort/collect_real.py
python3 /tmp/mintx-perf-20261022/run_locked.py python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261022/04-radix-sort/real_microbench.py
python3 /tmp/mintx-perf-20261022/ab_benchmark.py --baseline /tmp/mintx-perf-20261022/baseline/target/release/mintx-v2 --candidate /tmp/mintx-perf-20261022/candidate-04/target/release/mintx-v2 --out /opt/benchmark/user/repos/mintx/work/performance-ten-20261022/04-radix-sort/ab100k
```

The microbenchmarks assert full array equality to standard sorting on every invocation; the printed checksums are secondary diagnostics. Sort timers include radix's scratch allocation, but exclude generating/cloning input and the independent standard-sort oracle. Each mode runs as a separate process under `/usr/bin/time -l`, with alternating order, one discarded warmup and five measured pairs per case. Expected-vector storage is present in both modes, so microbench absolute RSS exceeds the production sort kernel; the delta measures the extra scratch array.

The real observations come from the first 100,000 DRR016127 read-1 records at k=27, 64 hash buckets, using the unchanged baseline exact counter. Four predetermined buckets (0, 1, 7, 31) were preserved with input hashes. Real collection is not a timed before/after comparison.

The E2E harness uses both mates, balanced profile, eight threads, one discarded warmup and three measured pairs. It records commands, input/binary/output SHA256, stage timings and macOS peak RSS. Our own builds/timings are serialized; unrelated user CPU jobs remain active. These are pilot measurements on one machine and accession.
