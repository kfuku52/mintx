# Reproduce proposal 03

Source revision: `cdae89a3aa56bc2cda92ac84e33de74808d9d3a1`. Baseline is a clean copy of that revision. Apply `candidate.patch` to a separate copy only. The source clone locations and toolchain are recorded below; these temporary directories are not required to understand the raw evidence.

Environment used: Apple Silicon arm64 macOS Darwin 27.0.0; 12 logical CPUs; 68,719,476,736 bytes RAM; native Rust 1.99.1. Release profile from the repository (`lto=thin`, `codegen-units=1`, `panic=abort`). All CPU-heavy work uses a common `fcntl.flock`, so timing runs do not overlap another candidate's build or measurement.

```sh
python3 run_locked.py cargo build --locked --release --manifest-path /tmp/mintx-perf-20261022/baseline/Cargo.toml -p mintx-v2 --bin mintx-v2
python3 run_locked.py cargo build --locked --release --manifest-path /tmp/mintx-perf-20261022/candidate-03/Cargo.toml -p mintx-v2 --bin mintx-v2
python3 ab_benchmark.py --baseline /tmp/mintx-perf-20261022/baseline/target/release/mintx-v2 --candidate /tmp/mintx-perf-20261022/candidate-03/target/release/mintx-v2 --out /opt/benchmark/user/repos/mintx/work/performance-ten-20261022/03-counter-io/ab100k
python3 run_locked.py cargo test --locked --manifest-path /tmp/mintx-perf-20261022/candidate-03/Cargo.toml -p mintx-kmer
python3 run_locked.py python3 microbench.py
```

`run_locked.py` injects the local CARGO_HOME, RUSTUP_HOME and native tool PATH. `ab_benchmark.py` selects the checked-in 100,000-pair DRR016127 pilot by absolute path and records SHA-256 of both compressed input files and both binaries in `ab100k/raw.json`; it runs a warmup pair then three alternating measured pairs with eight threads. Exact CLI flags and output hashes are recorded per run. Maximum RSS comes from macOS `/usr/bin/time -l`, in bytes. Timing excludes compilation.

The standard-library-only `writer_bench.rs` writes five million uniform hashed bucket observations to 64 files using 8 KiB, 64 KiB and 256 KiB buffers, with 8- and 17-byte records, one warmup and three measured runs per width/capacity in alternating capacity order. It measures the writing loop and explicit flush, and counts underlying Write calls. It is an I/O mechanism experiment, not a full counter benchmark; it omits sequence encoding, quality-window processing, sorting, aggregation and graph stages. The 17-byte record uses one write call, whereas MinTx's wide writer uses a 16-byte plus 1-byte call. Full output hashes are checked after each run. Files are removed only after hashing.
