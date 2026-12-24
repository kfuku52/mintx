# MinTx v3 default graph writer, 2026-12-24

**Keep batch ID resolution for corrected replay below eight threads.** On SRR12141748 at the four-thread default, median build time fell 10.4% on Mac and 9.1% on Linux relative to the [reduced-memory split](v3_graph_writer_memory_2026-12-24.md). Wall time fell 4.7% and 8.2%. Both hosts also beat the pre-parallel median. The tradeoff is a small repeatable build cost on SRR4733601. The Linux eight-thread wall result remains uncertain.

## Matched releases

[Raw runs](evidence/v3_writer_default_2026-12-24.tsv) are summarized as **base (B) / current (C) / candidate (F)** medians. Wins count triples where F finished faster than C. Changes compare unrounded F and C medians. Plant (SRR12141748, 951,813 pairs) and Fly (SRR4733601, 1,212,572) used gzip and automatic correction. DRR (DRR016127, 1,000,000) and Rice (SRR12023559_5M, 5,000,000) used plain mates with automatic correction inactive.

| Host and sample | T | Wins | Wall s | Δ | Build s | Δ | CPU s | Peak MiB |
|---|---:|---:|---|---:|---|---:|---|---|
| Mac Plant | 4 | 6/6 | 13.91 / 14.35 / 13.67 | -4.7% | 6.74 / 7.07 / 6.33 | -10.4% | 30.83 / 31.48 / 30.79 | 1291.7 / 1291.3 / 1293.8 |
| Mac DRR | 4 | 5/8 | 1.64 / 1.75 / 1.73 | -1.1% | 1.08 / 1.17 / 1.14 | -2.2% | 3.67 / 3.81 / 3.80 | 262.6 / 264.0 / 262.4 |
| Mac Fly | 4 | 2/8 | 5.86 / 6.04 / 6.11 | +1.2% | 3.61 / 3.74 / 3.83 | +2.3% | 15.07 / 15.40 / 15.36 | 560.5 / 557.4 / 559.9 |
| Mac Plant | 8 | 3/6 | 11.69 / 10.04 / 10.22 | +1.8% | 5.39 / 3.82 / 3.81 | -0.3% | 31.54 / 30.93 / 31.22 | 1305.0 / 1304.4 / 1314.3 |
| Mac Fly | 8 | 3/4 | 5.72 / 5.06 / 5.00 | -1.2% | 3.52 / 2.85 / 2.83 | -0.6% | 16.35 / 16.53 / 16.42 | 564.1 / 562.6 / 563.8 |
| Mac DRR | 8 | 3/4 | 1.57 / 1.23 / 1.20 | -1.9% | 1.04 / 0.68 / 0.68 | -0.4% | 3.69 / 3.86 / 3.81 | 270.4 / 270.3 / 271.2 |
| Mac DRR | 1 | 1/2 | 3.70 / 3.80 / 3.77 | -0.8% | 3.03 / 3.10 / 3.08 | -0.8% | 3.65 / 3.80 / 3.77 | 323.0 / 320.8 / 323.3 |
| Mac Fly | 1 | 0/4 | 14.37 / 14.21 / 14.37 | +1.1% | 10.70 / 10.51 / 10.67 | +1.6% | 14.31 / 14.20 / 14.36 | 538.8 / 537.0 / 537.8 |
| Mac Plant | 1 | 2/2 | 25.74 / 26.12 / 25.77 | -1.3% | 15.66 / 15.93 / 15.46 | -2.9% | 25.72 / 26.10 / 25.76 | 1277.4 / 1277.9 / 1278.2 |
| Linux Plant | 4 | 4/6 | 23.71 / 24.58 / 22.56 | -8.2% | 12.00 / 12.56 / 11.43 | -9.1% | 53.59 / 57.43 / 52.99 | 1242.2 / 1241.1 / 1242.9 |
| Linux Rice | 4 | 4/6 | 21.15 / 19.94 / 18.91 | -5.2% | 15.37 / 14.91 / 14.19 | -4.8% | 46.15 / 44.26 / 43.37 | 833.2 / 835.3 / 835.0 |
| Linux Plant | 8 | 1/4 | 28.95 / 17.53 / 21.15 | +20.7% | 9.97 / 7.26 / 7.63 | +5.1% | 61.27 / 52.62 / 55.82 | 1264.4 / 1261.0 / 1261.2 |
| Linux Rice | 8 | 2/4 | 20.84 / 15.32 / 14.94 | -2.5% | 15.46 / 10.23 / 9.92 | -3.1% | 45.52 / 46.35 / 46.02 | 814.2 / 817.8 / 819.0 |

Plant won all six four-thread Mac triples against C on build and wall time. Median within-triple wall change was −4.7% (−6.8% to −1.0%). Against B the wall and build medians fell 1.8% and 6.1%. Fly build rose in all eight triples, with a median paired increase of 2.8%. Its one-thread builds also slowed in all four. Plain DRR still took 5.7% longer than B at four threads. Its last two wall differences versus C were within 0.3%. At eight threads, Plant wall medians rose 1.8% versus C but the paired median was −0.4%, with wins evenly split. Peak medians across the Mac controls stayed within 1% of C.

At four threads on Linux, Plant won four of six triples on both wall and build. Median paired changes were −6.0% and −10.3%. Both medians fell 4.8% versus B. The wall gain versus C shrank from 12.7% to 2.7% on revisit. Omitting one triple at a time gives −20.7% to +5.3%. Rice wall changes within triples ranged from −29.3% to +46.6% and its revisit medians tied to 0.1%. The unchanged uncorrected loop gives no basis for claiming a rice speedup.

**Linux Plant at eight threads warrants caution.** Wall rose 20.7% and CPU 6.1% versus C. Build rose 5.1%, with two wins and a paired median of +1.1%. Reported total times in measured order were C 16.946, 18.057, 14.823, 18.893 s and F 18.932, 19.942, 16.863, 16.921 s (+2.4% in medians). The 83.36 s F run spent 64.43 s outside that timer. B and C also had gaps of 18.32 and 15.73 s. All runs count. Omitting any one triple moves the wall change between −6.3% and +49.3%. The split algorithm did not change. Shared load, placement, work outside the report timer and binary differences cannot be separated here. At eight threads the largest Linux Plant peaks were 1,263.0 MiB for C and 1,269.5 MiB for F.

## What changed

The [memory change](v3_graph_writer_memory_2026-12-24.md) separated keys and adjacency heads even for a single writer. The old loop interleaved dictionary probes, head checks, edge updates and fragment writes. On Plant the current four-thread consumer spent 4.39 of 4.41 s inside batches. It was rarely waiting for input. Separate key and head accesses are a plausible cost, though these measurements cannot isolate cache misses or compiler effects.

During unbudgeted corrected replay below eight threads, the [same writer](../crates/mintx-v3/src/graph.rs) now assigns IDs on first occurrence across a batch, then updates edges in input order. It reuses the split's exact neighboring-ID checks, in-place oriented IDs and half-capacity dictionary hint (at most 64 MiB initially). It adds no buffer, worker or channel. Growth still follows actual insertions. The split at eight or more threads, the uncorrected loop and all pressure and spill paths are unchanged.

In a separate four-thread Mac probe of C and F, count each ordinary dictionary call and each slot examined inside it, excluding rehash probes. Time growth and sum batch consumer intervals with `Instant`. Batch times include flushing. These instrumented runs are separate from release timings.

| Sample | Calls M | Slots M | Grows | Growth ms | Busy s |
|---|---|---|---|---|---|
| Plant | 21.20 → 29.23 | 60.66 → 53.45 | 15 → 1 | 213 → 119 | 4.18 → 3.87 |
| Fly | 9.73 → 11.48 | 21.15 → 15.09 | 13 → 0 | 40 → 0 | 2.26 → 2.41 |

Fewer probes came with more dictionary calls and a second pass over the seeds. Plant saved about 95 ms in growth, so rehashing explains part of the improvement. On Fly, head checks had already bypassed 31.25 of 40.98 million seeds. The extra work outweighed the savings.

In two exploratory four-thread triples per sample after warm-up, reserving slots alone gave Plant build 7.25 s versus 7.11 s current. Two passes gave 6.84 s but raised DRR build from 1.28 to 1.41 s. In another two triples, prechecking the first key of each read before two passes gave Plant 6.63 versus 7.13 s current, Fly 4.05 versus 4.04 and DRR 1.35 versus 1.24. We kept the simpler replay-only version. Probes and exploratory builds are excluded from the TSV.

## Reproduction and checks

B is pre-parallel `7a76669e`, C is the supplied `e3bdb828` tree matching `160db1b2`, and F is the tested candidate. The base archive SHA-256 was `60aebac9af86a9c14a889f45ee03323f835e297ec3a3d8bf98167e587576fba2`. Hash 68 lines in C path order for the regular files under Cargo.toml, Cargo.lock, crates and src. Each line contains lowercase SHA-256, two spaces, relative path and LF.

| Release | Manifest SHA-256 |
|---|---|
| B | `fe6875d9b46682ef7a04fdebe81f5ebc75180345572f5661b9a3b38c01a59e29` |
| C | `75c42b10c00d685f8a6a0ecdb5f84e1533161c2f82264f501c5ecf37b1ae4615` |
| F | `73d5dea1cd8cdf21a88f7805a28e282f1154fccbc2d0ba7005937dd0a9d34561` |

Use rustc and Cargo 1.94.0, `CARGO_INCREMENTAL=0 CARGO_PROFILE_DEV_DEBUG=0 CARGO_PROFILE_TEST_DEBUG=0`. Build each clean copy in a separate empty target with `cargo build --bin mintx --release --offline --locked -j4`. Use `python3 -BS` and run the three releases serially in fresh directories with `mintx assemble -1 R1 -2 R2 -t T --scratch-dir DIR --report REPORT -o FASTA`. Measure launch to exit, wait4 user plus system CPU and peak RSS in MiB (Darwin bytes, Linux KiB). Build includes input and any correction.

- macOS 27.0.1 arm64, 12 logical CPUs, biased-coin-rust-arm64 tools first, miniforge3-arm64 Python 3.14.7. Use [v3_parallel.measure](../bench/v3_parallel.py), verify the panel digest of both mates and quant.sf and inflate DRR. Visit Plant, DRR, Fly at four threads, then Plant, Fly, DRR at eight (four triples each). Revisit the four-thread rows, then DRR, Fly, Plant at one, then DRR 4, Fly 4, Fly 1 and Plant 8 (two triples per visit).
- SHIROKANE shared Xeon 6966P-C, Linux 5.14 x86_64, Python 3.12.0. Job `137107407` exited before building because the CPU labels were localized. After a queue check, job `137107483` used `LC_ALL=C` for lscpu and the [prior job 137100561 setup](v3_graph_writer_shirokane_2026-12-24.md) with `-q mjobs.q -pe def_slot 8 -l mjob,mem_req=5G,s_vmem=5G,h_rt=01:30:00`. Use scheduler TMPDIR, a fresh Cargo home and offline vendor replacement. Verify toolchain archives, 76 locked packages and 4,330 vendor files. Recheck source manifests after builds and tests. Tar ignored 3,425 Apple provenance attributes in the cached vendor archive. Use [v3_spectrum_scaling.measure](../bench/v3_spectrum_scaling.py), both mate hashes and the rice sampling record (seed 20261221). Visit Plant then Rice at four and eight (four triples each), then revisit both at four (two more).
- Follow the TSV order within each setting. Before each visit, exclude one warm-up triple in reverse of that visit’s first order. Every metric lists measured values chronologically per binary. Check every run including warm-ups against the [Mac](evidence/v3_parallel_2026-12-24.tsv) or [Linux](evidence/v3_spectrum_shirokane_2026-12-24.tsv) FASTA and ordered report SHA-256. Hash key, tab, value and LF, retaining effective threads and removing only build, simplify, compact, inference and total milliseconds. Also check Mac history with threads set to four and Linux cross-thread hashes after dropping the validated thread field.

The scheduler and job log both recorded exit 0 and the job left the queue. All 180 Mac and 78 Linux runs matched, including 48 and 18 warm-ups respectively. The TSV contains 13 settings and 768 measured values. Linux source-only tests passed for B, C and F (245, 249 and 251 tests plus one doctest each).

Mac passed `cargo fmt --all -- --check`, `cargo test --workspace --all-targets` (330), `cargo test --workspace --doc` (one), `cargo clippy --workspace --all-targets -- -D warnings` and `python3 -BS -m unittest discover -s bench` (19). Tests and Clippy used `--offline --locked -j4`. Both trial patches applied separately with `patch -p1 -F0`. New tests check hint use, index reuse across writes and equality of IDs, keys, adjacency order, links, sibling rows and fragment evidence through growth and partial batches.

## All changed files

- `bench/low_expression_probe.patch`
- `crates/mintx-v3/src/graph.rs`
- `crates/mintx-v3/src/graph/index.rs`
- `docs/evidence/v3_writer_default_2026-12-24.tsv`
- `docs/v3.md`
- `docs/v3_writer_default_2026-12-24.md`
