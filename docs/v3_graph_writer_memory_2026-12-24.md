# MinTx v3 graph writer memory on Mac, 2026-12-24

**At eight threads the candidate reduced median peak RSS by 8.7–11.1% versus the supplied split and stayed within 1.3% of the original direct writer’s peak.** In all 16 triples the candidate used less memory than the split and beat the original on both wall and build time. Median wall time fell 10.8–17.4% and build time fell 17.0–27.0% versus the original.

The [measurements](evidence/v3_graph_writer_memory_2026-12-24.tsv) below are medians in **base / split / candidate** order. RSS Δ compares candidate with split. DRR is DRR016127 (1,000,000 pairs, automatic correction inactive). SRR4733601 (1,212,572 pairs) and SRR12141748 (951,813 pairs) used gzip and automatic correction.

| Sample | Threads | Triples | Peak MiB | RSS Δ | Wall s | Build s | CPU s |
|---|---:|---:|---|---:|---|---|---|
| DRR plain | 8 | 4 | 272.1 / 306.4 / 275.5 | -10.1% | 1.89 / 1.53 / 1.56 | 1.28 / 0.91 / 0.94 | 4.03 / 4.45 / 4.57 |
| SRR4733601 | 8 | 4 | 561.2 / 628.5 / 559.9 | -10.9% | 6.37 / 5.76 / 5.68 | 3.86 / 3.30 / 3.21 | 18.44 / 18.56 / 18.70 |
| SRR12141748 | 8 | 4 | 1308.5 / 1433.0 / 1307.8 | -8.7% | 12.90 / 11.29 / 11.41 | 5.90 / 4.29 / 4.37 | 34.10 / 33.13 / 34.74 |
| DRR gzip | 8 | 4 | 269.8 / 300.7 / 267.3 | -11.1% | 1.76 / 1.50 / 1.52 | 1.18 / 0.93 / 0.93 | 4.26 / 4.57 / 4.58 |
| DRR plain | 1 | 6 | 321.5 / 321.7 / 323.0 | +0.4% | 3.95 / 3.97 / 4.04 | 3.23 / 3.26 / 3.33 | 3.89 / 3.96 / 4.04 |
| DRR plain | 4 | 6 | 264.7 / 264.9 / 262.2 | -1.0% | 1.85 / 1.93 / 1.95 | 1.24 / 1.32 / 1.33 | 3.90 / 3.99 / 4.07 |
| SRR4733601 | 4 | 3 | 554.7 / 554.8 / 561.2 | +1.2% | 6.32 / 6.29 / 6.38 | 3.87 / 3.86 / 3.91 | 16.13 / 16.05 / 16.21 |
| SRR4733601 | 1 | 9 | 539.1 / 539.2 / 539.3 | 0.0% | 15.45 / 15.09 / 15.41 | 11.30 / 11.16 / 11.28 | 15.33 / 15.08 / 15.41 |
| SRR12141748 | 4 | 6 | 1290.6 / 1293.7 / 1292.8 | -0.1% | 13.66 / 14.04 / 14.30 | 6.64 / 6.76 / 6.96 | 30.47 / 31.01 / 31.53 |
| SRR12141748 | 1 | 3 | 1279.1 / 1282.6 / 1280.3 | -0.2% | 30.32 / 29.95 / 30.50 | 18.40 / 18.19 / 18.64 | 29.72 / 29.68 / 30.30 |

At eight threads the candidate won 7/16 wall comparisons against the split. Median changes ranged from −1.5% to +2.4%. The largest CPU cost versus split was +4.9% on SRR12141748, where the smaller initial table requires a rehash. CPU rose 13.5% versus the direct base on plain DRR.

At one and four threads all six wall medians rose 1.3–2.1% versus split. Relative to the original, changes ranged from −0.2% to +5.5% (plain DRR at four). On SRR12141748 at four, the median change within triples was +2.2% versus split. On SRR4733601 at one, the first six triples gave a 6.5% increase in wall medians. A later reverse-order visit ran faster for all three binaries. With all nine triples the median increase was 2.1% and the median within-triple change was +1.7%. Host activity varied between visits, so the effect of order alone is unresolved.

## Storage and timing tradeoff

The [previous split](v3_graph_writer_2026-12-24.md) reserved space for each key twice and copied keys after joining. The new layout stores 8 bytes of key and 8 bytes of adjacency heads per vertex in separate arrays indexed by the same ID. The dictionary writer takes the final key array and returns it by move. The edge writer receives oriented IDs in order through a one-slot channel and initializes heads up to each batch’s exact vertex count. Fork flags reuse the key’s high bits after the index is dropped.

The direct writer appends heads only for new keys. Every budgeted build stays direct, as do builds below eight effective threads. Pressure estimates count growth copies independently. Both arrays spill, grow, remap and contribute to scratch bytes. The layout adds one private file on graph spill and separates accesses that used to share a cache line. On macOS uncorrected handoff reserves three lazy 1 MiB mappings. Growth can temporarily hold an old prefix and its replacement.

An initial trial kept the split’s eager dictionary reservation. At eight threads it cut median RSS to 593 MiB on SRR4733601, still 34 MiB above the direct release. Correction can collapse distinct words, and filling empty slots touches every page. The candidate starts one doubling below the key capacity, with 1,024 to 2²⁴ slots (64 MiB maximum initially). Normal growth at 75% load can still require a rehash. In a separate two-pair probe after warm-ups, median RSS fell from 593 to 557 MiB on SRR4733601 with wall time 5.90 → 5.77 s. SRR12141748 grew the index and peaked near 1,304 MiB with both hints (12.51 → 12.29 s). The probe is too small to distinguish close timings. These trials are excluded from the table.

## Reproduction

macOS 27.0.1 arm64, 12 logical CPUs, Rust and Cargo 1.94.0, Python 3.14.7. Use the biased-coin-rust-arm64 bin directory first on PATH and miniforge3-arm64 `python3 -BS`. Set `CARGO_INCREMENTAL=0 CARGO_PROFILE_DEV_DEBUG=0 CARGO_PROFILE_TEST_DEBUG=0`. Run `cargo build --release --locked --offline -j4 --bin mintx` in separate clean temporary targets, copying out each executable and removing its target before the next build.

Build the source manifest from the 68 regular files under Cargo.toml, Cargo.lock, crates and src. Sort relative paths in C order and hash the concatenation of each lowercase SHA-256, two spaces, path and LF. The supplied base archive had SHA-256 `60aebac9af86a9c14a889f45ee03323f835e297ec3a3d8bf98167e587576fba2`.

| Release | Source manifest SHA-256 | Local binary SHA-256 |
|---|---|---|
| B · `7a76669e42380ce53870f152f35a503e3f3b60e3` | `fe6875d9b46682ef7a04fdebe81f5ebc75180345572f5661b9a3b38c01a59e29` | `595457050d362d1ab10ab2c59bb75f19ef4f01a3b64352723429b4938df76349` |
| S · `736efc0172018d40a9fbdef1afec50b465089df4` | `68aad4b642d1bcf79a288214a895eacbda7f7ad39b4960d2467f90f7961db254` | `d320353257333b95c9ce08eb78e4c52d7d1d58858f9d6b78f26e167f10fad0f2` |
| C · candidate | `75c42b10c00d685f8a6a0ecdb5f84e1533161c2f82264f501c5ecf37b1ae4615` | `8b413019c77f69dfdf1592778ccbf8d026febe28b6006378c67aaf81b5e296fd` |

Use [v3_parallel.py](../bench/v3_parallel.py) and `perf.panel()`. Verify the frozen digest of both mates and quant.sf. Inflate only DRR for plain rows. Follow TSV row order, calling `measure` serially in fresh directories with `assemble -1 R1 -2 R2 -t T --scratch-dir DIR --report REPORT -o FASTA`. Rotate BSC → SCB → CBS. Each visit starts with one excluded triple immediately preceding its first listed rotation. Each metric series is chronological per release. Wall spans launch to exit, CPU sums user and system, peak RSS divides Darwin wait4 bytes by 2²⁰. Build includes input, correction and graph construction.

Run four measured triples at eight threads and three at one and four in TSV order. Then rewarm and run three more triples on DRR plain 1, DRR plain 4, SRR4733601 1 and SRR12141748 4 to check slower or noisy results. Finally rewarm SRR4733601 1 for the opposite rotation (BCS → CSB → SBC). Keep all visits.

All 192 runs, including 45 excluded warm-ups, matched the [frozen FASTA and ordered fields](evidence/v3_parallel_2026-12-24.tsv). The TSV stores actual threads in the counter digest. Only build, simplify, compact, inference and total milliseconds are excluded. Normalizing only threads to four also matched the [historical digest](evidence/v3_spectrum_2026-12-24.tsv). Linux will be measured separately.

## Verification

* The candidate matched plain DRR at every thread count from 1 through 12. At eight, all releases matched the frozen FASTA and each other’s ordered fields within each storage mode, excluding times and measured RSS. Fragment scratch bytes were 0 with forced memory and 19,783,100 with forced disk or a 1 GiB budget. A one-byte budget preserved prior FASTA and report files and left scratch empty.
* With correction forced on the first 50,000 gzip pairs of SRR12141748 at four threads, uncapped and 128 MiB runs produced identical FASTA (644 records). Under pressure, ordered fields agreed except for times, peak RSS and graph scratch bytes (70,825,888 / 72,998,784 / 72,998,784). Live RSS determines when migration starts. All spilled the graph, translation and correction replay. Candidate peak was 115.7 MiB.
* Tests compare both vertex arrays, links, siblings, outgoing order and fragment evidence across direct and parallel builds. They check replay allocation reuse, isolated IDs, disk migration, growth, thread budgets and in-flight read and write errors.
* Passed `cargo fmt --all -- --check`, `cargo test --workspace --all-targets` (328), `cargo test --workspace --doc` (one), `cargo clippy --workspace --all-targets -- -D warnings` and `python3 -BS -m unittest discover -s bench` (19). Tests and Clippy used `--locked --offline -j4`. Both trial patches applied with `patch -p1 -F0` in separate disposable copies.

## All changed files

- `bench/low_expression_probe.patch`
- `crates/mintx-v3/src/graph.rs`
- `crates/mintx-v3/src/graph/index.rs`
- `docs/evidence/v3_graph_writer_memory_2026-12-24.tsv`
- `docs/v3.md`
- `docs/v3_graph_writer_memory_2026-12-24.md`
