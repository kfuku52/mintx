# MinTx v3 parallel graph writing on Mac, 2026-12-24

**At eight threads the final release cut median build time 17–32% and end-to-end wall time 11–19%.** Construction was faster in 19/20 pairs and the full command in 18/20. The cost was 10–12% higher median peak RSS. CPU rose 7–10% on DRR and 2% on SRR4733601, and fell 3% on SRR12141748.

## Matched releases

The table summarizes the [raw measurements](evidence/v3_graph_writer_2026-12-24.tsv) as base → final medians. Speedup divides the two wall medians. Paired Δ is the median within-pair wall change. DRR is DRR016127 (1,000,000 pairs, automatic correction inactive). SRR4733601 (1,212,572 pairs) and SRR12141748 (951,813 pairs) used gzip and automatic correction.

| Sample | T | Wall wins | Wall s | Speedup | Paired wall Δ | Build s | Build wins | CPU s | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| DRR plain | 8 | 4/4 | 1.90 → 1.54 | 1.24× | -20.6% | 1.30 → 0.91 | 4/4 | 4.14 → 4.44 | 275.0 → 306.9 |
| DRR gzip | 8 | 5/6 | 1.79 → 1.55 | 1.15× | -10.7% | 1.20 → 0.95 | 5/6 | 4.34 → 4.76 | 272.9 → 299.9 |
| SRR4733601 | 8 | 4/4 | 6.01 → 5.33 | 1.13× | -10.9% | 3.69 → 3.06 | 4/4 | 16.96 → 17.34 | 562.3 → 632.0 |
| SRR12141748 | 8 | 5/6 | 12.41 → 10.53 | 1.18× | -14.8% | 5.71 → 3.91 | 6/6 | 32.77 → 31.71 | 1306.7 → 1437.3 |
| DRR plain | 4 | 1/2 | 2.00 → 2.00 | 1.00× | -0.1% | 1.34 → 1.36 | 1/2 | 4.36 → 4.14 | 268.9 → 264.5 |
| DRR gzip | 4 | 3/4 | 1.95 → 1.94 | 1.01× | -0.2% | 1.29 → 1.30 | 1/4 | 4.66 → 4.56 | 264.4 → 265.9 |
| SRR4733601 | 4 | 2/8 | 6.25 → 6.32 | 0.99× | +0.9% | 3.83 → 3.83 | 2/8 | 15.98 → 16.02 | 558.0 → 557.4 |
| SRR12141748 | 4 | 2/2 | 17.44 → 16.08 | 1.08× | -7.6% | 8.38 → 8.30 | 1/2 | 36.02 → 34.81 | 1293.9 → 1291.9 |
| DRR plain | 1 | 4/6 | 3.91 → 3.93 | 1.00× | -1.3% | 3.21 → 3.23 | 1/6 | 3.90 → 3.92 | 322.6 → 322.0 |
| DRR gzip | 1 | 2/8 | 4.21 → 4.29 | 0.98× | +0.9% | 3.50 → 3.55 | 2/8 | 4.20 → 4.25 | 321.6 → 322.4 |
| SRR4733601 | 1 | 2/2 | 15.67 → 15.46 | 1.01× | -1.3% | 11.50 → 11.28 | 2/2 | 15.54 → 15.40 | 541.6 → 539.2 |
| SRR12141748 | 1 | 0/4 | 28.44 → 28.75 | 0.99× | +1.1% | 17.48 → 17.39 | 2/4 | 28.38 → 28.69 | 1280.4 → 1278.6 |

Only the eight-thread rows use the split. The two slower runs were on DRR gzip (longer build) and SRR12141748 (faster build but longer overall). Peak RSS rose in all 20 pairs. The highest peaks were 1,314 → 1,452 MiB on SRR12141748.

Shared load varied between visits, including on unchanged stages. At four threads SRR4733601's apparent 7.1% slowdown after four pairs narrowed to 1.1% after eight. At one thread paired median wall changes ranged from −1.3% to +1.1%. SRR12141748 took longer in all four pairs despite slightly lower median build time. A small single-thread cost remains possible.

All 154 final release runs matched, including 42 excluded warm-ups. Run the TSV rows once with four pairs at eight threads and two elsewhere. After profiling and storage checks, repeat DRR gzip 8, SRR12141748 8, DRR gzip 4, SRR4733601 4, DRR gzip 1 and SRR12141748 1 for two pairs each to check slower or noisy results. Finish with four more pairs each on DRR plain 1, DRR gzip 1 and SRR4733601 4. Rewarm each visit. The series retain every measured run in visit order.

## Writer probes and cutoff

The original writer bypassed dictionary lookup on 23.41 of 30.18 million DRR seeds, 31.25 of 40.98 million for SRR4733601 and 34.58 of 55.78 million for SRR12141748. On SRR12141748 at eight threads, sampling every 64th read with a rotating offset gave 62 ms in interning after a miss, 48 ms on successful head checks including observation and fragment append, and 34 ms in connect and append after a miss. These sampled intervals include timer overhead and exclude most reads. Separately, flushing batches took 121 ms across the full pass.

The first split reused vertex records for predicting the next ID and kept separate temporary adjacency records. It peaked at 1,818 MiB on SRR12141748. Compact keys, exact neighboring ID checks and reserving dictionary slots from the replay hint reduced that to 1,435 MiB in the next probe. Before enabling the split, a separate opt-in build won 26/32 eight-thread pairs across two visits, with higher peak RSS in all 32. These exploratory builds are excluded from the final TSV.

The table shows single disposable runs of the final writer with the split forced off and on. Seconds cover uncorrected input or corrected replay, excluding spectrum counting and final restoration. The direct column measures the ordered consumer lifetime. Split time starts before reservations and ends after join. Per-batch `Instant` intervals measure vertex resolution, channel send including blocking, and edge processing through flush and recycling. Overlap sums intersections of work intervals. These elapsed times include descheduling. Edge idle is split time minus edge work and includes startup.

| Input | T | Direct | Split | Vertex | Send | Edge | Idle | Overlap |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| DRR plain | 8 | 1.123 | 0.736 | 0.638 | 0.093 | 0.692 | 0.044 | 0.598 |
| DRR gzip | 8 | 1.102 | 0.924 | 0.698 | 0.074 | 0.766 | 0.158 | 0.550 |
| SRR4733601 | 8 | 2.249 | 1.567 | 1.122 | 0.426 | 1.537 | 0.030 | 1.108 |
| SRR12141748 | 8 | 4.014 | 2.405 | 1.308 | 1.068 | 2.377 | 0.028 | 1.300 |
| DRR plain | 4 | 1.062 | 1.430 | 0.717 | 0.016 | 0.750 | 0.680 | 0.114 |
| SRR4733601 | 4 | 2.220 | 2.329 | 0.938 | 0.020 | 1.572 | 0.757 | 0.490 |
| SRR12141748 | 4 | 4.148 | 3.402 | 1.013 | 0.019 | 2.206 | 1.196 | 0.520 |

At eight the direct writer waited only 4–10 ms. In the split, edge updates limited corrected replay and the key copy after join took 2–8 ms. At four the extra writer left one dedicated preparation worker. Vertex input waits rose to 0.70–2.36 s and two of three graph passes slowed down. Eight is the lowest tested count with consistent gains. Five through seven retain the direct path.

## How the writers stay ordered

With eight effective threads and no memory limit, five workers prepare batches, the caller reads and two threads write. The caller also prepares every sixth batch in corrected replay. Above eight, extra threads still go to preparation. Counting, mapping and simplification are unchanged. Lower thread counts and all budgeted builds keep the direct writer and its pressure and spill checks.

1. The ordered consumer inserts canonical keys, grows the dictionary and assigns permanent vertex IDs on first occurrence. It tries the previous ID's two neighbors before hashing. Only an exact key match counts, including across read boundaries. This shortcut never implies an edge. Each seed's key becomes its oriented ID in place, preserving full positions and read boundaries.
2. A one-slot channel carries the batch and its ending vertex count. The edge writer initializes the new incidence heads, inserts and promotes links, updates counts and origin flags, and records overhangs, fragment runs and spills. The same loop processes observations in the same order. Its fast check now compares oriented ID and gap, equivalent to checking key, strand and gap.
3. Both writers check handle capacity before mutation. Each owns its growing arrays exclusively. Closing the sender drains the last partial round. A failed consumer drops its receiver to unblock producers. Joining the edge writer recovers a failed flush's original error. On success the builder copies keys into their vertex records before the usual adjacency restoration.

Replacing a preparation worker and its output slot frees room for the second writer and its queue. The extra array costs eight bytes per vertex plus spare capacity and possible growth copies. The initial dictionary uses the graph's capacity hint up to 128 MiB of slots, then grows normally. Links and fragment evidence exist only once. The split adds no per-read locks or scratch files.

## Reproduction

Use the supplied `7a76669e42380ce53870f152f35a503e3f3b60e3` copy and the final sources. This Mac ran macOS 27.0.1 arm64, Rust and Cargo 1.94.0 and Python 3.14.7. Put the biased-coin-rust-arm64 tools first on PATH and use miniforge3-arm64 `python3 -BS`. Set `CARGO_INCREMENTAL=0 CARGO_PROFILE_DEV_DEBUG=0 CARGO_PROFILE_TEST_DEBUG=0`. Run `cargo build --release --offline --locked -j4 --bin mintx` in separate clean temporary targets. As in the [pipeline note](v3_pipeline_2026-12-24.md), sort the 68 regular files under Cargo.toml, Cargo.lock, crates and src by relative path in C order. Hash lines of lowercase SHA-256, two spaces, path and LF.

| SHA-256 | Base | Final |
|---|---|---|
| Source manifest | `fe6875d9b46682ef7a04fdebe81f5ebc75180345572f5661b9a3b38c01a59e29` | `68aad4b642d1bcf79a288214a895eacbda7f7ad39b4960d2467f90f7961db254` |
| Local release | `4160e54e4e6afdb51977214a2c90bd4bdd089033c403573f38ea7077e1c62bfd` | `2403d24b61d5c56d05658a56e4673e2ddbbd857e7b855dc63049a624bb0c3169` |

Use [v3_parallel.py](../bench/v3_parallel.py) with `perf.panel()`, checking the frozen digest of both mates and quant.sf. Inflate DRR for plain input. Call `measure` serially in fresh directories with `assemble -1 R1 -2 R2 -t T --scratch-dir DIR --report REPORT -o FASTA`. Follow TSV order and alternate `perf.order` from `first`, warming both binaries in reverse order at each visit. Measure launch to exit with `wait4` user plus system CPU and Darwin peak bytes divided by 2²⁰. Build includes input, correction and graph construction.

Check each run against the [frozen FASTA and ordered report](evidence/v3_parallel_2026-12-24.tsv), retaining actual threads and excluding only build, simplify, compact, inference and total milliseconds. Check the [historical digest](evidence/v3_spectrum_2026-12-24.tsv) after normalizing threads to four.

## Verification

* Passed `cargo fmt --all -- --check`, `cargo test --workspace --all-targets` (327), `cargo test --workspace --doc` (one), `cargo clippy --workspace --all-targets -- -D warnings` and `python3 -BS -m unittest discover -s bench` (19). Tests and Clippy used `--offline --locked -j4`. Both bench patches applied separately with `patch -p1 -F0`.
* Tests compare all vertices, links, sibling rows and outgoing order before and after restoration, plus fragment runs and tails. They cover orientation, ambiguous gaps, hot forks, repeats, growth, empty and partial batches, thread accounting and read and write failures in flight. Repeated interleaved CLI runs check FASTA and ordered counters.
* At eight threads plain DRR matched the frozen FASTA in forced memory, forced disk and 1 GiB budget modes. Ordered fields agreed within mode apart from times and measured RSS. Fragment scratch bytes were 0, 19,783,100 and 19,783,100. A one-byte budget failed cleanly on both releases, preserving prior files with empty scratch. Linux verification is separate.

## All changed files

- `bench/low_expression_probe.patch`
- `crates/mintx-v3/src/graph.rs`
- `crates/mintx-v3/src/graph/fragments.rs`
- `crates/mintx-v3/src/graph/index.rs`
- `crates/mintx-v3/src/graph/prepare.rs`
- `crates/mintx-v3/src/input.rs`
- `crates/mintx-v3/src/scratch.rs`
- `docs/evidence/v3_graph_writer_2026-12-24.tsv`
- `docs/v3.md`
- `docs/v3_graph_writer_2026-12-24.md`
- `tests/cli_v3.rs`
