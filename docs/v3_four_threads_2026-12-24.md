# MinTx v3 four-thread graph construction, 2026-12-24

**Grouping dictionary lookups and reading both endpoints directly cut four-thread build time on all three main samples.** On this Mac, the final release (F) reduced median build time versus current (C) by 14.8% on plain DRR, 18.0% on Fly and 12.5% on Plant. Wall time fell 9.4%, 10.7% and 5.5%. In all 23 four-thread triples on these samples, including gzip DRR, F beat both C and pre-writer B on build and wall time.

## What changed

- Without a memory budget, [resolve](../crates/mintx-v3/src/graph/index.rs) reads the home slots of up to 64 seeds together. XOR with the expected high tag leaves an ID on a tag match. A mismatch usually falls outside the key array. The group holds only 64 indices (512 bytes on arm64). Every hit requires a full key match in the live array, even across a resize. On a miss the writer tries both neighboring IDs and then the normal dictionary. Insertions still occur on first observation.
- The [writer](../crates/mintx-v3/src/graph.rs) reuses prepared seeds for oriented IDs on uncorrected input too. Each pair of consecutive seeds within a read now supplies both endpoints directly. This breaks the dependency on the previous edge lookup. Exact head, orientation and distance checks, promotion, observations, overhangs and fragment boundaries stay ordered.
- Below eight effective threads one writer performs both steps. At eight and above, two writers still overlap through a one-slot queue. A memory limit always keeps one writer, on-demand interning, pressure checks and migration. No new read pass, worker, queue or graph copy. Keys and heads remain separate. Initial dictionary sizing and the [memory fixes](v3_graph_writer_memory_2026-12-24.md) remain in place.

## Matched releases

[Raw measurements](evidence/v3_four_threads_2026-12-24.tsv) give **base B / current C / candidate F** in that order. Medians use all measured runs. Changes compare unrounded F and C medians. DRR is DRR016127 (1,000,000 pairs, automatic correction inactive). Fly is SRR4733601 (1,212,572 pairs) and Plant is SRR12141748 (951,813), both corrected automatically. All inputs are gzip except DRR plain. The final two rows check additional libraries.

| Sample, T | n | Build s | Δ vs C | Wall s | Δ vs C | CPU s | Peak MiB |
|---|---:|---|---:|---|---:|---|---|
| DRR plain 4 | 6 | 1.066 / 1.124 / 0.958 | -14.8% | 1.603 / 1.671 / 1.514 | -9.4% | 3.64 / 3.72 / 3.57 | 260.7 / 262.7 / 263.5 |
| Fly 4 | 8 | 3.785 / 4.089 / 3.353 | -18.0% | 6.244 / 6.536 / 5.837 | -10.7% | 15.86 / 16.17 / 15.40 | 555.6 / 554.9 / 555.8 |
| Plant 4 | 6 | 6.560 / 6.401 / 5.598 | -12.5% | 13.608 / 13.657 / 12.901 | -5.5% | 30.45 / 30.75 / 29.85 | 1291.4 / 1290.6 / 1291.5 |
| DRR gzip 4 | 3 | 1.100 / 1.156 / 0.990 | -14.4% | 1.678 / 1.728 / 1.566 | -9.4% | 4.06 / 4.14 / 3.96 | 261.4 / 262.2 / 263.9 |
| DRR plain 8 | 2 | 1.119 / 0.722 / 0.651 | -9.7% | 1.679 / 1.278 / 1.207 | -5.6% | 3.78 / 3.93 / 3.66 | 270.9 / 270.2 / 271.0 |
| Fly 8 | 2 | 3.704 / 2.899 / 2.822 | -2.6% | 6.007 / 5.200 / 5.145 | -1.1% | 16.78 / 16.88 / 16.44 | 565.9 / 563.8 / 565.2 |
| Plant 8 | 2 | 5.844 / 4.062 / 3.891 | -4.2% | 12.534 / 10.861 / 10.783 | -0.7% | 32.64 / 32.76 / 31.91 | 1305.6 / 1302.0 / 1305.5 |
| DRR plain 1 | 2 | 3.144 / 3.087 / 2.889 | -6.4% | 3.819 / 3.784 / 3.567 | -5.7% | 3.81 / 3.78 / 3.56 | 323.7 / 325.1 / 326.4 |
| Fly 1 | 2 | 10.649 / 10.816 / 10.143 | -6.2% | 14.330 / 14.645 / 14.073 | -3.9% | 14.28 / 14.59 / 14.05 | 536.0 / 539.6 / 537.3 |
| Plant 1 | 2 | 16.092 / 15.662 / 14.791 | -5.6% | 26.545 / 26.078 / 25.471 | -2.3% | 26.48 / 26.01 / 25.43 | 1277.6 / 1277.8 / 1277.9 |
| SRR22878494 4 | 2 | 0.806 / 0.917 / 0.767 | -16.4% | 1.294 / 1.406 / 1.263 | -10.2% | 3.03 / 3.15 / 3.02 | 256.3 / 255.9 / 256.4 |
| SRR27930027 4 | 6 | 3.849 / 3.832 / 3.824 | -0.2% | 4.486 / 4.466 / 4.460 | -0.1% | 13.09 / 13.41 / 12.98 | 468.3 / 466.5 / 469.8 |

Wins count triples in which F beat C and B respectively. Paired changes give the median and range of 100 × (F/C − 1) within triples.

| Sample, T | Build wins C / B | Paired build Δ vs C, % | Wall wins C / B | Paired wall Δ vs C, % |
|---|---:|---|---:|---|
| DRR plain 4 | 6 / 6 | -14.6 (-20.2 to -8.6) | 6 / 6 | -9.7 (-14.3 to -3.9) |
| Fly 4 | 8 / 8 | -17.3 (-57.7 to -14.8) | 8 / 8 | -10.2 (-43.6 to -8.4) |
| Plant 4 | 6 / 6 | -12.5 (-32.6 to -11.1) | 6 / 6 | -5.8 (-27.6 to -4.1) |
| DRR gzip 4 | 3 / 3 | -13.8 (-14.4 to -12.3) | 3 / 3 | -8.0 (-10.8 to -6.3) |
| DRR plain 8 | 2 / 2 | -9.6 (-12.0 to -7.3) | 2 / 2 | -5.6 (-7.6 to -3.6) |
| Fly 8 | 2 / 2 | -2.6 (-4.3 to -0.9) | 1 / 2 | -1.1 (-2.2 to +0.1) |
| Plant 8 | 2 / 2 | -4.2 (-4.6 to -3.9) | 2 / 2 | -0.7 (-0.9 to -0.5) |
| DRR plain 1 | 2 / 2 | -6.4 (-7.2 to -5.6) | 2 / 2 | -5.7 (-6.0 to -5.5) |
| Fly 1 | 2 / 2 | -6.2 (-6.6 to -5.8) | 2 / 2 | -3.9 (-5.0 to -2.8) |
| Plant 1 | 2 / 2 | -5.5 (-6.8 to -4.3) | 2 / 2 | -2.3 (-4.1 to -0.6) |
| SRR22878494 4 | 2 / 2 | -16.3 (-18.7 to -13.9) | 2 / 2 | -10.1 (-11.5 to -8.7) |
| SRR27930027 4 | 3 / 3 | +0.3 (-1.4 to +2.1) | 4 / 3 | -0.5 (-1.2 to +2.5) |

**How stable are the wins?** Fly had a 10.31 s C run and an 8.09 s B run. C's build rose to 7.78 s from a 4.09 s median while CPU rose from 16.17 to 17.37 s. All three releases ran faster on revisit, with Fly wall medians of 5.972 / 6.200 / 5.669 s. Plant also had early slow runs, including an 18.20 s F warm-up with a 5.69 s build. Placement and host activity were uncontrolled. Leaving out any one measured triple still gives wall savings versus C of 8.5–10.2% on plain DRR, 10.3–11.1% on Fly and 5.4–5.7% on Plant. Against B the full-series wall savings were 5.5%, 6.5% and 5.2%.

The one- and eight-thread controls give only two triples per setting. At eight, Fly and Plant wall times were close to C even though both retained substantial gains over B. The largest Plant peaks at eight were 1304.9 MiB for C and 1306.0 for F. All 12 median peaks stayed within 1% of C. Uncorrected SRR22878494 improved, while corrected SRR27930027 was effectively tied. Its median wall change versus C was +0.6% on the first two triples and −0.3% on the next four. These results cover one Mac. Linux and other machines remain untested here.

## Where four threads spend time

At four threads the caller and workers supply **one** ordered writer. I built disposable instrumented copies of B, the [intermediate memory revision](v3_graph_writer_memory_2026-12-24.md) (I, `160db1b2`) and C. Medians of two opposite orders after warming all three, separate from the release series. The pipeline covers input for DRR or replay alone for corrected reads. Writer time sums per-batch `Instant` intervals for ID resolution and consumption through fragment flush. The residual includes waiting for preparation, startup, recycling and teardown. Growth is nested inside the writer. Restoration starts after the pipeline.

| 4T, B / I / C | Pipeline ms | Writer ms | Residual ms | Rehash ms | Restore ms |
|---|---|---|---|---|---|
| DRR plain | 1023 / 1092 / 1067 | 1019 / 1088 / 1063 | 4 / 4 / 4 | 42 / 41 / 42 | 57 / 54 / 55 |
| Fly | 2256 / 2337 / 2490 | 2234 / 2310 / 2476 | 22 / 27 / 14 | 44 / 44 / 0 | 69 / 69 / 66 |
| Plant | 3931 / 4179 / 3715 | 3890 / 4153 / 3682 | 41 / 26 / 33 | 207 / 201 / 109 | 192 / 200 / 205 |

- DRR spent 26 / 26 / 27 ms setting up batches including graph array growth. All three made 6.77 million dictionary calls and examined 18.08 million slots excluding rehashes. The I and C direct loops both use separate keys and heads. B kept them together. The difference lies mostly inside the writer loop. The timings cannot isolate cache misses from code generation, and even I and C differ on the same work.
- On Fly, 31.25 of 40.98 million seeds matched the outgoing head, including 28.27 million moves to a neighboring ID. I used 9.73 million dictionary calls and 21.15 million slot probes. C used 11.48 and 15.09 million. Resolving the batch first cost 1029 ms, then edges and fragments took 1447 ms. Avoiding 13 rehashes and reducing probes did not cover the extra work.
- On Plant, 34.58 of 55.78 million seeds followed the head, 25.83 million to a neighboring ID. Calls rose from 21.20 to 29.23 million and probes fell from 60.66 to 53.45 million. C spent 1605 ms resolving and 2077 ms consuming. Growth fell from 15 rehashes to one, explaining only part of the saving.

## Controlled variants

Four-thread release probes used disposable copies and the same output checks as the main series. Values are median build seconds. Each comparison started with one excluded warm-up per binary. Orders reverse within pairs of rounds. Compare within rows because even the unchanged builds moved between visits.

| Change in order of comparison | Rounds | DRR plain | Fly | Plant |
|---|---:|---|---|---|
| C / handle the first seed separately / direct lookup with grouped read starts | 2 | 1.309 / 1.266 / 1.278 | 3.949 / 3.984 / 3.608 | — |
| C / direct with grouped starts / grouped home slots for all seeds during corrected replay | 2 | — | 3.949 / 3.608 / 3.427 | 6.223 / 6.463 / 5.763 |
| C / probe ahead on direct misses / grouped resolution with original edge loop (U) / separate first seed / also prevalidate hints | 4 | 1.193 / 1.123 / 1.105 / 1.106 / 1.130 | — | — |
| B / U / U + tag / U + seed pairs / both | 4 | 1.022 / 1.076 / 1.032 / 0.983 / 0.933 | — | — |
| C / U / both | 2 | — | 3.996 / 3.460 / 3.329 | 6.286 / 5.786 / 5.491 |

The first two rows share the Fly runs. Grouped home probes in these trials used 64 slots and masked off the tag. The tag variant uses the XOR filter. The seed-pair variant reads both IDs from adjacent seeds after separating the first seed. Direct replay there with the dictionary hint and separate first seed but without looking ahead took 3.761 s. Looking up starts in groups of 32 was insufficient on DRR. Grouping dictionary reads across all seeds made a second pass worthwhile even without correction. Using both IDs from the seed buffer also removes a dependency on the preceding link destination. These are source comparisons. They do not measure cache misses or isolate compiler decisions.

### Final writer probe

A second instrumented visit compared C and F in both orders after warm-up. Times are median milliseconds. Searches and ordinary probes count calls to `intern_key` and slots examined there in millions. F additionally reads **one home slot per seed**, including those that miss. Neither probe count includes rehashes.

| Input | Resolve C → F | Consume C → F | Residual C → F | Searches C → F | Ordinary probes C → F | F home hits / reads, M |
|---|---|---|---|---|---|---|
| DRR plain | fused → 396 | 1181 → 558 | 4 → 4 | 6.77 → 5.25 | 18.08 → 16.86 | 23.03 / 30.18 |
| Fly | 1055 → 462 | 1491 → 1255 | 13 → 49 | 11.48 → 5.07 | 15.09 → 8.69 | 35.26 / 40.98 |
| Plant | 1604 → 881 | 2123 → 1928 | 29 → 85 | 29.23 → 17.15 | 53.45 → 41.37 | 38.15 / 55.78 |

The extra reads increase total probes. They expose independent addresses, reducing serial searches and time in resolution. Head hits stayed identical. The larger residuals on corrected reads still accounted for under 3% of F's pipeline time. All 146 exploratory and instrumented assemblies including warm-ups passed the same equivalence checks.

## Reproduction

macOS 27.0.1 arm64, 12 logical CPUs, rustc and Cargo 1.94.0, miniforge3-arm64 Python 3.14.7. Put the biased-coin-rust-arm64 bin directory first on PATH. Set `CARGO_INCREMENTAL=0 CARGO_PROFILE_DEV_DEBUG=0 CARGO_PROFILE_TEST_DEBUG=0`. In separate clean copies and empty targets run `cargo build --bin mintx --release --offline --locked -j4`. B is `7a76669e`, C is the unmodified `870c162d` snapshot saved before editing, F is this change. Source manifests hash 68 lines in C path order under Cargo.toml, Cargo.lock, crates and src. Each line is the regular file's lowercase SHA-256, two spaces, relative path and LF.

| Build | Source manifest SHA-256 | Local executable SHA-256 |
|---|---|---|
| B | `fe6875d9b46682ef7a04fdebe81f5ebc75180345572f5661b9a3b38c01a59e29` | `bff6c4deebd04488d81e7f13552e8cffec4edc64e9c1facf05c5e8a667f1ba78` |
| C | `73d5dea1cd8cdf21a88f7805a28e282f1154fccbc2d0ba7005937dd0a9d34561` | `7a6c0822c237c55b80353fa04184bd9d726fb3c178e19509d0068d6e14416b49` |
| F | `b7e4a1b267ce32490b2bda0ae1c8197f038603b6b26fe5c46a51e3028c1eef2e` | `dc3fbc54b48ed3ca969eef25465b753d147d01005ae082390666930ba9b854f0` |

B and I archive SHA-256 values were `60aebac9af86a9c14a889f45ee03323f835e297ec3a3d8bf98167e587576fba2` and `86928826aaa30275eefa5194248ad2029cc8226c27fbb04bc8dfdcaa8677eab0`. I's source manifest was `75c42b10c00d685f8a6a0ecdb5f84e1533161c2f82264f501c5ecf37b1ae4615`.

Use `python3 -BS` and [v3_parallel.py](../bench/v3_parallel.py). Verify `perf.panel()` digests over both mates and quant.sf. Decompress DRR for plain input. In TSV row and triple order, call `measure` serially in fresh directories. Visit the first ten rows in order (first six triples only for Fly at four), then revisit Fly at four for two triples, run the two secondary rows for two triples each and revisit SRR27930027 for four. Warm each release once in reverse of the first measured order at each visit. Keep every subsequent measurement in chronological order per release. Run `mintx assemble -1 R1 -2 R2 -t T --scratch-dir DIR --report REPORT -o FASTA`. Wall spans launch to exit, CPU sums wait4 user and system time, and peak RSS divides Darwin bytes by 2²⁰. Reported build time includes input and correction. Compiles, tests and probes ran outside these timings.

Check actual threads and compare FASTA bytes by SHA-256 and ordered report fields against [frozen results](evidence/v3_parallel_2026-12-24.tsv). Hash key, tab, value and LF after removing only build, simplify, compact, inference and total milliseconds. Also compare to [history](evidence/v3_spectrum_2026-12-24.tsv) after setting only the validated thread field to four. Verify scratch cleanup and unchanged executables.

## Verification and limits

- `cargo fmt --all -- --check`, `cargo test --workspace --all-targets` (333), `cargo test --workspace --doc` (one), `cargo clippy --workspace --all-targets -- -D warnings` and `python3 -BS -m unittest discover -s bench` (19) passed. Tests and Clippy used `--offline --locked -j4`. Both trial patches applied separately with `patch -p1 -F0`. The new tests force a false fingerprint and mid-group resize, check repeated and reverse transitions across gaps and read boundaries, and compare uncorrected IDs, keys, heads, links, siblings, outgoing order and fragments before simplification.
- At eight threads, plain DRR matched the frozen FASTA on B, C and F with forced memory (omit `--scratch-dir`), disk and `--max-memory 1GiB`. Ordered fields matched within each mode except timers and measured peak. Fragment scratch bytes were 0, 19,783,100 and 19,783,100. A one-byte budget and the invalid memory plus scratch combination both failed on all three, preserving prior outputs with no scratch left.
- For the first 50,000 Plant pairs, gzip, four threads and `--correction on`, uncapped and 128 MiB assemblies matched exactly (644 records). The budgeted releases agreed except for timers, measured peak and graph scratch bytes (68,612,736 / 71,919,328 / 71,919,328). All spilled graph, translation and replay. Reported peaks were 116.1 / 115.9 / 114.2 MiB.
- The first 1 GiB DRR check reported 301.0 / 298.0 / 317.2 MiB at eight. Rechecking at eight then four with the six plain DRR four-thread orders after a reverse warm-up gave median report peaks of 306.4 / 303.4 / 306.9 MiB and 284.1 / 291.3 / 288.7 MiB respectively. At eight the C and F ranges were 298.4–306.2 and 300.8–316.7 MiB. A small budgeted RSS cost remains possible. All 42 rechecks matched the frozen FASTA and each other's ordered fields within mode except timers and peak RSS.

The raw series contains 516 metrics from 129 measured assemblies. All 171 runs including 42 warm-ups matched. SHA-256 of the TSV is `4c3239543d9de5c7321045a2c646929401b5a7845a18bd365bb397a2c9023049`.

## All changed files

- `bench/low_expression_probe.patch`
- `crates/mintx-v3/src/graph.rs`
- `crates/mintx-v3/src/graph/index.rs`
- `docs/evidence/v3_four_threads_2026-12-24.tsv`
- `docs/v3.md`
- `docs/v3_four_threads_2026-12-24.md`
