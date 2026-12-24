# MinTx v3 four-thread validation, 2026-12-24

**On the 15-library Mac panel, summed median wall time fell 8.0% and build time fell 12.1%.** The candidate finished faster in 90 of 96 pairs. On Linux the candidate cut median Fly wall time by 17.0% and won all six pairs. Plain DRR took 2.9% longer. Plant and 5M rice wall medians moved less than 1% amid large swings on the shared node.

[All measured runs](evidence/v3_four_threads_validation_2026-12-24.tsv) compare only `870c162d` → `5e037a0b`. Tables show medians and 100 × (candidate / base − 1) computed before rounding. The two win counts give the number of pairs with lower candidate wall time and lower candidate build time, respectively. The last column of each per-library table gives the range of individual paired wall changes. † means that automatic correction was active. DRR is DRR016127, Fly is SRR4733601 and Plant is SRR12141748.

## Mac · four threads, gzip

| Across 15 libraries | Base | Candidate | Change | Lower in pairs |
|---|---:|---:|---:|---:|
| Sum of median wall seconds | 61.636584 | 56.684870 | −8.0% | 90/96 |
| Sum of median build seconds | 41.5690 | 36.5225 | −12.1% | 92/96 |
| Sum of median CPU seconds | 157.4417305 | 150.6572725 | −4.3% | 96/96 |
| Largest measured peak MiB | 1290.19 | 1290.34 | +0.01% | 41/96 |

Each sum counts one assembly per library, regardless of repeats. Both maximum peaks were on Plant. The candidate had lower median wall, build and CPU times on all 15 libraries. Gains varied considerably.

| Library | Pairs | Wins (wall, build) | Wall s | Build ms | CPU s | Peak MiB | Paired wall Δ% |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SRR22878494 | 2 | 2, 2 | 1.396 → 1.296 (-7.1%) | 903.5 → 782.0 (-13.4%) | 3.16 → 3.05 (-3.6%) | 256.0 → 256.7 (+0.3%) | -7.2 to -7.1 |
| DRR016127 | 8 | 8, 8 | 1.721 → 1.567 (-8.9%) | 1134.0 → 1001.0 (-11.7%) | 4.13 → 3.97 (-3.9%) | 261.6 → 261.9 (+0.1%) | -13.9 to -5.2 |
| SRR27930027 † | 6 | 6, 6 | 4.251 → 4.198 (-1.3%) | 3661.5 → 3623.0 (-1.1%) | 12.85 → 12.41 (-3.4%) | 468.5 → 469.0 (+0.1%) | -1.6 to -0.3 |
| SRR11541883 | 8 | 8, 8 | 1.617 → 1.582 (-2.2%) | 1047.0 → 1030.5 (-1.6%) | 3.94 → 3.72 (-5.6%) | 185.2 → 184.9 (-0.2%) | -2.8 to -0.1 |
| SRR5285888 † | 2 | 2, 2 | 3.503 → 3.170 (-9.5%) | 2399.0 → 2077.5 (-13.4%) | 9.06 → 8.50 (-6.2%) | 495.9 → 499.2 (+0.7%) | -9.6 to -9.4 |
| SRR11214545 † | 8 | 8, 8 | 4.676 → 4.090 (-12.5%) | 3969.0 → 3368.0 (-15.1%) | 13.12 → 12.35 (-5.8%) | 575.1 → 573.9 (-0.2%) | -13.2 to -11.9 |
| SRR5285482 † | 8 | 8, 8 | 4.013 → 3.491 (-13.0%) | 3020.5 → 2492.5 (-17.5%) | 10.50 → 9.84 (-6.3%) | 499.8 → 500.1 (+0.1%) | -14.1 to -11.4 |
| SRR15294172 † | 8 | 8, 8 | 4.901 → 4.053 (-17.3%) | 4065.0 → 3223.5 (-20.7%) | 12.79 → 11.86 (-7.3%) | 570.0 → 571.4 (+0.3%) | -19.8 to -16.2 |
| ERR16803549 † | 6 | 4, 4 | 2.430 → 2.420 (-0.4%) | 1706.0 → 1699.5 (-0.4%) | 7.06 → 6.90 (-2.3%) | 276.0 → 273.7 (-0.8%) | -0.7 to +0.5 |
| ERR16804251 † | 6 | 4, 4 | 2.720 → 2.712 (-0.3%) | 2054.5 → 2050.5 (-0.2%) | 8.17 → 8.03 (-1.7%) | 316.7 → 317.5 (+0.3%) | -2.1 to +1.0 |
| SRR4733601 † | 6 | 6, 6 | 6.347 → 5.705 (-10.1%) | 3960.0 → 3294.5 (-16.8%) | 15.90 → 15.14 (-4.8%) | 558.0 → 560.5 (+0.4%) | -11.7 to -8.1 |
| SRR12141748 † | 6 | 6, 6 | 13.204 → 12.566 (-4.8%) | 6204.5 → 5495.5 (-11.4%) | 29.96 → 29.34 (-2.1%) | 1289.3 → 1289.4 (+0.0%) | -6.0 to -3.6 |
| SRR8270463 | 6 | 4, 6 | 1.605 → 1.593 (-0.8%) | 1030.5 → 1019.5 (-1.1%) | 3.73 → 3.57 (-4.1%) | 254.7 → 255.6 (+0.3%) | -1.8 to +0.8 |
| SRR5304369 † | 8 | 8, 8 | 4.112 → 3.651 (-11.2%) | 2932.5 → 2484.5 (-15.3%) | 10.42 → 9.86 (-5.4%) | 523.5 → 525.0 (+0.3%) | -12.4 to -9.8 |
| SRR5262995 † | 8 | 8, 8 | 5.141 → 4.590 (-10.7%) | 3481.5 → 2880.5 (-17.3%) | 12.66 → 12.10 (-4.4%) | 597.5 → 577.9 (-3.3%) | -12.3 to -9.8 |

### Stability and exceptions

- Using only the first two pairs per library gave 61.773 → 57.047 s (−7.7%) for summed median wall. Omitting one library at a time from the full series left a 7.2–8.9% reduction. The candidate won 44/48 pairs when base went first and 46/48 in the reverse order.
- On DRR gzip, Fly and Plant the candidate won all 20 pairs on both wall and build. Leaving out any one pair within each library still gave wall reductions of 8.4–9.5%, 9.7–10.5% and 4.3–5.4%, respectively.
- All six wall losses occurred on ERR16803549, ERR16804251 and SRR8270463. On each of these, the candidate won only two of the four additional pairs on wall time. Treat their sub-1% median wall changes as near ties. On ERR16804251 the median paired wall change was +0.4% with base first and −1.3% with candidate first. Its largest loss was 27.9 ms, including 22 ms in build. SRR8270463 built faster in every pair, but time outside build rose by 6.3 and 21.7 ms in the two losses.
- Median peak RSS rose by at most 0.7%. The largest drop, 3.3% on SRR5262995, came with overlapping ranges (572.7–601.7 vs 570.2–601.2 MiB) and only five lower peaks in eight pairs. Evidence for a general memory benefit is weak.

## Linux · SHIROKANE

| Library · T · input | Pairs | Wins (wall, build) | Wall s | Build ms | CPU s | Peak MiB | Paired wall Δ% |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SRR4733601 · 4 · gzip † | 6 | 6, 6 | 10.311 → 8.559 (-17.0%) | 7081.0 → 5374.5 (-24.1%) | 27.53 → 23.50 (-14.7%) | 519.1 → 519.5 (+0.1%) | -33.1 to -2.0 |
| DRR016127 · 4 · plain | 6 | 2, 3 | 2.329 → 2.396 (+2.9%) | 1531.0 → 1582.0 (+3.3%) | 5.72 → 5.85 (+2.3%) | 259.8 → 261.0 (+0.4%) | -29.9 to +28.8 |
| SRR12141748 · 4 · gzip † | 6 | 3, 3 | 20.415 → 20.454 (+0.2%) | 10005.0 → 9622.0 (-3.8%) | 48.68 → 48.01 (-1.4%) | 1240.5 → 1239.1 (-0.1%) | -18.1 to +37.7 |
| SRR12023559_5M · 4 · plain | 6 | 4, 5 | 15.253 → 15.140 (-0.7%) | 10948.5 → 10726.5 (-2.0%) | 38.88 → 38.58 (-0.8%) | 830.5 → 835.1 (+0.6%) | -22.3 to +33.4 |
| SRR12141748 · 8 · gzip † | 4 | 1, 1 | 16.072 → 16.137 (+0.4%) | 6819.0 → 6885.5 (+1.0%) | 52.50 → 49.03 (-6.6%) | 1259.6 → 1258.4 (-0.1%) | -7.3 to +14.7 |

- **Fly reproduced the Mac gain.** All six Linux pairs improved on wall, build and CPU. The median paired wall changes were −13.8% with base first and −13.9% with candidate first. Base builds ranged from 5.490 to 10.295 s, contributing to a wide spread. Omitting any one pair still gives 13.6–20.2% lower median wall time.
- **Plain DRR regressed on this node.** The [earlier Mac plain result](v3_four_threads_2026-12-24.md#matched-releases) was −9.4% wall for these releases. The fresh Mac panel uses gzip. On Linux the first four pairs suggested −14.3% wall, but only two favored the candidate. In both, base spent an extra 636–682 ms in simplification and compaction alone. Both recheck pairs went the other way (+17.5%, +28.8%). In the latter, 515 ms of the 673 ms loss came from those same stages. All three base-first pairs favored base. Dropping any single pair leaves wall up 1.6–4.2% and build up 1.5–5.2%. Treat the observed slowdown as a risk. Its size and cause remain uncertain.
- **Plant at four** had three wins in six pairs for both wall and build. The median build fell 383 ms, yet the median within-pair build difference was +165 ms. Paired wall changes had opposite medians by order (+7.5% base first, −6.3% candidate first). Pair 5 cost the candidate an extra 7.81 s, including 4.68 s in build and 2.91 s in simplification and inference. Pair 3 cost base 4.28 s, including 3.61 s in build. Leaving one pair out gives −1.5% to +1.9% for wall. The Mac wall gain did not repeat clearly.
- **Rice** built faster in five pairs. The first measured candidate run took 20.618 vs 15.451 s, with 3.214 s extra in build and 1.809 s extra in simplification and compaction. The two rechecks instead had slow base builds (14.333 and 14.740 s vs 10.664–10.994 s on the first visit). Leaving out one pair gives −2.6% to +1.1% for wall but −2.2% to −1.8% for build. The median peak rose 4.6 MiB, with four higher peaks in six pairs.
- **Plant at eight** saw just one candidate wall win. Inference rose in all four, by 56–1,015 ms. In the worst pair (+14.7% wall), build added 444 ms, simplification 741 ms and inference 1,015 ms. Omitting one pair shifts the median wall comparison between −0.5% and +1.4%. This small control gives no clear speedup.

The [writer](../crates/mintx-v3/src/graph.rs#L334) resolves IDs and consumes edges on one thread at four and splits that work at eight. Only whole releases were compared. Build includes other work, and changes in later stages, process placement and load on a shared host can affect wall time. These data cannot isolate the writer's contribution. Results are specific to these libraries, layouts, automatic settings and two hosts. The TSV preserves the four requested metrics. The stage breakdowns above use the other report timers recorded during the runs.

## How to reproduce

### Matched releases

Base is `870c162d` (C in the [earlier comparison](v3_four_threads_2026-12-24.md)). The candidate is `5e037a0b6aefff0a69b7dca4f7d3329a28b176e3` (F). The supplied base archive matched SHA-256 `d46f1c3946f306f23f7bc2b9d0e762074f8361bc9d9f5461bf5bfbf424a46111`. Each tree contains 68 regular files under `Cargo.toml`, `Cargo.lock`, `crates` and `src`. Sort relative paths in C order and hash the concatenation of lowercase SHA-256, two spaces, path and LF for each. Only [graph.rs](../crates/mintx-v3/src/graph.rs) and [graph/index.rs](../crates/mintx-v3/src/graph/index.rs) differ. Both platforms verified the manifests before and after compilation.

| SHA-256 | Base | Candidate |
|---|---|---|
| Source manifest | `73d5dea1cd8cdf21a88f7805a28e282f1154fccbc2d0ba7005937dd0a9d34561` | `b7e4a1b267ce32490b2bda0ae1c8197f038603b6b26fe5c46a51e3028c1eef2e` |
| Mac executable | `0d6d995f0520a22fd04b6a244d64ac9fc25153afe81834b82b39f5ea3200f360` | `ba6594f2cbe957bbc197253315fd07168382c5c76dc6e798a0358a93fc20b16f` |
| Linux executable | `82f862bffe55f242a5951b18e0be48a84135070f1890a797e1357d2f288db195` | `6e048821e9ccb611bb2483b5245d91e509cabfb544f4005a6450be5756fc2a4e` |

On each host use rustc and Cargo 1.94.0, `CARGO_INCREMENTAL=0 CARGO_PROFILE_DEV_DEBUG=0 CARGO_PROFILE_TEST_DEBUG=0 CARGO_NET_OFFLINE=true` and an empty separate `CARGO_TARGET_DIR` for each release. Run `cargo build --bin mintx --release --offline --locked -j4` with the workspace profile. Use private directories with `umask 077`.

- **Mac** ran macOS 27.0.1 on Apple M2 Max (arm64, 12 logical CPUs, 64 GiB). Put the biased-coin-rust-arm64 environment first on PATH and use miniforge3-arm64 Python 3.14.7 with `-BS`.
- **SHIROKANE** job `137111203` waited about 19 minutes, then ran on one shared Intel Xeon 6966P-C node (Linux 5.14 x86_64, Python 3.12.0). The scheduler and the script both returned 0. No resubmission. Follow the [pipeline setup](v3_pipeline_2026-12-24.md) and [offline Cargo invocation](v3_parallel_shirokane_2026-12-24.md#workloads-and-reproduction). Before use the job verified SHA-256 for the three Rust tool archives, the two vendor archives and the scaling helper. It checked the 76 locked registry packages (37 panel, 39 spectrum) against Cargo.lock and all 4,330 listed vendor file hashes.
- The job request was `qsub -sync y -cwd -S /bin/bash -l mjob,mem_req=5G,s_vmem=5G,h_rt=01:30:00 -pe def_slot 8 -q mjobs.q -N v3Valid24 -j y -o run.log run.sh`. All Linux builds, mate copies and run scratch used private scheduler `TMPDIR` storage. No pinning or exclusive access.

### Public data and equivalence

Verify all 15 [branch rows](evidence/v3_orf_default_comparison.tsv) in `perf.panel()` order by SHA-256 of gzip R1, gzip R2 and quant.sf concatenated. Only the mates enter assembly. Compare to the [Mac parallel rows](evidence/v3_parallel_2026-12-24.tsv) for each layout and thread count and the [Mac spectrum history](evidence/v3_spectrum_2026-12-24.tsv) for four threads.

For Linux use the [frozen spectrum rows](evidence/v3_spectrum_shirokane_2026-12-24.tsv) for Plant (951,813 gzip pairs) and rice (5,000,000 plain pairs, seed 20261221, automatic correction inactive). Reuse these inputs and the offline build assets read-only from the earlier [preparation, build and timing jobs](v3_spectrum_shirokane_2026-12-24.md) `137073825`, `137073839` and `137073928` and their panel and peak caches. Check each mate against the frozen SHA-256 and the rice sample against its QC record. Use the verified Mac mates for Fly (1,212,572 pairs) and DRR (1,000,000 pairs). Inflate DRR before timing, preserving bytes. The following SHA-256 values specify the additional inputs.

| Input | R1 | R2 |
|---|---|---|
| Fly gzip | `ad3bc4f66b2eec128965247a7d69769946c5537e27715e01b2bec6b0a65960b5` | `04691e6ef4f9d695056315a1fa956ee97f251f2bd7a12b4daa0371e70a411e5a` |
| DRR gzip | `a43a8a9048d8ba5f0ab1079545f2d09f036a5bea4572f3faba235a5307e1c4ea` | `08cb87bc108f0b4c38eaa7f35227c58a9ecc68282a2ddc8f8f5958e2f8813d4f` |
| DRR plain | `6650e622ccfbc460b867def5d66872e401ba6ed22da8b427e334edaf6a8487b9` | `853cda859b3efc6ff77ecd18a15eb9f054751d65cbf246686afb131bbc9200b8` |

Run one process at a time per host in fresh directories, after all builds on that host. Use [v3_parallel.measure](../bench/v3_parallel.py) on Mac and [v3_spectrum_scaling.check and fingerprint](../bench/v3_spectrum_scaling.py) with the same launch and resource accounting on Linux. Leave correction on automatic and use the default memory policy.

```sh
mintx assemble -1 R1 -2 R2 -t T --scratch-dir DIR --report REPORT -o FASTA
```

Wall seconds span launch to exit. CPU seconds sum `wait4` user and system time. Peak RSS is MiB (Darwin bytes / 2²⁰, Linux KiB / 1024). [Build](../crates/mintx-v3/src/lib.rs#L656) includes reading, correction when active and graph construction. Compilation, checksum checks and decompression of plain inputs are outside the timing.

Require successful exit, v3 eukaryote, expected input count, effective threads, correction state, full FASTA SHA-256 and ordered report SHA-256 on every call. Hash key, tab, value and LF in report order, omitting only build, simplify, compact, inference and total milliseconds. The TSV columns `base_sha256` and `candidate_sha256` identify the two FASTAs. The `counters_sha256` hash includes actual threads. For secondary comparisons only, set validated threads to four for Mac history or remove the field for Linux spectrum normalization. Check that only FASTA and report remain before removing each run directory. Recheck executables and inputs after measurement.

### Order and repeats

Visit rows in TSV order per host. At every visit warm both releases once in reverse of the next measured order. Exclude warm-ups. Start with the release in `first`, reverse within each subsequent pair and keep alternating on revisits. Each comma-separated series is chronological per release, with equal indices paired. No outliers removed.

- **Mac** started with two pairs. Add two immediately if `extend_reason(runs, False)` or `revisit` flags the cell, median wall, CPU or build fails to decrease, or build varies by a factor over 1.05 within a release or in paired ratios. Apply the same checks to the expanded series for a four-pair revisit. The existing helpers check wall, CPU and RSS increases above 3% or spread over 1.05, plus wall ratios outside [0.90, 1.03] or RSS shifts over 10%. The seven eight-pair rows took this route. In a final pass, revisit remaining two-pair rows for DRR, Fly or Plant, or if wall or build savings were below 3%, either metric failed to improve in any pair, or median RSS changed by over 1% in either direction. Add four pairs per revisit. Six libraries finished with six pairs and two with two pairs. Each pass retained panel order.
- **Linux** started with four pairs in each row. For four-thread rows, add two pairs in a second pass if `extend_reason(runs, False)` flags the first four or if median wall, CPU or build fails to decrease or any of these varies by a factor over 1.05 within either release or in paired ratios. Wall spread alone triggered all four revisits. Keep the eight-thread Plant control at four pairs.

### Verification

- Mac passed `cargo fmt --all -- --check`, `cargo test --workspace --all-targets` (333), `cargo test --workspace --doc` (one), `cargo clippy --workspace --all-targets -- -D warnings` and `python3 -BS -m unittest discover -s bench` (19). Tests and Clippy used `--offline --locked -j4`. Both bench patches passed separate `patch --dry-run -p1 -F0` checks. Build and test logs had no warnings. SSH reported that the connection lacked post-quantum key exchange. Batch mode, strict host checks and disabled agent forwarding were retained.
- All 248 Mac assemblies (192 measured, 56 warm-ups) and all 74 Linux assemblies (56 measured, 18 warm-ups) passed. Fly, DRR and Plant matched the Mac fingerprints for the same layout and effective threads. I checked every TSV value against the chronological run logs and independently replayed visit selection, order and warm-up exclusions.
- The TSV contains 20 scenarios, 124 measured pairs and 992 metric values. SHA-256 `1c8800644a37abcb7851cadb82a5c3fdc95ae6a7ebe04ac66edf3556318ab842`.

## Linux DRR recheck

**The +2.9% plain slowdown did not repeat.** On DRR016127 at four threads, median wall time fell **9.0%** (2.743 → 2.496 s), close to the [Mac plain reduction of 9.4%](v3_four_threads_2026-12-24.md#matched-releases). The median paired change was −5.4%. All four plain blocks favored the candidate (paired medians −8.3%, −4.0%, −5.3%, −11.1%). Gzip was inconclusive.

[All 28 pairs in run order](evidence/v3_four_threads_drr_linux_2026-12-24.tsv). Base → candidate gives release medians. Percentages summarize 100 × (candidate / base − 1) per pair, with medians split by first release. Wins count lower candidate values.

| Layout · metric | Base → candidate | Paired median % | Range % | Base first % | Candidate first % | Wins |
|---|---:|---:|---:|---:|---:|---:|
| Plain · wall s | 2.743 → 2.496 | −5.4 | −34.4 to +31.2 | −1.7 | −16.3 | 14/20 |
| Plain · build ms | 1716.5 → 1578 | −8.1 | −37.4 to +19.1 | −3.5 | −10.6 | 15/20 |
| Plain · total ms | 2725 → 2472.5 | −5.6 | −34.5 to +30.5 | −1.5 | −16.6 | 14/20 |
| Plain · CPU s | 6.249 → 5.929 | −4.0 | −20.3 to +15.3 | −0.3 | −11.1 | 13/20 |
| Plain · peak MiB | 255.24 → 255.13 | −0.1 | −1.2 to +1.9 | −0.1 | −0.3 | 12/20 |
| Gzip · wall s | 2.596 → 2.577 | −0.7 | −28.3 to +19.9 | −5.4 | +3.9 | 4/8 |
| Gzip · build ms | 1609 → 1590.5 | −1.6 | −31.7 to +13.4 | −10.5 | +1.6 | 4/8 |
| Gzip · total ms | 2567 → 2558 | −0.6 | −28.2 to +20.0 | −5.4 | +4.1 | 4/8 |
| Gzip · CPU s | 6.437 → 6.398 | −2.0 | −17.2 to +9.2 | −3.9 | +1.4 | 5/8 |
| Gzip · peak MiB | 255.47 → 255.78 | +0.2 | −0.8 to +2.7 | +1.5 | −0.2 | 4/8 |

- **Stages.** All 14 plain wall wins included faster builds. The largest loss (+867 ms) included +324 ms in build, +226 in simplification, +267 in compaction and +24 in inference. Within the reported total, time after build (`total_ms − build_ms`) shifted by a median −18.5 ms plain (−590 to +518) and +69.5 ms gzip. For plain input its median paired change was +0.5% with base first and −22.1% with candidate first. Subtracting this interval from wall left paired medians of −7.9% plain (15/20 wins) and −1.6% gzip (4/8). Wall outside total (`1000 × wall_s − total_ms`) had medians of 19.46 → 19.27 ms plain and 19.08 → 19.00 ms gzip.
- **Variability.** Plain wall wins split 6/10 base first and 8/10 candidate first. Of all 14,400 six-pair subsets with three of each order, 971 gave a higher candidate wall median, including 555 with at least a 2.9% increase. These overlapping subsets show how sample choice can reverse the result. Shared load and placement were uncontrolled. One allocation cannot establish the cause, a platform effect or the writer’s contribution.

**Reproduction.** SHIROKANE job `137112885` ran once on a shared Xeon 6966P-C (Linux 5.14 x86_64, Python 3.12.0). Use `qsub -sync y -cwd -S /bin/bash -l mjob,mem_req=5G,s_vmem=5G,h_rt=00:30:00 -pe def_slot 4 -q mjobs.q -N drr4Dec24 -j y -o run.log run.sh`. Scheduler and script exited 0. Repeat the [matched builds](#matched-releases) and [assembly command](#public-data-and-equivalence) above in private scheduler `TMPDIR` with separate clean rustc/Cargo 1.94.0 locked offline releases, serial `-t 4` runs, fresh scratch and outputs, and no pinning.

| Release | Source manifest SHA-256 | Fresh executable SHA-256 |
|---|---|---|
| Base `870c162d` | `73d5dea1cd8cdf21a88f7805a28e282f1154fccbc2d0ba7005937dd0a9d34561` | `79344a8244643a1fb5c9d9500812bd91162322f00535e795e4cf1d4479de7b7d` |
| Candidate `5e037a0b` | `b7e4a1b267ce32490b2bda0ae1c8197f038603b6b26fe5c46a51e3028c1eef2e` | `536ad6514fcea390efffd96392686573d4c9bd8080f114f0838e7d4e96764de8` |

Alternate plain and gzip starting with plain. Before timing, shuffle each balanced block (all B entries followed by all C entries) with one Python `random.Random(2026122404)`. Pair starters were `BCBC BC CCBBCB BC BBCCBC CB CCBB BC` (B base, C candidate). Warm each release once per block in reverse of its first pair. Exclude only warm-ups.

Verified the base archive, both 68-file manifests before and after compilation, three tool archives, two vendor archives, scaling helper, 76 packages and 4,330 vendor files. Both mates matched the gzip and plain hashes above. Fresh binary hashes differed from the prior job’s and stayed fixed through timing, as did the inputs. All 72 runs including 16 warm-ups matched the validation and [parallel](evidence/v3_parallel_2026-12-24.tsv) FASTA and ordered non-timer hashes with four effective threads and automatic correction inactive. Replayed the order and checked all 448 values. TSV SHA-256 `7f06c764591182e80be4c5eb391136fa8815a06fc6ff6f98c19c9db8e0fd71a8`.
