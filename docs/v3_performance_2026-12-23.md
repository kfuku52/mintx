# MinTx v3 bulk paired-read performance, 2026-12-23

Across 11 plant and four fly libraries, **summed median wall time fell 10.5% and CPU time fell 4.3%**. Wall time fell in all 48 measured pairs and CPU time in 47. Peak RSS fell in 31 pairs and 10 library medians. The median of the 15 library-level RSS changes was **−7.5%**. On the most memory-intensive library, SRR12141748, the final release used **6.9% less peak RSS than the first candidate** in eight direct pairs. Compared with the original, it still used **4.2% more** in the panel and **1.3% more** across the panel and reruns combined.

Both releases matched all 15 full FASTA SHA-256 values in the [frozen branch rows](evidence/v3_orf_default_comparison.tsv). Every ordered non-timing report field agreed and every counter fingerprint matched the first pass. The panel produced 233,492 transcripts including 153 ORF branch paths. Ten libraries kept fragments in memory and five used disk, with the same 224,157,940 total fragment scratch bytes. ORF branching stayed on by default and experiments stayed off.

The [TSV](evidence/v3_performance_2026-12-23.tsv) includes all raw measurements, wall, CPU and RSS medians, FASTA hashes, link counts, scratch bytes and ORF branch counts. Each time below sums one independently calculated median per library, in seconds.

| Metric | Original | Final | Change | Lower in |
|---|---:|---:|---:|---:|
| Wall | 70.392 | 63.013 | -10.5% | 15/15 |
| CPU | 166.271 | 159.126 | -4.3% | 15/15 |
| Build | 46.525 | 41.340 | -11.1% | 13/15 |
| Simplify | 7.572 | 6.461 | -14.7% | 15/15 |
| Compact | 4.139 | 3.534 | -14.6% | 15/15 |
| Inference | 11.722 | 11.210 | -4.4% | 14/15 |

## Per-library results

Medians go from original to final. The last column gives the range of paired wall-time changes. Negative values mean less time or memory.

| Library | Wall s | CPU s | Peak RSS MiB | RSS change | Wall change range |
|---|---:|---:|---:|---:|---:|
| SRR22878494 | 1.315 → 1.258 | 3.236 → 2.994 | 346.8 → 342.9 | -1.1% | -4.9% to -3.5% |
| DRR016127 | 1.646 → 1.594 | 4.229 → 3.969 | 364.3 → 364.4 | +0.02% | -4.5% to -2.4% |
| SRR27930027 | 5.354 → 4.726 | 14.294 → 13.784 | 633.5 → 536.6 | -15.3% | -12.3% to -11.3% |
| SRR11541883 | 1.617 → 1.560 | 4.027 → 3.808 | 313.7 → 316.6 | +0.9% | -3.5% to -2.0% |
| SRR5285888 | 4.162 → 3.682 | 9.643 → 9.243 | 573.1 → 583.5 | +1.8% | -13.1% to -11.5% |
| SRR11214545 | 5.096 → 4.466 | 13.882 → 13.452 | 776.5 → 644.7 | -17.0% | -12.4% to -12.0% |
| SRR5285482 | 4.515 → 3.975 | 11.144 → 10.699 | 674.7 → 586.7 | -13.0% | -12.5% to -11.7% |
| SRR15294172 | 5.047 → 4.545 | 13.161 → 12.751 | 764.4 → 662.2 | -13.4% | -12.9% to -9.1% |
| ERR16803549 | 2.941 → 2.661 | 7.757 → 7.470 | 330.0 → 305.4 | -7.5% | -10.1% to -9.4% |
| ERR16804251 | 3.186 → 2.899 | 8.597 → 8.487 | 409.5 → 362.8 | -11.4% | -9.1% to -8.2% |
| SRR4733601 | 7.348 → 6.548 | 17.205 → 16.292 | 796.8 → 692.6 | -13.1% | -13.3% to -8.6% |
| SRR12141748 | 15.927 → 14.129 | 30.756 → 29.060 | 1563.3 → 1628.2 | +4.2% | -11.7% to -10.9% |
| SRR8270463 | 1.714 → 1.595 | 3.980 → 3.640 | 334.1 → 331.6 | -0.8% | -8.9% to -6.0% |
| SRR5304369 | 4.710 → 4.127 | 11.025 → 10.586 | 615.6 → 677.2 | +10.0% | -12.8% to -8.8% |
| SRR5262995 | 5.813 → 5.247 | 13.337 → 12.891 | 747.0 → 684.3 | -8.4% | -10.8% to -9.7% |

## Peak memory on SRR12141748

The first pass reduced summed wall time by 8.1% but raised this sample’s median peak from 1,597.3 to 1,717.8 MiB (+7.5%). Both versions held 41,983,070 fragment links in 78,354,336 slots across 1,539 blocks. Earlier measurements found the higher peak during fragment support.

In two first-candidate probes, live RSS just after freeing the raw graph was **638 and 1,141 MiB**, then 1,291 and 1,705 MiB before finishing link counts. The 503 MiB spread is close to the 518 MiB of vertex and edge records. Variable allocator retention could explain the shift in peak stage. The exact cause of the initial 120 MiB gap is uncertain.

During corrected replay without a memory limit, the assembler now uses the existing resident array storage to release the raw graph’s pages at compaction. It estimates the initial capacity from the number of correction table slots times 2/9, the two endpoint positions among nine possible syncmer minima. This can reserve excess virtual address space. The arrays grow if needed. Small arrays and failed reservations fall back to normal vector growth. The change adds no platform-specific calls, dependencies, threads or scratch files. Budgeted allocation, link tables, overflow counts and scan order are unchanged.

Growing resident arrays from scratch peaked at 1,703 and 1,730 MiB during replay. Reserving before replay peaked at 1,483 and 1,518 MiB. This trial sized reservations from spectrum bytes, rounding to the same capacity as the final estimate here. After graph drop, live RSS was 616 and 620 MiB vs 1,138 and 1,215 MiB with reserved vectors.

Follow-up stage probes on the final code showed 732 and 676 MiB live just after graph drop. At the end of link construction RSS was 1,383 and 1,278 MiB, below peaks of 1,598 and 1,573 MiB near the start of simplification. Two paired first-candidate probes reached 1,642 and 1,693 MiB. Preallocating read batches changed peak RSS by −24 and +92 MiB in another trial and was discarded.

## Variability and regressions

Additional comparisons used the same driver, warm-ups and correctness checks. They are separate from the TSV. Peak RSS series are chronological, in MiB.

* Against the original, four additional SRR12141748 pairs gave 1,482/1,593/1,814/1,596 → 1,590/1,562/1,629/1,608. The extra medians differed by +0.3%. Combining these with the four panel pairs, the medians were **1,594.5 → 1,615.6 (+1.3%)**, with higher candidate peaks in six pairs. Wall time fell in all eight, 15.988 → 14.185 s by median. CPU fell from 30.784 to 29.149 s. Inference improved just 0.6%. The largest gains came earlier, in build (−14.4%), simplify (−16.6%) and compact (−20.1%).
* To isolate the new memory change, the first candidate and final release ran two sets of four SRR12141748 pairs. Peak RSS fell in **seven of eight pairs**, from a median of **1,649.4 to 1,536.0 MiB (−6.9%)**. The raw peaks were 1,486/1,494/1,801/1,599 → 1,496/1,490/1,542/1,574 and 1,743/1,650/1,744/1,649 → 1,554/1,530/1,634/1,522. Median wall changes were +3.5% then −2.7%, CPU +2.9% then −1.9%. One inference pass rose from 4.148 to 5.555 s. Across both sets wall medians were 15.022 → 14.673 s, CPU 30.384 → 29.930 s. These mixed timings give little evidence of a separate throughput effect.

The original-versus-final follow-up also included two pairs each on five libraries. All 14 additional pairs used less CPU and wall time. The panel’s only CPU increase was 1.2% in the first ERR16804251 pair, followed by reductions of 1.5% and 1.3%.

* DRR016127 build time rose 6 ms in the panel and fell 5.5 ms in the follow-up. RSS rose by 0.06 MiB and 8.8 MiB respectively. SRR11541883 had a 2.9 MiB higher panel median despite a 91 MiB drop in one pair. Neither library uses corrected replay.
* SRR15294172 inference rose 13 ms in the panel and fell 23 ms in the follow-up. SRR5285888 and SRR5304369 had higher panel RSS medians (+1.8% and +10.0%) but lower follow-up medians (−3.6% and −3.5%).
* One SRR4733601 pair reached **815 → 1,312 MiB** (+61%). The other final peaks were 693 and 647 MiB and the reruns gave 774/772 → 679/644. A stage probe peaked at 665 MiB during compaction. The spike remains unexplained and is included in the TSV.

Peak memory varies even on identical input. Allow headroom. The panel supports a throughput improvement and lower typical RSS across libraries. It cannot guarantee a lower peak for an individual run.

## Where time went

Temporary `Instant` timers in a separate baseline release build gave these single observations in milliseconds. The panel used uninstrumented binaries.

| Library | Correction spectrum | Read or replay pipeline | Restore edge order | Collapse chains | Fragment support | Bridges | Seed walks | ORF passes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SRR22878494, forced disk | off | 1,018 | 42 | 169 | 68 | 90 | 60 | 12 |
| SRR27930027, auto memory | 2,555 | 2,125 | 41 | 159 | 140 | 93 | 89 | 46 |
| SRR12141748, auto disk | 3,649 | 3,997 | 191 | 794 | 2,571 | 655 | 690 | 11 |

* In the two correction runs the producer spent 2,003 and 3,058 ms sending full batches into the bounded queue. With a single counting worker, the producer now owns every fourth table. It restores those tables to their original positions before the final partial flush. Each table keeps one owner and its original key order. Budgeted direct insertion and the thread budget are unchanged.
* A mate offset must have enough first-word matches even under the longest overlap's error allowance. Screening by that necessary condition preserves the shorter noisy windows and the original scoring order. The eight-slot syncmer scan now has a constant suffix bound for graph seeds. In four alternating trials on the first 100,000 pairs of SRR22878494 and SRR27930027, median merge time fell from 101.5 to 81 ms (plant) and 96 to 74.5 ms (fly). Four k=31 scans of both mates took 536.5 → 514 ms and 534 → 521.5 ms respectively. Hit counts and seed checksums matched. Reading alone took 106–119 ms.
* Graph k is at most 31. After dictionary lookup ends, the two unused key bits record which orientations have siblings. Unlinking the penultimate incidence clears that flag. Spelling masks both bits. This saves indirect reads during simplification and compaction. Fork ranking reuses the first edge count throughout a single decision. Appending a gap decodes two groups of four bases and copies the requested suffix. A compile-time assertion checks that STEP is eight.
* A per-fragment bit mask can prove that neither orientation has appeared. Possible collisions still use exact comparisons. Canonical handle pairs can be ordered by their first handles alone because a tie implies identical second handles. Link multiplicities, saturation, traversal order and dense-fragment limits stay intact.
* On SRR22878494 optional quantification took 246 ms to index, 973 ms to map and 1 ms to fit. It shares mate handling. Estimation, the FASTQ parser, ORF decisions and bridge scoring stayed unchanged. Early experiments with returning spare counter buffers and explicit allocator reclamation did not consistently lower peak RSS. Both were discarded.

## Reproduce

Use the original source with ORF branching already enabled and the final source. The original was reconstructed in isolation from the saved first candidate. All six original Rust files matched their supplied SHA-256 digests before the build. Build each with Cargo 1.94.0 and rustc 1.94.0 (4a4ef493e), aarch64-apple-darwin, in separate fresh temporary targets. Keep the workspace release profile, lockfile and inputs identical.

```sh
export CARGO_INCREMENTAL=0 CARGO_PROFILE_DEV_DEBUG=0 CARGO_PROFILE_TEST_DEBUG=0
# From each respective source root, set CARGO_TARGET_DIR to a fresh directory.
cargo build --release --locked --offline -j4 --bin mintx
# From the final project root, using the two resulting executables
python3 -BS bench/v3_performance.py "$BASE" "$CANDIDATE" --tmp "$SCRATCH" > full.tsv
# Retain all raw series and the review columns in the compact TSV.
cut -f1-11,34-36,38- full.tsv > panel.tsv
```

The [driver](../bench/v3_performance.py) ran on Darwin 27.0.0 arm64 with Python 3.14.7. It verifies the concatenated SHA-256 of each pair of compressed mates and quant.sf from `orf_default_comparison.libraries()`. It uses only `assemble -1 R1 -2 R2 -t 4 --scratch-dir DIR --report REPORT -o FASTA` in fresh directories. Every FASTA must match its frozen hash. All ordered report fields except the five timers must agree across runs, including warm-ups. `counters_sha256` covers those tab-separated fields with LF endings.

The SHA-256 of `sample` and `counters_sha256` from full.tsv in panel order (tab separator, LF endings, no header) was `cb3e4572dddccc5fb68b4de4af364edf61d89f487f8ad7bb0acf59eb4f93f883`.

Each library had one excluded warm-up per binary. Order alternated by library index and pair number. The driver measured four pairs each for SRR22878494, SRR27930027 and SRR12141748. For the other 12 libraries it measured one pair initially and two more on a second visit. All observations were retained, giving 126 invocations including warm-ups. Measurement started with the original on odd-numbered data rows and the candidate on even rows. Series run chronologically per binary.

Wall time spans launch through exit. CPU sums user and system time. Darwin `wait4` peak RSS is bytes divided by 2²⁰. Phase timers exclude final output publication and teardown. Runs were serial, without concurrent builds, timed work or idle waits. Other host activity was uncontrolled.

To reproduce the follow-up, add `--pairs 2` to the Python command and one `--sample` flag each for DRR016127, SRR5285888, SRR15294172, SRR4733601, SRR12141748 and SRR5304369. The driver keeps the four-pair minimum for SRR12141748. For the direct comparison use the first candidate as `$BASE` and run twice with `--sample SRR12141748`.

### Release executable SHA-256 for this run

* Original `514673cf9ad54d704f02afd94548ae6ee64817a4d2980bf622fa343a7a5cb016`
* First candidate rebuilt for diagnosis `f437e806899fe841319c13e7cf75975867c2df8fd954ca61d24445704b728b3a`
* Final `93b01b068bd3a4adf919212a4bd7da4f0e0d5273e2c3723ef6c5037dbf983b2c`

## Verification

* Passed `cargo fmt --all -- --check`, `cargo clippy --workspace --all-targets --locked --offline -j4 -- -D warnings`, `cargo test --workspace --all-targets --locked --offline -j4` (310 tests) and `cargo test --workspace --doc --locked --offline -j4` (one doctest).
* Focused checks cover unavailable and underestimated reservations, failed growth with prefix preservation, live incidence lists after removals, self-mirrors, k=31 spelling, exhaustive overlap scoring, colliding fragment bits, partial batches, overflow, spills, early syncmer termination, CLI and library defaults, opt-outs and invalid inputs.
* `python3 -BS -m unittest discover -s bench` passed 98 tests, including frozen evidence and raw median validation. The run exercised the raw attrition scanner, disposable probes and 11 local multi-k Rust example tests. Standalone `rustc --edition=2021 -O --test` runs passed seven protein and five paired-end tests.
* The two releases matched FASTAs, deterministic reports and stderr on SRR11214545 with `--no-orf-branches`, `--extend-orfs` and both together. All three historical hashes matched. Also checked SRR22878494 interleaved at one thread and trimmed prokaryote k=17, and SRR27930027 with a 2 GiB cap on disk. The latter kept identical correction and fragment scratch bytes with no graph or link spill. Measured RSS and timers were excluded.
* For SRR22878494 and SRR27930027, forced disk and memory matched across storage modes and builds for FASTA, GFA, confidence, filtered sequences, representatives, map and both quantification files. Quantification assigned 420,923/500,000 and 858,294/1,000,000 fragments in 530 and 920 EM iterations. Both builds also rejected forced memory with `--scratch-dir` identically and left no outputs. The valid check omitted that option.
* Both disposable patches applied with `patch -p1 -F0` in separate temporary copies. After installing the supplied modules and rebuilding both release binaries, each reproduced the frozen SRR22878494 FASTA. The probe tracked all 4,819 bases of tx1 through output. The retry emitted `retry-summary 9589 2099 243 0`. The three focused probe tests and all 178 retry library tests passed. Only the first pass needed a probe context update. Neither trial changed logic.

**Existing diagnostic limitation.** Running the entire library suite with the disposable probe and an empty `watch` fixture failed the same 70 tests on the saved first candidate and final source (107 and 108 passed respectively). The probe expects one graph per process. Its process-wide gap and flank lists can be read before initialization or set more than once in unit tests. The failures were confined to those hooks in `probe.rs` at lines 295, 303 and 308. Production and the focused probe checks passed.

## Changed files relative to the original source

- `bench/low_expression_probe.patch`
- `bench/test_v3_performance.py`
- `bench/v3_performance.py`
- `crates/mintx-kmer/src/syncmer.rs`
- `crates/mintx-v3/src/counting.rs`
- `crates/mintx-v3/src/graph.rs`
- `crates/mintx-v3/src/input.rs`
- `crates/mintx-v3/src/overlap.rs`
- `crates/mintx-v3/src/paths.rs`
- `crates/mintx-v3/src/scratch.rs`
- `crates/mintx-v3/src/simplify.rs`
- `docs/evidence/v3_performance_2026-12-23.tsv`
- `docs/v3_performance_2026-12-23.md`
