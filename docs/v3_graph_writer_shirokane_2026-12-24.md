# MinTx v3 graph writer on SHIROKANE, 2026-12-24

**At eight threads the clearest gain was on uncorrected rice.** Median wall time fell 20.0% (16.67 → 13.34 s) and build time fell 41.1%. The final writer won all six pairs on both measures, with 6.7% more median CPU time. With correction forced on, rice wall time fell 6.9% in the medians, with four wins. Arabidopsis was effectively tied on wall time (−0.5%, three wins). Its median build fell 13.8% and CPU rose 9.2%. Median peak RSS changed by less than 1% in every row.

**The main regression risk is four-thread Arabidopsis.** Wall time rose 8.8% and build time rose 14.3%. Five of six pairs slowed on both measures. The effect was much smaller on the second visit. Both releases use the direct writer at four threads.

All 144 assemblies, including the 36 excluded warm-ups, matched the frozen FASTA and ordered counters. The [raw series](evidence/v3_graph_writer_shirokane_2026-12-24.tsv) retain all 54 measured pairs.

## Wall time and scaling

* **Plant** is SRR12141748, 951,813 gzip-compressed Arabidopsis read pairs with automatic correction active.
* **Rice auto** is SRR12023559_5M, 5,000,000 uncompressed pairs with automatic correction inactive. **Rice on** uses the same mates with correction forced on.

Tables show original → final medians. Δ compares unrounded medians. Faster counts pairs with lower candidate time for the named metric. Paired changes use 100 × (candidate / base − 1) within each pair. Speedup divides each release's own one-thread wall median by its median at T threads.

| Input | T | Wall s | Δ | Faster | Paired Δ % (median and range) | Speedup vs 1T |
|---|---:|---:|---:|---:|---:|---:|
| Plant | 1 | 48.18 → 47.39 | -1.6% | 3/6 | +3.1 (-7.7 to +15.4) | 1.00× → 1.00× |
| Plant | 4 | 20.27 → 22.04 | +8.8% | 1/6 | +7.2 (-3.5 to +28.2) | 2.38× → 2.15× |
| Plant | 8 | 20.94 → 20.83 | -0.5% | 3/6 | -1.6 (-18.9 to +36.5) | 2.30× → 2.28× |
| Rice auto | 1 | 44.27 → 42.40 | -4.2% | 4/6 | -4.2 (-10.8 to +0.9) | 1.00× → 1.00× |
| Rice auto | 4 | 15.78 → 16.49 | +4.5% | 3/6 | +2.3 (-16.2 to +26.6) | 2.80× → 2.57× |
| Rice auto | 8 | 16.67 → 13.34 | -20.0% | 6/6 | -25.6 (-42.3 to -4.6) | 2.66× → 3.18× |
| Rice on | 1 | 104.87 → 106.03 | +1.1% | 3/6 | +0.3 (-5.5 to +13.4) | 1.00× → 1.00× |
| Rice on | 4 | 50.73 → 42.88 | -15.5% | 4/6 | -3.8 (-23.1 to +16.1) | 2.07× → 2.47× |
| Rice on | 8 | 40.37 → 37.60 | -6.9% | 4/6 | -3.4 (-23.8 to +6.2) | 2.60× → 2.82× |

On the candidate, eight threads took 5.5%, 19.1% and 12.3% less wall time than four on Plant, Rice auto and Rice on respectively. Total CPU time rose 25.9%, 8.7% and 29.5% in that same comparison. Both the thread count and the writer change at this boundary.

## Build, CPU and memory

| Input | T | Build s | Faster | CPU s | Peak MiB |
|---|---:|---:|---:|---:|---:|
| Plant | 1 | 29.33 → 32.17 (+9.7%) | 2/6 | 47.67 → 47.01 (-1.4%) | 1204.7 → 1206.4 (+0.1%) |
| Plant | 4 | 9.96 → 11.38 (+14.3%) | 1/6 | 47.54 → 50.19 (+5.6%) | 1240.9 → 1238.0 (-0.2%) |
| Plant | 8 | 10.62 → 9.15 (-13.8%) | 4/6 | 57.87 → 63.16 (+9.2%) | 1265.5 → 1259.6 (-0.5%) |
| Rice auto | 1 | 39.26 → 37.52 (-4.4%) | 4/6 | 43.96 → 42.10 (-4.2%) | 817.0 → 824.2 (+0.9%) |
| Rice auto | 4 | 11.48 → 11.38 (-0.9%) | 4/6 | 40.20 → 40.38 (+0.5%) | 829.9 → 830.8 (+0.1%) |
| Rice auto | 8 | 12.54 → 7.38 (-41.1%) | 6/6 | 41.12 → 43.90 (+6.7%) | 823.6 → 820.3 (-0.4%) |
| Rice on | 1 | 100.71 → 101.84 (+1.1%) | 3/6 | 104.13 → 105.07 (+0.9%) | 1412.6 → 1415.9 (+0.2%) |
| Rice on | 4 | 46.72 → 39.33 (-15.8%) | 4/6 | 133.36 → 116.93 (-12.3%) | 1432.6 → 1439.8 (+0.5%) |
| Rice on | 8 | 36.74 → 34.03 (-7.4%) | 4/6 | 150.40 → 151.43 (+0.7%) | 1447.1 → 1449.3 (+0.2%) |

## Rechecks and variability

Each row had four pairs on the first visit and two after a fresh warm-up. First four and Next two compare wall medians within each visit. The last three give median within-pair differences (candidate minus base) over all six pairs, in seconds. Rest is each run's wall time minus its reported build time. It includes later assembly stages and launch and output overhead. Medians of differences need not add up.

| Input | T | First four | Next two | Δ wall s | Δ build s | Δ rest s |
|---|---:|---:|---:|---:|---:|---:|
| Plant | 1 | -3.1% | +5.6% | +1.39 | +3.08 | -1.66 |
| Plant | 4 | +14.0% | -0.6% | +1.50 | +1.29 | +0.20 |
| Plant | 8 | +12.9% | -12.5% | -0.37 | -1.89 | +1.12 |
| Rice auto | 1 | -6.6% | -5.2% | -1.87 | -1.74 | -0.14 |
| Rice auto | 4 | -1.4% | +7.1% | +0.41 | -0.09 | +0.07 |
| Rice auto | 8 | -12.9% | -33.1% | -4.47 | -5.48 | +0.40 |
| Rice on | 1 | -1.1% | +3.6% | +0.23 | +0.26 | -0.04 |
| Rice on | 4 | -15.5% | +9.7% | -2.03 | -1.94 | -0.11 |
| Rice on | 8 | -3.6% | -13.7% | -1.41 | -1.27 | +0.21 |

### Four threads

[Builder::write](../crates/mintx-v3/src/graph.rs) uses a single ordered consumer below eight effective threads or with a memory budget. Only the uncapped eight-thread candidate rows here separate vertex resolution from edge updates. The candidate stores keys and adjacency heads in separate arrays even on the direct path. [Interning](../crates/mintx-v3/src/graph/index.rs) appends a head for each new key. This changes memory access at one and four threads too. These two releases cannot isolate layout, allocation or code generation costs.

* **Plant** slowed in all four initial pairs. The paired median wall change was +5.6% with base first and +11.7% with candidate first (three pairs each). Omitting any one pair in turn still gave a wall median increase of 2.5–15.1%. The largest loss included 2.71 s more build time and 2.89 s more outside build. On recheck the wall differences were −0.70 and +0.45 s, and the build median increase shrank from 20.9% to 2.3%. A cost in the direct path remains plausible, with uncertain size.
* **Rice auto** had a 4.5% higher wall median, split the pairs evenly and had slightly lower median build time. Both rechecks slowed. In one, build fell 0.02 s while simplification, compaction and inference rose 0.46, 0.69 and 0.34 s. In the other, build rose 0.91 s. Omitting one pair at a time moved the wall change between −1.0% and +9.9%. There is no consistent build penalty here.
* **Rice on** won the first four and lost the next two. The largest build differences were −11.49 and +9.34 s. The paired wall median (−3.8%) suggests a smaller typical gain than the ratio of medians (−15.5%). Both rice modes changed direction between visits.

### One and eight threads

At one thread, Plant's pooled build median rose 9.7%. Later stages offset part of the cost. Within pairs, median build time rose 3.08 s and the rest fell 1.66 s. Wall changes were evenly split. Rice on also split three wins apiece. Its 1.1% wall increase tracked build. Rice auto was faster on both visits by wall medians, with a 7.1 MiB higher median peak.

At eight threads, Plant's initial wall regression reversed on revisit. The worst pair lost 6.43 s, including 2.81 s in build and 2.74 s in inference. CPU was higher in five pairs, with the median change falling from +16.5% initially to −0.2% on recheck. Rice auto's CPU increase also varied (+9.0% then −0.4%), while every build saved time. Rice on had a higher peak in five pairs, with a small median difference of 2.3 MiB. The highest measured peaks were 1,456.5 → 1,462.0 MiB.

These are paired observations on one shared node. Other users' activity and placement were uncontrolled. Visit and order effects can be large even outside graph construction. Six pairs give limited precision. The stage breakdown uses ordinary report timers. It cannot attribute a change to a specific writer operation, and the results do not establish scaling on other nodes, memory-limited builds or other inputs.

## Releases and reproduction

This compares the original single writer with the final writer and its memory changes. The intermediate [split](v3_graph_writer_2026-12-24.md) and its [memory probes](v3_graph_writer_memory_2026-12-24.md) were separate Mac experiments. All Linux assembly timings here use the two unmodified release binaries. There were no profiling builds or software changes in this run.

| SHA-256 | Base | Candidate |
|---|---|---|
| Source manifest | `fe6875d9b46682ef7a04fdebe81f5ebc75180345572f5661b9a3b38c01a59e29` | `75c42b10c00d685f8a6a0ecdb5f84e1533161c2f82264f501c5ecf37b1ae4615` |
| Linux mintx | `2116a9bb0775a11ed5b38df8d9afbd2e44c32afb5aee36f2d61239a7f2edbc18` | `bde9fa3a216001c3803b49500886801656d018d309f8bdb556360c7799a7c079` |

* The supplied base archive identified `7a76669e42380ce53870f152f35a503e3f3b60e3` and hashed to `60aebac9af86a9c14a889f45ee03323f835e297ec3a3d8bf98167e587576fba2`. The candidate is the supplied `160db1b211ceb9330312913111c99d741234e618` snapshot. As in the [pipeline comparison](v3_pipeline_2026-12-24.md), sort the 68 regular files in Cargo.toml, Cargo.lock, crates and src by relative path in C order. Hash the concatenated lowercase SHA-256, two spaces, path and LF for each file. Both manifests matched locally. On Linux they matched before compilation, after compilation and after tests. The same Cargo.lock hashed to `0d57db68082e9afad8eb9906c0af2baf60951432c789d65787dbb9617a9edad4`.
* SHIROKANE job `137100561` used one shared Intel Xeon 6966P-C node (two 96-core sockets, one hardware thread per core), Linux 5.14 x86_64, Python 3.12.0. Eight slots were reserved. No pinning or exclusive access. Submit with `umask 077` and `qsub -sync y -cwd -S /bin/bash -l mjob,mem_req=5G,s_vmem=5G,h_rt=04:00:00 -pe def_slot 8 -q mjobs.q -N v3Write24 -j y -o run.log run.sh`. Use a fresh private directory in scheduler `TMPDIR` for tool installation, source trees, builds, mate copies and scratch.
* Follow the [offline setup](v3_parallel_shirokane_2026-12-24.md#source-and-build) with the read-only caches from [jobs 137073825, 137073839 and 137073928](v3_spectrum_shirokane_2026-12-24.md). Verify all three x86_64 Linux tarballs for rustc, rust-std and Cargo 1.94.0 against the prior SHA-256 list (list digest `f0003b587e77096886db5b340f25155b7d7039e7c12ecf511be1d9d8d40b61b1`). Check each package against the lock and every listed file against its vendor manifest. All 76 packages (37 panel, 39 spectrum) and 4,330 files passed.
* Use rustc 1.94.0 (`4a4ef493e`), Cargo 1.94.0, a fresh Cargo home and no additional Rust flags. Build base first, then candidate, with separate empty targets, thin LTO, one codegen unit and panic abort. Compilation took 34.928 and 36.768 s respectively and is excluded from assembly time.

```sh
CARGO_INCREMENTAL=0 CARGO_NET_OFFLINE=true CARGO_TARGET_DIR="$FRESH_TARGET" \
  cargo --config 'source.crates-io.replace-with="vendored-sources"' \
  --config "source.vendored-sources.directory=\"$VENDOR\"" \
  build --release --bin mintx --locked --offline -j4
```

Import the [scaling driver](../bench/v3_spectrum_scaling.py) with `python3 -BSu`. Its SHA-256 was `2fbb60a5b7fdc07ee0ec9491dfba9ddb608c171854f6cd861b0c1e1beb611e03`. Use [the frozen rows](evidence/v3_spectrum_shirokane_2026-12-24.tsv) in file order for settings, mate hashes, initial order and expected results (TSV SHA-256 `febe240e0c38ab37edc9bb370aa98b2c8dda9e6275617839d8bcd48f612419d8`). Rice was sampled without replacement in input order from 18,930,413 pairs of 150-base reads, seed 20261221. Check both individual mate SHA-256 values for each input, plus the rice sampling record.

1. Call `measure` serially in fresh directories after all builds and tests. Run `mintx assemble -1 R1 -2 R2 -t T --scratch-dir DIR --report REPORT -o FASTA`. Only the forced row group adds `--correction on`. Use `order` to alternate which release goes first in successive pairs, starting with `first`. At the start of every visit warm both once in reverse order and exclude that pair.
2. Start with two measured pairs. Call `extend_reason(runs, T == 8)` so **all** eight-thread rows get four pairs. Elsewhere add two pairs for a median increase above 3% or a max/min ratio above 1.05 in either release or their paired ratios, checking wall, CPU and RSS in turn. The TSV's `extra_pairs_reason` records this initial decision.
3. After the nine rows, revisit every four-thread row and any other row with an initial increase in median wall, build, CPU or RSS. Take two more alternating pairs in each selected row in file order. Each initial count is even, so `first` still applies. Append all measured values in order, including slower runs.

Wall spans launch through exit. Linux `wait4` supplies user plus system CPU seconds and per-process peak RSS in KiB divided by 1,024. Build covers input, correction when active and graph construction. The five report timers in the TSV are milliseconds.

## Verification

* Job `137100561` ran from 07:00:19 to 08:39:23 UTC by script timestamps. The synchronous scheduler response and the job's exit record both gave 0. The job left the active queue. Both executable and all four mate hashes matched their starting values. Scratch was empty after each assembly. No compilation, tests or other benchmark invocations overlapped the measurements.
* Both supplied source sets were tested with `cargo test --workspace --all-targets` and `cargo test --workspace --doc` with the same offline source replacement, `--locked --offline -j4`, separate test targets, dev and test debug info disabled and `RUST_TEST_THREADS=1`. Base passed 245 tests and one doctest. Candidate passed 249 and one, including writer thread budgeting, array reuse, direct versus split graph equality, partial rounds and I/O errors. The job log contained no warnings or failures. All five supplied driver tests passed locally with `python3 -BS -m unittest discover -s bench`.
* Every call checked v3, eukaryote, effective T, twice the expected pair count as input records, correction setting, k = 31 and disk fragment storage. Plant, Rice auto and Rice on corrected 933,675 / 0 / 916,351 bases and emitted 3,785 / 52,435 / 52,096 transcripts respectively.
* Hash the exact FASTA bytes. For counters hash ordered `key<TAB>value<LF>` lines, retaining all 69 fields after removing only build, simplify, compact, inference and total milliseconds. For the cross-thread hash remove only the already validated `threads` field as well. Both releases, all repeats and all warm-ups matched the [spectrum](evidence/v3_spectrum_shirokane_2026-12-24.tsv) and [parallel](evidence/v3_parallel_shirokane_2026-12-24.tsv) references. Overlapping [pipeline](evidence/v3_pipeline_2026-12-24.tsv) results matched too. Plant matched the [branch FASTA](evidence/v3_orf_default_comparison.tsv) and, with threads set to four, the [Mac counter digest](evidence/v3_spectrum_2026-12-24.tsv).
* A separate check reconstructed visit order, repeat and revisit decisions, warm-up exclusions, hashes and all 864 measured values from the per-run log. Each row has six values per release for each of eight metrics. The 39-column TSV has SHA-256 `b44bbbdf623fb8e175235b5ccef027dc5d498a4d8d955e810f21d229df98fbb8`.
