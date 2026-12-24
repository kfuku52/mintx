# MinTx v3 parallel efficiency on SHIROKANE, 2026-12-24

**Eight-thread efficiency improved on the two corrected workloads and fell on uncorrected rice.** With the [parallel changes](v3_parallel_2026-12-24.md), median wall time fell by 15.7% on Arabidopsis and 9.1% on rice with correction forced on. Both also ran faster at one thread. Relative to each release's own one-thread time, eight-thread speedup rose from 2.38× to 2.50× and from 2.53× to 2.61× respectively.

**Default rice regressed in all six eight-thread pairs.** Median wall time rose 41.99 → 45.71 s and CPU time rose 6.2%. Four threads gave the fastest median for both releases on this workload. On the candidate, going from four to eight threads took 31.6% more wall time and 95.3% more CPU.

The [raw series](evidence/v3_parallel_shirokane_2026-12-24.tsv) contain 44 measured pairs. All 114 assemblies, including 26 excluded warm-ups, matched the frozen FASTA and report counters for their settings.

## Wall time and parallel efficiency

Entries show baseline → candidate medians. **Plant** is gzip-compressed Arabidopsis with automatic correction. **Rice auto** and **Rice on** use the same uncompressed 5M rice pairs with correction inactive and forced on respectively. Faster pairs count how often the candidate took less wall time than the baseline. Percentage changes compare unrounded medians. The range uses individual paired changes, 100 × (candidate / baseline − 1).

For each release, speedup is median wall time at one thread divided by median wall time at T threads. Efficiency is 100 × speedup / T. It measures scaling relative to one thread, independently of the eight slots reserved for the job.

| Input | T | Faster pairs | Wall s | Speedup × | Efficiency % | Paired wall change % |
|---|---:|---:|---:|---:|---:|---:|
| Plant | 1 | 4/4 | 60.69 → 53.70 (-11.5%) | 1.00 → 1.00 | 100.0 → 100.0 | -16.7 to -8.1 |
| Plant | 4 | 4/6 | 31.12 → 31.97 (+2.7%) | 1.95 → 1.68 | 48.7 → 42.0 | -22.8 to +23.3 |
| Plant | 8 | 3/4 | 25.49 → 21.49 (-15.7%) | 2.38 → 2.50 | 29.8 → 31.2 | -44.1 to +3.8 |
| Rice auto | 1 | 3/6 | 47.45 → 46.34 (-2.3%) | 1.00 → 1.00 | 100.0 → 100.0 | -5.1 to +9.2 |
| Rice auto | 4 | 4/6 | 34.87 → 34.73 (-0.4%) | 1.36 → 1.33 | 34.0 → 33.4 | -22.6 to +55.6 |
| Rice auto | 8 | 0/6 | 41.99 → 45.71 (+8.8%) | 1.13 → 1.01 | 14.1 → 12.7 | +2.2 to +49.0 |
| Rice on | 1 | 3/4 | 125.63 → 117.51 (-6.5%) | 1.00 → 1.00 | 100.0 → 100.0 | -24.0 to +9.6 |
| Rice on | 4 | 3/4 | 55.73 → 46.32 (-16.9%) | 2.25 → 2.54 | 56.4 → 63.4 | -31.0 to +13.4 |
| Rice on | 8 | 3/4 | 49.63 → 45.11 (-9.1%) | 2.53 → 2.61 | 31.6 → 32.6 | -13.8 to +3.2 |

## CPU, memory and assembly stages

Build covers input, any correction and graph construction. Simplify includes the parallel branch evaluation. Each column is a separate median. Stage medians need not sum to wall time. Compaction, inference and total timers are also in the TSV.

| Input | T | CPU s | Peak RSS MiB | Build s | Simplify s |
|---|---:|---:|---:|---:|---:|
| Plant | 1 | 60.15 → 53.20 (-11.6%) | 1201.1 → 1207.0 (+0.5%) | 37.33 → 33.37 (-10.6%) | 6.880 → 6.075 (-11.7%) |
| Plant | 4 | 61.66 → 68.99 (+11.9%) | 1234.2 → 1233.5 (-0.1%) | 14.89 → 15.82 (+6.3%) | 6.510 → 5.234 (-19.6%) |
| Plant | 8 | 63.55 → 63.81 (+0.4%) | 1255.4 → 1255.4 (+0.0%) | 11.07 → 10.68 (-3.5%) | 6.619 → 3.892 (-41.2%) |
| Rice auto | 1 | 47.03 → 45.90 (-2.4%) | 819.9 → 819.1 (-0.1%) | 41.47 → 40.62 (-2.1%) | 1.200 → 1.167 (-2.8%) |
| Rice auto | 4 | 87.43 → 87.82 (+0.4%) | 806.9 → 819.9 (+1.6%) | 29.77 → 29.14 (-2.1%) | 1.109 → 0.951 (-14.3%) |
| Rice auto | 8 | 161.54 → 171.50 (+6.2%) | 813.0 → 818.2 (+0.6%) | 36.96 → 40.20 (+8.8%) | 1.187 → 0.716 (-39.7%) |
| Rice on | 1 | 124.30 → 116.35 (-6.4%) | 1414.1 → 1416.6 (+0.2%) | 120.95 → 112.24 (-7.2%) | 0.688 → 0.758 (+10.2%) |
| Rice on | 4 | 158.05 → 129.77 (-17.9%) | 1431.9 → 1432.4 (+0.0%) | 51.77 → 42.63 (-17.7%) | 0.661 → 0.468 (-29.3%) |
| Rice on | 8 | 198.55 → 195.47 (-1.6%) | 1454.3 → 1451.2 (-0.2%) | 44.13 → 39.87 (-9.6%) | 1.006 → 0.500 (-50.3%) |

Simplification took less time in 13 of 14 eight-thread pairs and tied once. Only six of those pairs finished faster overall. The largest median peak RSS increase was 13.0 MiB on four-thread Rice auto, where the peak rose in all six pairs. All other median RSS changes were within 0.7%.

* **Rice auto, eight threads.** Build took longer in all six pairs, by 0.43–13.79 s. Its median rose by 3.24 s while simplification saved 0.47 s. The candidate used 3.74 times its one-thread CPU time for just 1.01× speedup. Both run orders showed the slowdown. The stage timers locate most of it in build but cannot separate reading, counting, graph construction or contention.
* **Rice on.** At four threads the candidate saved 9.41 s wall and 28.28 s CPU, with a 9.14 s drop in median build. Moving the candidate from four to eight threads saved 1.22 s wall at a cost of 50.6% more CPU. The four-thread result offers nearly the same elapsed time at much lower CPU cost. At one thread, simplification rose by 70 ms despite the faster build.
* **Plant.** Eight-thread simplification fell in every pair. Its median fell by 2.73 s and inference by 1.17 s. The largest paired wall drop included an unusually slow baseline build of 16.36 s versus 9.57–11.55 s in the other three. At four threads the candidate saved 1.28 s in median simplification while build rose 0.93 s and inference rose 1.39 s. CPU increased in four of six pairs.

## Regression checks and noise

Each row below had four initial pairs and two more after fresh warm-ups. Columns compare medians within each visit and across all six pairs. All observations were retained.

| Input | T | Initial wall | Revisit wall | Pooled wall | Initial CPU | Revisit CPU | Pooled CPU |
|---|---:|---:|---:|---:|---:|---:|---:|
| Plant | 4 | -1.9% | -10.7% | +2.7% | +15.9% | -2.1% | +11.9% |
| Rice auto | 1 | +0.4% | -4.4% | -2.3% | +0.3% | -4.4% | -2.4% |
| Rice auto | 4 | +11.5% | -8.8% | -0.4% | +5.0% | -6.7% | +0.4% |
| Rice auto | 8 | +8.2% | +29.2% | +8.8% | +4.9% | +23.9% | +6.2% |

The Plant four-thread wall medians favor the candidate within both visits, yet the pooled median is 2.7% slower. The revisit was faster for both releases, changing which observations set each pooled median. The median of the six paired changes was −3.3%. CPU rose 11.9% overall, with the sign reversing on revisit. There is no stable wall-time gain here.

Rice auto at one and four threads also changed direction between visits. At eight threads the regression persisted, but its size varied substantially. The last two paired wall changes were +26.6% and +31.8%. The shared node's other activity was uncontrolled. Thread counts ran in separate blocks, so shifts in load can also affect speedup. For example, Plant one-thread wall times fell from 65.70 to 52.33 s for baseline and from 60.38 to 43.59 s for candidate over the four pairs. These small, adaptively extended samples cannot establish a machine-wide speedup or isolate the effect of each code change.

## Workloads and reproduction

Use the [preceding nine frozen rows](evidence/v3_spectrum_shirokane_2026-12-24.tsv) for both mate hashes, FASTA hashes and report hashes. The TSV row order, labels and settings follow the [spectrum run](v3_spectrum_shirokane_2026-12-24.md). All timings here come from fresh builds and assemblies.

* **Plant** uses the same gzip-compressed SRR12141748 library, 951,813 Arabidopsis pairs. Auto correction is active.
* **Rice auto** uses the cached 5,000,000 uncompressed SRR12023559 pairs. Auto correction is off. **Rice on** uses those same files with `--correction on`. The [prior preparation](v3_spectrum_shirokane_2026-12-24.md#inputs-and-execution) sampled in input order without replacement from 18,930,413 pairs of 150-base reads with seed 20261221.

Submit one job with `umask 077`, `qsub -sync y -cwd -S /bin/bash -l mjob,mem_req=5G,s_vmem=5G,h_rt=04:00:00 -pe def_slot 8 -q mjobs.q -N v3Par24 -j y -o run.log run.sh`. Use a private directory within scheduler `TMPDIR` for the builds, copies of both input sets, executables and assembly scratch. Job `137081411` ran on one shared Intel Xeon 6966P-C node, Linux 5.14 x86_64, Python 3.12.0. There was no pinning or exclusive access.

After both builds, run the unchanged [scaling driver](../bench/v3_spectrum_scaling.py) serially with the appropriate mate paths and SHA-256 values. Set `AF` and `RF` to the default FASTA hashes from the frozen rows.

```sh
python3 -BS bench/v3_spectrum_scaling.py "$BASE" "$CAND" "$A1" "$A2" \
  --tmp "$SCRATCH" --sample SRR12141748 --pairs 951813 --threads 4 1 8 \
  --mates "$AH1" "$AH2" --frozen-fasta "$AF" > plant.tsv
python3 -BS bench/v3_spectrum_scaling.py "$BASE" "$CAND" "$R1" "$R2" \
  --tmp "$SCRATCH" --sample SRR12023559_5M --pairs 5000000 --threads 8 1 4 \
  --mates "$RH1" "$RH2" --frozen-fasta "$RF" --force-if-off > rice.tsv
```

Each call to `assemble -1 R1 -2 R2 -t T --scratch-dir DIR --report REPORT -o FASTA` uses a fresh directory. Only `SRR12023559_5M_forced_on` adds `--correction on`. Wall time spans launch to exit. Linux `wait4` supplies user plus system CPU seconds and peak RSS in KiB divided by 1,024. The five internal timers are in milliseconds in the TSV.

Each visit excludes one warm-up per binary. Alternate release order within consecutive pairs, starting with the TSV's `first`. After two pairs the driver adds two for corrected eight-thread rows, a median increase over 3% in wall, CPU or RSS, or max/min above 1.05 in either series or its paired ratios. The TSV's `extra_pairs_reason` describes this first decision.

After all nine rows, revisit each row once in the same sequence if its initial median wall increased at all or CPU or RSS increased by more than 3%. Use the driver's `measure` and `order` again, with fresh warm-ups and two more alternating pairs. Append the measurements chronologically. `repeats` includes the revisit. Every initial visit had an even number of pairs, so the first measured binary stays the same.

## Source and build

The supplied archive identifies commit `575bbd703aed38fe2b4e59c497066f3d2b0ec456`. Its SHA-256 is `cf2cb7bb73f45b027169bc6ab19dc490309115fb3b56c063a7c24b14939c12f0`. The candidate is the supplied parallel snapshot. The [previous SHIROKANE candidate](v3_spectrum_shirokane_2026-12-24.md) is the source baseline here. Only `counting.rs`, `graph.rs` and `simplify.rs` differ under `crates/mintx-v3/src`.

Each manifest has 68 regular files from `Cargo.toml`, `Cargo.lock`, `crates` and `src`. Sort by relative path in C order and hash the lines containing the lowercase SHA-256, two spaces, the path and LF.

| SHA-256 | Digest |
|---|---|
| Baseline manifest | `a56f9dea875c268da7d030d62f5d8314b05dca7443e28af531235b4d8a087769` |
| Candidate manifest | `807480bc6c676d7e61d7a36f504666f24e7a83e8ec5f73129ff5a311eac1ddc5` |
| Shared Cargo.lock | `0d57db68082e9afad8eb9906c0af2baf60951432c789d65787dbb9617a9edad4` |
| Baseline executable | `8ace688e6242a2cbba910d2f803193483bf73a0f91544c087d019acbe840d95b` |
| Candidate executable | `f54e3970e569e8ade57fb3bd2831ca980d4c7e99790ec770a81b364f52ab1884` |

Both trees matched their manifests before and after compilation. The baseline manifest also matched the prior candidate manifest byte for byte. The rebuilt baseline executable digest differs from the earlier candidate's `b727ca74d5757cf84cbb3be5c125a076e6185e843b1e38e76bf9c9f694f41186`. The reason is undetermined. Neither prior binary was used.

The job verified the cached Linux toolchain archives, all 76 locked package checksums and the files listed in their vendor manifests. It used Cargo 1.94.0 and rustc 1.94.0 (`4a4ef493e`, `x86_64-unknown-linux-gnu`), with 37 packages from the prior panel cache and 39 from the spectrum cache. Each tree had a separate empty target directory, a local vendored source replacement and the default release profile (thin LTO, one codegen unit, panic abort). No extra Rust flags.

```sh
CARGO_INCREMENTAL=0 CARGO_NET_OFFLINE=true CARGO_TARGET_DIR="$FRESH_TARGET" \
  cargo --config 'source.crates-io.replace-with="vendored-sources"' \
  --config "source.vendored-sources.directory=\"$VENDOR\"" \
  build --release -j4 --locked --offline --bin mintx
```

The baseline compiled first. The builds took 39.51 → 40.39 s wall and 77.76 → 81.91 s CPU. Linux child resource usage reported 497.6 → 505.8 MiB maximum RSS for an individual process. These are single builds, sensitive to cache state and other activity. They are excluded from assembly timings.

## Verification

* Job `137081411` ran from 01:32:02 to 03:05:39 UTC by its script timestamps. The synchronous scheduler response and the job's exit record both gave 0. Both release builds and every assembly exited successfully. The final executable and mate hashes matched their starting values. Assembly scratch was empty. No builds or other benchmark invocations overlapped the timings.
* The prior preparation, build and timing jobs were `137073825`, `137073839` and `137073928`. Only cached inputs, offline build assets, the matching driver and reference data were reused. The driver SHA-256 was `2fbb60a5b7fdc07ee0ec9491dfba9ddb608c171854f6cd861b0c1e1beb611e03`. The reference TSV SHA-256 was `febe240e0c38ab37edc9bb370aa98b2c8dda9e6275617839d8bcd48f612419d8`.
* The driver checked v3, eukaryote, twice the expected pair count as input records and the effective thread count against each actual `-t`. All rows used k = 31 and disk fragment storage. Plant corrected 933,675 bases and emitted 3,785 transcripts. Rice auto corrected none and emitted 52,435. Rice on corrected 916,351 bases and emitted 52,096.
* All nine rows matched the frozen mate, full FASTA, ordered counter and cross-thread SHA-256 values and every reported detail. Counter hashing keeps the ordered tab-separated report lines except the five timers. Cross-thread normalization also removes the validated `threads` field. Plant matched the [frozen branch FASTA](evidence/v3_orf_default_comparison.tsv) and the [four-thread Mac counter hash](evidence/v3_spectrum_2026-12-24.tsv).
* All five driver tests passed with `python3 -BS -m unittest discover -s bench`. The per-run log matched the TSV for order, settings, hashes and every measured value. I independently checked repeat decisions, revisit triggers and warm-up exclusions. Final TSV SHA-256 is `9f3b62f9b734f47e8e4938c3241059f1a51e1cdebcd17bf7bcb0807ae4ff5901`.

## All changed files

- `docs/v3_parallel_shirokane_2026-12-24.md`
- `docs/evidence/v3_parallel_shirokane_2026-12-24.tsv`
