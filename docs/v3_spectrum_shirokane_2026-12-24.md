# MinTx v3 correction spectrum on SHIROKANE, 2026-12-24

**Peak RSS fell in all 22 measured pairs with 19-mer correction active.** Median reductions were 1.6–2.2% on Arabidopsis and 2.1–3.5% on 5M rice pairs with correction forced on. Wall time fell in 18 of those 22 pairs. At eight threads, corrected rice took 40.70 → 37.99 s and used 1491.9 → 1461.3 MiB. The memory result was more consistent than the timing gain on this shared node.

The [nine matched comparisons](evidence/v3_spectrum_shirokane_2026-12-24.tsv) cover 34 measured pairs and 18 excluded warm-ups. All 86 assemblies matched across releases and thread counts for their input and setting. Arabidopsis auto-corrected 933,675 bases (3,785 transcripts). Rice defaulted to correction off (52,435 transcripts). Forcing it on corrected 916,351 bases (52,096 transcripts).

## Matched results

Entries show baseline → candidate medians. Percentages compare medians. Speedup divides each release’s one-thread median wall time by its median at the listed thread count. The last column gives the smallest and largest individual paired wall changes.

| Input | Threads | Repeats | Wall s | CPU s | Peak MiB | Speedup | Paired wall range |
|---|---:|---:|---:|---:|---:|---:|---:|
| Arabidopsis | 1 | 4 | 48.01 → 45.72 (−4.8%) | 47.68 → 45.41 (−4.8%) | 1228.2 → 1206.0 (−1.8%) | 1.00× → 1.00× | −19.3% to −2.1% |
| Arabidopsis | 4 | 4 | 22.84 → 21.32 (−6.7%) | 49.89 → 46.12 (−7.6%) | 1270.8 → 1243.2 (−2.2%) | 2.10× → 2.14× | −8.7% to −1.0% |
| Arabidopsis | 8 | 4 | 29.70 → 20.50 (−31.0%) | 68.93 → 51.41 (−25.4%) | 1287.6 → 1267.3 (−1.6%) | 1.62× → 2.23× | −42.4% to −8.1% |
| Rice auto | 1 | 4 | 44.16 → 46.28 (+4.8%) | 43.86 → 45.95 (+4.8%) | 822.5 → 818.9 (−0.4%) | 1.00× → 1.00× | +0.8% to +7.6% |
| Rice auto | 4 | 4 | 30.82 → 29.69 (−3.7%) | 77.73 → 77.35 (−0.5%) | 818.6 → 813.2 (−0.7%) | 1.43× → 1.56× | −14.0% to +13.1% |
| Rice auto | 8 | 4 | 37.31 → 33.20 (−11.0%) | 141.14 → 124.01 (−12.1%) | 815.1 → 820.6 (+0.7%) | 1.18× → 1.39× | −36.4% to +21.4% |
| Rice on | 1 | 2 | 115.48 → 110.02 (−4.7%) | 114.51 → 108.70 (−5.1%) | 1455.4 → 1413.7 (−2.9%) | 1.00× → 1.00× | −7.0% to −2.4% |
| Rice on | 4 | 4 | 48.81 → 49.60 (+1.6%) | 133.96 → 132.21 (−1.3%) | 1479.2 → 1427.8 (−3.5%) | 2.37× → 2.22× | −12.3% to +18.7% |
| Rice on | 8 | 4 | 40.70 → 37.99 (−6.7%) | 162.86 → 141.85 (−12.9%) | 1491.9 → 1461.3 (−2.1%) | 2.84× → 2.90× | −20.6% to +5.2% |

### Median stage seconds

| Input | Threads | Build | Simplify | Compact | Inference |
|---|---:|---:|---:|---:|---:|
| Arabidopsis | 1 | 31.13 → 28.73 | 5.36 → 5.23 | 1.36 → 1.31 | 10.15 → 10.18 |
| Arabidopsis | 4 | 10.43 → 9.51 | 4.55 → 4.50 | 1.15 → 1.14 | 6.26 → 6.19 |
| Arabidopsis | 8 | 12.18 → 9.18 | 9.07 → 4.81 | 1.43 → 1.19 | 5.80 → 5.33 |
| Rice auto | 1 | 38.97 → 40.89 | 1.04 → 1.06 | 1.07 → 1.11 | 3.03 → 3.07 |
| Rice auto | 4 | 25.85 → 24.74 | 1.12 → 1.09 | 1.12 → 1.14 | 2.67 → 2.66 |
| Rice auto | 8 | 32.31 → 27.89 | 1.19 → 1.20 | 1.20 → 1.15 | 2.57 → 2.54 |
| Rice on | 1 | 110.98 → 105.41 | 0.71 → 0.72 | 0.95 → 0.97 | 2.76 → 2.85 |
| Rice on | 4 | 44.95 → 45.35 | 0.60 → 0.79 | 0.80 → 1.00 | 2.25 → 2.36 |
| Rice on | 8 | 36.65 → 33.83 | 0.69 → 0.71 | 0.91 → 0.94 | 2.31 → 2.41 |

### What the differences support

* The largest wall change, −31.0% on eight-thread Arabidopsis, includes a large shift outside correction. Baseline simplification took 12.26 and 13.41 s in the first two pairs, then 5.88 and 5.37 s. The optimized code runs in build. Shared-node activity was uncontrolled, so the full difference cannot be assigned to the spectrum.
* Rice auto bypassed correction. At one thread the candidate was slower in all four pairs, in both orders. Median build rose 1.93 s and wall rose 2.12 s. Eight-thread peak RSS rose 0.7%, and paired wall changes ranged from −36.4% to +21.4%. Four threads beat eight for both builds on this control. These shifts remain unexplained.
* With correction forced on, four-thread rice was 1.6% slower by median wall and used 1.3% less CPU. Build changes ranged from −7.25 to +7.64 s. Simplify, compact and inference each took longer in all four pairs, adding 0.31–0.73 s combined per pair. At eight threads the candidate improved wall time in just two of four rice pairs despite the lower median. Two to four pairs per row cannot establish a stable speedup or exclude occasional spikes.

## Inputs and execution

* **Arabidopsis** is the 951,813-pair SRR12141748 library, compressed as in the [Mac panel](v3_spectrum_2026-12-24.md). Both cached mate hashes matched the local files individually.
* **Rice auto** and **Rice on** use the same 5,000,000 uncompressed SRR12023559 pairs. Preparation job `137073825` checked both [manifest](v3_multispecies_candidates.tsv) MD5s, validated all 18,930,413 pairs (2 × 150 bp) and sampled without replacement in original order with seed 20261221. The scheduled copy of [sample_nested_pairs.py](../bench/sample_nested_pairs.py) used only the rice accession, URLs and MD5s, omitted the annotations import and checked equal lengths explicitly for compatibility with older Python. Both samplers produced identical nested FASTQs and QC on a fixture.
* Timing job `137073928` used `qsub -cwd -S /bin/bash -l mjob,mem_req=5G,s_vmem=5G,h_rt=04:00:00 -pe def_slot 8 -q mjobs.q time.sh` on one shared Intel Xeon 6966P-C node, Linux 5.14 x86-64, Python 3.12.0. Eight slots fit the available queue at submission. No pinning or exclusive access. All assemblies ran serially after preparation and compilation, using node-local copies and fresh private output and scratch directories. All settings used graph k = 31 and disk fragment storage.

Reproduction with the [driver](../bench/v3_spectrum_scaling.py), using the FASTA and individual mate SHA-256s in the [TSV](evidence/v3_spectrum_shirokane_2026-12-24.tsv)

```sh
python3 -BS bench/sample_nested_pairs.py docs/v3_multispecies_candidates.tsv SRR12023559 "$DATA" "$OUT" --both
python3 -BS bench/v3_spectrum_scaling.py "$BASE" "$CAND" "$A1" "$A2" --tmp "$TMPDIR" \
  --sample SRR12141748 --pairs 951813 --threads 4 1 8 --mates "$AH1" "$AH2" --frozen-fasta "$FROZEN"
python3 -BS bench/v3_spectrum_scaling.py "$BASE" "$CAND" "$OUT/5000000_1.fq" "$OUT/5000000_2.fq" \
  --tmp "$TMPDIR" --sample SRR12023559_5M --pairs 5000000 --threads 8 1 4 --mates "$RH1" "$RH2" --force-if-off
```

Each invocation ran `assemble -1 R1 -2 R2 -t T --scratch-dir DIR --report REPORT -o FASTA`. Only `SRR12023559_5M_forced_on` added `--correction on`. The driver excluded one warm-up per binary per row, then reversed order each pair. The TSV gives the first measured binary and chronological series. After two pairs, two more were specified for corrected eight-thread runs, any wall, CPU or RSS median increase over 3%, or max/min above 1.05 in either series or the paired ratios. All measured pairs were kept.

Wall spans launch to exit. Linux `wait4` gives user + system CPU seconds and peak RSS in KiB divided by 1,024 for MiB. Build includes input, any correction and graph construction. Stage medians need not sum to wall time.

## Source and archive checks

The private run directory is `mintx-spectrum-20261224.KnlAVfZ7` under the project scratch root. It holds the scripts, audited source bundle, manifests, releases, sample QC and run records. All jobs used `umask 077`, ordinary CPU slots in `mjobs.q` and scheduler-provided node storage. No reads or toolchains needed uploading.

* The supplied git archive SHA-256 is `d7dc74352fb2f9635ab80729cfec4eff1a578ae72614b053bf9fdbe6f7be1110`. Its embedded commit is `cacbddd24474b9502a427688b8e57751e84d5733`. The candidate is the supplied snapshot. Both trees were verified on Linux. Of 68 files each under `Cargo.toml`, `Cargo.lock`, `crates` and `src`, only `input.rs`, `input/correct.rs` and `input/spectrum.rs` within `crates/mintx-v3/src` differed.
* Manifest SHA-256 (sorted by relative path, `sha256sum` format, LF) was `8de8d1e6eb337c8a9602efd088c61994e78cee0dd7d436172977b5f534c4a64e` for base and `a56f9dea875c268da7d030d62f5d8314b05dca7443e28af531235b4d8a087769` for candidate. Shared lock SHA-256 `0d57db68082e9afad8eb9906c0af2baf60951432c789d65787dbb9617a9edad4`.
* Job `137073839` verified all 76 locked packages and their file checksums. The cached vendor tree supplied 37. Mac `cargo vendor --locked --offline --versioned-dirs` supplied the remaining 39. Only vendor and Cargo configuration were extracted from the older project archive. Linux Cargo, rust-std and rustc 1.94.0 tarballs matched local hashes. Both releases used `CARGO_INCREMENTAL=0 cargo build --release --locked --offline -j4 --bin mintx` in separate clean targets, thin LTO, one codegen unit.
* Linux executable SHA-256 was `e31f389a53b169568c85d441190b4907da7233035c37f4a6166cd9aaef23373f` for base and `b727ca74d5757cf84cbb3be5c125a076e6185e843b1e38e76bf9c9f694f41186` for candidate.

## Verification

Every run, including warm-ups, had to report v3, eukaryote, twice the expected pair count as input records and the requested effective thread count. Full FASTA SHA-256 and every ordered field except the five timers matched within each setting across binaries and repetitions. Across threads only the validated `threads` field was removed from the counter comparison. Arabidopsis also matched the [frozen branch FASTA](evidence/v3_orf_default_comparison.tsv) and the four-thread [Mac counter hash](evidence/v3_spectrum_2026-12-24.tsv).

All five driver tests passed with `python3 -BS -m unittest discover -s bench`. They cover drift, settings, order, warm-up exclusion, repeat selection, forced mode, wait status and Linux RSS units. The per-run log matched the TSV order, hashes, repeat counts and every measured value. Final binary and input hashes matched their starting values. The assembly scratch directory was empty. Scheduler accounting confirmed exit status 0 and no failures for all three jobs. Timing occupied eight slots for 3,637.6 s.

## All changed files

- `bench/test_v3_spectrum_scaling.py`
- `bench/v3_spectrum_scaling.py`
- `docs/evidence/v3_spectrum_shirokane_2026-12-24.tsv`
- `docs/v3_spectrum_shirokane_2026-12-24.md`
