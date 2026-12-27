# Exact alignment reuse in the native v4 scan

Median CPU fell **62.2% on DRR191208** and **11.9% on SRR24874357**. Both improved in all eight pairs. Summed input medians fell from 28.847 to 26.489 CPU seconds (8.2%). The seven-input total improved by 7.2–9.3% in every round. The other five inputs together used less CPU in seven rounds, with mixed results on individual inputs.

## Four-thread results

Times and peak RSS are medians, baseline → changed. CPU change compares medians. The range and faster count use matched CPU pairs.

| Assembly | CPU s | CPU change | Paired change (%) | Faster | Wall s | Peak RSS MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SRR14352896 | 0.459 → 0.463 | +0.81% | −10.0 to +12.0 | 6/8 | 0.55 → 0.52 | 24.37 → 25.15 |
| DRR191208 | 2.542 → 0.961 | −62.22% | −64.1 to −59.3 | 8/8 | 3.28 → 1.01 | 28.67 → 28.87 |
| SRR24874357 | 4.175 → 3.678 | −11.91% | −15.6 to −8.0 | 8/8 | 4.60 → 3.62 | 30.63 → 32.12 |
| SRR32097004 | 2.147 → 2.090 | −2.65% | −6.3 to +2.8 | 6/8 | 2.20 → 2.17 | 36.93 → 38.45 |
| SRR26924267 | 1.993 → 1.996 | +0.14% | −6.9 to +11.8 | 3/8 | 2.13 → 2.19 | 38.21 → 38.91 |
| SRR11214545-mintx | 4.592 → 4.593 | +0.02% | −2.6 to +4.0 | 4/8 | 6.64 → 6.79 | 134.71 → 136.36 |
| DRR016127 | 12.939 → 12.708 | −1.78% | −6.1 to +1.6 | 6/8 | 18.03 → 17.64 | 141.97 → 143.41 |

The largest median RSS increase was 1.65 MiB. Summed wall medians fell from 37.44 to 33.94 s. Host load was high and variable (one-minute load average 305–395 at launch), so elapsed times are less reliable than CPU.

An [independent repeat on the merged tree](completeness_v4_reuse.tsv) compared frozen revisions `26e7e5a8` and `40d6c50e` (Apple M2 Max, rustc 1.100.1, four threads, concurrent load). Only `completeness_scan.rs` differed among 109 Cargo, source and test files. The same seven inputs spanned three named lineages. Each input had one warmup per binary and four timed pairs, with each binary first twice. All 35 pairs (70 fresh invocations) produced byte-identical summaries and marker tables. For this repeat’s 28 timed pairs, the sum of per-input CPU medians fell 8.4% (25.751 → 23.593 s). The highest median peak RSS across inputs rose 0.5 MiB (141.8 → 142.3 MiB).

## Scope and tradeoffs

A 64-entry prototype saved only 3.8% CPU on SRR24874357. A separate diagnostic run showed its 3,072-byte cutoff bypassed 413 codon queries on DRR191208. The final layout gives each worker 16 FIFO buckets per batch, each capped at 32 results and 12 KiB of query bytes (192 KiB total plus metadata). Longer queries bypass reuse. The rolling word iterator also drives seed lookup directly, preserving vote order.

A hit requires the same borrowed immutable marker, ID, stride, diagonal, band and full encoded sequence. Cached results include rejected paths. Fragment checks, competition and rescue decisions still run in their original contexts.

## Reproduction

On arm64 macOS 27.3.1 with rustc 1.100.1, build each version with `cargo build --locked --offline --release -j 2 --bin mintx` using a private temporary `CARGO_TARGET_DIR`. Save the original binary before editing. The baseline scanner SHA-256 was `ed3b7192050d069fe076c99ce064c2f99912e183c38e66e746e3666516b7999f`.

Use `speed=work/completeness-v4-3d632e72/speed`, the warm v2 indexes and the first three fields of each `cases.tsv` row. Use a fresh output prefix per invocation.

```sh
"$exe" completeness -i "$speed/$sample.fa" --lineage "$lineage" \
  --genetic-code "$code" --no-auto-download-db --db-dir "$speed/db" \
  -t 4 -o "$out.tsv" --marker-out "$out.markers"
```

Run one fresh process at a time in manifest order. Warm up both binaries once per input, then run eight rounds of adjacent pairs. Start with baseline first on odd-numbered inputs and changed first on even inputs, reversing each round. Measure user plus system CPU and peak RSS (bytes) with macOS `wait4`, and monotonic time from launch through exit.

All 126 scans, including warmups, matched both `safe/$sample.tsv` and `safe/$sample.markers` byte for byte. On all seven inputs the changed binary also matched at one thread. With `--no-codon-rescue`, four-thread results matched the one-thread baseline byte for byte. All seven FASTA hashes matched the manifest and all three warm index hashes remained unchanged.
