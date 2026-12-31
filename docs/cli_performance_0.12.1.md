# MinTx 0.12.1 offline CLI measurements

Across 12 synthetic workloads, summed median elapsed time fell **1.2%**
and CPU time fell **0.9%**. Coassembly finished **2.1%** sooner both
with and without the 96 MiB cap. The largest reduction was **7.6%** for
quantification with active sequence bias. All 106 comparison streams
matched. Default short assembly and noisy long assembly ran slightly
slower in this series.

## Five paired runs per workload

The thread budget was four except for bounded assembly and quality-aware
quantification, which used one. RSS is the median of per-process peaks.
Each win means that B took less time than A in the same pair.

| Case | Elapsed s A → B | Change | CPU s A → B | Change | RSS MiB A → B | Elapsed / CPU wins |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| short | 0.4998 → 0.5009 | +0.2% | 1.3309 → 1.3431 | +0.9% | 89.5 → 89.2 | 1 / 1 |
| uncorrected | 0.4404 → 0.4367 | -0.8% | 0.9502 → 0.9471 | -0.3% | 85.7 → 84.6 | 4 / 2 |
| bounded | 0.3134 → 0.3127 | -0.2% | 0.3092 → 0.3088 | -0.1% | 40.8 → 38.9 | 4 / 4 |
| quant | 0.1439 → 0.1404 | -2.4% | 0.3379 → 0.3316 | -1.9% | 35.5 → 33.3 | 5 / 5 |
| bias | 0.0864 → 0.0798 | -7.6% | 0.1428 → 0.1327 | -7.1% | 30.1 → 28.7 | 5 / 5 |
| quality | 0.4209 → 0.4175 | -0.8% | 0.4179 → 0.4146 | -0.8% | 23.9 → 23.7 | 5 / 5 |
| coassemble | 0.6263 → 0.6130 | -2.1% | 1.0167 → 0.9926 | -2.4% | 36.4 → 38.8 | 5 / 5 |
| co-capped | 0.7753 → 0.7587 | -2.1% | 0.9861 → 0.9684 | -1.8% | 34.4 → 33.8 | 5 / 5 |
| long | 0.4234 → 0.4258 | +0.6% | 0.7023 → 0.7018 | -0.1% | 81.1 → 81.6 | 2 / 3 |
| perfect | 0.0667 → 0.0658 | -1.3% | 0.1242 → 0.1242 | 0.0% | 27.3 → 26.8 | 3 / 3 |
| long-quant | 0.0675 → 0.0659 | -2.3% | 0.1662 → 0.1590 | -4.3% | 13.5 → 13.6 | 5 / 5 |
| native | 0.1374 → 0.1362 | -0.9% | 0.4903 → 0.4863 | -0.8% | 39.4 → 39.3 | 5 / 4 |
| **Sum** | 4.0014 → 3.9537 | -1.2% | 6.9749 → 6.9102 | -0.9% | — | 49 / 47 |

## Controls and limits

The seven-pair recheck covered eight cases. Both coassembly cases won all
seven pairs on elapsed and CPU time, with elapsed medians down 1.6%.
Bias elapsed fell 9.7% and long-quant CPU fell 4.6%. Short and long
assembly changed direction, finishing 1.0% and 0.7% faster. Bounded
assembly took 0.4% longer. The small assembly differences remain uncertain.
Across these eight cases summed elapsed and CPU fell 1.4% and 1.2%.

Uncapped coassembly peak RSS rose 2.5 MiB in the main run but fell
1.4 MiB in the recheck. Bias RSS fell 1.4 MiB then rose 2.0 MiB.
Bounded assembly used 1.9–2.5 MiB less at the median. The largest main
median peak was for short assembly at 89.5 → 89.2 MiB.

With one thread, the six cases below saved 1.7% summed elapsed time and
1.8% CPU over five pairs. Bias saved 8.4% elapsed and coassembly saved
1.3%. The TSV lists the controls separately. These warm local runs on one
machine cannot establish performance on real libraries, cold disks, other
CPUs or larger catalogs. Elapsed times varied substantially with host load
during development. Only the final Rust revision enters these comparisons.

## Workloads and comparison

The [unchanged CLI driver](../bench/cli_performance.py) ran the
[0.12.0 synthetic workloads](cli_performance.md#workloads) on arm64 macOS
27.3.1 with rustc and Cargo 1.100.1 and Python 3.14.7. A is the supplied
0.12.0 copy identified as `6604a9171b9178c8e9cbe56e5461ae55d2f5f822`.
B includes the Rust changes for 0.12.1. Both reported 0.12.0 during timing
so the other executable could verify each coassembly checkpoint. The version
bump followed all comparisons.

Each case used one warmup per binary, then alternating AB and BA pairs
starting with AB. Times include process startup through exit. CPU is child
user plus system time. Peak RSS comes from each child's `wait4` record.
The table uses separate medians, B/A minus one, and paired wins for B.
A sum counts each workload once. The [raw TSV](evidence/cli_performance_0.12.1.tsv)
retains each series separately with chronological samples in seconds and
MiB. Fixture generation, comparisons and resumes are outside timed runs.

The driver compares exit status, diagnostics, file lists and contents
against the baseline warmup. It normalizes report times, resource counters
and derived checkpoint metadata as described in the
[comparison rules](cli_performance.md#equivalence-and-measurement).
It checks output manifests, embedded metrics and byte preservation on
cross-resume. Coassembly digests include input provenance and can differ
between fixture generations. Truncated and invalid UTF-8 FASTQ controls
must fail without disturbing prior results, then succeed on repaired input.

## What changed

* When the first library fills and settles the initial sampling round,
  coassembly reuses that estimate and the same prepared prefix. Preparation
  can only shorten reads. The base limit on the prepared prefix cannot
  stop the joint sample earlier. Partial and unsettled rounds still scan
  across libraries.
* Bias fitting accumulates each symmetric off-diagonal entry once in a
  contiguous matrix. It keeps the diagonal with the right-hand side and
  mirrors entries before elimination. Each entry receives the original
  sequence of floating-point operations. At 101 levels, one block now
  uses two vector allocations for the fit. Previously it allocated
  103 vectors per iteration. Buffers are cleared before reuse.
* Long-read gap alignment recognizes one-edit prefixes after stripping
  the exact suffix. Traceback can skip eight equal diagonals together.
  The original length and score guards still apply. Tests compare scores
  and ordered edits with full dynamic programming, including rejected traces.

A trial that batched 14 quantification seed decisions improved an isolated
scan but increased quality-aware elapsed time by 4.0% over three pairs.
It was dropped. Collecting sampled contexts in batches of 128 saved
about 0.9 ms per 8,192 reads in isolation. In a six-run comparison,
short-read peak RSS rose from 93.3 to 94.4 MiB relative to the preceding
trial build and elapsed time rose from 0.782 to 0.806 s. That experiment
was removed. Direct byte comparisons for mate overlap also lost to the
existing packed implementation. On the paired input, a standalone scan of
both gzip streams took about 69 ms to inflate 76 MB and 86 ms to read as
fragments. These diagnostics are separate from the paired CLI results.

## Reproduce offline

Start with the supplied baseline and prepared locked dependencies. Apply
only the candidate Rust diff between the two builds in the same copy.

```sh
set -eu
umask 077
work=$(mktemp -d /private/tmp/mintx-perf.XXXXXXXX)
work=$(cd "$work" && pwd -P)
test -w "$work"
test -O "$work"
export TMPDIR="$work" CARGO_TARGET_DIR="$work/target"
export XDG_CACHE_HOME="$work/cache" CLANG_MODULE_CACHE_PATH="$work/clang"
export PYTHONDONTWRITEBYTECODE=1
export PATH="$HOME/miniforge3-arm64/bin:$PATH"
cargo build --offline --locked --release
cp "$CARGO_TARGET_DIR/release/mintx" "$work/baseline"
# Apply the candidate Rust changes here, with the root version still 0.12.0.
cargo build --offline --locked --release
compare_cli() {
    python3 bench/cli_performance.py --baseline "$work/baseline" \
        --candidate "$CARGO_TARGET_DIR/release/mintx" "$@"
}
compare_cli --threads 4 --repeats 5
compare_cli --threads 1 --repeats 5 --case short --case quant --case bias \
    --case coassemble --case long --case long-quant
compare_cli --threads 4 --repeats 7 --case short --case bounded \
    --case coassemble --case co-capped --case long --case perfect \
    --case long-quant --case bias
```
