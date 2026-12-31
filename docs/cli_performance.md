# MinTx 0.12.0 offline CLI comparison

Across twelve synthetic workloads the sum of median elapsed times fell
**11.0%**, from 4.659 to 4.144 s. The sum of median CPU times fell
**13.6%**, from 8.349 to 7.210 s. Default paired assembly took 7.0% less
wall time and 11.9% less CPU. Noisy long-read assembly had the largest
wall-time reduction at 26.5%. All 106 streams, counted once per workload,
matched under the comparison rules below.

A is the supplied 0.12.0 source identified as
`2e78abc54926e228db3c8ea4ea78d5ba700f448d`.
B is the same copy with the changes described here. The run used an Apple
M2 Max (12 logical CPUs, 64 GiB), arm64 macOS 27.3.1, Rust and Cargo 1.100.1,
and Python 3.14.7. Both binaries used the locked release profile. The
[measurements and checksums](evidence/cli_performance.tsv) cover five
alternating pairs per workload on a warm filesystem. The thread budget was
four except for **bounded** and **quality**, which used one. Each win counts
one pair in which B took less time than A. Negative changes mean lower cost.

| Workload | Wall s A → B | Change | CPU s A → B | Change | Peak MiB A → B | Wall / CPU wins |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| short | 0.5669 → 0.5272 | -7.0% | 1.5917 → 1.4026 | -11.9% | 91.4 → 89.8 | 5 / 5 |
| uncorrected | 0.5071 → 0.4589 | -9.5% | 1.2004 → 0.9945 | -17.2% | 87.9 → 86.7 | 5 / 5 |
| bounded | 0.3679 → 0.3335 | -9.3% | 0.3638 → 0.3294 | -9.4% | 42.4 → 38.2 | 5 / 5 |
| quant | 0.1689 → 0.1477 | -12.5% | 0.4380 → 0.3547 | -19.0% | 36.3 → 34.3 | 5 / 5 |
| bias | 0.1230 → 0.0914 | -25.7% | 0.1513 → 0.1518 | +0.4% | 28.7 → 30.5 | 5 / 1 |
| quality | 0.5153 → 0.4290 | -16.7% | 0.5115 → 0.4257 | -16.8% | 24.0 → 23.9 | 5 / 5 |
| coassemble | 0.6983 → 0.6549 | -6.2% | 1.0723 → 1.0434 | -2.7% | 36.9 → 38.6 | 5 / 5 |
| co-capped | 0.8156 → 0.7955 | -2.5% | 1.0493 → 1.0033 | -4.4% | 35.3 → 33.5 | 5 / 5 |
| long | 0.5801 → 0.4265 | -26.5% | 1.0334 → 0.7064 | -31.6% | 81.4 → 81.3 | 5 / 5 |
| perfect | 0.0702 → 0.0687 | -2.2% | 0.1327 → 0.1276 | -3.8% | 26.9 → 27.2 | 4 / 5 |
| long-quant | 0.0836 → 0.0699 | -16.4% | 0.2232 → 0.1693 | -24.2% | 14.0 → 15.6 | 5 / 5 |
| native | 0.1619 → 0.1410 | -12.9% | 0.5815 → 0.5017 | -13.7% | 39.5 → 39.2 | 5 / 5 |
| **Sum** | 4.6586 → 4.1443 | -11.0% | 8.3491 → 7.2103 | -13.6% | — | 59 / 56 |

## Limits and tradeoffs

The gains depend on read type and thread budget. These warm runs on one
Mac do not establish throughput on real libraries, cold storage, larger
catalogs, other CPUs or archive downloads. Coassembly still spends time
in gzip decoding and replay hashing. The sum gives each case one run,
so it depends on the mix of controls and workloads.

**Bias** saved 25.7% wall time while using 0.4% more CPU and 1.8 MiB more
peak memory at the median. In a seven-pair repeat, wall time fell 25.7%,
CPU fell 0.5% and peak memory rose 0.7 MiB. The CPU difference is too
small and inconsistent to call a saving. Uncapped **coassemble** also used
more memory in both runs (+1.8 and +1.5 MiB). The **long-quant** increase
of 1.5 MiB did not repeat (13.9 → 13.5 MiB). The highest median peak
in the twelve-case run was for **short** at 91.4 → 89.8 MiB. In an earlier
run it was 91.6 → 92.5 MiB.

The error-free control warrants caution. On the original 2,304 error-free
reads, the overlap and alignment changes raised median wall time from
21.8 to 23.0 ms over three pairs. Adding the syncmer change gave 23.2 →
22.6 ms. The table uses a longer control to reduce startup noise. The
seven-pair repeat lowered median wall time for **perfect** by only 1.0%.
Its small improvement is less certain than the gain on noisy reads.

The extra series in the TSV are excluded from the twelve-case sum. The
earlier run without **co-capped** lowered the eleven-case sums by 12.8%
for wall time and 14.8% for CPU. At one thread, **short**, **quant**,
**bias**, **coassemble** and **perfect** saved 12.2%, 21.3%, 4.9%, 5.3%
and 6.3% wall time respectively. The CPU reductions were 12.2%, 21.4%,
4.9%, 5.2% and 6.4%. The median **bias** memory gap shrank to 0.05 MiB.
Single-thread coassembly peak RSS increased by 2.5 MiB in three pairs.
A five-pair repeat gave 32.3 → 32.8 MiB with overlapping ranges of
30.8–33.7 and 30.2–33.9 MiB.

## Workloads

All data are artificial. The [fixture generator](../bench/cli_performance_fixtures.py)
uses the existing [long panel](../bench/long_read_panel.py) and
[coassembly panel](../bench/coassemble_performance.py). The timed steps use the
same files for both binaries, including a fixed catalog independent of either
assembly. The [driver](../bench/cli_performance.py) lists the exact arguments.

* **short** uses 120,000 inward-facing gzip FASTQ pairs of length 150 from
  480 loci and 640 targets, with variable depth, insert sizes from 217 to 430,
  splice variants, substitutions, ambiguous calls and low quality scores
  (seed 12045). The default pipeline selected noisy mate overlap and automatic
  correction, changed 137,902 bases, and produced 652 transcripts and 480
  representatives. Timing includes both quantification tables and all sidecars.
  **uncorrected** switches correction off on the same input. **bounded** uses
  one thread, the first 40,000 pairs, 256 MiB and disk fragment storage.
* **quant** uses those gzip pairs with the fixed catalog. **quality** adds
  quality-aware placement and trimming with one thread. **bias** uses 90,000
  uncompressed single-end records with CASAVA labels and enriched G starts
  (seed 52). It requires the first-end bias factor to activate. This tests
  non-neutral fitting as well as the neutral factors in the paired panel.
* **coassemble** runs a fresh workflow with per-library quantification on
  three libraries of two runs each, 24,000 fragments per run, 240,000 reads
  total (seed 3702). These include single-end, split and interleaved gzip
  files, different orientations and trimming policies. Each completed catalog
  is also resumed by the other binary outside timing. **co-capped** uses
  the same plan and reads with a 96 MiB memory limit.
* **long** assembles 2,304 noisy direct RNA inserts from 96 loci (seed 918),
  including polishing. **perfect** uses four copies of the error-free panel
  with distinct IDs and the PacBio preset. **long-quant** maps the 2,304 noisy
  cDNA reads to 384 fixed references with support, representative, map and
  group outputs. These error profiles exercise code paths without modeling a
  particular instrument.
* **native** translates the 640 targets and searches a local artificial protein
  FASTA with 480 full proteins and 146 short copies. Half of the full proteins
  have periodic substitutions. The copies exercise repeated seeds and score
  ties. No database downloads or external aligners are used.

## What changed

Separate 1 ms macOS `sample` runs of the baseline guided the work. Counts
below are samples at the top of the stack in individual runs. They include
inlined code and cover only the portion after attachment. The paired CLI
timings measure the combined effect of the changes.

* At four threads, short assembly had 245 samples in correction proposals,
  111 in overlap alignment, 99 in graph preparation and 93 in quantification
  seed selection. At one thread, fixed-catalog quantification had 68 in
  alignment and 59 in anchor collection. Overlap screening now counts the
  first 32 bases together when the maximum error allowance reaches seven.
  It handles short ends separately and preserves offset order, exact budgets
  and ambiguity scoring. Correction probes two neighboring slots together
  and rechecks only windows intersecting the edited interval. All proposal
  boundaries are still considered.
* Graph and long-read scans collect the winners of eight adjacent syncmer
  tests in a bit mask and emit them in position order. The original direct
  path handles dense ties. Without it, time per 150-base homopolymer (31/23)
  rose from 380 to 507 ns. Restoring it gave 344 → 363 ns on homopolymers
  and 641 → 448 ns on varied reads. These are scanner-only diagnostics
  with an ordered digest callback.
  Quantification retains its existing 25/11 scan.
* Multiple passes through the gzip inputs showed time in inflation, header
  splitting and UTF-8 validation. The shared FASTQ parser now tests the last
  sequence length, checks delimiters and printable bytes, and keeps the
  original parser for other layouts. Removing the separate first-token check
  slowed long CASAVA headers in a reader-only trial, so it stays in place.
* Coassembly showed 93 samples in graph preparation and 67 in bias training
  at four threads. During training the first iteration has exactly zero log
  contrasts. Large uncapped fits can train the two pilots independently,
  then score independent targets with at most four workers within the thread
  budget. Reductions keep their original order. Small or capped fits stay
  serial, as does target scoring above 4,096 target groups. The parallel
  path uses extra temporary storage for a second pilot and per-target results.
* In long assembly, gap alignment accounted for 344 samples at four threads.
  The new bit-vector edit matrix processes strips of 64 columns. It keeps
  tied moves for the original diagonal, deletion and insertion traceback,
  including the partial edits of a failed trace. Length limits and score
  thresholds still use the full gap. The trace for a 384-base square
  falls from 296,450 to 73,728 bytes before allocation rounding. The new
  recurrence can do more work on early score failures. Two polishing experiments
  (inline postings and generation tags) changed median runtime by less than
  1% in five-pair follow-ups and were dropped.
* In a preliminary native run with 480 proteins, 54 samples were in memory
  clearing and 340 in the search worker. Search now reuses rescue buffers
  across words, bypasses empty posting lists and reserves a bounded initial
  capacity for the repeat map. Every live rescue lane is overwritten before
  use. Posting order and the isolated-seed thresholds stay unchanged.

## Equivalence and measurement

Each workload starts with one warmup per binary. The baseline warmup serves
as the reference for every later run. Five timed pairs alternate AB, BA, AB,
BA, AB. A fresh working directory is created at the same path each time.
Wall time spans process launch through exit. CPU is user plus system time
from each child's `wait4`, and peak RSS is `ru_maxrss` converted to MiB from
bytes on macOS or KiB on Linux. Fixture creation, comparison and resume
verification are outside timing. The evidence TSV adds a series name to
each row. Its vectors give each binary's samples in chronological order,
excluding warmups. Table changes use the ratio of separate medians. Totals
sum one median per case for each binary.

The driver checks exit status, stdout, stderr, the complete file list and
actual file contents. It compares bytes including row order, line endings,
floating-point text and secondary outputs. Report normalization replaces
only numeric values of `build_ms`, `simplify_ms`, `compact_ms`, `inference_ms`,
`total_ms`, `assembly_peak_rss_bytes` and `peak_rss_bytes` where present.
JSON comparison ignores object key order. In the coassembly summary and
checkpoints it excludes the five report times, the capped assembly peak,
stage and summary times and peaks, the report's derived size and hash, and
the dependent checkpoint hashes.
The driver checks that both embedded assembly reports agree with the TSV
on each variable metric. It validates output manifests against actual files.
Resuming with the other binary verifies the checkpoint chain and must leave
all catalog bytes unchanged.
A separate untimed test checks truncation and invalid UTF-8 after 12,000
records, requires exit 1 and unchanged input and prior output, then compares
the successful retry after repair.

The TSV digest is SHA-256 over sorted relative stream names, each followed by
a zero byte and the binary SHA-256 of its comparison contents. JSON uses
sorted-key Python serialization. Coassembly retains the actual input paths,
timestamps and file identities in provenance, so its digest is specific to
one fixture creation. Those fields must match across builds within that run.
The assembly digest also retains the thread count. For **short** and
**perfect**, only the `threads` row differed across the one- and four-thread
controls after timing normalization.

## Reproduce offline

Use a disposable 0.12.0 copy at the baseline revision with the locked Rust
dependencies already available. Use Python 3.9+ on macOS or Linux and an
OS temporary directory outside the copy. Run both builds in the same copy.
Set `TMPDIR` to a suitable OS location before starting if needed.

```sh
set -eu
work=$(mktemp -d)
work=$(cd "$work" && pwd -P)
test -w "$work"
export TMPDIR="$work" CARGO_TARGET_DIR="$work/target"
export XDG_CACHE_HOME="$work/cache" CLANG_MODULE_CACHE_PATH="$work/clang"
export PYTHONDONTWRITEBYTECODE=1
cargo build --locked --offline --release
cp "$CARGO_TARGET_DIR/release/mintx" "$work/baseline"
# Apply the candidate source and benchmark changes here.
cargo build --locked --offline --release
python3 -B bench/cli_performance.py --baseline "$work/baseline" \
  --candidate "$CARGO_TARGET_DIR/release/mintx" --threads 4 --repeats 5
```

The driver removes its temporary input and output trees. After collecting
results, discard the private build directory and saved executable.

The command above reproduces the `final` series. To reproduce the controls,
keep the two binary paths and use these arguments. Each case uses the same
warmup and alternating order. The first three controls preceded the addition of
the 96 MiB case and the extra consistency check for embedded report metrics.

| Series | Threads | Pairs | Cases (one `--case NAME` per entry) |
| --- | ---: | ---: | --- |
| initial | 4 | 5 | All except co-capped |
| single | 1 | 3 | short, quant, bias, coassemble, perfect |
| rss-repeat | 1 | 5 | coassemble |
| recheck | 4 | 7 | bias, coassemble, perfect, long-quant |
