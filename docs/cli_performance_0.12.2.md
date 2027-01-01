# MinTx 0.12.2 CLI performance

Default assembly and quantification of 15 paired-read libraries took
**26.1% less elapsed time** and **26.7% less CPU time** than 0.12.1 on
an Apple M2 Max. Summing one median per library gives 85.95 → 63.50
seconds elapsed and 187.71 → 137.55 CPU seconds. Every library had a lower
median for both measures. The largest median peak RSS was almost unchanged
at 1,294.2 → 1,295.3 MiB.

Read the tables as 0.12.1 (A) → the optimized build (B). Values are
medians unless otherwise stated. Negative percentages mean lower cost.
“Faster pairs” and “Lower CPU” count the pairs in which B used less
elapsed time and CPU time, respectively. The [measurement details](#measurement-and-output-checks)
explain the sums and file checks.

## Default assembly with four threads

The inputs contained 15,761,789 read pairs and 3,102,974,863 bases.
Both builds reported 230,875 output records in total. Across 60 timed pairs
and 15 warmup pairs, all 135 output and diagnostic streams agreed after
normalizing timing and memory measurements. Counts of streams include each file
once per library. The comparisons establish agreement with the previous
release on these inputs. They do not measure biological accuracy.

| Library | Elapsed s | Change | CPU s | Change | Peak RSS MiB | Faster pairs | Lower CPU |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SRR22878494 | 2.51 → 1.85 | -26.1% | 4.99 → 4.05 | -18.9% | 257.0 → 256.0 | 4/4 | 4/4 |
| DRR016127 | 4.20 → 3.70 | -12.1% | 8.51 → 8.12 | -4.5% | 267.0 → 267.8 | 3/4 | 2/4 |
| SRR27930027 | 5.14 → 3.63 | -29.5% | 13.69 → 9.24 | -32.5% | 475.8 → 478.1 | 4/4 | 4/4 |
| SRR11541883 | 3.02 → 2.29 | -24.2% | 7.01 → 6.10 | -12.9% | 179.2 → 176.1 | 4/4 | 4/4 |
| SRR5285888 | 4.45 → 3.05 | -31.6% | 10.26 → 7.29 | -29.0% | 495.1 → 494.2 | 4/4 | 4/4 |
| SRR11214545 | 7.55 → 4.90 | -35.2% | 17.48 → 11.98 | -31.5% | 581.6 → 579.2 | 4/4 | 4/4 |
| SRR5285482 | 9.26 → 6.95 | -25.0% | 16.19 → 11.67 | -27.9% | 500.5 → 500.0 | 4/4 | 4/4 |
| SRR15294172 | 10.03 → 7.96 | -20.7% | 17.02 → 12.05 | -29.2% | 564.4 → 565.4 | 4/4 | 4/4 |
| ERR16803549 | 3.52 → 2.40 | -31.8% | 8.64 → 5.80 | -32.9% | 281.3 → 282.4 | 4/4 | 4/4 |
| ERR16804251 | 2.77 → 2.08 | -24.8% | 7.59 → 5.31 | -30.1% | 323.6 → 325.9 | 4/4 | 4/4 |
| SRR4733601 | 6.82 → 5.18 | -24.0% | 16.22 → 11.85 | -27.0% | 575.1 → 567.5 | 4/4 | 4/4 |
| SRR12141748 | 13.10 → 9.52 | -27.3% | 29.01 → 20.63 | -28.9% | 1294.2 → 1295.3 | 4/4 | 4/4 |
| SRR8270463 | 3.16 → 2.40 | -24.1% | 6.18 → 5.30 | -14.3% | 254.9 → 256.0 | 4/4 | 4/4 |
| SRR5304369 | 4.70 → 3.43 | -27.0% | 11.26 → 8.31 | -26.2% | 522.3 → 522.9 | 4/4 | 4/4 |
| SRR5262995 | 5.71 → 4.17 | -26.9% | 13.66 → 9.85 | -27.8% | 597.9 → 597.2 | 4/4 | 4/4 |
| **Sum** | 85.95 → 63.50 | -26.1% | 187.71 → 137.55 | -26.7% | — | 59/60 | 58/60 |

Across libraries the median elapsed saving ranged from 12.1% on
DRR016127 to 35.2% on SRR11214545. Peak RSS showed no consistent
reduction. Its median rose on eight libraries and fell on seven.
The largest increase was 2.3 MiB on SRR27930027 and the largest
decrease was 7.6 MiB on SRR4733601.

DRR016127 accounted for the one slower elapsed pair and both slower CPU
pairs. We repeated this library and its quality-aware quantification
on a fixed catalog. B cut elapsed time from 2.67 to 2.09 s for assembly
with quantification and from 2.47 to 1.80 s for the fixed catalog. All
14 additional pairs used less CPU time and finished sooner with B. When
we ran A against a copy of itself, the copy finished sooner in
five of ten pairs. The median paired elapsed changes were +1.6% for the
full command and −1.0% for the fixed catalog. The TSV lists the repeats
and controls separately. Neither contributes to the original totals.

### Where the time went

The [per-run report fields](evidence/cli_stages_0.12.2.tsv) separate the
assembly stages. The build stage includes reading and preparing fragments.
On the 11 libraries where MinTx enabled correction automatically, B was
faster in all 44 pairs. Complete runs saved 27.1% in elapsed and 29.2% in
CPU time across that group. The other four saved 20.6% and 11.7%. Input
sizes and composition differ between the groups.

| Stage | All libraries, s | Change | Correction on, s | Correction off, s |
| --- | ---: | ---: | ---: | ---: |
| Graph construction | 35.45 → 30.65 | -13.5% | 32.14 → 27.37 | 3.31 → 3.28 |
| Simplification | 6.00 → 4.09 | -31.7% | 5.56 → 3.76 | 0.44 → 0.34 |
| Compaction | 4.20 → 3.23 | -23.2% | 3.43 → 2.64 | 0.77 → 0.59 |
| Path inference | 10.60 → 9.44 | -10.9% | 9.52 → 8.43 | 1.08 → 1.01 |
| Assembly through selection | 57.57 → 48.63 | -15.5% | 51.64 → 43.13 | 5.93 → 5.50 |

The last row uses `total_ms`, which includes selection and stops before
publishing the assembly and running quantification. The individual stages
are rounded down to milliseconds in the report. We use a separate elapsed
timer for the complete CLI command.

## Quantification and other assembly settings

### Fixed catalogs

With A's transcripts and representative map held constant, seven
quantification workloads used **31.8% less elapsed time** (12.03 → 8.21 s)
and **20.9% less CPU time** (28.89 → 22.85 s). B was faster in 27 of 28
paired runs. On SRR27930027, quality-aware placement and trimming used
50.5 MiB less peak RSS. On DRR016127, ordinary quantification used about
2.5 MiB more. Rows ending in `.quality` use both quality-aware placement
and trimming. The `.bootstrap` run requested three replicates.

| Fixed catalog | Elapsed s | Change | CPU s | Change | Peak RSS MiB | Faster pairs | Lower CPU |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| DRR016127.quant | 1.34 → 0.87 | -34.9% | 3.17 → 2.66 | -16.0% | 98.9 → 101.4 | 4/4 | 4/4 |
| SRR27930027.quant | 1.85 → 1.19 | -35.3% | 4.77 → 3.75 | -21.3% | 163.7 → 160.4 | 4/4 | 4/4 |
| SRR5285888.quant | 1.24 → 0.81 | -34.3% | 2.58 → 2.13 | -17.5% | 65.6 → 66.3 | 4/4 | 4/4 |
| DRR016127.quality | 2.63 → 1.90 | -27.9% | 5.40 → 4.36 | -19.3% | 135.3 → 122.3 | 3/4 | 3/4 |
| SRR27930027.quality | 2.48 → 1.48 | -40.5% | 6.03 → 4.22 | -30.0% | 266.4 → 216.0 | 4/4 | 4/4 |
| SRR27930027.nobias | 1.06 → 1.01 | -5.3% | 3.74 → 3.06 | -18.2% | 153.7 → 152.2 | 4/4 | 4/4 |
| DRR016127.bootstrap | 1.43 → 0.94 | -33.9% | 3.21 → 2.66 | -16.9% | 100.1 → 101.3 | 4/4 | 4/4 |
| **Sum** | 12.03 → 8.21 | -31.8% | 28.89 → 22.85 | -20.9% | — | 27/28 | 27/28 |

### Correction, quantification and thread count

Rows ending in `.nq` disable integrated quantification. Assembly alone
took 17.2% and 20.9% less time. The `.on` and `.off` rows override
automatic correction. Each of the 16 pairs used less CPU and elapsed
time with B.

| Four threads | Elapsed s | Change | CPU s | Change | Peak RSS MiB | Faster pairs | Lower CPU |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SRR27930027.nq | 4.26 → 3.52 | -17.2% | 11.49 → 9.24 | -19.6% | 476.5 → 475.3 | 4/4 | 4/4 |
| DRR016127.on | 4.56 → 3.20 | -29.8% | 11.72 → 8.38 | -28.5% | 422.4 → 421.2 | 4/4 | 4/4 |
| SRR27930027.off | 3.74 → 3.00 | -19.8% | 9.25 → 7.90 | -14.6% | 266.6 → 267.5 | 4/4 | 4/4 |
| SRR12141748.nq | 10.83 → 8.57 | -20.9% | 24.06 → 18.70 | -22.3% | 1292.4 → 1292.6 | 4/4 | 4/4 |

With eight requested threads the graph builder can split seed resolution
and edge insertion across two workers. We repeated two cases to exercise
that path. All 16 streams also matched the four-thread results after
setting the reported thread count to four for this additional comparison.
The TSV keeps the thread count in its digests.

| Eight threads | Elapsed s | Change | CPU s | Change | Peak RSS MiB | Faster pairs | Lower CPU |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SRR27930027 | 4.21 → 2.79 | -33.8% | 15.24 → 9.88 | -35.2% | 479.7 → 479.2 | 4/4 | 4/4 |
| SRR12141748.nq | 17.45 → 12.25 | -29.8% | 32.64 → 25.02 | -23.3% | 1303.1 → 1303.6 | 3/4 | 4/4 |

## Running with less memory

We applied the same [RSS budget](v3.md#run) to both builds. The number
after the accession is the requested limit in MiB. MinTx checks current
resident memory during the run, so a short peak can exceed the request.
Rows ending in `.nq` skip quantification.

For every completed assembly, the output files matched A without a
budget on the same library. For `.nq` we compared the four files that
remain when the two quantification tables are omitted. Report fields
can reflect the budget and the chosen storage strategy.

### Assembly

This table shows the **highest** peak RSS in any timed run of each build.
The two scratch columns are medians in MiB. They show file allocation
for graph arrays and bytes written for the initial 19-mer runs. Zero
means the corresponding structures needed no temporary files. The
[other scratch fields](evidence/cli_scratch_0.12.2.tsv) cover separate
phases. We measured the complete command, including quantification
where enabled. The five cases in this table completed on both builds
in every attempt. B finished sooner and used less CPU time in all
20 timed pairs.

| Assembly | Elapsed s | Change | CPU s | Max RSS MiB | Graph MiB | 19-mer MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SRR5285888.416.nq | 56.73 → 4.73 | -91.7% | 147.26 → 8.82 | 389.6 → 350.5 | 240.9 → 200.0 | 269.2 → 134.6 |
| SRR27930027.512.nq | 7.90 → 4.43 | -44.0% | 12.91 → 7.45 | 451.4 → 409.0 | 285.3 → 176.0 | 0.0 → 0.0 |
| DRR016127.512 | 3.21 → 2.72 | -15.3% | 6.56 → 5.67 | 291.9 → 278.1 | 0.0 → 0.0 | 0.0 → 0.0 |
| SRR5285888.512 | 14.94 → 5.79 | -61.2% | 32.40 → 11.23 | 451.5 → 376.2 | 220.6 → 0.0 | 264.1 → 132.1 |
| SRR12141748.1024.nq | 121.43 → 31.65 | -73.9% | 108.89 → 39.13 | 965.6 → 898.7 | 1016.7 → 652.0 | 560.7 → 280.3 |

On SRR5285888 at 416 MiB, the initial count runs shrank from 269.2
to 134.6 MiB. The time through graph construction fell from 53.28 to
3.37 s, accounting for most of the elapsed saving. Freeing count
tables after a spill and storing shorter suffixes can let MinTx keep
the merged index in memory. This avoids repeated file lookups during
correction. SRR27930027 at 512 MiB used no count files in either
build. Its graph allocation fell from 285.3 to 176.0 MiB.

At 512 MiB with integrated quantification, SRR5285888 finished in
14.02–16.86 s with A and 5.56–6.06 s with B. All four timed runs of A
used 220.6 MiB of file-backed graph arrays. B kept these arrays in
memory. A's warmup took 51.86 s and allocated 284.1 MiB for the graph.
We excluded both warmups as in every other row. Decisions to use disk
depend on live memory usage, so the savings can change abruptly across
budgets or even between runs.

At 1 GiB on SRR12141748, the fragment-link file shrank from 640.6
to 320.3 MiB. Median path inference time fell from 78.06 to 12.39 s.
The load on the host changed markedly across these runs. The complete
commands took 72.77–226.03 s with A and 23.16–52.35 s with B. B finished
68.0–79.8% sooner and used 61.4–69.3% less CPU time in individual pairs.
Median paired elapsed changes were −74.3% in AB order and −72.4% in
BA order. The two pairs per order give little information about the
size of any order effect.

### Runs that reached the memory limit

At `SRR5285888.256.nq`, A stopped during path inference in the warmup.
After releasing unused memory, it still had 262.9 MiB resident. All
four subsequent runs of A completed, with peaks of 262.3–285.1 MiB.
B finished all five attempts with peaks of 228.2–230.0 MiB. The
difference between a failing run and a successful run with a higher
peak illustrates why the checks use current RSS.

At `SRR5285888.208.nq`, the first run of A finished with a peak of
248.8 MiB. Its next two runs stopped during path inference at 215.4
and 214.2 MiB. The fourth run finished with a peak of 253.5 MiB.
The last stopped during fragment linking at 208.6 MiB. In all, A
completed two of five attempts. B completed all five with peak RSS
between 195.58 and 198.25 MiB. Each used 200.0 MiB of graph files,
165.5 MiB of initial count runs and 20.2 MiB of fragment links.

We excluded both cases from the timing comparison. The
[individual attempts](evidence/cli_budget_attempts_0.12.2.tsv)
include warmups as trial zero. For a failure the TSV records the stage
and current RSS at the check. For a success it gives the full-command
peak and the two output digests with and without scratch size fields.
All completed runs agreed on the four output files with the uncapped
A command. They also agreed on the remaining report fields and
diagnostics within each case.

### Quantification

For `SRR27930027.136.ql`, we ran quality-aware quantification with
trimming on the fixed catalog. A stopped while computing placement
weights on all five attempts, with current RSS of 136.4–139.6 MiB.
B completed all five with peaks of 112.5–114.3 MiB. All four output
and diagnostic streams matched the uncapped `SRR27930027.quality`
run. The [attempts](evidence/cli_budget_attempts_0.12.2.tsv) use the
same trial numbers as above. Quantification has no assembly
report, so there is only one digest per successful command.

At 96 MiB we limited input to 250,000 reads (125,000 pairs) with
`--max-reads` and kept the same catalog and placement settings. Peak
RSS in this table is the median of four runs per build. We also ran
both builds on the same prefix without a memory limit. Both reproduced
the four streams from the limited runs.

| Fixed catalog | Elapsed s | Change | CPU s | Change | Peak RSS MiB | Faster pairs | Lower CPU |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SRR27930027.96.r250000.ql | 4.40 → 3.17 | -28.0% | 11.14 → 7.97 | -28.5% | 85.5 → 62.8 | 4/4 | 4/4 |

## Offline CLI benchmarks

The existing driver covers 12 synthetic workloads and compares 106
streams at one or four threads. The eight-thread rows cover 11 cases
and 81 streams. We report the exception below. The thread counts are
requests. `bounded` and `quality` always use one thread. The A/A rows
show the variation between two copies of the same 0.12.1 binary.

| Suite | Elapsed s | Change | CPU s | Change | Faster pairs | Lower CPU |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| macOS, four threads | 5.001 → 4.033 | -19.4% | 8.532 → 6.577 | -22.9% | 83/84 | 83/84 |
| macOS, one thread | 7.889 → 6.094 | -22.8% | 7.270 → 5.649 | -22.3% | 81/84 | 83/84 |
| macOS, eight threads (11 cases) | 3.002 → 2.329 | -22.4% | 6.380 → 4.753 | -25.5% | 77/77 | 77/77 |
| macOS A/A, four threads | 4.219 → 4.150 | -1.6% | 7.404 → 7.332 | -1.0% | 31/60 | 33/60 |
| macOS A/A, one thread | 7.114 → 7.120 | +0.1% | 6.981 → 6.983 | +0.0% | 24/60 | 25/60 |
| macOS A/A, eight threads (11 cases) | 3.059 → 3.034 | -0.8% | 6.539 → 6.489 | -0.8% | 32/55 | 30/55 |
| Linux VM, four threads | 4.115 → 3.161 | -23.2% | 7.759 → 5.549 | -28.5% | 59/60 | 60/60 |

### Four threads on macOS

Elapsed and CPU time fell for all 12 workloads at the median. On noisy
long reads, assembly took 0.43 → 0.20 s and used 39.8% less CPU time.
Native protein search used about half as much CPU time and 10.4 MiB
less peak RSS. The small `quant` case used 1.7 MiB more peak RSS.

| Four threads | Elapsed s | Change | CPU s | Change | Peak RSS MiB | Faster pairs | Lower CPU |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| short | 1.132 → 0.887 | -21.7% | 2.235 → 1.623 | -27.3% | 91.4 → 92.9 | 6/7 | 6/7 |
| uncorrected | 0.747 → 0.641 | -14.2% | 1.540 → 1.238 | -19.7% | 88.4 → 88.0 | 7/7 | 7/7 |
| bounded | 0.324 → 0.245 | -24.5% | 0.320 → 0.241 | -24.7% | 39.5 → 40.9 | 7/7 | 7/7 |
| quant | 0.143 → 0.136 | -5.0% | 0.340 → 0.280 | -17.8% | 33.4 → 35.1 | 7/7 | 7/7 |
| bias | 0.082 → 0.074 | -10.3% | 0.136 → 0.123 | -9.2% | 29.7 → 29.3 | 7/7 | 7/7 |
| quality | 0.447 → 0.337 | -24.5% | 0.441 → 0.334 | -24.1% | 23.6 → 23.8 | 7/7 | 7/7 |
| coassemble | 0.634 → 0.598 | -5.6% | 1.022 → 0.947 | -7.3% | 38.4 → 37.4 | 7/7 | 7/7 |
| co-capped | 0.785 → 0.734 | -6.5% | 0.999 → 0.905 | -9.4% | 35.5 → 33.7 | 7/7 | 7/7 |
| long | 0.430 → 0.204 | -52.4% | 0.712 → 0.428 | -39.8% | 81.0 → 78.7 | 7/7 | 7/7 |
| perfect | 0.067 → 0.052 | -21.9% | 0.123 → 0.105 | -14.6% | 27.6 → 27.3 | 7/7 | 7/7 |
| long-quant | 0.069 → 0.048 | -29.8% | 0.164 → 0.103 | -37.3% | 14.6 → 14.3 | 7/7 | 7/7 |
| native | 0.140 → 0.076 | -45.7% | 0.501 → 0.249 | -50.3% | 39.7 → 29.3 | 7/7 | 7/7 |
| **Sum** | 5.001 → 4.033 | -19.4% | 8.532 → 6.577 | -22.9% | — | 83/84 | 83/84 |

In the one-thread run the largest median peak RSS increases were
2.9 MiB for `coassemble` and 2.4 MiB for `bounded`. For `coassemble`,
the two elapsed medians differed by only 2.4%.

### Four threads on Linux

The Linux suite also completed with all 106 streams matching within
each case. CPU time fell in all 60 pairs and elapsed time fell in 59.
Across macOS and Linux, 56 streams for ten cases also had identical
digests. We omit the two coassembly commands from this extra comparison
because the input paths in their checkpoints change between runs.

The Linux driver returned a peak of exactly 36.109375 MiB for every
timed process in nine of the 12 workloads. A separate `wait4` check
on `/bin/true` in the same container image showed a higher peak after
a temporary allocation in the Python parent. Treat those repeated
values as a measurement floor. They cannot establish equal memory use.

We repeated the five-pair suite with a small launcher for each binary.
The [Linux child peaks](evidence/cli_linux_rss_0.12.2.tsv) give the
individual measurements in KiB and the medians in MiB. Both executable
hashes matched the first run. The driver performed the same output and
resume checks. Only the first run contributes to the timing table.

The isolated median peaks fell in three cases and rose in nine.
The largest drops were 5.1 MiB for noisy long reads and 4.9 MiB for
native search. The largest increase was 2.8 MiB for `bias`. In
`long-quant`, which hit the measurement floor in every original run,
the new measurement gave 12.6 → 13.0 MiB.

To repeat the peak check on Linux, supply two launchers to the CLI
driver. Each launcher calls `fork`, then the child uses `execv` on the
corresponding absolute MinTx path with the driver's arguments and
inherited file descriptors. In the parent, collect `ru_maxrss` with
`wait4`, log the value and binary name outside the workspace and
return the child's exit code. Keep only the timed commands, excluding
negative controls, warmups and `--resume` calls.

The first six launches check errors and recovery, three per build.
Then take the cases in the order printed by the driver. Each has one
AB warmup followed by AB, BA, AB, BA and AB. For the two coassembly
cases, skip the extra invocation of the other build immediately after
each command. The child peaks follow the same trial order as the time
vectors in the main TSV, from a separate set of runs.

### Other input sizes and formats

* With plain FASTQ as input to both builds, B cut elapsed time by
  25.3% for assembly and 15.8% for quantification at four threads.
  The single-thread quality-aware case took 36.4% less time.
  All 15 streams also matched the equivalent gzip cases. For gzip input
  with quantification disabled, assembly took 27.5% less time with
  automatic correction and 14.2% less with correction off.
* On a larger synthetic panel of 512 loci, long-read assembly took
  2.79 → 1.25 s and used 14.8 MiB less peak RSS. Long-read quantification
  took 0.347 → 0.238 s and used 1.8 MiB more peak RSS. All six pairs for
  each command were faster and used less CPU time with B.
* For hybrid assembly with short and long reads, the four cases used
  20.3% less elapsed and 22.8% less CPU time in total. All 28 pairs
  improved on both measures. Mapping alone on the smaller panel used
  1.5 MiB more peak RSS.
* With 120,000 single-end sequences cut from SRR27930027 and correction
  forced on, the elapsed reductions were 8.6%, 25.4% and 30.6% at 26,
  45 and 56 bases. The shortest case used 1.3 MiB more peak RSS.

### Why one eight-thread case is separate

The first attempt with eight threads and five timed pairs stopped in
`co-capped` at 96 MiB. The driver detected a changed assembly report.
We kept its seven complete workloads as `cli8partial` in the TSV. They
do not enter any sum in the tables.

For `quant`, the first series showed 3.5% more elapsed time and 14.4%
less CPU time. In the seven-pair repeat those changes were −4.7% and
−16.8% respectively. CPU time fell in all 12 pairs. The change in
elapsed time is less certain.

The [memory planner](../crates/mintx-v3/src/memory.rs) uses live RSS
to size each batch. In a separate check of the same 96 MiB command,
nine runs of A alone produced six batch sizes. The other value that
varied was the number of bytes used for fragment storage. Both values
appear in the assembly report and in two JSON files.

| Batch fragments | Fragment scratch, bytes | Runs of A | Runs of B |
| ---: | ---: | ---: | ---: |
| 684 | 2,644,830 | 1 | 4 |
| 685 | 2,645,850 | 1 | 2 |
| 686 | 2,646,870 | 2 | 3 |
| 687 | 2,647,975 | 1 | 0 |
| 688 | 2,649,020 | 2 | 0 |
| 689 | 2,631,910 | 2 | 0 |

We checked all 18 catalogs including their internal checksums. After
the driver's normal handling of timings, RSS and checkpoint metadata,
the other 22 streams matched. The only differences in the three reports
were `input_batch_fragments` and `fragment_scratch_bytes`. Resuming
each completed catalog with the other build preserved all catalog files.
We omit this condition from performance comparisons.

## What changed

* The reader validates plain FASTQ records in larger blocks. Correction
  and graph construction can scan packed reads directly. When a corrected
  assembly can [reuse its gzip reads](quantification.md#reusing-reads),
  it checks the compressed bytes again before using the original fragments
  for quantification. This can retain up to 128 MiB longer. A memory budget
  disables this reuse.
* The graph builder looks up seeds in groups and checks full keys on
  collisions. It still assigns IDs in input order. Simplification can reject
  a weak branch sooner. Workers inspect branches in parallel. If an
  earlier removal touched the same vertices, MinTx rechecks the branch
  before committing the change. Compaction looks up the next edges
  while decoding a segment.
* With [a memory budget](v3.md#run), MinTx sorts smaller records,
  merges adjacent runs and can keep a reduced index in memory after removing
  duplicates. It can release pages of a mapped graph without evicting
  unchanged file data from the OS cache. More frequent releases on tight
  budgets and smaller file growth steps trade extra mappings for less
  resident or temporary storage.
* [Short-read quantification](quantification.md) skips redundant anchor
  lookups, packs placement evidence and reuses weights between fits.
  Targets of the same length can share the sampling schedule while keeping
  each target's original accumulation order.
* Long-read assembly and quantification reuse seed and alignment buffers.
  Independent drafts can finish polishing in parallel. Each worker uses
  a 2 MiB table plus a clearing log. With a memory budget this step uses
  one worker. The dense sketch change alone
  saved 23% in isolated trials on simulated noisy reads. On fully periodic
  sequences or runs of one base it took 5–7% longer. These 13-run
  single-worker comparisons isolate commit `884c1049` against `4c287e1f`.
* Native protein alignment scores adjacent columns together. On Arm64
  with NEON, narrow scores are used within their exact range. A byte
  score above that range triggers a wider retry. The tests check both
  score and traceback, including ties.

## Environment and limits

The host was a 12-core Apple M2 Max with 64 GiB of RAM, arm64 macOS
27.3.1, Rust and Cargo 1.100.1 and Python 3.14.7. The additional Linux
comparison used an arm64 Debian Bookworm container on the same machine
with a four-CPU quota, 5 GiB memory limit, Rust 1.100.1 and Python
3.11.18. The builds used the release profile and locked dependencies.
The macOS drivers ran at `nice -n 14`, the Linux driver at `nice -n 12`.
The timed macOS executable grew from 7.29 to 7.57 MiB (+3.8%).

These are warm runs on a shared machine. Background work varied during
the tests. Pairing helps account for changing load, but even CPU time
depends on where the OS schedules the threads. Compare builds within a
row. Results from separate thread settings or systems cannot establish
thread scaling or predict cold-storage performance. The two Arm64 systems
do not measure performance on x86.

## How to repeat the comparison

Use release builds of `b0eb1e8b600128c9598a9664078889cda39ebbe8` (A)
and `613ca22a6ce269f66a29b847c3ab8572aa5ee84b` (B). Both print
`mintx 0.12.1`. This keeps the version in the coassembly checkpoints
constant. After timing we updated the version and documentation, added
test coverage and guarded a scratch allocation on systems without Unix
mappings. That condition is constant on both timed systems. The
[CLI driver](../bench/cli_performance.py) and its
[fixtures](../bench/cli_performance_fixtures.py) are identical at A and B.

From the repository root with the locked dependencies in the Cargo cache,
run the following in a POSIX shell. Use temporary storage outside the checkout.

```sh
set -eu
work=$(mktemp -d)
work=$(cd "$work" && pwd -P)
build_mintx_revision() {
    mkdir "$work/$1"
    git archive -o "$work/$1.tar" "$2"
    tar -C "$work/$1" -xf "$work/$1.tar"
    (cd "$work/$1" && CARGO_TARGET_DIR="$work/target-$1" cargo build --locked --offline --release)
}
build_mintx_revision A b0eb1e8b600128c9598a9664078889cda39ebbe8
build_mintx_revision B 613ca22a6ce269f66a29b847c3ab8572aa5ee84b
A="$work/target-A/release/mintx"
B="$work/target-B/release/mintx"
compare_mintx() {
    nice -n 14 python3 -B "$work/B/bench/cli_performance.py" \
        --baseline "$A" --candidate "$B" "$@"
}
for t in 4 1
do
    compare_mintx --threads "$t" --repeats 7 >"$work/cli$t.tsv"
done
compare_mintx --threads 8 --repeats 7 \
    --case short --case uncorrected --case bounded --case quant \
    --case bias --case quality --case coassemble --case long \
    --case perfect --case long-quant --case native >"$work/cli8.tsv"
```

The macOS A/A controls used a byte-for-byte copy of A for B and five
pairs at each of the three thread settings with the same case lists.
The Linux run used five pairs at four threads. Each invocation generates
its own fixtures. See the [workload definitions](cli_performance.md#workloads)
for the 12 cases. To investigate the 96 MiB exception separately, request
`--threads 8 --case co-capped --repeats 5`. The strict check may stop
as soon as two runs choose different batch sizes.

### Real reads

Use the two gzip files from each entry in
[`libraries()`](../bench/orf_default_comparison.py). The
[older input hashes](evidence/perf_cli_2026-12-30.tsv) include the
corresponding Salmon file. We rechecked all three files together before
timing. The new `inputs_sha256` covers the two compressed mates alone,
concatenated in argument order. Only the reads go to MinTx.

For each run create an empty output directory with a `scratch` subdirectory.
Set `TMPDIR` to the absolute path of that subdirectory. Use absolute paths
for the executable, mates and fixed catalog. Run **one** command in each
directory. Use four timed pairs at `t=4` except for `split`, which uses
four pairs at `t=8`, and the four-thread `repeat` and `stability` rows
with seven A/B and five A/A pairs respectively.

```sh
"$bin" assemble -1 "$R1" -2 "$R2" -t "$t" --scratch-dir scratch -o result.fa
"$bin" quant -1 "$R1" -2 "$R2" -t "$t" --scratch-dir scratch \
    --transcripts "$catalog/result.fa" \
    --representative-map "$catalog/result.representative-map.tsv" \
    --representative-quant groups.tsv -o q.tsv
```

* `default` runs the first command. `options` and `split` use the same
  command with `.nq` for `--no-quant`, `.on` for `--correction on` or
  `.off` for `--correction off`. In `budget`, the number after the accession
  sets `--max-memory` in MiB.
* `quant` and `quant-budget` run the second command on A's default assembly
  of the same library. We checked both catalog files against the new A
  warmup. Their concatenated SHA-256, FASTA first, is `catalog_sha256`.
  `.quant` uses the command as shown. `.quality` and `.ql` add
  `--quality-aware --trim-quality`, `.nobias` adds `--no-bias`, and
  `.bootstrap` adds `--bootstraps 3 --bootstrap-out bootstrap.tsv`.
  The number in `quant-budget` sets `--max-memory` in MiB and
  `.r250000` adds `--max-reads 250000`.
* `trim` uses a FASTA made from the first 60,000 SRR27930027 pairs.
  Alternate the left and right sequences, retaining the first 26, 45 or
  56 bases of each. Use names `s0` through `s119999`, one sequence per
  line and LF line endings. Here `inputs_sha256` hashes this FASTA.
  Run `assemble -1 reads.fa -t 1 --correction on --no-quant --scratch-dir scratch -k 17 --min-len 50 -o result.fa`.

### Additional synthetic cases

The extra FASTQ and hybrid tests used seven timed pairs each, as did the
three `trim` cases. The two larger long-read tests used six each. For
the 96-locus inputs, the driver uses seed 918. To create the input files
without timing, run these commands from the repository root.

```sh
PYTHONPATH=bench python3 -B - "$work/inputs" <<'PYTHON'
from pathlib import Path
from sys import argv
from cli_performance_fixtures import generate

root = Path(argv[1]).resolve()
root.mkdir()
generate(root)
PYTHON
for m in 1 2
do
    gzip -dc "$work/inputs/$m.fq.gz" >"$work/inputs/$m.fq"
done
mkdir "$work/large"
python3 -B bench/long_read_panel.py "$work/large/panel" --loci 512 --seed 918
```

* `extra4` and `extra1` use the driver's `short`, `quant` and `quality`
  commands with decompressed mates for `fq`, `qfq` and `qqfq` respectively.
  `noquant` adds `--no-quant` to `short` with the original gzip files.
  `noquant-off` and `correction` also set `--correction off` and
  `--correction on` respectively.
* `large` runs the standard `long` and `long-quant` commands on the
  512-locus panel.
* `hybrid` uses the 96-locus panel or, with `.large`, that same 512-locus
  panel. Run the following in a sibling of `panel`. For `.map`, replace
  the final two output options with `--long-map-only`.

```sh
"$bin" assemble -1 ../panel/short.fa --long ../panel/noisy.fa \
    --long-platform ont-cdna --no-default-outputs -o result.fa \
    --report result.report.tsv --long-evidence support.tsv -t 4 \
    --long-resolved resolved.fa --long-combined combined.fa
```

## Measurement and output checks

Each workload starts with one untimed run per build, then paired runs
in alternating AB and BA order, beginning with AB. Times cover process
launch through exit. CPU time is child user plus system time. Peak resident
memory is the child's `wait4` peak in MiB. File generation, validation
and cross-resume checks are outside the measured interval.

The main TSV has 147 rows with 628 timed A/B pairs and 185 A/A control
pairs. These counts include repeats and the seven finished cases of
the first eight-thread series. The 30 individual attempts in the
three incomplete memory-limited series and the Linux memory-only
repeat are separate.

The tables show separate medians for each build and `100 × (B/A − 1)`.
A sum counts each case once. A win means B took less time in that pair.
The [measurements](evidence/cli_performance_0.12.2.tsv) preserve the
chronological runs per build. Columns ending in `_paired_pct` give the
median of the individual paired changes. These can differ from the
changes in the tables. The `streams` column counts each file and both
standard streams once per row. Synthetic rows use the generator settings
above in place of input digests. The [assembly stage table](evidence/cli_stages_0.12.2.tsv)
uses the same run order and records whole milliseconds.

The [CLI comparison rules](cli_performance.md#equivalence-and-measurement)
cover the timing and RSS fields, checkpoint metadata and output hashes.
We checked file names, bytes, ordering and diagnostics against A's warmup.
The driver also tests invalid FASTQ input and a successful retry. Resuming
coassembly with the other build must preserve all catalog bytes. A new
fixture directory changes input provenance in coassembly digests. These
cross-resume checks use A and B with the same version. A released 0.12.2
binary rejects a 0.12.1 coassembly checkpoint because the
[recorded version](../src/workflow/coassemble.rs) is part of the plan.
Use the original version to resume a saved run.

In the real `budget` assemblies, scratch file sizes can change as well.
We checked that any remaining difference was confined to numeric
`*_scratch_bytes` values in the report. For these rows only, `sha256` in
the main TSV omits the scratch rows. The [scratch measurements](evidence/cli_scratch_0.12.2.tsv)
give the byte counts and the digest with those rows retained for every
timed run. These counters describe different structures and phases.
Their sum does not measure peak disk use.
