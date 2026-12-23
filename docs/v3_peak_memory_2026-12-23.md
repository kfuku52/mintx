# MinTx v3 paired assembly peak memory, 2026-12-23

Peak RSS fell in **66 of 68 pairs and all 15 library medians**. On SRR4733601 the maximum fell from **1,061.9 to 604.7 MiB**. The [historical 1,311.94 MiB event](v3_performance_2026-12-23.md) still has no trace. We observed substantial late spikes and directly measured retained pages, but cannot identify that run's cause.

Both releases matched the [frozen full FASTAs](evidence/v3_orf_default_comparison.tsv) and deterministic reports throughout the panel. Summed library medians fell 63.960 → 62.127 s wall (−2.9%) and 161.116 → 155.085 s CPU (−3.7%). The median library-level change in peak RSS was −10.3%.

## Uninstrumented releases

[All measured pairs](evidence/v3_peak_memory_2026-12-23.tsv) are included. Values run from d81b55fd to final. Times are medians. RSS is the process maximum. “Lower” counts pairs with lower final RSS.

| Library | Pairs | Median MiB | Max MiB | Lower | Wall s | CPU s |
|---|---:|---:|---:|---:|---:|---:|
| SRR22878494 | 3 | 349.4 → 314.2 | 352.0 → 336.6 | 3/3 | 1.255 → 1.304 | 3.022 → 3.021 |
| DRR016127 | 7 | 368.1 → 337.2 | 376.2 → 362.3 | 7/7 | 1.612 → 1.599 | 3.973 → 3.951 |
| SRR27930027 | 3 | 560.9 → 477.7 | 562.5 → 479.1 | 3/3 | 4.766 → 4.433 | 13.776 → 12.920 |
| SRR11541883 | 4 | 312.3 → 288.5 | 334.4 → 303.6 | 2/4 | 1.617 → 1.659 | 3.890 → 3.947 |
| SRR5285888 | 1 | 616.0 → 515.8 | 616.0 → 515.8 | 1/1 | 3.767 → 3.629 | 9.483 → 9.022 |
| SRR11214545 | 5 | 675.0 → 587.8 | 688.4 → 591.9 | 5/5 | 4.545 → 4.411 | 13.624 → 13.062 |
| SRR5285482 | 5 | 552.5 → 513.0 | 604.5 → 515.2 | 5/5 | 3.954 → 3.929 | 10.584 → 10.300 |
| SRR15294172 | 3 | 637.3 → 580.2 | 648.9 → 581.0 | 3/3 | 4.646 → 4.603 | 13.051 → 12.672 |
| ERR16803549 | 1 | 301.4 → 276.1 | 301.4 → 276.1 | 1/1 | 2.706 → 2.546 | 7.558 → 7.188 |
| ERR16804251 | 1 | 381.9 → 330.0 | 381.9 → 330.0 | 1/1 | 2.902 → 2.792 | 8.539 → 8.222 |
| SRR4733601 | 15 | 637.3 → 571.8 | 1061.9 → 604.7 | 15/15 | 6.981 → 6.678 | 17.161 → 16.352 |
| SRR12141748 | 9 | 1576.4 → 1313.9 | 1649.7 → 1321.0 | 9/9 | 14.473 → 13.958 | 29.614 → 28.425 |
| SRR8270463 | 1 | 329.3 → 327.8 | 329.3 → 327.8 | 1/1 | 1.546 → 1.552 | 3.535 → 3.627 |
| SRR5304369 | 9 | 626.4 → 540.9 | 657.0 → 548.4 | 9/9 | 4.074 → 3.932 | 10.530 → 9.967 |
| SRR5262995 | 1 | 709.5 → 628.9 | 709.5 → 628.9 | 1/1 | 5.116 → 5.102 | 12.777 → 12.410 |

* **SRR4733601** median −10.3%, nearest-rank p90 949.3 → 591.1 MiB. Peaks ≥700 MiB occurred 4/15 → 0/15 and ≥1 GiB 1/15 → 0/15. The last pair was 1061.9 → 570.8. It has no stage trace. Fifteen pairs cannot exclude rarer spikes.
* **SRR12141748** median −16.7%, ≥1,600 MiB 3/9 → 0/9. **SRR5304369** median −13.7%, ≥650 MiB 1/9 → 0/9. Nearest-rank p90 equals max for nine pairs.
* Wall fell in 53/68 pairs, CPU in 60/68. Median paired changes were −2.0% wall and −3.8% CPU with base first, −2.7% and −3.7% with final first. Timing varied across trials, so compare within pairs.
* Both RSS increases were on non-correcting SRR11541883 (298.7 → 303.6 and 231.0 → 289.7 MiB). Wall and CPU medians rose 2.6% and 1.5% there. SRR22878494 wall rose 3.9% with nearly flat CPU. SRR8270463 rose 0.4% wall and 2.6% CPU. Single pairs give little timing evidence.

## What leaves memory, and when

Disposable traces in run order. Each cell gives **live/high-water MiB** (Mach task resident size and `getrusage`, rounded). Minus signs mark measurements immediately after each drop. Heap figures below use Darwin `malloc_zone_statistics`, which excludes direct mappings. Final high waters matched parent `wait4` to rounding.

| Library and build | Replay start | Replay end | −Spec | −Index | Simplified | Before graph drop | −Graph | Links ready | Inferred |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| SRR4733601 base 1 | 349/349 | 603/603 | 603/603 | 603/603 | 619/619 | 642/642 | 495/642 | 592/642 | 622/642 |
| SRR4733601 final 1 | 326/326 | 569/569 | 385/569 | 353/569 | 373/569 | 399/569 | 228/569 | 404/569 | 435/569 |
| SRR12141748 final 1 | 596/596 | 1316/1316 | 835/1316 | 707/1316 | 716/1316 | 894/1316 | 376/1316 | 1004/1316 | 1041/1316 |
| SRR12141748 base 1 | 637/637 | 1452/1453 | 1452/1453 | 1452/1453 | 998/1489 | 1141/1489 | 623/1489 | 1168/1489 | 1194/1489 |
| SRR4733601 final 2 | 335/335 | 578/578 | 395/578 | 363/578 | 343/578 | 393/578 | 246/578 | 450/578 | 485/578 |
| SRR4733601 base 2 | 363/363 | 644/644 | 644/644 | 644/644 | 660/660 | 673/673 | 526/674 | 624/674 | 654/674 |
| SRR12141748 base 2 | 628/628 | 1446/1446 | 1446/1446 | 1446/1446 | 991/1483 | 1134/1483 | 616/1483 | 1119/1483 | 1151/1483 |
| SRR12141748 final 2 | 594/594 | 1316/1316 | 835/1316 | 707/1316 | 716/1316 | 873/1316 | 355/1316 | 1014/1316 | 1045/1316 |

**Index growth.** SRR12141748 base RSS went 1188 → 1316 and 1182 → 1310 MiB. Final went 1109 → 1045 → 1173 and 1110 → 1046 → 1174. Both released 64 MiB before filling 128 MiB. Reinsertion added ≤0.02 MiB. SRR4733601 (16 → 32 MiB) gave 513 → 545 and 527 → 559 vs 471 → 455 → 487 and 481 → 465 → 497.

**Retention.** In both SRR12141748 base runs heap use fell 664 → 183 → 55 MiB while live RSS stayed flat through both drops. High water rose another 37 MiB by the end of simplification. Final RSS immediately fell by 480.75 MiB (all 256 tables) then 128 MiB. SRR4733601 released 183.5 MiB (230 tables) of 186 MiB then 32 MiB. Neither base run showed a drop there.

All four final runs peaked at replay end. Releasing earlier generations limits growth peaks. The last drops prevent overlap with later stages but cannot lower an earlier high water. SRR12141748 still needs the 518 MiB graph, spectrum and index together, about 1,126 MiB before other storage.

**Late spikes.** Two earlier unstressed SRR4733601 base probes peaked at 1,053 and 629 MiB vs 571 and 574 with the mapped prototype. From compaction to link completion the first rose 538 → 1,022 MiB live and 508 → 1,020 allocated heap. The second went 498 → 598 live and 497 → 560 allocated. Heap use at link completion was similar (281 vs 277 MiB).

## Implementation and selection

* Unbudgeted correction tables and graph index use anonymous `Array<u32>` storage from 65,536 slots (256 KiB). Smaller tables and failed mappings use vectors. Across 256 power-of-two shards the last generation below the cutoff totals at most 32 MiB.
* The index releases old slots before rebuilding from vertices in ID order. Each spectrum shard keeps its predecessor through rehash. Both buffer pools below remain. Budgeted table storage, spill policy, workers and parameters are unchanged. No new scratch, platform calls or unsafe code.

### Selection trials, separate from the panel

Pilot peak MiB for first candidate / mapping from 1 MiB / mapping from 256 KiB, all with the read-end hint. SRR4733601 gave 624.5 / 606.9 / 581.3, SRR12141748 1508.9 / 1328.7 / 1318.5 (reverse order), SRR5304369 626.6 / 576.5 / 545.9. The smaller cutoff covers another 41.5 MiB on SRR4733601.

I removed the first candidate's reservation of two overhangs per normalized read. On SRR4733601 that reserved 27.6 MiB for 21.4 MiB used, versus 24 MiB capacity under normal growth. At the 256 KiB cutoff, all six peaks fell in alternating pairs after warm-ups. Timing was mixed.

| Library | Peak MiB with hint → without | Median wall s | Median CPU s |
|---|---:|---:|---:|
| SRR4733601 | 582.0,579.0 → 568.9,577.3 | 6.741 → 7.154 | 17.154 → 18.020 |
| SRR12141748 | 1318.0,1319.5 → 1313.5,1315.3 | 16.941 → 16.026 | 34.392 → 33.231 |
| SRR5304369 | 546.6,543.7 → 539.4,539.4 | 4.815 → 4.964 | 12.194 → 12.438 |

**Throughput iterations.** The first mapped prototype without the hint lowered RSS in all 52 pairs but summed median wall and CPU rose 4%. Compiled resident lookup had duplicate probe loops and stack space for paged reads. Selecting a slice and separating merged lookup saved 5.2% CPU (+0.5% wall) in two alternating pairs each on SRR11214545, SRR5285482, SRR4733601 and SRR5304369.

That intermediate build lowered 65/68 peaks (SRR4733601 maximum 1124.7 → 576.0) but summed median wall rose 4.4%, CPU 1.1%. SRR27930027 and SRR15294172 took 25% and 28% longer. In two probe pairs the latter reversed. On the former, time to replay rose 2.34 → 2.85 and 2.51 → 3.45 s. Replay itself was within 0.2 s.

The final counter borrows the slot slice once per existing batch, refreshing after each resize. It retains the per-key growth test, order and saturation. In two alternating pairs each vs that intermediate build, median wall changed −12.8%, −8.4%, +2.6% and +13.2% on SRR27930027, SRR15294172, SRR4733601 and SRR5304369. Summed median build fell 4.8%, wall 1.9%, CPU 1.7%. All timed pairs followed warm-ups. None enter the final TSV.

## First study before the table change

This section uses “candidate” for the **first candidate** with buffer reuse and the read-end hint. These runs are separate from the new panel.

All 52 earlier pairs matched outputs and counters. RSS fell in 23 pairs and five medians. Summed median wall fell 0.3% and CPU 0.6%. SRR4733601 median and maximum were 654.3 → 634.3 and 707.3 → 671.7 MiB in 15 pairs. Seven-pair medians rose 1537.2 → 1585.6 on SRR12141748 and 624.6 → 640.7 on SRR5304369.

Executable SHA-256 values were `0ac537a8df6a6d8afa9b98c678549dc4416012e839265507006c1cb041a09b54` and `e4e74ce1a861f78d4a3006eef3df9898838740fc002d3de113faee65943a7a4c`.

The first study sampled the same stage boundaries, every 100 batches and at fragment block boundaries. Live/high-water MiB follow.

| Sample and build | Begin replay | End replay | After simplify | Before graph drop | After drop | Links ready | Inferred |
|---|---:|---:|---:|---:|---:|---:|---:|
| SRR4733601 base | 375/375 | 649/649 | 666/666 | 680/680 | 464/680 | 608/680 | 638/680 |
| candidate | 342/342 | 566/616 | 586/616 | 589/616 | 442/616 | 597/616 | 627/628 |
| SRR12141748 base | 716/716 | 1537/1537 | 1081/1574 | 1224/1574 | 675/1574 | 1266/1574 | 1293/1574 |
| candidate | 744/744 | 1575/1575 | 1120/1612 | 1264/1612 | 746/1612 | 1287/1612 | 1311/1612 |
| SRR5304369 base | 335/335 | 583/583 | 587/587 | 596/596 | 384/596 | 470/596 | 498/596 |
| candidate | 342/342 | 600/600 | 604/604 | 614/614 | 401/614 | 479/614 | 507/614 |

**An unstressed outlier.** In a separate SRR4733601 baseline trace, RSS rose from 566 at fragment block 16 to 812 at link completion. High water had been 641 at compaction and reached 843 during inference. In-use heap rose from 270 to 313, while allocated heap rose from 563 to 859. Another baseline reached the same 313 in use with only 599 allocated and 591 resident at link completion. The extra pages were visible in live RSS. Sampling frequency or a misread high-water unit cannot explain this observation.

**Allocation lifetimes.** In the 843 MiB run, replacing the 16 MiB graph index with 32 MiB raised RSS from 511 to 543. The first automatic fragment spill raised it from 569 to 585 even as heap use fell by 37. Freeing the correction tables and then the index cut heap use from 261 to 75 to 43 while RSS stayed at 601. The final segment capacity doubling from 24 to 48 MiB moved RSS by 0.01 MiB. Dropping the raw graph released 147 MiB immediately. Its two 256 MiB reservations had never resized. A separate trial requesting allocator pressure relief saw 613 MiB both before and after the request at spectrum drop.

In the SRR12141748 base trace the last read-end resize (12 → 24 MiB) moved RSS from 1434 to 1428. Capacity changes alone are a poor measure of peak RSS.

* Round-robin input and one-slot result channels already bounded reordering. At four threads corrected replay has three producers, at most three queued results and one being consumed. The mapping-only pending count is bounded by its workers. Counting keeps one partial batch per table and four messages per worker queue. I found no path for a slow early batch to create an unbounded backlog.
* Without an explicit memory limit the writer clears the two prepared vectors and returns them to a per-pass pool. A worker allocates a fresh buffer only when the pool is empty, so at most seven ordinary buffers are needed here. The mutex covers only pop or push. A batch over 2 MiB of combined capacity is released after consumption.
* Each counting worker returns drained vectors over a nonblocking reverse queue. Four queued batches, one in use and one producer swap account for six slots. On SRR4733601 the spectrum still sent 35,292 batches of 16 KiB and fragment support sent 328,126 of 4 KiB. Fresh replacement allocations fell from those counts to 6 and 18. The latter stream alone previously requested 1,282 MiB cumulatively. Table growth, flush order, thread roles, direct budgeted insertion and spills are unchanged.

### Earlier controlled retention on SRR4733601

For SRR4733601, 1,185 prepared batches carried 655,758,976 bytes of seeds. The original discarded 1,177.6 MiB of final seed capacities across the pass. Seven reused vectors discarded 7 MiB in total. Growth events starting at a capacity of at least 16,384 seeds fell from 2,355 to 14. These are traffic counts. The peak depends on how much remains resident together.

Peak MiB. The first two rows used prepared-buffer reuse and reserved ends only. Subsequent rows used the first candidate.

| Buffers held back from reuse | Base | Candidate |
|---|---:|---:|
| Last 256 retired seed vectors, before counter change | 829.9 | 668.4 |
| All retired seed vectors, before counter change | 1258.1 | 675.9 |
| All retired seed vectors, first candidate | 1256.7 | 628.2 |
| Link control, no delay, two pairs | 617.7, 653.3 | 666.4, 680.9 |
| Last 32,768 retired link buffers per worker | 1175.5 | 622.4 |
| Last 65,536 retired link buffers per worker | 1370.2 | 627.3 |

In the final seed trial, releasing all 1,185 baseline buffers reduced heap use from 1,253 to 75 MiB while live RSS stayed at 1,161. The candidate released seven. In the largest link trial the workers held 195,032 → 3 discarded vectors at exit. Baseline live RSS reached 1,369 MiB at the last block, then 1,311 after joining. Only 521 and 524 different link buffer addresses were sent in the baseline controls, against 195,455 under the larger delay. The candidate used 460 in all four runs. In ordinary conditions the allocator often reuses storage effectively.

**Likely explanation and limits.** Variable reuse of short-lived allocations can make later stages overlap with resident pages from earlier ones. The unstressed link outlier, drops in allocator usage without immediate RSS changes, and the stress response support this mechanism. The old 693/1312/647 MiB series lacks stage and allocation traces. Neither the responsible allocation class nor the host and allocator state of that run can be recovered. The remaining large graph, spectrum and support tables still require headroom.

To reproduce the stress in disposable copies, use the same release command and four-thread SRR4733601 invocation. Run one delay at a time. Count capacity growth immediately before seed push and count allocations at the replacement in `Counter::flush`. Record live and peak RSS at each side of the growth, drop and stage boundaries above.

1. In the base writer iterate over `&batch.reads` to allow a `Drop` implementation on `Prepared`. On both builds, in that destructor move the seed vector with `mem::take` into a process-local mutex-protected FIFO. Evict the oldest above the specified length. Clear the FIFO at entry to `Builder::try_finish`. Recycled buffers only reach this destructor on retirement.
2. For the link trial, drain the keys in each counting worker. Keep emptied 512-key vectors that would have been freed in a FIFO per worker, evicting above the stated length and dropping it when the worker exits. Successfully returned buffers remain available to the producer. Count distinct full buffer addresses at dispatch before sorting and deduplicating the address log after join.

These experiments delay deallocation deliberately to model pages unavailable for reuse. They add no reads, votes or extra copies of the payload. The queue and pool bounds apply to the buffers alone. The experiments cannot estimate how often the native allocator retains pages.

## Reproduction and verification

Before edits I saved the first candidate and reversed the supplied hunks in a second copy. All three original source SHA-256 values matched. I built d81b55fd and the final source in fresh targets with identical lockfiles and profiles. macOS 27.0.1 arm64, rustc and Cargo 1.94.0, Python 3.14.7. Set `PY` to the Python executable.

```sh
export CARGO_INCREMENTAL=0 CARGO_PROFILE_DEV_DEBUG=0 CARGO_PROFILE_TEST_DEBUG=0
# In each source root, with CARGO_TARGET_DIR set to a distinct fresh directory
cargo build --release --offline --locked -j4 --bin mintx
# From the candidate root
"$PY" -BS bench/v3_peak_memory.py "$BASE" "$CANDIDATE" --tmp "$SCRATCH" > panel.tsv
```

The [driver](../bench/v3_peak_memory.py) calls `v3_performance.compare`. It verifies both compressed mates and quant.sf against the frozen input digest. It runs `assemble -1 R1 -2 R2 -t 4 --scratch-dir DIR --report REPORT -o FASTA` in fresh directories. Each visit starts with an excluded warm-up per binary. Measured order starts with the base on odd-numbered rows and the candidate on even rows and reverses each pair. Series are chronological per binary. Processes ran serially without concurrent tests or builds. Other host activity was uncontrolled. Wall spans launch to exit. CPU is user plus system. Darwin `wait4` reports peak RSS in bytes, divided by 2²⁰.

The d81b55fd and final executable SHA-256 values were `e632970bc48d0611b44b4a3b74f99de60e035582f43d208c8e327cf4031df1fd` and `9ce022038e04b3da548518aeb2f60045071ec495e0764ec117f18fde0c70003e`.

The final run on December 24 included 40 initial pairs and 12 repeat pairs, then two more pairs each on eight libraries selected for timing variation in the preceding iteration. All 56 excluded warm-ups were also checked. Only five timers are excluded from report comparisons. The panel SHA-256 of ordered sample and counter fingerprints matched `cb3e4572dddccc5fb68b4de4af364edf61d89f487f8ad7bb0acf59eb4f93f883`. Revisits check against the first visit.

For probes use the same command in disposable builds. Sample `memory.rs` live and peak readers at the stages above, around spectrum drop in `input::load`, index drop in `Builder::try_finish`, graph drop in compaction and each step of `Index::grow` (entry, release, fill, reinsert). Count slot bytes after flushing. Traces and selection trials matched frozen FASTAs and ordered non-timing fields within comparisons.

* Passed `cargo fmt --all -- --check`, `cargo clippy --workspace --all-targets --offline --locked -j4 -- -D warnings`, `cargo test --workspace --all-targets --offline --locked -j4` (315 tests), `cargo test --workspace --doc --offline --locked -j4` (one) and `"$PY" -BS -m unittest discover -s bench` (eight). Tests cover buffer return, clearing and oversize handling, sentinel initialization, large rehashes and IDs, budgeted storage, spills, errors and evidence validation.
* Both releases matched frozen output and each other's deterministic fields for SRR27930027 at one thread, SRR22878494 at three with forced disk and SRR4733601 at six with forced memory. At two threads with `--max-memory 2GiB`, SRR4733601 matched with 72,919,281 correction and 37,149,380 fragment scratch bytes, zero other spills. Only timers and measured RSS were excluded here. A one-byte budget rejected SRR11541883 without publication. Scratch directories were empty after exit.
* With `--correction on -t 4 --max-memory 128MiB` on the first 50,000 SRR12141748 pairs, all six alternating pairs matched the uncapped FASTA (644 transcripts) and stayed below 119 MiB. A strict comparison previously flagged `graph_scratch_bytes` on the intermediate build. In final checks it varied within each binary too (base 67,491,328–72,998,784 bytes, final 68,612,736–72,998,784). Migration depends on live RSS and sets the starting capacities for disk growth. All other non-timing fields agreed.
* In a disposable build forcing `Mapping::new(None, …)` to fail, SRR4733601 still matched the frozen FASTA, baseline counters and scratch usage at four threads.
* Both supplied patches applied unchanged with `patch -p1 -F0` in separate disposable copies. This checked application only. No diagnostic modules or instrumentation ship in the assembler.

## Changed files since d81b55fd

- `bench/test_v3_peak_memory.py`
- `bench/v3_peak_memory.py`
- `crates/mintx-v3/src/counting.rs`
- `crates/mintx-v3/src/graph.rs`
- `crates/mintx-v3/src/graph/index.rs`
- `crates/mintx-v3/src/input.rs`
- `crates/mintx-v3/src/input/spectrum.rs`
- `crates/mintx-v3/src/scratch.rs`
- `docs/evidence/v3_peak_memory_2026-12-23.tsv`
- `docs/v3.md`
- `docs/v3_peak_memory_2026-12-23.md`
