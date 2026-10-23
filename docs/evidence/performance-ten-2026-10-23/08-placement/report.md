# Proposal 08: stream compatible read paths instead of all placement hits

## Decision

Submit as an allocation/local-memory candidate. Ordinary-read speed and whole-process RSS improvement are not established. Random nohit CPU median increased 3.46%, so the parent should decide acceptance after real RNA-seq E2E verification.

Baseline is fixed commit `beee8d98e0fc83807243b20e7345155dbfc2ebc1`, copied from `/tmp/mintx-perf-20261023/baseline` into `candidate-08`. No main-worktree implementation edit or commit was made.

## Implementation

`thread_with_offsets` retains current and best compatible paths plus the pending collapsed hit, instead of a Vec of all PlacementHit records. Repeated same-unitig hits still collapse across absent/ambiguous k-mers and N gaps. On a different unitig, the original successor condition determines segment boundaries. Path length counts collapsed hits, and strict `>` keeps the earliest segment on ties. All offsets and read_len come from the same first/last hit fields as before. No dependency, public API, format, or production unsafe change.

## Method

Apple M2 Max, macOS arm64, Rust 1.99.1, release thin LTO, one codegen unit, panic abort. All builds and executions used shared `run_locked.py`; external host load was uncontrolled. CPU and wall time are recorded separately.

The same binary contains frozen baseline and candidate functions. k=27 graph uses 128 deterministic 1800bp sequences plus a variant of each, built through the real UnitigGraph. Cases: 150bp dense, 150bp scattered (N insertions), random nohit, exactly 3/4/5/512 collapsed hits separated by Ns, and 1800bp dense. One warmup A/B pair is excluded; five following A/B pairs alternate process order. All reads compare path and every offset/read_len field before timing. C clock() measures CPU, Instant measures wall. Allocation counts are collected outside timing.

| case | CPU baseline -> candidate (s) | CPU change | wall change | logical peak heap baseline -> candidate (B/call) |
|---|---:|---:|---:|---:|
| short-dense | 0.832173 -> 0.794281 | -4.55% | -3.77% | 256 -> 64 |
| short-scattered | 0.313406 -> 0.314684 | +0.41% | +0.37% | 256 -> 64 |
| nohit | 0.897663 -> 0.928683 | +3.46% | +3.46% | 0 -> 0 |
| 3 | 0.060083 -> 0.056299 | -6.30% | -6.24% | 256 -> 128 |
| 4 | 0.074755 -> 0.071784 | -3.97% | -3.81% | 256 -> 128 |
| 5 | 0.104900 -> 0.087345 | -16.73% | -16.78% | 448 -> 128 |
| long-dense | 0.722306 -> 0.717655 | -0.64% | -0.59% | 1024 -> 256 |
| 512 | 0.086081 -> 0.085012 | -1.24% | -1.06% | 24640 -> 128 |

CPU/wall changes use five-run medians; negative means less time. Cases have different call counts, so absolute times are not comparable across rows. The 3/4/5-hit cases improve CPU in every pair. 1800bp improves by 0.6-2.2% in all pairs, but the effect is small. Short-dense paired CPU reductions are +0.3, -6.0, -8.0, +17.6, +8.4%, so its speed effect is uncertain. Nohit is slower in four of five pairs.

A separate allocator probe measures logically live heap bytes during each call, excluding allocator metadata and transient old-plus-new realloc storage. Its timing is not used. Dense/scattered short-read alloc calls fall from 2 to 1/call. Long-dense alloc calls fall 2 to 1 and mean realloc calls 3.703 to 1.852/call. The 512-hit case keeps 2 alloc calls but removes all 7 realloc calls/call.

The raw micro field named inline_bytes is a legacy label: final value 272 is the summed high-level streaming state layout, not a native stack measurement. Use the following disassembly frame sizes for stack accounting. ARM64 disassembly of the timing binary shows baseline stack frame 240B and candidate 352B (+112B). Each measured hit-bearing case still uses less local memory after that additional stack; nohit keeps zero heap but adds 112B stack. Whole-probe RSS medians are 73,187,328 vs 73,138,176B, with ranges about 71.7-73.8MB. Graph/setup dominates RSS, and no process-RSS improvement is claimed.

## Correctness and checks

Two frozen-baseline differential tests cover k=5/15/27/32/33/63, empty/nohit, ambiguous keys, forward/reverse, N gaps, repeated same-unitig hits, dense/scattered/long reads, and 0/1/2/3/4/5/7/8/9/16/31/32/33/64/257-hit reads. Path plus all four offsets and read_len match.

`tests-differential.log` explicitly lists both new test names and 27 passed. Initial tests-initial/refined/streaming logs list only the existing 25 tests: module insertion used an absent marker and silently did not attach the new tests. This was corrected and reported to the parent. The actual micro equality assertions did execute for every measured variant. Acceptance relies on the later explicit differential-test log and final affected-test log.

Final format, affected evidence/v2 tests and release-v2 build status are recorded in source-manifest.json. Full workspace/Python/E2E verification belongs to the parent integrated run.

## Alternatives rejected

A four-hit inline buffer, then an inline buffer with cached pending hit, were evaluated first. Both improved 3-5-hit CPU, but ordinary dense-read improvement was uncertain, and extra stack (at least 200B) offsets the 192B heap saving. They were not selected. Their sources/raw/summary are archived under initial-inline and cached-inline. Their new unit tests were not attached due to the issue above, so they are not claimed to have passed the full differential test suite. Their per-read micro equality checks did execute. Final patch contains no inline buffer.

## Reproduction and artifacts

micro.py performs warmup plus five alternating pairs. micro-source.rs is the timing harness; micro-alloc-source.rs and allocation_probe.py measure logical heap and native stack frame separately. Raw/summary JSON, source hashes, assembly, and check logs are retained. Benchmark-only allocator/clock instrumentation uses unsafe; production does not. Inputs are generated from fixed seeds embedded in source.

To reproduce, make a fresh copy of fixed baseline, apply placement-streaming.patch, and install micro-source.rs at crates/mintx-evidence/src/bin/placement_perf08.rs. From that candidate copy:

```sh
python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/run_locked.py cargo build --locked --release -p mintx-evidence --bin placement_perf08
```

Set the probe path in micro.py to that binary, then run micro.py (it locks each process itself). Build micro-alloc-source.rs analogously as placement_alloc08 and run allocation_probe.py through run_locked.py. Temporary benchmark binaries were removed from the final candidate source tree.

Frozen deliverables are placement-streaming.patch and source-manifest.json. Parent owns integration, additional E2E checks, and main-worktree commits.
