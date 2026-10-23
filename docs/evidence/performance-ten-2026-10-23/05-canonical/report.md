# Proposal 05: in-place evidence path canonicalization

Baseline: `beee8d98e0fc83807243b20e7345155dbfc2ebc1`, copied from the fixed lab baseline into `/tmp/mintx-perf-20261023/candidate-05`. Scope is `mintx-evidence`; the similarly named inference function is unchanged.

## Candidate

Compare the reversed, orientation-flipped iterator lexicographically with the original path before materializing any reversed vector. Reverse and flip the owned input in place only when its reversed direction is canonical. For a new evidence class, shrink its retained vector to its length before storing it; repeated evidence hits keep the allocation-free canonicalization path. This addresses the allocation performed for every nonempty evidence input by the old function.

The capacity step is necessary because the producer `PlacementIndex::thread_with_offsets` builds paths with `Vec::new` and push, giving short paths spare capacity. The old function implicitly removed that capacity whenever it chose its newly allocated reverse vector. Simply reusing every input vector would retain that spare capacity in new reversed classes.

## Validation

- Independent allocating reference: empty/one-element paths, both orientations, extreme IDs, reverse-complement palindromes, repeated unitigs, 20,000 deterministic random paths of lengths 0–128, reverse inputs, idempotence, and large spare capacity.
- Class-order, read/pair/long support, class-index and merge equivalence over five shards and 20,480 evidence operations; saturating read support.
- New classes retain no spare capacity for repeated forward/reverse inputs with capacity 4,096.
- `cargo fmt --all` completed. `cargo test --locked -p mintx-evidence`: 28 passed, 0 failed, including the three new tests; doc-tests also passed. `cargo build --locked --release -p mintx-v2 --bin mintx-v2` passed (39.17 s build time). The frozen candidate binary and SHA-256 are in `binary.json`.
- Full-workspace and integration checks are reserved for the parent after combining adopted changes; this isolated patch does not modify unrelated crates.

## Measurements

| Workload | Baseline loop median s | Candidate loop median s | Loop reduction | CPU reduction |
|---|---:|---:|---:|---:|
| short | 0.438385 | 0.242357 | 44.7% | 45.2% |
| mixed | 0.156337 | 0.086244 | 44.8% | 46.7% |
| palindrome | 0.230676 | 0.162721 | 29.5% | 27.3% |
| overcap | 0.259006 | 0.216012 | 16.6% | 16.0% |
| classes-repeated | 0.080246 | 0.057799 | 28.0% | 28.6% |
| classes-unique | 0.036491 | 0.037189 | −1.9% | below useful resolution |

All six workloads had identical output hashes in all warmup and measured runs. The initial unique-class loop lasted only 36–37 ms; its process CPU totals round to 10 ms, so the apparent 33% CPU regression is quantization, not evidence of that magnitude. The longer batched class run below resolves the tradeoff at useful timing resolution; the initial repeated-class result is checked there as well.

For 100,000 canonical calls including input-vector construction, all four canonical-only conditions allocated 200,000 times in the baseline and 100,000 times in the candidate. The repeated-class analogue changed 201,035 allocations + 8 reallocations to 101,035 allocations + 776 reallocations; the unique-class analogue changed 300,017 allocations + 15 reallocations to 200,017 allocations + 75,015 reallocations. Shrinking is therefore amortized across repeated observations but has a visible once-per-new-class reallocation cost. Requested-byte totals and exact counts are in `micro/allocation.json`.

The focused follow-up holds the graph size per batch constant and repeats complete graph construction and destruction inside one process: 20 batches × 1,000,000 observations for repeated classes, and 50 batches × 150,000 new classes for unique classes. It uses a separate `canonical-batched.rs` source so the initial raw measurements remain exactly reproducible. One warmup plus five alternating pairs were measured.

| Batched class workload | Baseline loop / wall / CPU median s | Candidate loop / wall / CPU median s | CPU reduction | Paired CPU reductions |
|---|---|---|---:|---|
| classes-repeated | 1.857 / 1.874 / 1.70 | 1.479 / 1.490 / 1.28 | 24.7% | 30.6%, 25.0%, 22.4%, 26.4%, 28.1% |
| classes-unique | 2.721 / 2.732 / 2.42 | 2.571 / 2.584 / 2.30 | 5.0% | 2.9%, 8.0%, 8.3%, 10.5%, 1.3% |

Output hashes matched for every batched run. Median maximum RSS was identical at 2,965,504 bytes for repeated classes; unique-class medians were 281,657,344 and 281,100,288 bytes. The higher RSS in the repeated-graph stress may reflect allocator arena retention; this is an inference, and these RSS figures describe this stress process, not an assembly. The small RSS difference does not establish an end-to-end memory reduction. All paired CPU reductions were positive, while wall times varied with external scheduling. The source-level retained-capacity comparison and allocator counts provide the more direct evidence for memory/allocation behavior.

The host's 1-minute load average during the batched runs ranged from 93.95 to 106.36 across 12 logical CPUs. Other repositories' workloads were active. The shared mintx lock serializes this investigation's work but does not control external load. CPU time is therefore reported separately from wall time.

The initial class-only loop excludes destruction of the final stored graph, whereas the batched follow-up includes graph destruction at each batch boundary. Each baseline/candidate comparison uses identical lifecycle boundaries.

See `experiment.json` for workload sizes and environment. All builds and measurements run under `run_locked.py`. Timing binaries have no allocation instrumentation; separate binaries compiled with `--cfg track` count allocator/reallocator calls and requested bytes. The class workloads reproduce the HashMap/Vec operations in class_mut with a smaller support record; they isolate that operation rather than reproduce the entire EvidenceHypergraph memory layout. The canonical-only workload capacity sums are cumulative returned capacities, not concurrent live memory. The micro suite has one warmup plus five alternating AB/BA pairs per workload and records elapsed loop time, process wall time, CPU user+system, maximum RSS, load average and output hash.

The real-read capacity probe returned 14,376 classes from 20,000 reads (19,999 graph unitigs), with 10,115 inputs selecting the reversed direction. Length-one paths represented 10,336 reads and all had capacity four; 16,480/20,000 paths had length at most four, and the maximum observed length was sixteen. Old retained class-path capacity was 815,760 bytes. A plain in-place change would have retained 1,085,888 bytes (+33.1%); the candidate with new-class shrinking retained 533,168 bytes (−34.6%). Output classes matched the old canonical keys. These byte counts describe path allocations, not total process RSS.

The real-read capacity probe uses the first 10,000 records of each DRR016127 pilot100k mate, canonical k27 counts, a default graph/unitig build and the real public PlacementIndex thread method. It is a capacity-sizing probe without correction or pruning, rather than an end-to-end assembly benchmark. Its reported class path capacities exclude class-index/hash-table overhead, which is identical between variants.

## Reproduction

```sh
cd /tmp/mintx-perf-20261023/candidate-05
python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/run_locked.py cargo test --locked -p mintx-evidence
python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/run_locked.py cargo build --locked --release -p mintx-v2 --bin mintx-v2
python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/run_locked.py python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/05-canonical/micro/build.py
python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/run_locked.py python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/05-canonical/micro/run.py
python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/run_locked.py python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/05-canonical/micro/run-batched-workflow.py
```

Standalone micro source, build and run scripts are under `micro/`; allocation counts, per-run raw measurements and summaries are emitted next to them. The real probe's source and manifest are `real-profile-source.rs` and `real-profile-Cargo.toml`; `extract_real_reads.py` reproduces its input.

## Decision

Promote the frozen candidate to the parent's end-to-end equivalence and performance validation. The isolated evidence is favorable: canonical allocation count is halved including input construction, repeated-class CPU improves by about 25%, the longer all-new-class stress improves by about 5%, and retained class path capacity is bounded by the old behavior and lower on the real-read sizing fixture. The original 33% new-class CPU estimate was too coarsely measured to interpret. A small insertion-only penalty cannot be excluded: the initial high-resolution insertion loop was 1.9% slower, with overlapping observed ranges, while the longer lifecycle stress includes destruction and improved CPU by about 5%.

No full-assembly performance claim is made by this isolated investigation. Parent integration should verify transcript/tier/confidence outputs and non-timing report fields before adoption. Full-workspace tests and any combined-candidate checks remain the parent's responsibility. Production source and the release binary are frozen; no main-worktree files were modified and no commit was made by this agent.
