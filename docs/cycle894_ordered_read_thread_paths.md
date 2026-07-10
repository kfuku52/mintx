# Cycle894 ordered read-thread paths

Cycle893 reached the exact-overlap upper bound: 11 of 48 truth isoforms were at
least 90% complete in one record. Cycle894 carries read order and strand through
record boundaries and materializes short connectors that are absent from the
`k-1` overlap graph.

## Implementation

`mintx stitch --emit-read-thread-paths` builds an endpoint index over both
strands of every source record. For each input fragment it scans both reads and
their reverse complements, then records an ordered transition only when one
read contains:

1. the exact suffix anchor of an oriented left record;
2. followed by the exact prefix anchor of a different oriented record in the
   same output gene group.

The transition stores either the short exact overlap implied by the anchor
positions or the intervening read bases. Evidence is deduplicated per fragment
and must reach `--read-thread-min-support` (default 2). Inserted connectors are
bounded by `--read-thread-max-connector-bases` (default 100).

The path graph combines:

- Cycle893 exact suffix-prefix edges of at least `k-1` bases;
- shorter exact overlaps supported by ordered reads;
- read-supported insertion connectors.

Paths never reuse a source record, merge to an N-free sequence, and are
deduplicated against sources, exact-overlap paths, and reverse complements.
Headers report record order, strands, overlap lengths, connector bases, and
minimum/total thread support.

The stitched safety evaluator now includes `read_thread_path=1` records. The
runner exposes the anchor, support, connector-length, and per-group output
limits.

## Verification

```bash
cargo test
python3 -m unittest \
  bench.test_run_stitched_pack_panel \
  bench.test_summarize_stitched_pack_records \
  bench.test_summarize_stitched_pack_safety_panel \
  bench.test_diagnose_continuous_full_oracle \
  bench.test_run_continuous_full_oracle_panel
```

Rust tests cover ordered connector extraction and N-free connector
materialization. Debug and release FASTA SHA-1 checksums match for both seeds.

## Thread evidence

With 25-base anchors, minimum support 2, and at most 100 connector bases:

| Cycle | seed | raw transition keys | supported transitions | short-overlap transitions | insertion transitions |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 894 | 773 | 124 | 118 | 48 | 8 |
| 894 | 7 | 150 | 138 | 82 | 8 |

The remaining supported transitions are zero-gap boundary joins. Every one of
the eight output gene groups has supported thread edges on both seeds.

## Cycle894 comparison

All MinTx rows include Cycle893 exact paths at maximum three per group. The
thread-path limit was tested at 3, 6, and 12 per group.

| Cycle | mode | mean records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | union full | mean uncontained records |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 893 | exact paths, max 3/group | 86 | 0.021 | 0.229 | 0.643 | 1.000 | 9.0 |
| 894 | read threads, max 3/group | 110 | 0.063 | 0.792 | 0.905 | 1.000 | 9.0 |
| 894 | read threads, max 6/group | 134 | 0.063 | 0.958 | 0.980 | 1.000 | 9.0 |
| 894 | read threads, max 12/group | 158 | 0.063 | 1.000 | 0.996 | 1.000 | 9.0 |
| 870 | Trinity | 24 | 1.000 | 1.000 | 1.000 | 1.000 | 0.0 |

The max-12 setting recovers all `48/48` truth isoforms at 90% or greater in one
continuous record. Mean best coverage reaches `0.995800735`, equal to the exact
source-record union measured by the Cycle892 oracle. This closes the internal
continuous-path gap without truth-guided assembly.

Exact full recall is only `3/48`. Per-transcript diagnostics show that the
remaining 45 records already represent the full internal path but omit one to
four terminal bases. The next recall operation is therefore terminal
completion, not broader connector search.

## Safety

The max-12 panel emits 144 read-thread paths. All `144/144` are wholly contained
in one truth transcript. The complete promoted-record safety gate covers:

- 15 stitched spacer packs;
- 47 exact-overlap paths;
- 144 read-thread paths.

| Cycle | inspected records | assigned | multi-truth-gene | gate |
| ---: | ---: | ---: | ---: | --- |
| 894 | 206 | 206 | 0 | pass |

The uncontained count remains `9.0`, exactly the Cycle891 value, and consists
only of pre-existing spacer packs. Read-thread paths add no uncontained or
cross-gene records. K-mer precision remains `1.000`.

## Resources

The max-12 release run uses one warm-up and three measured repetitions per
seed. Time is the median and RSS is the maximum.

| Cycle | mode | pipeline seconds | pipeline peak RSS | stitch seconds | stitch peak RSS |
| ---: | --- | ---: | ---: | ---: | ---: |
| 891 | Rust spacer stitch | 0.216 | 10,848,256 | 0.111 | 7,141,376 |
| 894 | exact max 3 + thread max 12 | 0.312 | 10,848,256 | 0.207 | 7,577,600 |
| 870 | TransLiG | 0.769 | 30,949,376 | - | - |
| 870 | rnaSPAdes | 1.499 | 81,264,640 | - | - |

The continuous-full candidate remains `2.46x` faster than TransLiG and `4.80x`
faster than rnaSPAdes. Pipeline peak RSS is unchanged and is `7.49x` below
rnaSPAdes.

## Decision

Cycle894 solves internal continuity at the 90% threshold. The max-12 setting is
still experimental because it emits 158 records per seed on average versus 24
for Trinity. It remains opt-in.

Cycle895 will move terminal completion ahead of the previously planned general
phase decomposition: extend only read-thread path ends, require exact read
overhang consensus and solid introduced k-mers, and target the measured one-to-
four-base deficit. Once exact full recall is recovered, residual path
decomposition and output selection will reduce the record count while
preserving one path per isoform.
