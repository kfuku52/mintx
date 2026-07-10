# Cycle893 oriented exact-overlap paths

Cycle892 found that 11 of 48 truth isoforms already have at least 90% of their
sequence in a `k-1`-overlapping chain of MinTx records. Cycle893 adds a
non-oracle Rust materializer for those chains.

## Implementation

`mintx stitch --emit-exact-overlap-paths` now builds a directed graph with two
states per source record, one for each strand. An edge is allowed only when the
oriented left suffix exactly matches the oriented right prefix. The default
minimum is `k-1`; `--exact-path-min-overlap-bases` can override it.

Path enumeration:

- never reuses a source record in one path;
- merges edge overlaps into one sequence with no `N` bases;
- treats a path and its reverse complement as one candidate;
- suppresses candidates already present as a source or packed sequence;
- ranks paths by record count, minimum adjacent pair support, total pair
  support, and sequence length;
- is bounded by `--max-exact-paths-per-group` (`0` means no output limit).

Output headers record the source records, strands, overlap lengths, and pair
support. The existing spacer-pack output is retained in this experimental mode
so recall gains can be measured independently.

`bench/run_stitched_pack_panel.py` exposes the new Rust controls. The stitched
safety evaluator now includes `exact_overlap_path=1` records; previously it
only inspected `pair_graph_stitched_pack=1`, which would have left the new
records outside the safety gate.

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

- Rust tests: `345` passed.
- Relevant Python tests: `11` passed.
- Release outputs are deterministic across unmeasured and repeated resource
  runs for both seeds.

## Cycle893 comparison

The exact-path limit was tested at 3, 6, and 12 records per output gene group.
All results use two seeds and 48 truth isoforms.

| Cycle | mode | mean records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | full interval union | mean uncontained records |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 891 | MinTx Rust spacer stitch | 62.5 | 0.000 | 0.000 | 0.461 | 1.000 | 9.0 |
| 893 | exact paths, max 3/group | 86.0 | 0.021 | 0.229 | 0.643 | 1.000 | 9.0 |
| 893 | exact paths, max 6/group | 102.5 | 0.021 | 0.229 | 0.670 | 1.000 | 9.0 |
| 893 | exact paths, max 12/group | 111.5 | 0.021 | 0.229 | 0.711 | 1.000 | 9.0 |
| 870 | Trinity | 24.0 | 1.000 | 1.000 | 1.000 | 1.000 | 0.0 |

The 90% single-record result rises from `0/48` to `11/48`, exactly matching the
Cycle892 overlap-chain oracle. Increasing the output limit does not recover
additional 90%-full isoforms; it only raises mean best coverage by retaining
more partial paths. The default limit of three is therefore sufficient for the
overlap-only full-recall gain.

Only one of the 11 paths is exact full. The other ten omit at most four
terminal bases, so Cycle898 terminal completion remains necessary even after
their internal path is solved.

## Safety

The max-12 run emits 98 exact-overlap paths. All `98/98` are wholly contained
in one truth transcript and all are assigned to one truth gene. The expanded
promoted-record gate covers 98 exact paths plus 15 stitched spacer packs:

| Cycle | inspected records | assigned | multi-truth-gene | gate |
| ---: | ---: | ---: | ---: | --- |
| 893 | 113 | 113 | 0 | pass |

The mean uncontained count remains `9.0`, identical to Cycle891. Those records
are the pre-existing `N`-separated packs; exact-overlap paths add no new
uncontained records. Their rate falls only because the denominator grows, so
the count rather than the rate is the honest safety comparison.

## Resources

The max-12 setting was measured after one warm-up with three repetitions per
seed. Time is the median and RSS is the maximum.

| Cycle | mode | pipeline seconds | pipeline peak RSS | stitch seconds | stitch peak RSS |
| ---: | --- | ---: | ---: | ---: | ---: |
| 891 | Rust spacer stitch | 0.216 | 10,848,256 | 0.111 | 7,141,376 |
| 893 | Rust spacer + max-12 exact paths | 0.240 | 10,848,256 | 0.135 | 7,538,688 |

Exact-path enumeration adds about `0.024 s` end to end and does not change the
pipeline RSS peak. The result remains about `6.2x` faster and `7.5x` lower-RAM
than the current rnaSPAdes comparison row.

## Decision

Cycle893 validates oriented N-free path construction but reaches its structural
upper bound at `11/48`. All 11 near-full paths contain at least one adjacency
with zero support in the current unordered record-pair matrix. Requiring direct
pair support would therefore remove every gain.

Cycle894 must retain ordered read/mate threads through oriented records and
score complete edge transitions. The target is to distinguish a genuinely
read-supported transition from a zero in the coarse record-pair matrix, then
use those threads to generate the 37 paths that need short local connectors.
The exact-path feature remains opt-in until that evidence and output selection
are integrated.
