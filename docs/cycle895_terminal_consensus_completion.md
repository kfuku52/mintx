# Cycle895 terminal consensus completion

Cycle894 recovered all 48 truth isoforms at 90% or greater in one continuous
record, but exact full recall remained 3/48 because paths omitted one to four
terminal bases. Cycle895 adds non-oracle read-consensus terminal completion.

## Implementation

While scanning ordered read threads, `mintx stitch` now collects strand-aware
base votes immediately outside every oriented source-record endpoint. Votes
are deduplicated per input fragment and aligned by distance from the endpoint.

`--extend-materialized-path-terminals` applies the consensus to exact-overlap
and read-thread paths:

- each distance is extended only when the winning A/C/G/T base reaches
  `--terminal-extension-min-support`;
- tied bases stop extension at that distance;
- extension stops at the first unsupported distance;
- prefix votes are reversed into transcript order before materialization;
- `--terminal-extension-max-bases` bounds both ends;
- output headers report added bases and minimum support per side.

The implementation reuses the Cycle894 endpoint scan and does not rescan or
retain complete reads. No truth sequence is used during assembly.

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

The Rust test covers position-wise prefix/suffix consensus, support stopping,
and N-free sequence extension. Debug and release outputs have identical SHA-1
checksums for both seeds.

## Parameter comparison

The Cycle894 max-12 read-thread output was tested with 4- and 8-base terminal
caps and minimum support one or two.

| Cycle | max terminal bases | min support | exact full 1-record | >=90% single-record full | mean best 1-record coverage |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 894 | 0 | - | 0.063 | 1.000 | 0.996 |
| 895 | 4 | 2 | 0.500 | 1.000 | 0.999 |
| 895 | 8 | 2 | 0.500 | 1.000 | 0.999 |
| 895 | 4 | 1 | 1.000 | 1.000 | 1.000 |
| 895 | 8 | 1 | 1.000 | 1.000 | 1.000 |

Minimum support two reaches the Cycle892 read-DBG exact-path ceiling of 0.500.
The remaining transcript ends have only one supporting fragment. Support one
recovers all of them. The four-base cap is selected because it gives the same
recall as eight while matching the measured deficit and limiting exposure to
single-read errors.

## Tool comparison

The table uses two seeds and 48 truth isoforms.

| Cycle | tool/mode | mean records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | full interval union | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 895 | MinTx thread12 + terminal4/support1 | 158 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 870 | Trinity | 24 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 870 | TransLiG | 22 | 0.896 | 0.896 | 0.896 | 0.896 | - | 1.000 |
| 870 | rnaSPAdes | 13.5 | 0.458 | 0.542 | 0.541 | 0.542 | - | 0.958 |
| 870 | RNA-Bloom | 23.5 | 0.396 | 0.875 | 0.920 | 0.875 | - | 1.000 |

Cycle895 matches Trinity on all three requested continuous-full metrics on the
development panel.

## Safety

Terminal completion extends 188 materialized paths across the two seeds. The
four-base/support-one run retains the Cycle894 record count and passes the
expanded materialized-record gate:

| Cycle | inspected records | assigned | multi-truth-gene | new uncontained | gate |
| ---: | ---: | ---: | ---: | ---: | --- |
| 895 | 206 | 206 | 0 | 0 | pass |

All 47 exact-overlap paths and all 144 read-thread paths remain wholly
contained in one truth transcript after extension. The mean uncontained count
is still 9.0 and consists only of the old N-separated pack records.

Support-one terminal completion is intentionally bounded and remains opt-in
until holdout panels with sequencing errors verify that the one-read terminal
base is not overfit to error-free simulation.

## Resources

The selected setting uses one warm-up and three release measurements per seed.

| Cycle | mode | pipeline seconds | pipeline peak RSS | stitch seconds | stitch peak RSS |
| ---: | --- | ---: | ---: | ---: | ---: |
| 894 | thread12, no terminal completion | 0.312 | 10,848,256 | 0.207 | 7,577,600 |
| 895 | thread12 + terminal4/support1 | 0.333 | 10,848,256 | 0.228 | 7,817,216 |
| 870 | TransLiG | 0.769 | 30,949,376 | - | - |
| 870 | rnaSPAdes | 1.499 | 81,264,640 | - | - |
| 870 | Trinity | 44.862 | 659,087,360 | - | - |

Cycle895 remains `2.31x` faster than TransLiG, `4.50x` faster than rnaSPAdes,
and `134.6x` faster than Trinity. Pipeline RSS is unchanged and remains the
lowest row.

## Decision

The requested three sequence-recovery metrics now match Trinity, but this is
not yet a default/SOTA claim. MinTx emits 158 records per seed on average, and
the legacy spacer packs account for all nine uncontained records.

Cycle896 will select a residual set of phase-distinct materialized paths,
suppress their contained source fragments and N-separated packs, and target
roughly three transcript records per output gene group while preserving the
three `1.000` recovery metrics.
