# Cycle896 residual isoform selection

Cycle895 matched Trinity on the three requested continuous-full metrics but
emitted 158 records per seed on average. Cycle896 selects a phase-distinct
residual path set and suppresses the source fragments and N-separated packs it
replaces.

## Implementation

`--residual-select-materialized-paths` groups exact-overlap and read-thread
paths by output gene. It greedily selects at most
`--max-materialized-paths-per-group` records using only assembled sequence and
read-derived path scores:

1. maximize canonical k-mers not represented by paths already selected for the
   group;
2. prefer longer paths on a residual-k-mer tie;
3. prefer higher minimum and total ordered-thread support;
4. use the output ID only as a deterministic final tie-break.

This preserves alternative cassette paths rather than selecting only the three
longest, which recover just 0.667 and 0.792 exact recall on the two seeds.

`--materialized-paths-only` suppresses source and pack records for groups with
selected paths. Groups without a materialized path retain their source records
as a fallback. The output therefore never becomes empty merely because a
component lacks thread evidence.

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

The Rust test covers residual selection of three phase-distinct paths sharing a
common core. Debug and release FASTA SHA-1 checksums match for both seeds.

## Selection result

| Cycle | seed | candidate paths | selected paths | source records suppressed | pack records suppressed | output records |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 896 | 773 | 93 | 24 | 53 | 8 | 24 |
| 896 | 7 | 98 | 24 | 54 | 10 | 24 |

Each seed has eight output gene groups and three selected isoform paths per
group. The residual selector removes 143 unselected materialized candidates,
all source fragments, and all N-separated packs.

## Tool comparison

The two-seed panel contains 48 truth isoforms.

| Cycle | tool | mean records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | seconds | peak RSS bytes |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 896 | MinTx residual3 | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 0.344 | 10,848,256 |
| 870 | Trinity | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 44.862 | 659,087,360 |
| 870 | TransLiG | 22 | 0.896 | 0.896 | 0.896 | 0.022 | 0.769 | 30,949,376 |
| 870 | rnaSPAdes | 13.5 | 0.458 | 0.542 | 0.541 | 0.033 | 1.499 | 81,264,640 |
| 870 | RNA-Bloom | 23.5 | 0.396 | 0.875 | 0.920 | 0.043 | 5.378 | 887,169,024 |

MinTx now matches Trinity on all three requested sequence metrics, record count,
and zero chimeric rate on this panel. It is `130.4x` faster than Trinity,
`4.36x` faster than rnaSPAdes, and `2.24x` faster than TransLiG. Peak RSS is
`60.8x` below Trinity and `7.49x` below rnaSPAdes.

K-mer precision, k-mer recall, full interval union, and isoform inflation are
all `1.000`.

## Gene and isoform calls

Both seeds independently report:

| Cycle | output gene groups | output isoforms | assigned fraction | gene purity | gene merge | truth gene split | transcript call recall | complete multi-isoform genes | same-gene pair recall | same-output pair precision |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 896 | 8 | 24 | 1.000 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |

Thus the sequence gain is not produced by collapsing all isoforms into a gene
pack or by emitting many redundant records.

## Safety

All 48 selected records are assigned, wholly truth-contained, and restricted
to one truth gene. There are zero uncontained records, zero chimeric records,
and zero multi-truth-gene records. The strict materialized-record gate passes.

## Resources

The selected release setting uses one warm-up and three measurements per seed.

| Cycle | mode | pipeline seconds | pipeline peak RSS | stitch seconds | stitch peak RSS |
| ---: | --- | ---: | ---: | ---: | ---: |
| 895 | full candidate pool | 0.333 | 10,848,256 | 0.228 | 7,817,216 |
| 896 | residual3, paths only | 0.344 | 10,848,256 | 0.238 | 8,495,104 |

Residual selection adds about 0.011 seconds and does not change the pipeline RSS
peak.

## Decision

Cycle896 reaches the requested Trinity-level quality on the development panel
while preserving MinTx's speed and RAM advantages. It is not yet a project-wide
default claim because the path pipeline is still an opt-in `mintx stitch`
configuration and support-one terminal completion has not passed error/coverage
holdouts.

Cycle897 will package these controls as the default stitch preset and integrate
the stage into normal assembly output. Subsequent cycles will run locked
species, coverage, read-length, and error holdouts before promoting the result
as generalized SOTA behavior.
