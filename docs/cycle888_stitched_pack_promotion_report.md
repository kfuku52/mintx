# Cycle888 stitched-pack promotion report

Cycle887 added a panel-level safety gate for stitched pair-graph records.
Cycle888 adds a promotion report that combines that safety gate with
gene/isoform leaderboard deltas. This lets each stitched-pack configuration be
ranked by both quality movement and stitched-record safety before it is promoted
to broader validation or a default path.

## Implementation

Added `bench/summarize_stitched_pack_promotion.py`.

- Reads a gene/isoform tool leaderboard.
- Selects `--baseline-label` and `--candidate-label`.
- Reads a stitched safety panel summary from
  `bench/summarize_stitched_pack_safety_panel.py`.
- Writes one promotion TSV row with:
  - complete transcript recall delta
  - single-record supported transcript delta
  - records/extra-records per supported transcript deltas
  - purity/split checks
  - stitched safety gate values
  - `promote` and `reasons`

The default rule promotes only when the safety gate passes, single-record
support meets the requested minimum delta, complete recall/purity do not
regress, split does not increase, and records/extra-records per supported
transcript do not regress.

Added `bench/test_summarize_stitched_pack_promotion.py` with pass and failed
safety-gate regressions.

## Verification

```bash
python3 -m py_compile \
  bench/summarize_stitched_pack_safety_panel.py \
  bench/summarize_stitched_pack_promotion.py \
  bench/test_summarize_stitched_pack_safety_panel.py \
  bench/test_summarize_stitched_pack_promotion.py
python3 -m unittest \
  bench.test_summarize_stitched_pack_safety_panel \
  bench.test_summarize_stitched_pack_promotion
```

## Cycle888 promotion run

Compared the two Cycle886 overlap-guarded stitch settings and joined the
Cycle887 safety panel gate:

```bash
python3 bench/summarize_stitched_pack_promotion.py \
  --leaderboard work/cycle886_stitched_safety_summary/cycle886_leaderboard.tsv \
  --baseline-label mintx_cycle886_stitch_overlap1 \
  --candidate-label mintx_cycle886_stitch_overlap2 \
  --safety-summary work/cycle887_stitched_safety_gate/cycle887_panel_summary.tsv \
  --out work/cycle887_stitched_safety_gate/cycle888_overlap2_promotion.tsv \
  --min-single-record-delta 0
```

## Cycle-numbered performance comparison

Cycle888 does not change assembly behavior. It formalizes promotion reporting
for the Cycle886 overlap-guarded stitch candidates.

| cycle / mode | complete transcript recall | single-record supported tx | mean transcript coverage | records / supported tx | extra records / supported tx | purity | split |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cycle874 pair-graph union5 | 1.000 | 0.583 | 0.963 | 1.458 | 0.458 | 1.000 | 0.000 |
| Cycle886 stitch + overlap >= 1 | 1.000 | 0.708 | 0.963 | 1.312 | 0.312 | 1.000 | 0.000 |
| Cycle886 stitch + overlap >= 2 | 1.000 | 0.708 | 0.963 | 1.312 | 0.312 | 1.000 | 0.000 |

## Cycle888 promotion table

| candidate | baseline | delta complete recall | delta single-record tx | delta records/tx | safety stitched records | safety multi-truth-gene records | safety gate | promote | reasons |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Cycle886 overlap >= 2 | Cycle886 overlap >= 1 | 0.000 | 0.000 | 0.000 | 31 | 0 | 1 | 1 |  |

## Interpretation

Overlap `>=2` is performance-neutral versus overlap `>=1` on the current
two-seed panel, but it is the safer broad-validation candidate because Cycle885
showed it can reject a low-overlap seed7 stitch while preserving the leaderboard
metrics. The Cycle887 safety gate passes strictly: `31` stitched records, all
assigned, `0` multi-truth-gene records.

This cycle does not claim SOTA. It moves the stitched-pack work from an
encouraging local improvement to a gated promotion candidate. The next cycle
should run overlap `>=2` on a broader species/seed panel and require this same
promotion report to pass before integrating the behavior into the main MinTx
path.

