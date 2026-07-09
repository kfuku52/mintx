# Cycle887 stitched safety panel gate

Cycle886 added stitched-record-specific safety summaries. Cycle887 turns those
per-sample summaries into a panel-level gate so selected-pack stitching can be
validated on broader species/seed panels without manual table inspection.

## Implementation

Added `bench/summarize_stitched_pack_safety_panel.py`.

- Accepts multiple `bench/summarize_stitched_pack_records.py` summary TSVs via
  repeated `--summary`, either as `path` or `label=path`.
- Writes one per-sample detail TSV with pass/fail status.
- Writes one panel summary TSV with stitched-record totals, weighted mean
  best-hit fractions, multi-truth-gene totals/rates, overlap ranges, and gate
  status.
- Gate knobs:
  - `--max-multi-truth-gene-records`
  - `--max-multi-truth-gene-fraction`
  - `--min-assigned-fraction`

Added `bench/test_summarize_stitched_pack_safety_panel.py` to cover a failing
multi-truth-gene sample and weighted aggregation.

## Verification

```bash
python3 -m py_compile \
  bench/summarize_stitched_pack_records.py \
  bench/summarize_stitched_pack_safety_panel.py \
  bench/test_summarize_stitched_pack_records.py \
  bench/test_summarize_stitched_pack_safety_panel.py
python3 -m unittest \
  bench.test_summarize_stitched_pack_records \
  bench.test_summarize_stitched_pack_safety_panel
```

## Cycle887 gate run

Aggregated the four Cycle886 stitched summaries: seed773/seed7 at overlap guard
thresholds 1 and 2.

```bash
python3 bench/summarize_stitched_pack_safety_panel.py \
  --summary seed773_overlap1=work/cycle886_stitched_safety_summary/seed773_overlap1.stitched.summary.tsv \
  --summary seed7_overlap1=work/cycle886_stitched_safety_summary/seed7_overlap1.stitched.summary.tsv \
  --summary seed773_overlap2=work/cycle886_stitched_safety_summary/seed773_overlap2.stitched.summary.tsv \
  --summary seed7_overlap2=work/cycle886_stitched_safety_summary/seed7_overlap2.stitched.summary.tsv \
  --out work/cycle887_stitched_safety_gate/cycle887_panel_detail.tsv \
  --summary-out work/cycle887_stitched_safety_gate/cycle887_panel_summary.tsv \
  --max-multi-truth-gene-records 0 \
  --max-multi-truth-gene-fraction 0 \
  --min-assigned-fraction 1.0
```

## Cycle-numbered performance comparison

No assembly behavior changed in Cycle887; this cycle adds a gate over Cycle886
stitched safety summaries.

| cycle / mode | complete transcript recall | single-record supported tx | mean transcript coverage | records / supported tx | extra records / supported tx | purity | split |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cycle874 pair-graph union5 | 1.000 | 0.583 | 0.963 | 1.458 | 0.458 | 1.000 | 0.000 |
| Cycle886 stitch + safety summary overlap >= 1 | 1.000 | 0.708 | 0.963 | 1.312 | 0.312 | 1.000 | 0.000 |
| Cycle886 stitch + safety summary overlap >= 2 | 1.000 | 0.708 | 0.963 | 1.312 | 0.312 | 1.000 | 0.000 |

## Cycle887 safety gate

| cycle / panel | samples | stitched records | assigned stitched | weighted best record k-mer fraction | weighted best transcript k-mer fraction | multi-truth-gene records | multi-truth-gene rate | max truth genes | max truth transcripts | overlap edge range | gate pass |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| Cycle887 Cycle886 two-seed x two-threshold gate | 4 | 31 | 31 | 1.000 | 0.947 | 0 | 0.000 | 1 | 3 | 1-2 | 1 |

## Interpretation

The strict gate passes on the current stitched safety panel: all 31 stitched
records are assigned, none has multi-truth-gene k-mer support, and the maximum
truth-gene count per stitched record is one. Multi-transcript support remains
universal, which is expected for within-gene isoform sharing and is not a
gene-level chimera signal.

This makes the next cycle straightforward: run the overlap-guarded stitch plus
this panel gate on broader species/seed panels. Promotion should require the
same strict zero multi-truth-gene gate while preserving the Cycle884-886
single-record supported transcript gain.

