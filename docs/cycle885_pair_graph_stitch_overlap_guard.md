# Cycle885 selected-pack stitch overlap guard

Cycle884 improved pair-graph pack fragmentation by stitching selected fragment
packs that still had read-pair links between them. Cycle885 adds a transcript
path-shape guard: stitched selected-pack candidates now recompute exact
terminal-overlap shape across the final stitched record parts, and an optional
threshold can reject stitches that have too little overlap evidence.

## Implementation

Updated `bench/materialize_pair_graph_isoform_packs.py`.

- Added `--min-selected-pack-stitch-overlap-edges`, default `0`.
- Recomputed `contained_record_pairs`, `terminal_overlap_edges`,
  `max_terminal_overlap_bases`, `max_overlap_path_records`, and
  `overlap_path_fraction` for the final stitched candidate rather than summing
  member-pack diagnostics.
- Added summary fields:
  `min_selected_pack_stitch_overlap_edges` and
  `selected_pack_stitch_overlap_filtered`.
- Stitches that fail the overlap threshold are reported as
  `stitch_overlap_filtered`; their member packs are not consumed, so the
  original selected packs can still be materialized.

This moves the stitch prototype closer to path-based transcript assemblers:
mate-pair links nominate candidate pack components, while terminal-overlap
shape can be used as a guard before treating the component as one transcript
path.

## Verification

```bash
python3 -m py_compile \
  bench/materialize_pair_graph_isoform_packs.py \
  bench/test_materialize_pair_graph_isoform_packs.py
python3 -m unittest bench.test_materialize_pair_graph_isoform_packs
```

Added a regression test where read-pair links propose a stitch but the exact
terminal-overlap threshold rejects it, leaving the original selected packs
available.

## Cycle885 run

Two-seed synthetic panel, using the Cycle884 selected-pack stitch settings plus
the new overlap guard.

```bash
python3 bench/materialize_pair_graph_isoform_packs.py \
  --assembly work/cycle814_mintx_isoform_clean_compare/mintx_isoform_clean.fa \
  --left work/cycle775_gene_isoform_split_sota/data/isoform_1.fq \
  --right work/cycle775_gene_isoform_split_sota/data/isoform_2.fq \
  --out work/cycle885_pair_graph_stitch_overlap_guard/seed773_overlap1.fa \
  --detail-out work/cycle885_pair_graph_stitch_overlap_guard/seed773_overlap1.tsv \
  --summary-out work/cycle885_pair_graph_stitch_overlap_guard/seed773_overlap1.summary.tsv \
  -k 25 --min-anchor-kmers 3 --min-pack-records 3 --max-pack-records 4 \
  --max-packs-per-group 3 --min-linked-pair-fraction 0.5 \
  --min-total-pair-link-reads 1 --max-selected-jaccard 0.8 \
  --max-selected-union-records 5 --stitch-selected-packs \
  --min-selected-pack-stitch-links 1 \
  --min-selected-pack-stitch-overlap-edges 1 --spacer-bases 100
```

The seed7 run and overlap-edge threshold `2` used the same command shape.

Leaderboard command:

```bash
python3 bench/build_multi_hit_gene_isoform_leaderboard.py \
  --manifest work/cycle885_pair_graph_stitch_overlap_guard/manifest.tsv \
  --outdir work/cycle885_pair_graph_stitch_overlap_guard/eval \
  --summary-out work/cycle885_pair_graph_stitch_overlap_guard/cycle885_summary.tsv \
  --leaderboard-out work/cycle885_pair_graph_stitch_overlap_guard/cycle885_leaderboard.tsv \
  --quality-metric eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction \
  -k 25 --coverage-hit-min-transcript-kmer-fraction 0.90
```

## Cycle-numbered comparison

| cycle / mode | complete transcript recall | single-record supported tx | mean transcript coverage | records / supported tx | extra records / supported tx | purity | split |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cycle874 pair-graph union5 | 1.000 | 0.583 | 0.963 | 1.458 | 0.458 | 1.000 | 0.000 |
| Cycle884 selected-pack stitch links >= 1 | 1.000 | 0.708 | 0.963 | 1.312 | 0.312 | 1.000 | 0.000 |
| Cycle884 selected-pack stitch links >= 2 | 1.000 | 0.708 | 0.963 | 1.312 | 0.312 | 1.000 | 0.000 |
| Cycle885 stitch + overlap edges >= 1 | 1.000 | 0.708 | 0.963 | 1.312 | 0.312 | 1.000 | 0.000 |
| Cycle885 stitch + overlap edges >= 2 | 1.000 | 0.708 | 0.963 | 1.312 | 0.312 | 1.000 | 0.000 |

Materializer diagnostics:

| cycle / mode | seed | output records | selected output records | stitched output records | stitched member packs | overlap-filtered stitches |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Cycle885 overlap edges >= 1 | 773 | 61 | 8 | 8 | 24 | 0 |
| Cycle885 overlap edges >= 1 | 7 | 62 | 8 | 8 | 24 | 0 |
| Cycle885 overlap edges >= 2 | 773 | 61 | 8 | 8 | 24 | 0 |
| Cycle885 overlap edges >= 2 | 7 | 64 | 10 | 7 | 21 | 1 |

## Interpretation

The overlap guard preserves Cycle884's two-seed quality improvement. On seed7,
the stricter `>=2` threshold rejects one low-overlap stitched component, falls
back to materializing its member packs, and leaves the transcript-level
leaderboard unchanged. That is a useful safety behavior: the guard can reduce
over-aggressive stitching risk without losing the observed single-record
support gain on this panel.

Next step: broaden validation beyond this two-seed panel and measure chimeric
or multi-gene/copy-group risk for the stitched records specifically. If those
checks stay clean, the overlap-guarded stitch should be promoted from materializer
probe toward the main MinTx default path.

