# Cycle884 selected pack stitching

Cycle883 showed that selected-pack redundancy is not mostly near-duplicate
sequence content: k-mer Jaccard filtering either does nothing or removes useful
partial packs. Cycle884 therefore tests a different truth-free rule inspired by
path-based transcript assemblers: when selected partial isoform packs still have
read-pair evidence between them, emit one stitched candidate for that connected
selected-pack component instead of separate fragment packs.

## Implementation

Updated `bench/materialize_pair_graph_isoform_packs.py`.

- Added `--stitch-selected-packs`.
- Added `--min-selected-pack-stitch-links`, default `1`.
- After selected packs pass existing record-set, union-size, effective-record,
  and pack-k-mer filters, the materializer builds a graph over selected packs.
  An edge exists when read-pair links between the effective record sets meet the
  configured threshold.
- Each connected selected-pack component with at least two members is emitted as
  one synthetic pack candidate using ordered unique effective records.
- Original member rows are marked `stitched_member`; the emitted row is marked
  `selected`.
- Added summary fields:
  `stitch_selected_packs`, `min_selected_pack_stitch_links`,
  `stitched_pack_records`, and `stitched_pack_members`.

This is still an opt-in materializer probe. It intentionally does not promote a
default until it has broader cross-species and chimeric-risk validation.

## Verification

```bash
python3 -m py_compile \
  bench/materialize_pair_graph_isoform_packs.py \
  bench/test_materialize_pair_graph_isoform_packs.py
python3 -m unittest bench.test_materialize_pair_graph_isoform_packs
```

Added a regression test where two selected packs are connected by a bridging
read-pair link and are emitted as one stitched selected record.

## Cycle884 run

Two-seed synthetic panel, using the Cycle874 union5 pair-graph settings with
`--stitch-selected-packs`.

```bash
python3 bench/materialize_pair_graph_isoform_packs.py \
  --assembly work/cycle814_mintx_isoform_clean_compare/mintx_isoform_clean.fa \
  --left work/cycle775_gene_isoform_split_sota/data/isoform_1.fq \
  --right work/cycle775_gene_isoform_split_sota/data/isoform_2.fq \
  --out work/cycle884_pair_graph_pack_stitch/seed773_stitch1.fa \
  --detail-out work/cycle884_pair_graph_pack_stitch/seed773_stitch1.tsv \
  --summary-out work/cycle884_pair_graph_pack_stitch/seed773_stitch1.summary.tsv \
  -k 25 --min-anchor-kmers 3 --min-pack-records 3 --max-pack-records 4 \
  --max-packs-per-group 3 --min-linked-pair-fraction 0.5 \
  --min-total-pair-link-reads 1 --max-selected-jaccard 0.8 \
  --max-selected-union-records 5 --stitch-selected-packs \
  --min-selected-pack-stitch-links 1 --spacer-bases 100
```

The seed7 run and the `minlinks=2` threshold run used the same command shape.

Leaderboard command:

```bash
python3 bench/build_multi_hit_gene_isoform_leaderboard.py \
  --manifest work/cycle884_pair_graph_pack_stitch/manifest.tsv \
  --outdir work/cycle884_pair_graph_pack_stitch/eval \
  --summary-out work/cycle884_pair_graph_pack_stitch/cycle884_summary.tsv \
  --leaderboard-out work/cycle884_pair_graph_pack_stitch/cycle884_leaderboard.tsv \
  --quality-metric eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction \
  -k 25 --coverage-hit-min-transcript-kmer-fraction 0.90
```

## Cycle-numbered comparison

| cycle / mode | complete transcript recall | single-record supported tx | mean transcript coverage | records / supported tx | extra records / supported tx | purity | split |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cycle874 pair-graph union5 | 1.000 | 0.583 | 0.963 | 1.458 | 0.458 | 1.000 | 0.000 |
| Cycle882 suppress pack source records | 1.000 | 0.583 | 0.963 | 1.458 | 0.458 | 1.000 | 0.000 |
| Cycle883 pack k-mer Jaccard 0.85 | 1.000 | 0.583 | 0.963 | 1.458 | 0.458 | 1.000 | 0.000 |
| Cycle883 pack k-mer Jaccard 0.95 | 1.000 | 0.583 | 0.963 | 1.458 | 0.458 | 1.000 | 0.000 |
| Cycle884 selected-pack stitch links >= 1 | 1.000 | 0.708 | 0.963 | 1.312 | 0.312 | 1.000 | 0.000 |
| Cycle884 selected-pack stitch links >= 2 | 1.000 | 0.708 | 0.963 | 1.312 | 0.312 | 1.000 | 0.000 |

Materializer diagnostics:

| cycle / mode | seed | output records | selected output records | stitched member packs | stitched output records |
| --- | --- | ---: | ---: | ---: | ---: |
| Cycle884 stitch links >= 1 | 773 | 61 | 8 | 24 | 8 |
| Cycle884 stitch links >= 1 | 7 | 62 | 8 | 24 | 8 |
| Cycle884 stitch links >= 2 | 773 | 61 | 8 | 24 | 8 |
| Cycle884 stitch links >= 2 | 7 | 62 | 8 | 24 | 8 |

## Interpretation

This is the first pair-graph pack cycle in the recent series that moves the
fragmentation metric in the desired direction without reducing complete
transcript recall or gene/isoform purity on the two-seed panel. The selected
pack stitch converts 24 fragment pack members per seed into 8 stitched output
records, improving single-record supported transcript fraction from `0.583` to
`0.708` and reducing extra records per supported transcript from `0.458` to
`0.312`.

The unchanged `minlinks=1` and `minlinks=2` rows suggest these selected-pack
components have more than one read-pair bridge, at least on this synthetic
panel. Before promotion, the next cycles should broaden this to more species,
seeds, and chimeric-risk diagnostics, then add ordering/overlap constraints so
the stitch is more transcript-like than a generic gene-level concatenation.

