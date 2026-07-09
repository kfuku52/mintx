# Cycle883 selected pack k-mer redundancy filter

Cycle882 showed that suppressing original source records used by materialized
pair-graph packs compacts the FASTA but does not improve transcript-level
fragmentation metrics. Cycle883 tested the next truth-free hypothesis: the
remaining redundant pack records might be near-duplicate sequence/k-mer
representations of already selected packs.

## Implementation

Updated `bench/materialize_pair_graph_isoform_packs.py`.

- Added `--max-selected-pack-kmer-jaccard`, default `1.0`, to cap the k-mer
  Jaccard similarity of each selected effective pack against earlier selected
  effective packs from the same output gene.
- Added detail column `selected_pack_max_prior_kmer_jaccard`.
- Added summary fields `max_selected_pack_kmer_jaccard` and
  `selected_pack_kmer_jaccard_filtered`.
- Filtering happens after effective pack records are assigned and before FASTA
  materialization, so it can see the actual sequence parts that would be
  emitted.

The default value keeps existing behavior unchanged; the option is a diagnostic
and tuning guard, not a promoted default.

## Verification

```bash
python3 -m py_compile \
  bench/materialize_pair_graph_isoform_packs.py \
  bench/test_materialize_pair_graph_isoform_packs.py
python3 -m unittest bench.test_materialize_pair_graph_isoform_packs
```

Added a regression test where two different record sets have strongly
overlapping pack k-mer content. With
`--max-selected-pack-kmer-jaccard 0.5`, the second selected pack is marked
`selection_pack_kmer_jaccard_filtered`.

## Cycle883 run

Two-seed synthetic panel, using the same pair-graph pack settings as Cycle874
union5. `jaccard095` and `jaccard085` are the intended safe probes; `jaccard050`
is a stress diagnostic to see what happens when the filter actually fires.

```bash
python3 bench/materialize_pair_graph_isoform_packs.py \
  --assembly work/cycle814_mintx_isoform_clean_compare/mintx_isoform_clean.fa \
  --left work/cycle775_gene_isoform_split_sota/data/isoform_1.fq \
  --right work/cycle775_gene_isoform_split_sota/data/isoform_2.fq \
  --out work/cycle883_pair_graph_pack_kmer_jaccard/seed773_jaccard095.fa \
  --detail-out work/cycle883_pair_graph_pack_kmer_jaccard/seed773_jaccard095.tsv \
  --summary-out work/cycle883_pair_graph_pack_kmer_jaccard/seed773_jaccard095.summary.tsv \
  -k 25 --min-anchor-kmers 3 --min-pack-records 3 --max-pack-records 4 \
  --max-packs-per-group 3 --min-linked-pair-fraction 0.5 \
  --min-total-pair-link-reads 1 --max-selected-jaccard 0.8 \
  --max-selected-union-records 5 --max-selected-pack-kmer-jaccard 0.95 \
  --spacer-bases 100
```

The seed7 and lower-threshold runs used the same command shape with the
corresponding seed inputs and Jaccard thresholds.

Leaderboard command:

```bash
python3 bench/build_multi_hit_gene_isoform_leaderboard.py \
  --manifest work/cycle883_pair_graph_pack_kmer_jaccard/manifest.tsv \
  --outdir work/cycle883_pair_graph_pack_kmer_jaccard/eval \
  --summary-out work/cycle883_pair_graph_pack_kmer_jaccard/cycle883_summary.tsv \
  --leaderboard-out work/cycle883_pair_graph_pack_kmer_jaccard/cycle883_leaderboard.tsv \
  --quality-metric eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction \
  -k 25 --coverage-hit-min-transcript-kmer-fraction 0.90
```

## Cycle-numbered comparison

| cycle / mode | complete transcript recall | single-record supported tx | mean transcript coverage | records / supported tx | extra records / supported tx | purity | split |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cycle874 pair-graph union5 | 1.000 | 0.583 | 0.963 | 1.458 | 0.458 | 1.000 | 0.000 |
| Cycle882 suppress pack source records | 1.000 | 0.583 | 0.963 | 1.458 | 0.458 | 1.000 | 0.000 |
| Cycle883 pack k-mer Jaccard 0.95 | 1.000 | 0.583 | 0.963 | 1.458 | 0.458 | 1.000 | 0.000 |
| Cycle883 pack k-mer Jaccard 0.85 | 1.000 | 0.583 | 0.963 | 1.458 | 0.458 | 1.000 | 0.000 |
| Cycle883 pack k-mer Jaccard 0.50 diagnostic | 1.000 | 0.375 | 0.963 | 1.708 | 0.708 | 1.000 | 0.000 |

Materializer diagnostics:

| cycle / mode | seed | output records | selected packs | k-mer Jaccard filtered packs | max selected prior pack k-mer Jaccard |
| --- | --- | ---: | ---: | ---: | ---: |
| Cycle883 Jaccard 0.95 | 773 | 77 | 24 | 0 | 0.775 |
| Cycle883 Jaccard 0.95 | 7 | 78 | 24 | 0 | 0.735 |
| Cycle883 Jaccard 0.85 | 773 | 77 | 24 | 0 | 0.775 |
| Cycle883 Jaccard 0.85 | 7 | 78 | 24 | 0 | 0.735 |
| Cycle883 Jaccard 0.50 | 773 | 61 | 8 | 16 | 0.775 |
| Cycle883 Jaccard 0.50 | 7 | 63 | 9 | 15 | 0.735 |

## Interpretation

The safe thresholds did not fire because selected pack k-mer overlap stays below
0.85 on this panel. Forcing the filter to fire at 0.50 reduces emitted packs,
but it makes the single-record transcript metric worse. That means the Cycle874
to Cycle882 residual redundancy is not mainly near-duplicate pack sequence
content. It is more likely that multiple different fragment packs are each
covering different parts of the same truth transcript, so removing pack-like
sequence similarity discards useful pieces instead of merging them.

Next target: pack-to-pack stitching/ordering evidence, not pack-to-pack
deduplication. The useful signal is likely between selected packs that share a
truth transcript but have only moderate k-mer overlap, so the next truth-free
probe should inspect mate-pair links and terminal overlaps between selected
packs and try to emit one ordered isoform path instead of multiple fragment
packs.

