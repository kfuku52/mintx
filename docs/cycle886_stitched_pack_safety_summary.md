# Cycle886 stitched-pack safety summary

Cycle885 kept the selected-pack stitch quality gain while adding an exact
terminal-overlap guard. Cycle886 adds the missing promotion diagnostic: stitched
output records are now identifiable in FASTA headers, and a new helper reports
truth-assignment risk for those stitched records specifically.

## Implementation

Updated `bench/materialize_pair_graph_isoform_packs.py`.

- Stitched outputs now include header fields:
  `pair_graph_stitched_pack=1`, `stitch_member_count`,
  `stitch_overlap_edges`, and `stitch_overlap_path_records`.
- Non-stitched pair-graph packs carry `pair_graph_stitched_pack=0`.
- Detail TSV rows now include `stitch_member_count`.

Added `bench/summarize_stitched_pack_records.py`.

- Reads assembly FASTA headers, truth FASTA, and
  `evaluate_gene_isoform_calls.py --per-record-out` rows.
- Emits stitched-record detail rows with best truth assignment plus direct
  k-mer support counts across all truth genes/transcripts.
- Emits a summary with stitched count, assigned count, mean best-hit fractions,
  multi-truth-gene records, multi-truth-transcript records, and overlap/member
  count ranges.

This is deliberately a stitched-record-specific safety check. The normal
leaderboard says whether the assembly improved; this helper says whether the
new stitched records look gene-chimeric.

## Verification

```bash
python3 -m py_compile \
  bench/materialize_pair_graph_isoform_packs.py \
  bench/summarize_stitched_pack_records.py \
  bench/test_materialize_pair_graph_isoform_packs.py \
  bench/test_summarize_stitched_pack_records.py
python3 -m unittest \
  bench.test_materialize_pair_graph_isoform_packs \
  bench.test_summarize_stitched_pack_records
```

Added a regression test where a stitched record contains k-mers from two truth
genes and is flagged as `kmer_multi_truth_gene=1`.

## Cycle886 run

Regenerated the two-seed synthetic selected-pack stitch panel so the FASTA
headers include the new stitched annotations, then reran the gene/isoform
leaderboard.

```bash
python3 bench/materialize_pair_graph_isoform_packs.py \
  --assembly work/cycle814_mintx_isoform_clean_compare/mintx_isoform_clean.fa \
  --left work/cycle775_gene_isoform_split_sota/data/isoform_1.fq \
  --right work/cycle775_gene_isoform_split_sota/data/isoform_2.fq \
  --out work/cycle886_stitched_safety_summary/seed773_overlap2.fa \
  --detail-out work/cycle886_stitched_safety_summary/seed773_overlap2.tsv \
  --summary-out work/cycle886_stitched_safety_summary/seed773_overlap2.summary.tsv \
  -k 25 --min-anchor-kmers 3 --min-pack-records 3 --max-pack-records 4 \
  --max-packs-per-group 3 --min-linked-pair-fraction 0.5 \
  --min-total-pair-link-reads 1 --max-selected-jaccard 0.8 \
  --max-selected-union-records 5 --stitch-selected-packs \
  --min-selected-pack-stitch-links 1 \
  --min-selected-pack-stitch-overlap-edges 2 --spacer-bases 100
```

Stitched-record safety summary example:

```bash
python3 bench/summarize_stitched_pack_records.py \
  --assembly work/cycle886_stitched_safety_summary/seed773_overlap2.fa \
  --truth work/cycle775_gene_isoform_split_sota/data/isoform.transcripts.fa \
  --per-record work/cycle886_stitched_safety_summary/eval/003_cycle817_seed773_mintx_cycle886_stitch_overlap2.gene_isoform.records.tsv \
  --out work/cycle886_stitched_safety_summary/seed773_overlap2.stitched.tsv \
  --summary-out work/cycle886_stitched_safety_summary/seed773_overlap2.stitched.summary.tsv \
  -k 25 --min-record-kmer-fraction 0.05
```

## Cycle-numbered comparison

| cycle / mode | complete transcript recall | single-record supported tx | mean transcript coverage | records / supported tx | extra records / supported tx | purity | split |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cycle874 pair-graph union5 | 1.000 | 0.583 | 0.963 | 1.458 | 0.458 | 1.000 | 0.000 |
| Cycle885 stitch + overlap edges >= 1 | 1.000 | 0.708 | 0.963 | 1.312 | 0.312 | 1.000 | 0.000 |
| Cycle885 stitch + overlap edges >= 2 | 1.000 | 0.708 | 0.963 | 1.312 | 0.312 | 1.000 | 0.000 |
| Cycle886 stitch + safety summary overlap >= 1 | 1.000 | 0.708 | 0.963 | 1.312 | 0.312 | 1.000 | 0.000 |
| Cycle886 stitch + safety summary overlap >= 2 | 1.000 | 0.708 | 0.963 | 1.312 | 0.312 | 1.000 | 0.000 |

## Stitched-record safety table

| cycle / mode | seed | stitched records | assigned stitched | mean best record k-mer fraction | mean best transcript k-mer fraction | multi-truth-gene records | multi-truth-transcript records | max truth genes | max truth transcripts | overlap edge range |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Cycle886 overlap >= 1 | 773 | 8 | 8 | 1.000 | 0.936 | 0 | 8 | 1 | 3 | 2-2 |
| Cycle886 overlap >= 1 | 7 | 8 | 8 | 1.000 | 0.948 | 0 | 8 | 1 | 3 | 1-2 |
| Cycle886 overlap >= 2 | 773 | 8 | 8 | 1.000 | 0.936 | 0 | 8 | 1 | 3 | 2-2 |
| Cycle886 overlap >= 2 | 7 | 7 | 7 | 1.000 | 0.971 | 0 | 7 | 1 | 3 | 2-2 |

## Interpretation

The new header annotations and stitched-record summary preserve Cycle885's
leaderboard metrics exactly. On this two-seed panel, stitched records show no
multi-truth-gene k-mer support at a 5% record-k-mer threshold, so there is no
gene-level chimera signal in the newly stitched records. All stitched records
support multiple truth transcripts, but the maximum truth-gene count is still
one; this is expected for within-gene isoform sharing rather than cross-gene
chimerism.

The stricter overlap `>=2` row removes one seed7 stitch and improves mean best
transcript fraction among the remaining stitched records from `0.948` to
`0.971`, while preserving the main leaderboard score. That makes overlap `>=2`
the safer candidate for broader validation.

Next step: run the overlap-guarded stitch on broader species/seed panels with
the stitched-record safety summary enabled, then promote only if the
multi-truth-gene count stays zero or near-zero while the single-record support
gain persists.

