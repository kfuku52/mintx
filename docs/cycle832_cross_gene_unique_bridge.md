# Cycle832 cross-gene unique bridge diagnostics

Cycle832 added a cross-gene uniqueness guard and diagnostics to the
read-derived bridge patch prototype.

The idea was to test a truth-free safety filter: if a candidate's novel k-mers
are already present in other output genes, it is more likely to be a shared
repeat, paralogous sequence, or cross-gene artifact. Such candidates should be
down-ranked or rejected before MinTx uses this logic as default behavior.

## Implementation

`bench/materialize_read_bridge_patches.py` now computes, for each candidate:

- `unique_novel_kmers`: candidate k-mers absent from the current output gene
  and absent from all other output genes.
- `other_gene_novel_kmers`: candidate k-mers absent from the current output
  gene but present in at least one other output gene.

The candidate TSV and gene summary TSV include these fields, and the CLI now
supports:

```
--min-unique-novel-kmers N
```

## Evaluation

Cycle832 used the Cycle830 all-gene scan settings plus:

```
--min-unique-novel-kmers 20
```

Quality metric:
`eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall`
with `--coverage-hit-min-transcript-kmer-fraction 0.95`.

| cycle | dataset | profile | patch records | strict95 complete call recall | mean supported transcript fraction | called transcript recall | overcall rate |
|---:|---|---|---:|---:|---:|---:|---:|
| 817 | seed773 | mintx_isoform_clean baseline | 0 | 0.500 | 0.9707 | 0.9167 | 0.5000 |
| 830 | seed773 | scan all rel05 | 19 | 1.000 | 0.9957 | 1.0000 | 0.6667 |
| 832 | seed773 | scan all unique20 | 19 | 1.000 | 0.9957 | 1.0000 | 0.6667 |
| 817 | seed7 | mintx_isoform_clean baseline | 0 | 0.750 | 0.9653 | 0.8750 | 0.6667 |
| 830 | seed7 | scan all rel05 | 19 | 1.000 | 0.9956 | 1.0000 | 0.6667 |
| 832 | seed7 | scan all unique20 | 19 | 1.000 | 0.9956 | 1.0000 | 0.6667 |

## Result

The filter did not reduce patch count on this panel: all selected candidates
already had zero `other_gene_novel_kmers`. This is a negative result for patch
count reduction, but a useful safety result:

- the current successful bridge candidates are gene-specific by assembly k-mer
  context,
- cross-gene uniqueness is now available as a guard for larger/messier panels,
- the remaining over-emission problem must be addressed with a different
  signal, likely paired-end/local gap explanation rather than global
  cross-gene k-mer sharing.

## Verification

```
python3 -m unittest bench.test_materialize_read_bridge_patches bench.test_materialize_truth_bridge_patches bench.test_probe_strict95_bridge_read_support bench.test_summarize_coverage_hit_stitch_targets bench.test_evaluate_gene_isoform_calls bench.test_build_multi_hit_gene_isoform_leaderboard bench.test_materialize_group_local_overlap_stitches bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/materialize_read_bridge_patches.py bench/materialize_truth_bridge_patches.py bench/probe_strict95_bridge_read_support.py bench/summarize_coverage_hit_stitch_targets.py bench/evaluate_gene_isoform_calls.py bench/build_multi_hit_gene_isoform_leaderboard.py bench/materialize_group_local_overlap_stitches.py bench/summarize_tool_leaderboard.py bench/compare.py
python3 bench/build_multi_hit_gene_isoform_leaderboard.py --manifest work/cycle832_cross_gene_unique_bridge/manifest.tsv --outdir work/cycle832_cross_gene_unique_bridge/eval --summary-out work/cycle832_cross_gene_unique_bridge/cycle832_summary.tsv --leaderboard-out work/cycle832_cross_gene_unique_bridge/cycle832_leaderboard.tsv --quality-metric eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
```
