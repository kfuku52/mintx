# Cycle829 read bridge guard

Cycle829 moved the Cycle828 read-derived bridge patch prototype closer to a
usable MinTx strategy by reducing over-emitted candidates while preserving the
strict95 gain.

The practical lesson is similar to transcript graph assemblers that keep
alternative paths but prune redundant path variants: high-support paths alone
miss low-abundance isoform-specific bridges, while unguarded novelty-first
ranking emits nearby shifted windows. Cycle829 keeps novelty-first discovery
and adds candidate-level guards.

## Changes

`bench/materialize_read_bridge_patches.py` now supports:

- `--min-relative-support`: optional per-length relative support floor.
- `--collapse-overlap-bases`: collapses selected candidate patches that have
  terminal overlap with an already selected candidate.

The overlap collapse applies only among newly selected read patch candidates.
Existing assembly records are still used only for containment checks, so a
valid bridge patch is not rejected merely because it shares terminal sequence
with an existing contig.

## Guarded settings

```
--min-anchor-kmers 2
--min-support 3
--min-novel-kmers 20
--candidate-multiplier 3
--collapse-overlap-bases 25
```

| cycle | dataset | profile | patch records | output records |
|---:|---|---|---:|---:|
| 828 | seed773 | read bridge novelty-first | 21 | 74 |
| 829 | seed773 | read bridge guard | 10 | 63 |
| 828 | seed7 | read bridge novelty-first | 9 | 63 |
| 829 | seed7 | read bridge guard | 5 | 59 |

## Strict95 comparison

Quality metric:
`eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall`
with `--coverage-hit-min-transcript-kmer-fraction 0.95`.

| cycle | dataset | profile | strict95 complete call recall | mean best isoform fraction | mean supported transcript fraction | group purity | merge rate |
|---:|---|---|---:|---:|---:|---:|---:|
| 817 | seed773 | mintx_isoform_clean baseline | 0.500 | 0.708 | 0.9707 | 1.000 | 0.000 |
| 827 | seed773 | truth bridge patch upper bound | 1.000 | 1.000 | 0.9775 | 1.000 | 0.000 |
| 828 | seed773 | read bridge novelty-first | 1.000 | 1.000 | 0.9775 | 1.000 | 0.000 |
| 829 | seed773 | read bridge guard | 1.000 | 1.000 | 0.9791 | 1.000 | 0.000 |
| 817 | seed7 | mintx_isoform_clean baseline | 0.750 | 0.875 | 0.9653 | 1.000 | 0.000 |
| 827 | seed7 | truth bridge patch upper bound | 1.000 | 1.000 | 0.9691 | 1.000 | 0.000 |
| 828 | seed7 | read bridge novelty-first | 1.000 | 1.000 | 0.9691 | 1.000 | 0.000 |
| 829 | seed7 | read bridge guard | 1.000 | 1.000 | 0.9708 | 1.000 | 0.000 |

The guarded version keeps the Cycle828 strict95 complete-call recovery while
cutting emitted patch records from 30 to 15 across the two seeds.

## Next step

The next cycle should move this from a truth-assisted diagnostic harness
toward MinTx proper. The key missing piece is selecting target output genes
without truth-derived `near_target_main_internal_spans`. A reasonable next
implementation target is a self-contained candidate finder that scans MinTx
output genes for near-complete isoform-like coverage gaps using read-derived
novel bridge windows, then emits guarded patch candidates only when they pass
same-component and cross-gene rejection checks.

## Verification

```
python3 -m unittest bench.test_materialize_read_bridge_patches bench.test_materialize_truth_bridge_patches bench.test_probe_strict95_bridge_read_support bench.test_summarize_coverage_hit_stitch_targets bench.test_evaluate_gene_isoform_calls bench.test_build_multi_hit_gene_isoform_leaderboard bench.test_materialize_group_local_overlap_stitches bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/materialize_read_bridge_patches.py bench/materialize_truth_bridge_patches.py bench/probe_strict95_bridge_read_support.py bench/summarize_coverage_hit_stitch_targets.py bench/evaluate_gene_isoform_calls.py bench/build_multi_hit_gene_isoform_leaderboard.py bench/materialize_group_local_overlap_stitches.py bench/summarize_tool_leaderboard.py bench/compare.py
python3 bench/build_multi_hit_gene_isoform_leaderboard.py --manifest work/cycle829_read_bridge_guard/manifest.tsv --outdir work/cycle829_read_bridge_guard/eval --summary-out work/cycle829_read_bridge_guard/cycle829_summary.tsv --leaderboard-out work/cycle829_read_bridge_guard/cycle829_leaderboard.tsv --quality-metric eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
```
