# Cycle827 truth bridge patch upper bound

Cycle827 tested a truth-assisted upper bound for the current strict95
multi-isoform deficit. This is not a runtime MinTx feature: it uses the
truth transcript sequence at the already-diagnosed internal gap spans and
appends one short `MinTx_c*_g*_i*` patch record per missing bridge.

The goal was to answer whether the Cycle823-Cycle826 diagnosis is sufficient:
if the missing 47-48 bp internal bridge patches are present, does strict95
gene/isoform completion recover?

## Patch materialization

`bench/materialize_truth_bridge_patches.py` appends patch records from
`near_target_main_internal_spans`. A span `start-end` is interpreted as
inclusive k-mer starts, so the emitted truth sequence is:

```
truth[start : end + k]
```

The script assigns the next isoform ID within each output gene and suppresses
duplicate patch sequences only within the same output gene.

| cycle | dataset | input records | target rows | patch records | output records | skipped missing truth | skipped duplicates |
|---:|---|---:|---:|---:|---:|---:|---:|
| 827 | seed773 | 53 | 4 | 7 | 60 | 0 | 0 |
| 827 | seed7 | 54 | 2 | 3 | 57 | 0 | 0 |

## Strict95 comparison

Quality metric:
`eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall`
with `--coverage-hit-min-transcript-kmer-fraction 0.95`.

| cycle | dataset | tool/profile | strict95 complete call recall | mean best isoform fraction | mean supported transcript fraction |
|---:|---|---|---:|---:|---:|
| 817 | seed773 | mintx_isoform_clean baseline | 0.500 | 0.708 | 0.9707 |
| 827 | seed773 | mintx_truth_bridge_patch upper bound | 1.000 | 1.000 | 0.9775 |
| 817 | seed7 | mintx_isoform_clean baseline | 0.750 | 0.875 | 0.9653 |
| 827 | seed7 | mintx_truth_bridge_patch upper bound | 1.000 | 1.000 | 0.9691 |

The upper-bound patch records close the strict95 complete-call gap on both
seeds. This supports the current diagnosis: the remaining failure is dominated
by short internal bridge/patch sequence recovery, not by the evaluator or by
gene/isoform naming alone.

The next implementation cycle should make this truth-free by deriving the
same short bridge patches from read support around the diagnosed internal
gaps, with conservative per-gene containment and chimera guards before adding
records to the default assembly.

## Verification

```
python3 -m unittest bench.test_materialize_truth_bridge_patches bench.test_probe_strict95_bridge_read_support bench.test_summarize_coverage_hit_stitch_targets bench.test_evaluate_gene_isoform_calls bench.test_build_multi_hit_gene_isoform_leaderboard bench.test_materialize_group_local_overlap_stitches bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/materialize_truth_bridge_patches.py bench/probe_strict95_bridge_read_support.py bench/summarize_coverage_hit_stitch_targets.py bench/evaluate_gene_isoform_calls.py bench/build_multi_hit_gene_isoform_leaderboard.py bench/materialize_group_local_overlap_stitches.py bench/summarize_tool_leaderboard.py bench/compare.py
python3 bench/build_multi_hit_gene_isoform_leaderboard.py --manifest work/cycle827_truth_bridge_upper_bound/manifest.tsv --outdir work/cycle827_truth_bridge_upper_bound/eval --summary-out work/cycle827_truth_bridge_upper_bound/cycle827_summary.tsv --leaderboard-out work/cycle827_truth_bridge_upper_bound/cycle827_leaderboard.tsv --quality-metric eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall -k 25 --coverage-hit-min-transcript-kmer-fraction 0.95
```
