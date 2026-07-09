# Cycle824 internal gap spans

Cycle824 adds k-mer run spans to coverage-hit gap diagnostics. The diagnostic
now reports internal missing k-mer spans for top transcript hits, and
`bench/summarize_coverage_hit_stitch_targets.py` carries those spans into the
strict95 target table.

New target-summary column:

```text
near_target_internal_missing_spans
```

Each value is transcript-scoped:

```text
transcript:start-end[,start-end...]
```

Coordinates are k-mer start indices on the truth transcript in simulated
validation. They are diagnostic coordinates, not runtime MinTx inputs.

## Cycle-numbered comparison

Strict coverage-hit threshold: `0.95`.

| cycle | threshold | tool | coverage-hit complete multi-iso | coverage tx recall | full+contained | chimeric |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| 824 | 0.95 | trinity | 1.000 | 1.000 | 1.000 | 0.000 |
| 824 | 0.95 | translig | 1.000 | 1.000 | 0.896 | 0.022 |
| 824 | 0.95 | mintx_isoform_clean | 0.625 | 0.792 | 1.000 | 0.000 |

## Internal Gap Targets

| cycle | source | output gene | near-target transcripts | internal missing spans |
| --- | --- | --- | --- | --- |
| 824 | seed773 | MinTx_c0_g3 | g8_i3 | g8_i3:246-269 |
| 824 | seed773 | MinTx_c0_g6 | g6_i2,g6_i3 | g6_i2:79-101,512-512; g6_i3:211-233,476-476 |
| 824 | seed773 | MinTx_c0_g7 | g5_i3,g5_i2 | g5_i3:263-285; g5_i2:106-129 |
| 824 | seed773 | MinTx_c0_g8 | g3_i2,g3_i3 | g3_i2:116-139,488-488; g3_i3:261-284,470-470 |
| 824 | seed7 | MinTx_c0_g7 | g5_i2,g5_i3 | g5_i2:121-143,451-451; g5_i3:225-247,450-450 |
| 824 | seed7 | MinTx_c0_g8 | g6_i3 | g6_i3:263-286,488-488 |

## Interpretation

The strict95 gap is now localized to concrete k-mer spans. Most misses contain
one main 23-24 k-mer internal span, sometimes with an additional one-kmer
near-terminal span. This is consistent with the Cycle821 negative result:
exact-overlap stitching between existing fragments does not recover these
spans.

The next implementation should generate group-local internal bridge candidates
that specifically cover the main missing span between two covered runs. A
reasonable first pass is still diagnostic/prototype-level: materialize candidate
bridges inside one `MinTx_c*_g*` group, then keep only variants that improve
strict95 coverage-hit complete recall without increasing coverage-hit merge or
split.

## Verification

```bash
python3 -m unittest \
  bench.test_evaluate_gene_isoform_calls \
  bench.test_summarize_coverage_hit_stitch_targets \
  bench.test_build_multi_hit_gene_isoform_leaderboard \
  bench.test_materialize_group_local_overlap_stitches \
  bench.test_summarize_tool_leaderboard \
  bench.test_compare_mintx_profiles

python3 -m py_compile \
  bench/evaluate_gene_isoform_calls.py \
  bench/summarize_coverage_hit_stitch_targets.py \
  bench/build_multi_hit_gene_isoform_leaderboard.py \
  bench/materialize_group_local_overlap_stitches.py \
  bench/summarize_tool_leaderboard.py \
  bench/compare.py
```
