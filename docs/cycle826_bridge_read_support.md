# Cycle826 bridge read support

Cycle826 adds `bench/probe_strict95_bridge_read_support.py`, a simulated-truth
probe that asks whether the short strict95 bridge patches identified in Cycle825
are present in the reads.

This is not a runtime MinTx method. It is a feasibility check for the next
truth-free implementation: if the 47-48 bp bridge patches are visible in reads,
then a group-local read-supported internal bridge pass is plausible.

## Cycle-numbered comparison

Strict coverage-hit threshold: `0.95`.

| cycle | threshold | tool | coverage-hit complete multi-iso | coverage tx recall | full+contained | chimeric |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| 826 | 0.95 | trinity | 1.000 | 1.000 | 1.000 | 0.000 |
| 826 | 0.95 | translig | 1.000 | 1.000 | 0.896 | 0.022 |
| 826 | 0.95 | mintx_isoform_clean | 0.625 | 0.792 | 1.000 | 0.000 |

## Read Support Probe

Seed-specific read support for the 10 target bridge patches:

| cycle | dataset | target transcripts | patch support min-max | left+patch support min-max | patch+right support min-max | full 25bp-flank bridge zero-count |
| --- | --- | ---: | --- | --- | --- | ---: |
| 826 | seed773 | 7 | 3-133 | 2-61 | 1-73 | 2 |
| 826 | seed7 | 3 | 10-39 | 7-22 | 2-20 | 1 |

Per-target summary:

| cycle | dataset | transcript | patch bp | patch support | left+patch | patch+right | full bridge |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 826 | seed773 | g8_i3 | 48 | 10 | 2 | 6 | 0 |
| 826 | seed773 | g6_i2 | 47 | 26 | 16 | 12 | 3 |
| 826 | seed773 | g6_i3 | 47 | 47 | 31 | 17 | 4 |
| 826 | seed773 | g5_i3 | 47 | 8 | 4 | 5 | 1 |
| 826 | seed773 | g5_i2 | 48 | 83 | 48 | 29 | 3 |
| 826 | seed773 | g3_i2 | 48 | 133 | 61 | 73 | 6 |
| 826 | seed773 | g3_i3 | 48 | 3 | 2 | 1 | 0 |
| 826 | seed7 | g5_i2 | 47 | 39 | 22 | 20 | 5 |
| 826 | seed7 | g5_i3 | 47 | 26 | 20 | 7 | 4 |
| 826 | seed7 | g6_i3 | 48 | 10 | 7 | 2 | 0 |

## Interpretation

All 10 strict95 bridge patches are directly present in same-seed reads. Full
25bp-left + patch + 25bp-right bridge support is missing for 3/10 targets, but
every target has patch support and both one-sided flank supports. That suggests
the next implementation should not require a whole 97-98 bp read-spanning bridge
at first. A practical first runtime candidate rule is:

- stay within one `MinTx_c*_g*` group
- find short read-supported internal bridge sequences around 47-48 bp
- require patch support plus left+patch and patch+right evidence
- retain only variants that improve strict95 coverage-hit complete recall
  without increasing merge/split diagnostics in simulation

## Verification

```bash
python3 -m unittest \
  bench.test_probe_strict95_bridge_read_support \
  bench.test_summarize_coverage_hit_stitch_targets \
  bench.test_evaluate_gene_isoform_calls \
  bench.test_build_multi_hit_gene_isoform_leaderboard \
  bench.test_materialize_group_local_overlap_stitches \
  bench.test_summarize_tool_leaderboard \
  bench.test_compare_mintx_profiles

python3 -m py_compile \
  bench/probe_strict95_bridge_read_support.py \
  bench/summarize_coverage_hit_stitch_targets.py \
  bench/evaluate_gene_isoform_calls.py \
  bench/build_multi_hit_gene_isoform_leaderboard.py \
  bench/materialize_group_local_overlap_stitches.py \
  bench/summarize_tool_leaderboard.py \
  bench/compare.py
```
