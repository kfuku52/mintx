# Cycle889 stitched-pack panel runner

Cycle888 added a promotion report, but broad validation still required many
manual commands. Cycle889 adds a single panel runner that executes the
selected-pack stitch materializer, gene/isoform leaderboard, stitched-record
safety summaries, and safety gate from one manifest.

## Implementation

Added `bench/run_stitched_pack_panel.py`.

Input manifest columns:

- `dataset`
- `label`
- `assembly`
- `left`
- `right`
- `truth`
- `summary`

The runner:

1. Runs `bench/materialize_pair_graph_isoform_packs.py` for each manifest row
   and each `--overlap-edges` value.
2. Builds an evaluated manifest.
3. Runs `bench/build_multi_hit_gene_isoform_leaderboard.py`.
4. Runs `bench/summarize_stitched_pack_records.py` for each evaluated row.
5. Runs `bench/summarize_stitched_pack_safety_panel.py`.
6. Optionally runs `bench/summarize_stitched_pack_promotion.py` when both
   promotion labels are provided.

Added `bench/test_run_stitched_pack_panel.py` for overlap parsing and
materializer command construction.

## Verification

```bash
python3 -m py_compile \
  bench/run_stitched_pack_panel.py \
  bench/test_run_stitched_pack_panel.py
python3 -m unittest bench.test_run_stitched_pack_panel
```

## Cycle889 run

Ran the new runner on the existing two-seed synthetic shared-isoform panel with
the promoted safer overlap threshold `2`.

```bash
python3 bench/run_stitched_pack_panel.py \
  --manifest work/cycle889_stitched_pack_panel_runner/input_manifest.tsv \
  --outdir work/cycle889_stitched_pack_panel_runner/run \
  --overlap-edges 2 \
  --max-multi-truth-gene-records 0 \
  --max-multi-truth-gene-fraction 0 \
  --min-assigned-fraction 1.0
```

## Cycle-numbered performance comparison

| cycle / mode | complete transcript recall | single-record supported tx | mean transcript coverage | records / supported tx | extra records / supported tx | purity | split |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cycle874 pair-graph union5 | 1.000 | 0.583 | 0.963 | 1.458 | 0.458 | 1.000 | 0.000 |
| Cycle886 overlap-guarded stitch >= 2 | 1.000 | 0.708 | 0.963 | 1.312 | 0.312 | 1.000 | 0.000 |
| Cycle889 runner overlap-guarded stitch >= 2 | 1.000 | 0.708 | 0.963 | 1.312 | 0.312 | 1.000 | 0.000 |

## Cycle889 safety gate

| cycle / panel | samples | stitched records | assigned stitched | weighted best transcript k-mer fraction | multi-truth-gene records | multi-truth-gene rate | overlap edge range | gate pass |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| Cycle889 runner two-seed overlap >= 2 | 2 | 15 | 15 | 0.952 | 0 | 0.000 | 2-2 | 1 |

## Interpretation

The runner reproduces the Cycle886 overlap `>=2` result from a single manifest:
single-record supported transcript fraction stays `0.708`, records per
supported transcript stays `1.312`, and the strict stitched safety gate passes
with zero multi-truth-gene records.

This removes a practical blocker for broader validation. The next cycle can use
the same runner on additional species/seeds, then feed its leaderboard and
safety gate into the Cycle888 promotion report before any default-path
promotion.

