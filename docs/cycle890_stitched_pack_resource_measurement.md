# Cycle890 stitched-pack resource measurement

Cycle889 reported gene/isoform quality after selected-pack stitching, but its
runtime and peak RSS still came from the base MinTx assembly. Cycle890 adds
resource accounting for the stitch materializer and reruns the same two-seed
panel.

## Implementation

Updated `bench/run_stitched_pack_panel.py` so resource measurement is enabled
by default. Each materializer invocation is wrapped with platform-appropriate
`/usr/bin/time` arguments, and the runner writes a derived resource summary for
the stitched assembly.

The stitched pipeline is sequential, so the combined fields are:

- `seconds = base assembly seconds + stitch seconds`
- `peak_rss_bytes = max(base assembly RSS, stitch RSS)`

The derived summary also preserves separate `base_*` and `stitch_*` fields and
is passed into the leaderboard builder. `--no-measure-materializer-resources`
can disable this behavior for smoke runs.

## Verification

```bash
python3 -m py_compile \
  bench/run_stitched_pack_panel.py \
  bench/test_run_stitched_pack_panel.py
python3 -m unittest bench.test_run_stitched_pack_panel
```

The test suite covers macOS and GNU time output parsing and verifies that a
sequential pipeline uses the larger stage RSS rather than adding RSS values.

## Cycle890 run

```bash
python3 bench/run_stitched_pack_panel.py \
  --manifest work/cycle889_stitched_pack_panel_runner/input_manifest.tsv \
  --outdir work/cycle890_stitched_pack_resource_measurement/run \
  --overlap-edges 2 \
  --max-multi-truth-gene-records 0 \
  --max-multi-truth-gene-fraction 0 \
  --min-assigned-fraction 1.0
```

| Cycle | seed | base seconds | stitch seconds | pipeline seconds | base peak RSS | stitch peak RSS | pipeline peak RSS |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 890 | seed773 | 0.105 | 9.897 | 10.002 | 10,801,152 | 27,353,088 | 27,353,088 |
| 890 | seed7 | 0.106 | 10.941 | 11.047 | 10,895,360 | 27,164,672 | 27,164,672 |
| 890 | mean | 0.106 | 10.419 | 10.524 | 10,848,256 | 27,258,880 | 27,258,880 |

The Cycle890 FASTA SHA-1 checksums exactly match Cycle889 for both seeds.
Gene/isoform quality is therefore unchanged: complete transcript recall is
`1.000`, single-record supported transcript fraction is `0.708`, mean
transcript coverage is `0.963`, and records per supported transcript is
`1.312`.

## Tool comparison

The external tool rows are the same Cycle870 two-seed measurements. MinTx now
uses the Cycle890 assembler-plus-stitch resource accounting.

| Cycle | tool | seconds | peak RSS bytes | peak RSS decimal MB |
| ---: | --- | ---: | ---: | ---: |
| 890 | MinTx stitch overlap >= 2 | 10.524 | 27,258,880 | 27.3 |
| 870 | TransLiG | 0.769 | 30,949,376 | 30.9 |
| 870 | rnaSPAdes | 1.499 | 81,264,640 | 81.3 |
| 870 | Trinity | 44.862 | 659,087,360 | 659.1 |
| 870 | RNA-Bloom | 5.378 | 887,169,024 | 887.2 |

## Interpretation

MinTx remains the lowest-RSS row on this panel after counting stitching, but
the margin over TransLiG is narrow: `27.3 MB` versus `30.9 MB`. It still uses
about one third of rnaSPAdes RSS and far less RAM than Trinity or RNA-Bloom.

The runtime conclusion changes substantially. The Python materializer dominates
the tiny panel, making stitched MinTx slower than TransLiG, rnaSPAdes, and
RNA-Bloom, while remaining faster than Trinity. Future reports must use the
Cycle890 combined resource fields for this stitched mode. Moving the selected-
pack construction into the MinTx binary or replacing repeated Python k-mer/read
scans is now the main performance target before this mode can be considered for
default integration.
