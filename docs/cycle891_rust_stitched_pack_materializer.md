# Cycle891 Rust stitched-pack materializer

Cycle890 showed that the promoted selected-pack stitch logic preserved quality
but that its Python materializer dominated runtime and peak RSS. Cycle891 ports
the promoted Cycle889 path into the MinTx Rust binary and changes the panel
runner to use Rust by default.

## Implementation

Added `mintx stitch` in `src/stitch.rs`. The command accepts the Cycle889 pack
and stitch controls, emits the same FASTA/detail/summary artifacts, and keeps the
Python implementation as a reference backend.

The Rust implementation also changes the hot path rather than translating the
Python loops literally:

- builds one global `u64` k-mer posting index for all component records;
- streams paired reads once instead of rescanning all reads for every gene;
- accumulates pair support directly into small dense per-gene matrices;
- generates reverse-complement read k-mers without materializing reverse reads;
- reuses sorted/deduplicated k-mer and hit scratch buffers;
- preserves deterministic candidate ranking, pack-component order, headers,
  detail rows, and FASTA wrapping.

Updated `bench/run_stitched_pack_panel.py`:

- `--materializer-backend rust` is now the default;
- `--materializer-backend python` retains the reference path;
- `--mintx-bin` selects the Rust executable;
- `--materializer-warmup-runs` and `--materializer-resource-repeats` support
  stable resource measurement;
- repeated measurements use median wall time and maximum peak RSS.

The stitch command is part of the Rust MinTx binary, but this cycle still runs
assembly and stitching as two sequential commands. It is not yet invoked
automatically by `mintx assemble`.

## Verification

```bash
cargo test
python3 -m unittest \
  bench.test_run_stitched_pack_panel \
  bench.test_materialize_pair_graph_isoform_packs \
  bench.test_summarize_stitched_pack_records \
  bench.test_summarize_stitched_pack_safety_panel \
  bench.test_summarize_stitched_pack_promotion
```

- Rust tests: `343` passed.
- Python stitched-panel tests: `27` passed.
- seed773 FASTA SHA-1 matches Cycle889:
  `fe2b0cc9513ff49376ae9487a31792ba0f3af548`.
- seed7 FASTA SHA-1 matches Cycle889:
  `374810c7df98c93479232f9dd7b1656210c09d71`.
- Detail TSV rows match field-for-field: `436/436` for seed773 and `503/503`
  for seed7.

## Cycle891 run

```bash
cargo build --release
python3 bench/run_stitched_pack_panel.py \
  --manifest work/cycle891_rust_stitched_pack_panel/input_manifest.tsv \
  --outdir work/cycle891_rust_stitched_pack_panel/run_median3 \
  --materializer-backend rust \
  --mintx-bin target/release/mintx \
  --materializer-warmup-runs 1 \
  --materializer-resource-repeats 3 \
  --overlap-edges 2 \
  --max-multi-truth-gene-records 0 \
  --max-multi-truth-gene-fraction 0 \
  --min-assigned-fraction 1.0
```

Each seed uses one unmeasured warm-up followed by three measured runs. Stitch
time is the median and stitch RSS is the maximum. Because assembly and stitch
are sequential, pipeline time is their sum and pipeline RSS is their maximum.

| Cycle | backend | stitch seconds | stitch peak RSS | pipeline seconds | pipeline peak RSS |
| ---: | --- | ---: | ---: | ---: | ---: |
| 890 | Python | 10.419 | 27,258,880 | 10.524 | 27,258,880 |
| 891 | Rust | 0.111 | 7,141,376 | 0.216 | 10,848,256 |

Relative to Cycle890, Rust is `94.3x` faster for the stitch stage and `48.7x`
faster end to end. Stitch RSS is `3.82x` lower. End-to-end RSS falls by `60.2%`;
the base assembler is once again the pipeline peak.

## Tool comparison

The two-seed shared-isoform panel uses the current Cycle891 MinTx resource
measurement and the same Cycle870 external-tool measurements.

| Cycle | tool | seconds | peak RSS bytes | peak RSS decimal MB |
| ---: | --- | ---: | ---: | ---: |
| 891 | MinTx Rust stitch | 0.216 | 10,848,256 | 10.8 |
| 870 | TransLiG | 0.769 | 30,949,376 | 30.9 |
| 870 | rnaSPAdes | 1.499 | 81,264,640 | 81.3 |
| 870 | RNA-Bloom | 5.378 | 887,169,024 | 887.2 |
| 870 | Trinity | 44.862 | 659,087,360 | 659.1 |

MinTx is `3.56x` faster than TransLiG, `6.94x` faster than rnaSPAdes, `24.9x`
faster than RNA-Bloom, and `207.7x` faster than Trinity on this small panel. It
also remains the lowest-RSS row.

## Quality and safety

| Cycle | mode | full+contained | complete multi-iso | supported tx coverage | single-record tx | records / tx | extra records / tx | purity | split | chimeric |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 889 | Python stitch | 1.000 | 1.000 | 0.963 | 0.708 | 1.312 | 0.312 | 1.000 | 0.000 | 0.000 |
| 891 | Rust stitch | 1.000 | 1.000 | 0.963 | 0.708 | 1.312 | 0.312 | 1.000 | 0.000 | 0.000 |

The Cycle891 safety panel contains `15` stitched records, all assigned. It has
zero multi-truth-gene records, weighted best-transcript k-mer fraction `0.95238`,
and passes the strict safety gate.

## Interpretation

The Python bottleneck is removed without changing assembly output. The Rust
stage now spends about `0.08s` of CPU per seed; the measured `0.11s` wall time is
already dominated by process startup, FASTQ/FASTA input, and output writing.
The next speed improvement would come from invoking the stitch engine inside
`mintx assemble` and reusing its in-memory record/read indexes, but that is no
longer required to beat the compared tools on this panel.
