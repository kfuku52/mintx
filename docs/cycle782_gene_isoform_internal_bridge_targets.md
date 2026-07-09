# Cycle782 Full-Kmer Internal Bridge Targets

Cycle782 returns from read-extension defaults to the remaining full-recall gap.
After guarded primary read-extension, the largest actionable residual class is
internal gaps: transcripts whose evidence is already present in multiple
records, but whose intervals are not stitched into a full transcript.

## Implementation

`bench/summarize_partial_bridge_targets.py` now supports residual filters:

- `--partial-action ACTION`, repeatable
- `--min-interval-coverage FLOAT`
- `--min-kmer-coverage FLOAT`
- `--full-kmer-only`
- `--partial-only`

The summary TSV now also reports:

- `same_orientation_bridge_gaps`
- `orientation_conflict_bridge_gaps`
- `reverse_bridge_gaps`

This lets the readext residuals be reduced to the safest next bridge replay
surface: partial transcripts that are already full-kmer, have high interval and
k-mer coverage, and have same-orientation internal gaps.

## Target Extraction

Command used for the seed7 readext residual:

```bash
python3 bench/summarize_partial_bridge_targets.py \
  --per-transcript seed7=work/cycle781_gene_isoform_primary_readext_default/seed7_final/mintx_readext.per_transcript.tsv \
  --partial-action stitch_or_bridge_internal \
  --min-interval-coverage 0.60 \
  --min-kmer-coverage 0.90 \
  --full-kmer-only \
  --partial-only \
  --min-gap-bases 20 \
  --out work/cycle782_gene_isoform_internal_bridge_targets/seed7.full_kmer_internal_bridge_targets.tsv \
  --summary-out work/cycle782_gene_isoform_internal_bridge_targets/seed7.full_kmer_internal_bridge_targets.summary.tsv
```

| Cycle/run | Rows read | Target transcripts | Bridge gaps | Same-orientation | Orientation-conflict | Top transcript | Max gap |
| --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| 782-seed773 | 24 | 0 | 0 | 0 | 0 | n/a | 0 |
| 782-seed7 | 24 | 2 | 2 | 1 | 1 | g1_i2 | 204 |

Seed7 targets:

| Transcript | Action | Interval | K-mer | Gap | Left record | Right record | Bridge action |
| --- | --- | ---: | ---: | ---: | --- | --- | --- |
| g1_i2 | stitch_or_bridge_internal | 0.780 | 0.939 | 128 | MinTx_c0_g13_i1 | MinTx_c0_g4_i4 | bridge_internal_gap |
| g1_i3 | stitch_or_bridge_internal | 0.663 | 0.942 | 204 | MinTx_c0_g13_i1 | MinTx_c0_g4_i3 | bridge_internal_gap_orientation_conflict |

The next replay should start with `g1_i2`: it is full-kmer, partial-interval,
same-orientation, and has a single 128 bp internal gap between two selected
records. `g1_i3` is useful for calibration but should not be promoted before an
orientation-aware guard exists.

## Final All-Tool Benchmark

Dataset: the Cycle775 seed773 isoform simulation.

| Cycle/run | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Uncontained | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 782-seed773 | mintx | ok | 0.944 | 16.5 MB | 48 | 0.125 | 0.125 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.500 | 1.000 | 0.792 | 0.375 | 0.809 |
| 782-seed773 | mintx_precise | ok | 0.962 | 16.6 MB | 16 | 0.000 | 0.000 | 0.708 | 0.000 | 0 | 1.000 | 0.000 | 0.125 | 1.000 | 0.500 | 0.125 | 0.750 |
| 782-seed773 | mintx_readext | ok | 7.355 | 32.6 MB | 48 | 0.167 | 0.167 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.500 | 1.000 | 0.917 | 0.625 | 0.809 |
| 782-seed773 | rnaspades | ok | 1.365 | 76.8 MB | 12 | 0.500 | 0.500 | 0.500 | 0.000 | 0 | 1.000 | 0.000 | 0.500 | 1.000 | 0.500 | 0.000 | 0.000 |
| 782-seed773 | trinity | ok | 46.091 | 628.6 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 782-seed773 | rnabloom | ok | 5.527 | 930.4 MB | 24 | 0.917 | 0.917 | 0.958 | 0.042 | 1 | 1.000 | 0.000 | 1.000 | 1.000 | 1.000 | 0.000 | 0.000 |
| 782-seed773 | translig | ok | 0.715 | 29.4 MB | 21 | 0.875 | 0.875 | 0.875 | 0.000 | 0 | 1.000 | 0.000 | 1.000 | 1.000 | 0.875 | 0.000 | 0.000 |

## Extra-Seed Check

Dataset: the Cycle775 seed7 isoform simulation.

| Cycle/run | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Uncontained | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 782-seed7 | mintx | ok | 0.913 | 16.3 MB | 43 | 0.000 | 0.000 | 0.958 | 0.000 | 0 | 1.000 | 0.000 | 0.625 | 1.000 | 0.750 | 0.250 | 0.764 |
| 782-seed7 | mintx_precise | ok | 0.860 | 16.3 MB | 18 | 0.000 | 0.000 | 0.708 | 0.000 | 0 | 1.000 | 0.000 | 0.286 | 0.875 | 0.542 | 0.000 | 0.737 |
| 782-seed7 | mintx_readext | ok | 8.136 | 32.4 MB | 43 | 0.042 | 0.042 | 0.917 | 0.000 | 0 | 1.000 | 0.000 | 0.625 | 1.000 | 0.750 | 0.250 | 0.764 |
| 782-seed7 | rnaspades | ok | 1.279 | 78.3 MB | 15 | 0.583 | 0.583 | 0.583 | 0.067 | 1 | 1.000 | 0.000 | 0.875 | 1.000 | 0.625 | 0.000 | 0.000 |
| 782-seed7 | trinity | ok | 47.002 | 628.6 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 782-seed7 | rnabloom | ok | 5.486 | 844.2 MB | 23 | 0.875 | 0.875 | 0.917 | 0.043 | 1 | 1.000 | 0.000 | 1.000 | 1.000 | 0.958 | 0.000 | 0.000 |
| 782-seed7 | translig | ok | 0.690 | 29.6 MB | 23 | 0.917 | 0.917 | 0.917 | 0.043 | 1 | 1.000 | 0.000 | 1.000 | 1.000 | 0.917 | 0.000 | 0.000 |

## Interpretation

Cycle782 does not change assembly output. It narrows the next implementation
target: a same-orientation full-kmer internal bridge for seed7 `g1_i2`.
Because seed773 has no full-kmer internal bridge target under these filters,
the next cycle should focus on materializing `g1_i2` as a guarded replay and
then generalizing the selector only if chimeric/uncontained remains zero.

## Verification

```bash
python3 -m py_compile bench/summarize_partial_bridge_targets.py
python3 -m unittest bench.test_summarize_partial_bridge_targets
python3 bench/compare.py ... --tools mintx,mintx_readext,mintx_precise,rnaspades,trinity,rnabloom,translig
```

All verification commands passed for the listed checks.
