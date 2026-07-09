# Cycle794 Rescue Prefix-Family Jaccard Clusters

Cycle794 tests whether source-sink rescue duplicates can be reduced without
losing the seed11 isoform that was dropped by stricter suffix/top-N rules.

## Implementation

Added `bench/summarize_rescue_prefix_family_pairs.py`, a diagnostic that groups
`source_sink_rescue` records by `(component, suffix3)` and compares rescue
prefix families with truth-free path features:

- path-unitig Jaccard
- ordered prefix/suffix sharing
- length, bridge-support, and mean-coverage ratios

Truth gene/transcript labels are joined only for offline calibration.

Added a materialized candidate rule to `bench/filter_source_sink_rescue_records.py`:

```text
keep-jaccard40-rescue-clusters-per-suffix3
```

Within each `(component, suffix3)` group, rescue records with path-unitig
Jaccard `>=0.40` are connected into duplicate clusters, and the best
support-ranked record is retained per cluster. Lower-Jaccard prefix families
remain separate candidates, preserving divergent isoforms such as seed11
`MinTx_c11_g1_i6`.

## Pair Diagnostics

Output:

```text
work/cycle794_rescue_prefix_pair_diagnostics/cycle794_prefix_family_summary.tsv
```

| Cycle | Seed | Component | Rescue records | Prefix families | Same-truth pairs | Different-truth pairs | Same-truth Jaccard range | Max different-truth Jaccard |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| Cycle794 | seed11 | 11 | 5 | 3 | 6 | 4 | 0.458-0.737 | 0.292 |
| Cycle794 | seed11 | 13 | 2 | 2 | 1 | 0 | 0.692-0.692 |  |
| Cycle794 | seed13 | 9 | 3 | 1 | 3 | 0 | 0.682-0.714 |  |
| Cycle794 | seed7 | 0 | 2 | 2 | 1 | 0 | 0.583-0.583 |  |
| Cycle794 | seed773 | 7 | 6 | 3 | 15 | 0 | 0.467-0.840 |  |

On this four-seed panel, Jaccard `0.40` separates same-transcript rescue
duplicates from the seed11 different-transcript isoform pair.

## Performance

Output:

```text
work/cycle794_rescue_prefix_pair_diagnostics/cycle794_jaccard40_comparison.tsv
```

| Cycle | Seed | Mode | Records | Filtered rescue | Full+contained | Partial/full | Mean transcript coverage | Chimeric | Uncontained | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cycle794 | seed7 | baseline | 37 | 0 | 0.292 | 0.958 | 0.731 | 0.108 | 4 | 0.875 | 0.500 | 0.311 |
| Cycle794 | seed7 | keep-isoform1 | 35 | 2 | 0.292 | 0.958 | 0.731 | 0.057 | 2 | 0.875 | 0.500 | 0.317 |
| Cycle794 | seed7 | jaccard40 clusters | 36 | 1 | 0.292 | 0.958 | 0.731 | 0.083 | 3 | 0.875 | 0.500 | 0.309 |
| Cycle794 | seed773 | baseline | 38 | 0 | 0.125 | 0.750 | 0.546 | 0.395 | 15 | 0.875 | 0.500 | 0.475 |
| Cycle794 | seed773 | keep-isoform1 | 31 | 7 | 0.125 | 0.750 | 0.546 | 0.258 | 8 | 0.875 | 0.500 | 0.353 |
| Cycle794 | seed773 | jaccard40 clusters | 33 | 5 | 0.125 | 0.750 | 0.546 | 0.303 | 10 | 0.875 | 0.500 | 0.377 |
| Cycle794 | seed11 | baseline | 31 | 0 | 0.125 | 0.750 | 0.536 | 0.355 | 11 | 0.750 | 0.250 | 0.516 |
| Cycle794 | seed11 | keep-isoform1 | 24 | 7 | 0.125 | 0.750 | 0.536 | 0.167 | 4 | 0.708 | 0.125 | 0.333 |
| Cycle794 | seed11 | jaccard40 clusters | 27 | 4 | 0.125 | 0.750 | 0.536 | 0.259 | 7 | 0.750 | 0.250 | 0.405 |
| Cycle794 | seed13 | baseline | 33 | 0 | 0.167 | 0.875 | 0.619 | 0.212 | 7 | 0.875 | 0.250 | 0.364 |
| Cycle794 | seed13 | keep-isoform1 | 30 | 3 | 0.167 | 0.875 | 0.619 | 0.133 | 4 | 0.875 | 0.250 | 0.250 |
| Cycle794 | seed13 | jaccard40 clusters | 31 | 2 | 0.167 | 0.875 | 0.619 | 0.161 | 5 | 0.875 | 0.250 | 0.283 |

## Interpretation

`jaccard40 clusters` is the best Cycle794 safety point: it preserves
full+contained recall, partial/full recall, mean transcript coverage, isoform
recall, and complete multi-isoform gene recall on all four seeds, while reducing
uncontained records from `37` to `25` and lowering chimeric rate on every seed.

It is weaker than `keep-isoform1` for artifact reduction, but `keep-isoform1`
loses the seed11 `g8_i2` isoform call. The next cycle should move this from
bench materialization toward a production option or report-side selector, then
validate it on broader simulated and public panels before considering default
promotion.

## Verification

```bash
python3 bench/test_filter_source_sink_rescue_records.py
python3 bench/test_summarize_rescue_prefix_family_pairs.py
python3 -m py_compile \
  bench/filter_source_sink_rescue_records.py \
  bench/test_filter_source_sink_rescue_records.py \
  bench/summarize_rescue_prefix_family_pairs.py \
  bench/test_summarize_rescue_prefix_family_pairs.py
```
