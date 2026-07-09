# Cycle795 Native Source-Sink Rescue Jaccard Prune

Cycle795 moves the Cycle794 posthoc `jaccard40 clusters` materializer into
MinTx as an opt-in native component-path pruning option.

## Implementation

Added a MinTx assembler option:

```text
--component-prune-source-sink-rescue-jaccard-clusters FLOAT
```

The option is disabled at `0.0`. When enabled, MinTx groups final
`source_sink_rescue` component records by `(component_id, suffix3 unitigs)`.
Within each group, records whose unitig-set Jaccard is at least the configured
threshold are connected into duplicate clusters. MinTx keeps the best
support-ranked representative per cluster and drops the rest.

Cycle795 used:

```text
--component-prune-source-sink-rescue-jaccard-clusters 0.40
```

The older blunt `--component-prune-source-sink-rescue` option is unchanged.

The option is also forwarded by:

- `bench/run_mintx_readext.py`
- `bench/compare.py`

Reports now include:

- `component_path_source_sink_rescue_jaccard_cluster_filtered_paths`
- `component_path_source_sink_rescue_jaccard_cluster_min_unitig_jaccard`

## Performance

Output:

```text
work/cycle795_source_sink_rescue_jaccard_native/cycle795_native_jaccard40_comparison.tsv
```

| Cycle | Seed | Mode | Records | Jaccard-filtered | Full+contained | Partial/full | Mean transcript coverage | Chimeric | Uncontained | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cycle795 | seed7 | baseline | 37 | 0 | 0.292 | 0.958 | 0.731 | 0.108 | 4 | 0.875 | 0.500 | 0.311 |
| Cycle795 | seed7 | posthoc jaccard40 | 36 | 1 | 0.292 | 0.958 | 0.731 | 0.083 | 3 | 0.875 | 0.500 | 0.309 |
| Cycle795 | seed7 | native jaccard40 | 36 | 1 | 0.292 | 0.958 | 0.731 | 0.083 | 3 | 0.875 | 0.500 | 0.309 |
| Cycle795 | seed773 | baseline | 38 | 0 | 0.125 | 0.750 | 0.546 | 0.395 | 15 | 0.875 | 0.500 | 0.475 |
| Cycle795 | seed773 | posthoc jaccard40 | 33 | 5 | 0.125 | 0.750 | 0.546 | 0.303 | 10 | 0.875 | 0.500 | 0.377 |
| Cycle795 | seed773 | native jaccard40 | 33 | 5 | 0.125 | 0.750 | 0.546 | 0.303 | 10 | 0.875 | 0.500 | 0.377 |
| Cycle795 | seed11 | baseline | 31 | 0 | 0.125 | 0.750 | 0.536 | 0.355 | 11 | 0.750 | 0.250 | 0.516 |
| Cycle795 | seed11 | posthoc jaccard40 | 27 | 4 | 0.125 | 0.750 | 0.536 | 0.259 | 7 | 0.750 | 0.250 | 0.405 |
| Cycle795 | seed11 | native jaccard40 | 27 | 4 | 0.125 | 0.750 | 0.536 | 0.259 | 7 | 0.750 | 0.250 | 0.405 |
| Cycle795 | seed13 | baseline | 33 | 0 | 0.167 | 0.875 | 0.619 | 0.212 | 7 | 0.875 | 0.250 | 0.364 |
| Cycle795 | seed13 | posthoc jaccard40 | 31 | 2 | 0.167 | 0.875 | 0.619 | 0.161 | 5 | 0.875 | 0.250 | 0.283 |
| Cycle795 | seed13 | native jaccard40 | 31 | 2 | 0.167 | 0.875 | 0.619 | 0.161 | 5 | 0.875 | 0.250 | 0.283 |

Native output matches the Cycle794 posthoc materializer on all four seeds.
The option preserves full+contained recall, partial/full recall, mean transcript
coverage, isoform recall, and complete multi-isoform gene recall while reducing
total uncontained records from `37` to `25`.

## Interpretation

This is not yet a default change. It is a production-ready opt-in option that
turns the Cycle794 diagnostic into a native MinTx behavior. The next cycle
should validate `0.40` on broader simulated/public panels and decide whether
the same-gene pair recall tradeoff is acceptable, needs a narrower guard, or
should remain a non-default cleanup mode.

## Verification

```bash
cargo test source_sink_rescue -- --nocapture
python3 -m py_compile bench/run_mintx_readext.py bench/compare.py
cargo build --release
```
