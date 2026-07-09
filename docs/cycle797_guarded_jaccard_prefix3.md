# Cycle797: Guard source/sink rescue Jaccard pruning with prefix-family representatives

## Change

Added an opt-in native guard for source/sink rescue Jaccard-cluster pruning:

```text
--component-prune-source-sink-rescue-jaccard-clusters 0.40
--component-prune-source-sink-rescue-jaccard-clusters-protect-prefix3
```

The existing Jaccard pruning collapses source/sink rescue records that share a
component suffix family and have similar unitig sets. Cycle796 showed that this
is a strong artifact cleanup, but it can remove an isoform call in uniform seed23.
The new guard keeps the best source/sink rescue record per `(component, prefix3)`
family after Jaccard pruning, using the same support/coverage/length ordering as
the Jaccard representative selection.

The guard is deliberately opt-in. It preserves isoform calls better than plain
Jaccard pruning, but it gives back some of the artifact reduction.

## Combined 12-run comparison

Panels: degraded_s6 and uniform_s6, seeds 7/11/13/17/19/23.
All runs use the degraded-recall-full-chase-noisy preset.

| cycle | mode | runs | records sum | Jaccard filtered sum | full+contained mean | partial/full mean | mean transcript coverage | k-mer recall | k-mer precision | chimeric rate | uncontained sum | isoform recall | complete multi-iso gene | same-gene pair recall |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle796 | baseline | 12 | 1188 | 0 | 0.048611 | 0.918981 | 0.467521 | 0.783383 | 0.881877 | 0.536144 | 667 | 0.849537 | 0.277778 | 0.203895 |
| Cycle796 | jaccard40 | 12 | 1014 | 230 | 0.048611 | 0.918981 | 0.467521 | 0.778412 | 0.900648 | 0.472111 | 493 | 0.847222 | 0.277778 | 0.125475 |
| Cycle797 | jaccard40_prefix3protect | 12 | 1040 | 199 | 0.048611 | 0.918981 | 0.467521 | 0.779870 | 0.896395 | 0.483355 | 519 | 0.849537 | 0.277778 | 0.132975 |

## Interpretation

Cycle797 restores the isoform recall lost by plain Jaccard pruning
(`0.847222 -> 0.849537`, matching baseline) while retaining most of the artifact
cleanup: uncontained records drop `667 -> 519` and chimeric rate drops
`0.536144 -> 0.483355`.

The tradeoff is that it is less aggressive than plain Jaccard pruning
(`493` uncontained, `0.472111` chimeric) and same-gene pair recall still falls
relative to baseline (`0.203895 -> 0.132975`). This makes the guarded mode a safer
cleanup option, but not yet the core gene/isoform SOTA reconstruction step.

Uniform seed23, the previous isoform-loss case, is fixed:

| cycle | mode | records | full+contained | partial/full | chimeric | uncontained | isoform recall | same-gene pair recall |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Cycle796 | baseline | 133 | 0.055556 | 0.916667 | 0.646617 | 86 | 0.777778 | 0.188836 |
| Cycle796 | jaccard40 | 104 | 0.055556 | 0.916667 | 0.548077 | 57 | 0.750000 | 0.078059 |
| Cycle797 | jaccard40_prefix3protect | 110 | 0.055556 | 0.916667 | 0.572727 | 63 | 0.777778 | 0.090909 |

## Verification

```text
cargo test source_sink_rescue_jaccard_cluster_filter -- --nocapture
python3 -m unittest bench.test_filter_source_sink_rescue_records
python3 -m py_compile bench/filter_source_sink_rescue_records.py bench/run_mintx_readext.py bench/compare.py
cargo build --release
```

Native 12-run validation output:

```text
work/cycle797_guarded_jaccard_native/cycle797_native_comparison.tsv
work/cycle797_guarded_jaccard_native/cycle797_native_aggregate.tsv
```

## Next

This closes one artifact-cleanup regression, but it does not address the central
deficit versus Trinity/RNA-Bloom-style reconstruction: MinTx still needs a
truth-free isoform graph/path solver that chains partial evidence into full
isoforms instead of only pruning duplicate-looking rescue records.
