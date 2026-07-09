# Cycle796 Jaccard40 Broader Validation

Cycle796 validates the native Cycle795 source-sink rescue Jaccard prune on a
broader existing simulated panel before considering default promotion.

## Setup

Panels:

- `degraded_s6`: `work/probe-component-fit-prune-residual-degraded-s6/inputs`
- `uniform_s6`: `work/probe-component-fit-prune-residual-uniform-s6/inputs`

Seeds:

```text
seed7, seed11, seed13, seed17, seed19, seed23
```

Each seed was run twice with current MinTx:

- `baseline`
- `jaccard40`: `--component-prune-source-sink-rescue-jaccard-clusters 0.40`

Output root:

```text
work/cycle796_jaccard40_broader_validation/
```

## Aggregate Performance

| Cycle | Panel | Mode | Runs | Records | Jaccard-filtered | Full+contained | Partial/full | Mean transcript coverage | K-mer recall | K-mer precision | Chimeric | Uncontained | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cycle796 | degraded_s6 | baseline | 6 | 451 | 0 | 0.065 | 0.903 | 0.470 | 0.777 | 0.913 | 0.452 | 209 | 0.847 | 0.250 | 0.215 |
| Cycle796 | degraded_s6 | jaccard40 | 6 | 413 | 74 | 0.065 | 0.903 | 0.470 | 0.775 | 0.923 | 0.406 | 171 | 0.847 | 0.250 | 0.150 |
| Cycle796 | uniform_s6 | baseline | 6 | 737 | 0 | 0.032 | 0.935 | 0.465 | 0.790 | 0.851 | 0.620 | 458 | 0.852 | 0.306 | 0.193 |
| Cycle796 | uniform_s6 | jaccard40 | 6 | 601 | 156 | 0.032 | 0.935 | 0.465 | 0.782 | 0.878 | 0.538 | 322 | 0.847 | 0.306 | 0.101 |
| Cycle796 | combined_s12 | baseline | 12 | 1188 | 0 | 0.049 | 0.919 | 0.468 | 0.783 | 0.882 | 0.536 | 667 | 0.850 | 0.278 | 0.204 |
| Cycle796 | combined_s12 | jaccard40 | 12 | 1014 | 230 | 0.049 | 0.919 | 0.468 | 0.778 | 0.901 | 0.472 | 493 | 0.847 | 0.278 | 0.125 |

Detailed tables:

- `work/cycle796_jaccard40_broader_validation/degraded_s6/cycle796_degraded_s6_comparison.tsv`
- `work/cycle796_jaccard40_broader_validation/degraded_s6/cycle796_degraded_s6_deltas.tsv`
- `work/cycle796_jaccard40_broader_validation/degraded_s6/cycle796_degraded_s6_aggregate.tsv`
- `work/cycle796_jaccard40_broader_validation/uniform_s6/cycle796_uniform_s6_comparison.tsv`
- `work/cycle796_jaccard40_broader_validation/uniform_s6/cycle796_uniform_s6_deltas.tsv`
- `work/cycle796_jaccard40_broader_validation/uniform_s6/cycle796_uniform_s6_aggregate.tsv`
- `work/cycle796_jaccard40_broader_validation/cycle796_combined_s12_aggregate.tsv`

## Worst Deltas

Across all 12 runs:

| Cycle | Metric | Worst delta | Panel | Seed |
| --- | --- | ---: | --- | --- |
| Cycle796 | full+contained | 0.000 | degraded_s6 | seed11 |
| Cycle796 | partial/full | 0.000 | degraded_s6 | seed11 |
| Cycle796 | mean transcript coverage | 0.000 | degraded_s6 | seed11 |
| Cycle796 | k-mer recall | -0.015 | uniform_s6 | seed7 |
| Cycle796 | isoform recall | -0.028 | uniform_s6 | seed23 |
| Cycle796 | complete multi-iso gene | 0.000 | degraded_s6 | seed11 |
| Cycle796 | same-gene pair recall | -0.146 | degraded_s6 | seed19 |
| Cycle796 | uncontained records | -29 | uniform_s6 | seed11 |
| Cycle796 | chimeric rate | -0.108 | uniform_s6 | seed19 |

## Interpretation

`jaccard40` generalizes as a strong artifact cleanup option:

- records: `1188 -> 1014`
- uncontained records: `667 -> 493`
- mean chimeric rate: `0.536 -> 0.472`
- mean k-mer precision: `0.882 -> 0.901`
- full+contained recall: unchanged
- partial/full recall: unchanged
- mean transcript coverage: unchanged
- complete multi-isoform gene recall: unchanged

It should not be promoted as the default yet:

- mean k-mer recall drops slightly (`0.783 -> 0.778`)
- uniform `seed23` loses one isoform call (`isoform recall -0.0278`)
- same-gene pair recall drops substantially because same-suffix rescue
  alternatives are collapsed aggressively

The uniform seed23 loss is `g1_i1`. Baseline assigned it through short
`source_sink_rescue` records in component `c62`, while `jaccard40` retained only
a shorter sibling record from that component. This is not a full/partial recall
loss, but it is a gene/isoform call loss and therefore blocks default
promotion.

## Next Step

Keep `--component-prune-source-sink-rescue-jaccard-clusters 0.40` as an opt-in
cleanup mode. The next implementation cycle should add a truth-free guard that
protects high-evidence rescue clusters when collapsing would remove all
supporting alternatives for a component/prefix family. Candidate guard signals:

- retain at least two prefix-family representatives when a suffix group has
  high bridge support and multiple divergent prefixes;
- protect the top record per `(component, prefix3)` if its bridge support or
  mean coverage is close to the suffix-cluster representative;
- require an additional near-duplicate condition beyond Jaccard, such as
  similar ordered suffix plus length ratio, before collapsing records with
  distinct prefix families.

## Verification

Commands run:

```bash
cargo test source_sink_rescue -- --nocapture
python3 -m py_compile bench/run_mintx_readext.py bench/compare.py
cargo build --release
```

The Cycle796 panel runs used `bench/run_mintx_readext.py`, `bench/evaluate_sim.py`,
and `bench/evaluate_gene_isoform_calls.py` for all 12 baseline/jaccard40 pairs.
