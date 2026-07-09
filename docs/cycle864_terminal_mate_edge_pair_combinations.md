# Cycle864 terminal mate-edge pair combinations

## Objective

Test whether Cycle863 single-edge candidates can be combined across both ends
of the same target transcript. Cycle863 materialized 13 edge-ready candidates
and all improved coverage, but none reached full recovery. This cycle checks
whether left/right candidate pairs close the remaining gap.

## Implementation

Added `bench/summarize_terminal_mate_edge_pair_combinations.py`.

The diagnostic consumes:

- the Cycle856 case summary;
- the Cycle863 mate-edge candidate TSV;
- the Cycle863 mate-edge candidate FASTA.

For each dataset/output-gene/transcript with both left and right candidates, it
reports:

- left candidate coverage;
- right candidate coverage;
- k-mer union coverage;
- exact suffix/prefix stitch coverage when a left/right sequence overlap exists.

Added `bench/test_summarize_terminal_mate_edge_pair_combinations.py`.

## Verification

```text
python3 -m unittest bench.test_summarize_terminal_mate_edge_pair_combinations
python3 -m py_compile bench/summarize_terminal_mate_edge_pair_combinations.py bench/test_summarize_terminal_mate_edge_pair_combinations.py
```

Both passed.

## Cycle-numbered comparison

Run:

```text
python3 bench/summarize_terminal_mate_edge_pair_combinations.py \
  --case-summary work/cycle856_positive_case_scan/cycle809_conservative_near_below_summary.tsv \
  --edge-candidates work/cycle863_terminal_mate_edge_candidates/cycle856_terminal_mate_edge_candidates.tsv \
  --edge-fasta work/cycle863_terminal_mate_edge_candidates/cycle856_terminal_mate_edge_candidates.fa \
  --out work/cycle864_terminal_mate_edge_pair_combinations/cycle856_terminal_mate_edge_pair_combinations.tsv \
  --summary-out work/cycle864_terminal_mate_edge_pair_combinations/cycle856_terminal_mate_edge_pair_combinations.summary.tsv \
  -k 25 --full-threshold 0.95 --min-stitch-overlap 20
```

Outputs:

```text
work/cycle864_terminal_mate_edge_pair_combinations/cycle856_terminal_mate_edge_pair_combinations.tsv
work/cycle864_terminal_mate_edge_pair_combinations/cycle856_terminal_mate_edge_pair_combinations.summary.tsv
```

Terminal-deficit progression:

| cycle | diagnostic/materializer | target coverage | full conversions | key result |
|---:|---|---:|---:|---|
| 861 | mate-chain gap-reduction | 18 / 18 target sides mate-union gap-reducing | 0 | mate records carry missing k-mers |
| 862 | mate-chain junction bounds | 6 / 18 target sides edge-ready | not materialized | subset has mate anchors near record edge |
| 863 | mate-edge materialization | 13 / 13 edge-ready rows gap-reducing | 0 | concrete sequences improve coverage but remain partial |
| 864 | left/right edge-pair combination | 6 / 14 pairs improve over best single | 0 | simple two-end pairing still does not reach full |

Pair-combination summary:

| cycle | pair rows | target transcripts | genes | union gap-reducing rows | exact-stitch gap-reducing rows | union full rows | exact-stitch full rows | mean best-single fraction | mean union fraction |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 864 | 14 | 3 | 3 | 6 | 6 | 0 | 0 | 0.538 | 0.542 |

Top pair rows:

| cycle | pair | dataset | output gene | transcript | left candidate | right candidate | left fraction | right fraction | union fraction | exact-stitch fraction | union gain vs best single | exact overlap |
|---:|---|---|---|---|---|---|---:|---:|---:|---:|---:|---:|
| 864 | terminal_mate_edge_pair_1 | c809_val_soft_degraded_s6_seed7 | MinTx_c5_g1 | g5_i1 | terminal_mate_chain_31 | terminal_mate_chain_4 | 0.710 | 0.711 | 0.711 | 0.711 | 0 | 0 |
| 864 | terminal_mate_edge_pair_7 | c809_main_degraded_s6_seed7 | MinTx_c5_g1 | g5_i1 | terminal_mate_chain_30 | terminal_mate_chain_1 | 0.710 | 0.711 | 0.711 | 0.711 | 0 | 0 |
| 864 | terminal_mate_edge_pair_10 | c809_val_skew64_s6_seed17 | MinTx_c5_g1 | g6_i1 | terminal_mate_chain_9 | terminal_mate_chain_34 | 0.314 | 0.303 | 0.339 | 0.339 | 26 | 384 |
| 864 | terminal_mate_edge_pair_11 | c809_val_skew64_s6_seed17 | MinTx_c5_g1 | g6_i1 | terminal_mate_chain_7 | terminal_mate_chain_34 | 0.280 | 0.303 | 0.304 | 0.304 | 1 | 384 |

## Interpretation

Cycle864 rules out the simplest next idea: combining one left edge and one
right edge is not enough to recover full transcripts in this terminal target
panel.

For `g5_i1`, left/right candidates are largely redundant in target k-mer space:
the best single edge is already about `0.711`, and the pair union remains
`0.711`. For `g6_i1`, exact left-to-right overlap exists and improves coverage,
but only to about `0.339`. Therefore the missing sequence is not just one
terminal mate edge on each side; it is an internal/path completion problem
between or beyond those edges.

The next cycle should pivot from terminal-edge pairing to internal path
completion for these same targets:

1. use the Cycle863/Cycle864 best partial candidates as anchors;
2. find remaining target-missing k-mers after the best edge or pair candidate;
3. ask which same-gene records or read-pair-supported windows contain those
   remaining k-mers;
4. materialize only bounded internal additions whose novel k-mers are read
   supported.

This is closer to what transcript graph assemblers gain from path traversal:
terminal evidence gets MinTx onto the right local component, but full isoform
recovery still needs an internal path through the graph rather than a simple
two-edge merge.
