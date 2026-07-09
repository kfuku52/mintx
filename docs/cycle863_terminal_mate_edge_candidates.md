# Cycle863 terminal mate-edge candidates

## Objective

Turn the Cycle862 `edge_ready=1` subset into concrete sequence candidates. The
goal is not to change default MinTx output yet, but to test whether a bounded
terminal-extension plus mate-edge materializer actually increases target
transcript coverage.

## Implementation

Added `bench/materialize_terminal_mate_chain_edge_candidates.py`.

The materializer consumes:

- the Cycle856 case summary;
- the Cycle860 mate-chain worklist, for the actual terminal extension
  sequence;
- the Cycle862 junction-bound TSV, for mate-edge orientation and edge distance;
- each run's truth and component-path FASTA.

For each `edge_ready=1` row within the configured junction-span cap, it builds:

- right side: `source + terminal_extension + mate_left_edge`;
- left side: `mate_right_edge + terminal_extension + source`.

The junction is compacted by exact suffix/prefix overlap to avoid duplicating
the terminal extension. The script writes a detail TSV, summary TSV, and
optional FASTA.

Added `bench/test_materialize_terminal_mate_chain_edge_candidates.py`.

## Verification

```text
python3 -m unittest bench.test_materialize_terminal_mate_chain_edge_candidates
python3 -m py_compile bench/materialize_terminal_mate_chain_edge_candidates.py bench/test_materialize_terminal_mate_chain_edge_candidates.py
```

Both passed.

## Cycle-numbered comparison

Run:

```text
python3 bench/materialize_terminal_mate_chain_edge_candidates.py \
  --case-summary work/cycle856_positive_case_scan/cycle809_conservative_near_below_summary.tsv \
  --worklist work/cycle860_terminal_mate_chain_worklist/cycle856_terminal_mate_chain.worklist.tsv \
  --junction-bounds work/cycle862_terminal_mate_chain_junction_bounds/cycle856_terminal_mate_chain_junction_bounds.tsv \
  --out work/cycle863_terminal_mate_edge_candidates/cycle856_terminal_mate_edge_candidates.tsv \
  --summary-out work/cycle863_terminal_mate_edge_candidates/cycle856_terminal_mate_edge_candidates.summary.tsv \
  --fasta-out work/cycle863_terminal_mate_edge_candidates/cycle856_terminal_mate_edge_candidates.fa \
  -k 25 --full-threshold 0.95 --max-junction-span-bases 80
```

Outputs:

```text
work/cycle863_terminal_mate_edge_candidates/cycle856_terminal_mate_edge_candidates.tsv
work/cycle863_terminal_mate_edge_candidates/cycle856_terminal_mate_edge_candidates.summary.tsv
work/cycle863_terminal_mate_edge_candidates/cycle856_terminal_mate_edge_candidates.fa
```

Terminal-deficit progression:

| cycle | diagnostic/materializer | genes covered / total | target sides covered / total | full conversions | key result |
|---:|---|---:|---:|---:|---|
| 857 | pair selector on terminal targets | 0 / 5 | 0 / 18 | 0 | pair-count selector misses terminal class |
| 858 | direct read-terminal support | 5 / 5 | 18 / 18 supported | 1 / 18 sides gap-closed | support exists, but direct extension is usually too short |
| 859 | mate landing | 5 / 5 | 18 / 18 | not materialized | mate/path chain evidence exists for every terminal side |
| 860 | mate-chain worklist | 5 / 5 | 18 / 18 | not materialized | 54 ranked candidate edges, 0 component-path-terminal edges |
| 861 | mate-chain gap-reduction | 5 / 5 | 18 / 18 mate-union gap-reducing | 0 | mate records carry missing k-mers, but exact stitch cannot connect them |
| 862 | mate-chain junction bounds | 3 / 5 edge-ready | 6 / 18 edge-ready | not materialized | subset has read-pair anchors close to the mate-record edge |
| 863 | mate-edge materialization | 3 / 5 gap-reducing | 6 / 18 gap-reducing | 0 | 13 edge-ready candidates all improve coverage, but none reaches full |

Materialized-candidate summary:

| cycle | group | materialized rows | target sides | genes | gap-reducing rows | full rows | mean source fraction | mean materialized fraction | mean gap reduction | max gap reduction |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 863 | all | 13 | 6 | 3 | 13 | 0 | 0.326 | 0.509 | 194.0 | 750 |
| 863 | left | 7 | 3 | 3 | 7 | 0 | 0.120 | 0.453 | 352.3 | 750 |
| 863 | right | 6 | 3 | 3 | 6 | 0 | 0.566 | 0.575 | 9.3 | 26 |

Top materialized rows:

| cycle | materialized id | candidate | dataset | output gene | transcript | side | edge distance | junction span | source fraction | materialized fraction | gap reduction | full |
|---:|---|---|---|---|---|---|---:|---:|---:|---:|---:|---:|
| 863 | terminal_mate_edge_candidate_1 | terminal_mate_chain_30 | c809_main_degraded_s6_seed7 | MinTx_c5_g1 | g5_i1 | left | 0 | 3 | 0.000 | 0.710 | 750 | 0 |
| 863 | terminal_mate_edge_candidate_2 | terminal_mate_chain_31 | c809_val_soft_degraded_s6_seed7 | MinTx_c5_g1 | g5_i1 | left | 0 | 3 | 0.000 | 0.710 | 750 | 0 |
| 863 | terminal_mate_edge_candidate_5 | terminal_mate_chain_9 | c809_val_skew64_s6_seed17 | MinTx_c5_g1 | g6_i1 | left | 47 | 48 | 0.279 | 0.314 | 38 | 0 |
| 863 | terminal_mate_edge_candidate_6 | terminal_mate_chain_34 | c809_val_skew64_s6_seed17 | MinTx_c5_g1 | g6_i1 | right | 45 | 71 | 0.279 | 0.303 | 26 | 0 |

## Interpretation

Cycle863 confirms that the Cycle862 edge-ready subset is productive: every
materialized row improves target-transcript k-mer coverage. This is the first
terminal mate-chain step in the current branch that turns the read-pair
diagnostic into actual candidate sequences.

It still does not solve full conversion. The strongest left-side candidates
recover about `0.71` of `g5_i1`, which is a large improvement from zero source
coverage, but still below the `0.95` full threshold. The right-side candidates
mostly add small gains because their source record already carries much of the
target and the mate edge adds only a small missing slice.

The next cycle should therefore add a second-stage evaluation before any default
promotion:

1. combine the best left and right materialized candidates for the same target
   transcript when both sides are edge-ready;
2. reject candidates whose mate-edge segment is too broad unless the added
   k-mers are read-supported;
3. run a leave-one-in assembly replay with only gap-reducing candidates to
   measure full/contained recall, uncontained contigs, and chimeric rate.

This follows the transcript-graph lesson: a paired edge is useful, but full
isoform recovery usually needs consistent chaining across both transcript ends
or across an internal path, not one terminal edge alone.
