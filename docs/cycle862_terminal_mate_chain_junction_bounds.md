# Cycle862 terminal mate-chain junction bounds

## Objective

Continue the Cycle861 terminal mate-chain branch by checking whether paired
reads constrain the missing junction between the terminal extension and the
mate record. Cycle861 showed that mate records carry missing target k-mers, but
exact suffix/prefix stitching cannot connect them. This cycle measures whether
the mate read anchors close enough to the relevant mate-record edge to support a
bounded terminal junction.

## Implementation

Added `bench/summarize_terminal_mate_chain_junction_bounds.py`.

For each Cycle860 worklist row, the diagnostic:

1. rescans paired reads for reads supporting the row's terminal extension;
2. checks the supporting read's mate against the selected mate record;
3. records the best exact mate-record anchor position and anchor length;
4. measures edge distance: left edge for right extensions, right edge for left
   extensions;
5. reports `edge_ready=1` when the best mate anchor is within
   `--edge-ready-bases` of the relevant record edge.

Added `bench/test_summarize_terminal_mate_chain_junction_bounds.py`.

## Verification

```text
python3 -m unittest bench.test_summarize_terminal_mate_chain_junction_bounds
python3 -m py_compile bench/summarize_terminal_mate_chain_junction_bounds.py bench/test_summarize_terminal_mate_chain_junction_bounds.py
```

Both passed.

## Cycle-numbered comparison

Run:

```text
python3 bench/summarize_terminal_mate_chain_junction_bounds.py \
  --case-summary work/cycle856_positive_case_scan/cycle809_conservative_near_below_summary.tsv \
  --worklist work/cycle860_terminal_mate_chain_worklist/cycle856_terminal_mate_chain.worklist.tsv \
  --out work/cycle862_terminal_mate_chain_junction_bounds/cycle856_terminal_mate_chain_junction_bounds.tsv \
  --summary-out work/cycle862_terminal_mate_chain_junction_bounds/cycle856_terminal_mate_chain_junction_bounds.summary.tsv \
  -k 25 --min-anchor 35 --max-overlap 140 --max-extension-bases 160 \
  --min-mate-anchor-kmers 3 --edge-ready-bases 50
```

Outputs:

```text
work/cycle862_terminal_mate_chain_junction_bounds/cycle856_terminal_mate_chain_junction_bounds.tsv
work/cycle862_terminal_mate_chain_junction_bounds/cycle856_terminal_mate_chain_junction_bounds.summary.tsv
```

Terminal-deficit progression:

| cycle | diagnostic | genes covered / total | target sides covered / total | full conversions | key result |
|---:|---|---:|---:|---:|---|
| 857 | pair selector on terminal targets | 0 / 5 | 0 / 18 | 0 | pair-count selector misses terminal class |
| 858 | direct read-terminal support | 5 / 5 | 18 / 18 supported | 1 / 18 sides gap-closed | support exists, but direct extension is usually too short |
| 859 | mate landing | 5 / 5 | 18 / 18 | not materialized | mate/path chain evidence exists for every terminal side |
| 860 | mate-chain worklist | 5 / 5 | 18 / 18 | not materialized | 54 ranked candidate edges, 0 component-path-terminal edges |
| 861 | mate-chain gap-reduction | 5 / 5 | 18 / 18 mate-union gap-reducing | 0 | mate records carry missing k-mers, but exact stitch cannot connect them |
| 862 | mate-chain junction bounds | 3 / 5 edge-ready | 6 / 18 edge-ready | not materialized | subset has read-pair anchors close to the mate-record edge |

Junction-bound summary:

| cycle | group | candidate rows | target sides | mate-anchor rows | edge-ready rows | edge-ready target sides | edge-ready genes | median edge distance | median junction span |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 862 | all | 54 | 18 | 54 | 13 | 6 | 3 | 176 | 223 |
| 862 | left | 27 | 9 | 27 | 7 | 3 | 3 | 176 | 223 |
| 862 | right | 27 | 9 | 27 | 6 | 3 | 3 | 162 | 163 |
| 862 | relation=disjoint | 36 | 18 | 36 | 12 | 6 | 3 | 159 | 186 |
| 862 | relation=shared_suffix | 16 | 10 | 16 | 1 | 1 | 1 | 434 | 441 |

Top edge-ready candidates:

| cycle | candidate | dataset | output gene | transcript | side | gap kmers | source | mate | relation | extension bases | supporting reads | mate-anchor reads | edge-ready reads | best edge distance | junction span |
|---:|---|---|---|---|---|---:|---|---|---|---:|---:|---:|---:|---:|---:|
| 862 | terminal_mate_chain_1 | c809_main_degraded_s6_seed7 | MinTx_c5_g1 | g5_i1 | right | 102 | MinTx_c5_g1_i2 | MinTx_c5_g1_i1 | disjoint | 1 | 204 | 171 | 102 | 0 | 1 |
| 862 | terminal_mate_chain_30 | c809_main_degraded_s6_seed7 | MinTx_c5_g1 | g5_i1 | left | 2 | MinTx_c5_g1_i1 | MinTx_c5_g1_i2 | disjoint | 3 | 163 | 141 | 138 | 0 | 3 |
| 862 | terminal_mate_chain_7 | c809_val_skew64_s6_seed17 | MinTx_c5_g1 | g6_i1 | left | 83 | MinTx_c5_g1_i4 | MinTx_c5_g1_i1 | disjoint | 1 | 66 | 66 | 7 | 24 | 25 |
| 862 | terminal_mate_chain_34 | c809_val_skew64_s6_seed17 | MinTx_c5_g1 | g6_i1 | right | 1 | MinTx_c5_g1_i4 | MinTx_c5_g1_i1 | disjoint | 26 | 102 | 102 | 1 | 45 | 71 |

## Interpretation

Cycle862 shows that the read-pair junction problem is not uniformly hopeless.
Every Cycle860 candidate has mate anchors, and a useful subset has mate anchors
near the mate-record edge:

- `13 / 54` candidate rows are edge-ready at the 50 bp threshold;
- those rows cover `6 / 18` target sides and `3 / 5` target genes;
- most edge-ready rows are `disjoint`, so path relation alone would have
  rejected them even though read-pair evidence makes them plausible;
- the best rows have very small junction spans (`1-3` bp), which are strong
  candidates for a first bounded materializer.

This narrows the next implementation step. The materializer should not consume
all mate-union rows from Cycle861. It should start with Cycle862 `edge_ready=1`
rows, require the terminal extension and mate anchor to be supported by the same
read pair, and only append the mate-record edge segment when the resulting
sequence reduces the measured target gap. That is closer to transcript graph
threading: use paired reads to choose a local path, not a broad same-gene merge.
