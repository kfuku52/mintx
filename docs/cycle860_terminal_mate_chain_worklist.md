# Cycle860 terminal mate-chain worklist

## Objective

Convert the Cycle859 mate-landing diagnostic into a concrete candidate
worklist for terminal partial-to-full recovery. Cycle859 showed that mates of
terminal-supporting reads almost always land on other records in the same
output gene. This cycle records which source record, missing side, extension
sequence, and mate record should be considered by a terminal chain
materializer.

## Implementation

Added `bench/build_terminal_mate_chain_worklist.py`.

The worklist builder consumes:

- the Cycle856 near-below case summary;
- the Cycle859 terminal mate-landing TSV;
- each run's component-path FASTA.

For each terminal side, it:

1. keeps the top same-gene mate landing records;
2. computes the component-path relation between the source and mate records;
3. reports the read-supported extension sequence and missing-side gap size;
4. ranks candidates by gap size, mate landing support, side, extension length,
   and whether the component path is already terminal-contiguous.

Added `bench/test_build_terminal_mate_chain_worklist.py`.

## Verification

```text
python3 -m unittest bench.test_build_terminal_mate_chain_worklist
python3 -m py_compile bench/build_terminal_mate_chain_worklist.py bench/test_build_terminal_mate_chain_worklist.py
```

Both passed.

## Cycle-numbered comparison

Run:

```text
python3 bench/build_terminal_mate_chain_worklist.py \
  --case-summary work/cycle856_positive_case_scan/cycle809_conservative_near_below_summary.tsv \
  --mate-landings work/cycle859_terminal_mate_landings/cycle856_terminal_mate_landings.tsv \
  --out work/cycle860_terminal_mate_chain_worklist/cycle856_terminal_mate_chain.worklist.tsv \
  --summary-out work/cycle860_terminal_mate_chain_worklist/cycle856_terminal_mate_chain.summary.tsv \
  --min-landing-reads 1 --max-mates-per-side 3
```

Outputs:

```text
work/cycle860_terminal_mate_chain_worklist/cycle856_terminal_mate_chain.worklist.tsv
work/cycle860_terminal_mate_chain_worklist/cycle856_terminal_mate_chain.summary.tsv
```

Terminal-deficit progression:

| cycle | diagnostic | genes covered / total | target sides covered / total | key result |
|---:|---|---:|---:|---|
| 857 | pair selector on terminal targets | 0 / 5 | 0 / 18 | pair-count selector misses terminal class |
| 858 | direct read-terminal support | 5 / 5 | 18 / 18 supported, 1 / 18 gap-closed | support exists, but direct extension is usually too short |
| 859 | mate landing from terminal-supporting reads | 5 / 5 with other-record mate landing | 18 / 18 with other-record mate landing | mate/path chain evidence exists for every terminal side |
| 860 | mate-chain worklist | 5 / 5 with same-gene mate candidates | 18 / 18 with same-gene mate candidates | 54 ranked candidate edges, but 0 component-path-terminal edges |

Worklist summary:

| cycle | group | worklist rows | terminal-path rows | same-gene rows | target genes | genes with terminal path | source records | mate records | mean gap kmers | mean landing reads |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 860 | all | 54 | 0 | 54 | 5 | 0 | 5 | 9 | 47.2 | 69.7 |
| 860 | left | 27 | 0 | 27 | 5 | 0 | 3 | 7 | 27.0 | 37.6 |
| 860 | right | 27 | 0 | 27 | 5 | 0 | 3 | 7 | 67.4 | 101.9 |

Path-relation breakdown:

| cycle | relation | candidate rows |
|---:|---|---:|
| 860 | disjoint | 36 |
| 860 | shared_suffix | 16 |
| 860 | internal_variant_same_ends | 2 |

Top ranked candidates:

| cycle | dataset | output gene | side | gap kmers | source record | mate record | mate landing reads | path relation | priority score |
|---:|---|---|---|---:|---|---|---:|---|---:|
| 860 | c809_main_degraded_s6_seed7 | MinTx_c5_g1 | right | 102 | MinTx_c5_g1_i2 | MinTx_c5_g1_i1 | 171 | disjoint | 21802.5 |
| 860 | c809_val_soft_degraded_s6_seed7 | MinTx_c5_g1 | right | 102 | MinTx_c5_g1_i2 | MinTx_c5_g1_i1 | 171 | disjoint | 21802.5 |
| 860 | c809_main_degraded_s6_seed7 | MinTx_c5_g1 | right | 102 | MinTx_c5_g1_i2 | MinTx_c5_g1_i3 | 160 | disjoint | 20400.0 |
| 860 | c809_val_soft_degraded_s6_seed7 | MinTx_c5_g1 | right | 102 | MinTx_c5_g1_i2 | MinTx_c5_g1_i3 | 160 | disjoint | 20400.0 |
| 860 | c809_main_degraded_s6_seed7 | MinTx_c5_g1 | right | 102 | MinTx_c5_g1_i2 | MinTx_c5_g1_i4 | 58 | shared_suffix | 7395.0 |

## Interpretation

Cycle860 confirms that the terminal targets are not lacking mate evidence:
every Cycle856 terminal target gene now has ranked same-gene mate-chain
candidates. However, none of those candidates is a simple terminal extension
according to the current component-path relation. Most are `disjoint`, with a
smaller `shared_suffix` class.

That means the next materializer should not only look for source/mate component
paths that already concatenate cleanly. The useful signal is read-pair support:
a terminal-supporting read supplies the first extension, and its mate points to
another same-gene record that may carry the downstream sequence. The safe next
step is therefore a conservative read-pair/materialized-chain prototype that:

1. starts from the highest-priority Cycle860 rows;
2. requires same-gene mate landing and gap reduction;
3. allows disjoint or shared-suffix source/mate paths only when the read-pair
   evidence supplies the missing link;
4. reports candidate gap reduction before changing default assembly output.

This keeps the failure visible: Cycle860 did not improve full recall by itself.
It produced the target list needed for the first terminal-chain materializer.
