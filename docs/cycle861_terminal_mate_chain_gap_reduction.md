# Cycle861 terminal mate-chain gap reduction

## Objective

Continue the Cycle860 terminal mate-chain branch by separating two questions:

1. do same-gene mate records actually contain missing target-transcript k-mers?
2. can the current exact-overlap materialization safely connect those records?

Cycle860 showed that all terminal targets have same-gene mate candidates, but
none has a simple terminal component-path relation. This cycle measures whether
the mate side is biologically useful before writing a broader junction
materializer.

## Implementation

Added `bench/summarize_terminal_mate_chain_gap_reduction.py`.

The diagnostic consumes:

- the Cycle856 near-below case summary;
- the Cycle860 terminal mate-chain worklist;
- each run's truth transcript FASTA and component-path assembly FASTA.

For each worklist row, it reports target-transcript 25-mer coverage for:

1. the source record alone;
2. the source record plus the direct terminal read extension;
3. the union of source/extension k-mers and mate-record k-mers;
4. an exact suffix/prefix source-to-mate stitch, if one exists.

Added `bench/test_summarize_terminal_mate_chain_gap_reduction.py`.

## Verification

```text
python3 -m unittest bench.test_summarize_terminal_mate_chain_gap_reduction
python3 -m py_compile bench/summarize_terminal_mate_chain_gap_reduction.py bench/test_summarize_terminal_mate_chain_gap_reduction.py
```

Both passed.

## Cycle-numbered comparison

Run:

```text
python3 bench/summarize_terminal_mate_chain_gap_reduction.py \
  --case-summary work/cycle856_positive_case_scan/cycle809_conservative_near_below_summary.tsv \
  --worklist work/cycle860_terminal_mate_chain_worklist/cycle856_terminal_mate_chain.worklist.tsv \
  --out work/cycle861_terminal_mate_chain_gap_reduction/cycle856_terminal_mate_chain_gap_reduction.tsv \
  --summary-out work/cycle861_terminal_mate_chain_gap_reduction/cycle856_terminal_mate_chain_gap_reduction.summary.tsv \
  -k 25 --full-threshold 0.95 --min-stitch-overlap 20
```

Outputs:

```text
work/cycle861_terminal_mate_chain_gap_reduction/cycle856_terminal_mate_chain_gap_reduction.tsv
work/cycle861_terminal_mate_chain_gap_reduction/cycle856_terminal_mate_chain_gap_reduction.summary.tsv
```

Terminal-deficit progression:

| cycle | diagnostic | genes covered / total | target sides covered / total | full conversions | key result |
|---:|---|---:|---:|---:|---|
| 857 | pair selector on terminal targets | 0 / 5 | 0 / 18 | 0 | pair-count selector misses terminal class |
| 858 | direct read-terminal support | 5 / 5 | 18 / 18 supported | 1 / 18 sides gap-closed | support exists, but direct extension is usually too short |
| 859 | mate landing | 5 / 5 | 18 / 18 | not materialized | mate/path chain evidence exists for every terminal side |
| 860 | mate-chain worklist | 5 / 5 | 18 / 18 | not materialized | 54 ranked candidate edges, 0 component-path-terminal edges |
| 861 | mate-chain gap-reduction diagnostic | 5 / 5 | 18 / 18 mate-union gap-reducing | 0 | mate records carry missing k-mers, but exact stitch cannot yet connect them |

Gap-reduction summary:

| cycle | group | candidate rows | target sides | extension gap-reducing rows | mate-union gap-reducing rows | exact-stitch gap-reducing rows | extension full rows | mate-union full rows | exact-stitch full rows |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 861 | all | 54 | 18 | 30 | 52 | 0 | 0 | 0 | 0 |
| 861 | left | 27 | 9 | 3 | 25 | 0 | 0 | 0 | 0 |
| 861 | right | 27 | 9 | 27 | 27 | 0 | 0 | 0 | 0 |

Target-side coverage summary:

| cycle | group | target sides with extension gain | target sides with mate-union gain | target sides with exact-stitch gain | mean source fraction | mean extension fraction | mean mate-union fraction | mean exact-stitch fraction |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 861 | all | 10 / 18 | 18 / 18 | 0 / 18 | 0.374 | 0.378 | 0.653 | 0.374 |
| 861 | left | 1 / 9 | 9 / 9 | 0 / 9 | 0.031 | 0.031 | 0.576 | 0.031 |
| 861 | right | 9 / 9 | 9 / 9 | 0 / 9 | 0.717 | 0.725 | 0.730 | 0.717 |

Best mate-union rows by target side:

| cycle | candidate | dataset | output gene | transcript | side | gap kmers | source | mate | mate reads | relation | source fraction | extension fraction | mate-union fraction | mate-union gap reduction |
|---:|---|---|---|---|---|---:|---|---|---:|---|---:|---:|---:|---:|
| 861 | terminal_mate_chain_37 | c809_main_degraded_s6_seed23 | MinTx_c4_g1 | g3_i1 | left | 26 | MinTx_c4_g1_i2 | MinTx_c4_g1_i1 | 1 | disjoint | 0.000 | 0.000 | 0.838 | 1004 |
| 861 | terminal_mate_chain_30 | c809_main_degraded_s6_seed7 | MinTx_c5_g1 | g5_i1 | left | 2 | MinTx_c5_g1_i1 | MinTx_c5_g1_i2 | 141 | disjoint | 0.000 | 0.000 | 0.710 | 750 |
| 861 | terminal_mate_chain_36 | c809_val_skew64_s6_seed17 | MinTx_c5_g1 | g6_i1 | right | 1 | MinTx_c5_g1_i4 | MinTx_c5_g1_i3 | 37 | shared_suffix | 0.279 | 0.303 | 0.338 | 63 |
| 861 | terminal_mate_chain_15 | c809_main_degraded_s6_seed23 | MinTx_c4_g1 | g3_i2 | right | 67 | MinTx_c4_g1_i1 | MinTx_c4_g1_i4 | 97 | shared_suffix | 0.769 | 0.776 | 0.801 | 31 |

## Interpretation

Cycle861 gives a sharper diagnosis than Cycle860. The mate records are not
noise: using mate-record k-mers increases target-transcript coverage on every
terminal target side (`18 / 18`). The gain is especially large on left-side
cases, where the selected source record alone often carries no target k-mers
but the mate record recovers `0.50-0.84` of the target transcript.

However, this still does not produce full transcripts. No row reaches the
`0.95` full threshold under mate-union, and no row has an exact suffix/prefix
stitch with `>=20` bp overlap. So the missing piece is not "find the mate
record"; it is "construct the junction between terminal support and mate
record without creating a chimera".

The next cycle should implement a conservative read-pair junction search for
the high-priority Cycle861 rows:

1. start from terminal extension support;
2. use the mate read to anchor into the mate record;
3. infer only the bounded interval between the terminal extension and mate
   anchor;
4. require all junction-novel k-mers to be read-supported;
5. accept only candidates that reduce the measured target gap before adding
   them to assembly output.

This mirrors the useful part of transcript graph assemblers: paired reads do
not merely choose another contig; they constrain the missing path between a
terminal partial and an isoform-compatible downstream sequence.
