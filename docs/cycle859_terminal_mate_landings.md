# Cycle859 terminal-support mate landings

## Objective

Continue the terminal-deficit branch from Cycle858. Cycle858 showed that all
terminal targets have direct read-terminal support, but most direct extensions
are too short to close the measured gap. This cycle tests whether the mates of
those terminal-supporting reads land on other records in the same output gene,
which would support a mate/path-guided terminal chain rather than a single read
tail append.

## Implementation

Added `bench/summarize_terminal_support_mate_landings.py`.

The diagnostic consumes:

- the Cycle856 near-below case summary;
- the Cycle858 terminal support TSV;
- each run's raw component-path FASTA and paired reads.

For each Cycle858 terminal-support side, it:

1. parses the best extension from the support profile;
2. rescans paired reads for reads supporting that extension from the best
   source record;
3. checks whether the mate read has at least `--min-mate-anchor-kmers` exact
   k-mers in any same-output-gene record;
4. reports landing-read counts and whether mates land on records other than the
   source record.

Added `bench/test_summarize_terminal_support_mate_landings.py`.

## Verification

```text
python3 -m unittest bench.test_summarize_terminal_support_mate_landings
python3 -m py_compile bench/summarize_terminal_support_mate_landings.py bench/test_summarize_terminal_support_mate_landings.py
```

Both passed.

## Cycle-numbered comparison

Run:

```text
python3 bench/summarize_terminal_support_mate_landings.py \
  --case-summary work/cycle856_positive_case_scan/cycle809_conservative_near_below_summary.tsv \
  --terminal-support work/cycle858_terminal_deficit_support/cycle856_terminal_support.tsv \
  --out work/cycle859_terminal_mate_landings/cycle856_terminal_mate_landings.tsv \
  --summary-out work/cycle859_terminal_mate_landings/cycle856_terminal_mate_landings.summary.tsv \
  -k 25 --min-anchor 35 --max-overlap 140 --max-extension-bases 160 \
  --min-mate-anchor-kmers 3
```

Outputs:

```text
work/cycle859_terminal_mate_landings/cycle856_terminal_mate_landings.tsv
work/cycle859_terminal_mate_landings/cycle856_terminal_mate_landings.summary.tsv
```

Terminal-deficit progression:

| cycle | diagnostic | genes covered / total | target sides covered / total | key result |
|---:|---|---:|---:|---|
| 857 | pair selector on terminal targets | 0 / 5 | 0 / 18 | pair-count selector misses terminal class |
| 858 | direct read-terminal support | 5 / 5 | 18 / 18 supported, 1 / 18 gap-closed | support exists, but direct extension is usually too short |
| 859 | mate landing from terminal-supporting reads | 5 / 5 with other-record mate landing | 18 / 18 with other-record mate landing | mate/path chain evidence exists for every terminal side |

Mate landing summary:

| cycle | group | target sides | supporting reads | mate landing reads | mate landing fraction | sides with other-record landing | genes with other-record landing |
|---:|---|---:|---:|---:|---:|---:|---:|
| 859 | all | 18 | 1490 | 1424 | 0.956 | 18 | 5 |
| 859 | left | 9 | 398 | 398 | 1.000 | 9 | 5 |
| 859 | right | 9 | 1092 | 1026 | 0.940 | 9 | 5 |

Representative rows:

| cycle | dataset | output gene | side | gap kmers | supporting reads | mate landing reads | other landing records | max mate anchor kmers |
|---:|---|---|---|---:|---:|---:|---:|---:|
| 859 | main_degraded_s6_seed23 | MinTx_c4_g1 | right | 67 | 97 | 97 | 4 | 76 |
| 859 | main_degraded_s6_seed7 | MinTx_c5_g1 | right | 102 | 204 | 171 | 5 | 76 |
| 859 | val_skew64_s6_seed17 | MinTx_c5_g1 | left | 83 | 66 | 66 | 3 | 76 |
| 859 | val_soft_degraded_s6_seed7 | MinTx_c5_g1 | right | 102 | 204 | 171 | 5 | 76 |

## Interpretation

Cycle859 gives the missing terminal-chain signal. The terminal-supporting read
itself often contributes only a short extension, but its mate almost always
lands on another record in the same output gene. This is exactly the evidence
needed for a mate/path-guided terminal chain:

- choose a deficient side from coverage-hit gaps;
- choose a source record from direct read-terminal support;
- use the supporting read's mate landing to choose the next same-gene record;
- materialize only chains that reduce the measured terminal gap.

This is much closer to what graph/path assemblers exploit implicitly: paired
fragments connect a terminal partial record to another isoform-compatible
record even when one read does not span the full missing interval.

The next implementation cycle should convert this diagnostic into a candidate
worklist: source record, side, extension sequence, mate landing record, and
same-gene path relation. The first materializer should be conservative and
report candidate gap-reduction before changing the default assembly output.
