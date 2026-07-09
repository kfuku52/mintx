# Cycle866 terminal carrier intervals

## Objective

Cycle865 showed that every remaining terminal target has a same-gene carrier
record, but even adding all carrier k-mers does not reach full recovery. This
cycle checks whether the useful carrier k-mers form bounded internal intervals
that can be safely cut out and materialized.

## Implementation

Added `bench/summarize_terminal_carrier_intervals.py`.

The diagnostic consumes:

- the Cycle856 case summary;
- the Cycle863 mate-edge candidates and FASTA;
- the Cycle864 left/right pair combinations;
- the Cycle865 remaining-kmer carrier detail;
- each run's truth and component-path assembly FASTA.

For each target, it reconstructs the best source sequence, finds target k-mers
missing from that source, maps those missing k-mers onto the top carrier record,
and reports:

- carrier interval count;
- largest missing-kmer interval in the carrier;
- nearest best-source k-mer on the left and right of that interval;
- whether the interval is bounded within `--max-bound-distance-kmers`.

Added `bench/test_summarize_terminal_carrier_intervals.py`.

## Verification

```text
python3 -m unittest bench.test_summarize_terminal_carrier_intervals
python3 -m py_compile bench/summarize_terminal_carrier_intervals.py bench/test_summarize_terminal_carrier_intervals.py
```

Both passed.

## Cycle-numbered comparison

Run:

```text
python3 bench/summarize_terminal_carrier_intervals.py \
  --case-summary work/cycle856_positive_case_scan/cycle809_conservative_near_below_summary.tsv \
  --edge-candidates work/cycle863_terminal_mate_edge_candidates/cycle856_terminal_mate_edge_candidates.tsv \
  --edge-fasta work/cycle863_terminal_mate_edge_candidates/cycle856_terminal_mate_edge_candidates.fa \
  --pair-combinations work/cycle864_terminal_mate_edge_pair_combinations/cycle856_terminal_mate_edge_pair_combinations.tsv \
  --remaining-carriers work/cycle865_terminal_remaining_kmer_carriers/cycle856_terminal_remaining_kmer_carriers.tsv \
  --out work/cycle866_terminal_carrier_intervals/cycle856_terminal_carrier_intervals.tsv \
  --summary-out work/cycle866_terminal_carrier_intervals/cycle856_terminal_carrier_intervals.summary.tsv \
  -k 25 --max-bound-distance-kmers 25
```

Outputs:

```text
work/cycle866_terminal_carrier_intervals/cycle856_terminal_carrier_intervals.tsv
work/cycle866_terminal_carrier_intervals/cycle856_terminal_carrier_intervals.summary.tsv
```

Terminal-deficit progression:

| cycle | diagnostic/materializer | useful coverage | full conversions | key result |
|---:|---|---:|---:|---|
| 863 | mate-edge materialization | 13 / 13 edge-ready rows gap-reducing | 0 | concrete edge sequences improve coverage but remain partial |
| 864 | left/right edge-pair combination | 6 / 14 pairs improve over best single | 0 | simple two-end pairing still does not reach full |
| 865 | remaining k-mer carriers | 3 / 3 targets have same-gene carriers | 0 | carrier records add missing k-mers but still do not close full |
| 866 | carrier interval boundedness | 3 / 3 carriers have single useful interval | 0 bounded intervals | useful carrier intervals are not bounded by best-source k-mers |

Carrier interval summary:

| cycle | target rows | carrier rows | bounded rows | mean remaining missing kmers | mean carrier missing kmers | mean interval count | mean largest interval kmers | mean source kmers in carrier |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 866 | 3 | 3 | 0 | 439.7 | 134.7 | 1.0 | 134.7 | 8.7 |

Target details:

| cycle | target | best source | carrier | carrier bases | carrier missing kmers | intervals | largest interval | left bound | right bound | bounded |
|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| 866 | c809_main_degraded_s6_seed7:MinTx_c5_g1:g5_i1 | terminal_mate_edge_pair_7 | MinTx_c5_g1_i6 | 146 | 122 | 1 | 122 | -1 | -1 | 0 |
| 866 | c809_val_soft_degraded_s6_seed7:MinTx_c5_g1:g5_i1 | terminal_mate_edge_pair_6 | MinTx_c5_g1_i6 | 146 | 122 | 1 | 122 | -1 | -1 | 0 |
| 866 | c809_val_skew64_s6_seed17:MinTx_c5_g1:g6_i1 | terminal_mate_edge_pair_10 | MinTx_c5_g1_i5 | 210 | 160 | 1 | 160 | 1 | -1 | 0 |

## Interpretation

Cycle866 rules out the safest internal-cut strategy for these targets. The
carrier k-mers are cleanly localized: each target has one carrier interval, and
the useful interval is only `122-160` k-mers long. But the interval is not
bounded by best-source k-mers on both sides. For `g5_i1`, the top carrier is
essentially an unanchored 146 bp segment. For `g6_i1`, one side is close to a
best-source k-mer, but the other side remains unbounded.

This matters because a bounded carrier segment could be promoted with a simple
subpath cut. That is not justified here. The next cycle should therefore test
orthogonal safety signals for these unbounded carrier segments:

1. raw-read support across the carrier segment;
2. mate-pair links from the best source candidate to the carrier segment;
3. whether the carrier segment is contained in the truth-like read path without
   introducing uncontained sequence in replay.

In short, the remaining fullization problem has moved from "find the carrier"
to "prove the unbounded carrier segment belongs in this isoform".
