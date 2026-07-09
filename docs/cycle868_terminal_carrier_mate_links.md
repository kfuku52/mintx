# Cycle868 terminal carrier mate links

## Objective

Cycle867 showed that every unbounded carrier interval is strongly supported by
raw-read k-mers, but no single read spans a whole interval. This cycle checks
whether paired reads link the current best source candidate to the carrier
interval, which is the missing safety signal before materializing the interval.

## Implementation

Added `bench/summarize_terminal_carrier_mate_links.py`.

The diagnostic consumes:

- the Cycle856 case summary;
- the Cycle863 mate-edge candidate TSV and FASTA;
- the Cycle864 pair-combination TSV;
- the Cycle866 carrier interval TSV;
- each run's raw paired reads and component-path assembly FASTA.

For each carrier interval, it reconstructs the best source sequence, builds
k-mer sets for the source and carrier interval, and counts read pairs where one
mate anchors to the source and the other mate anchors to the carrier interval.
Both read orientations are considered by default.

Added `bench/test_summarize_terminal_carrier_mate_links.py`.

## Verification

```text
python3 -m unittest bench.test_summarize_terminal_carrier_mate_links
python3 -m py_compile bench/summarize_terminal_carrier_mate_links.py bench/test_summarize_terminal_carrier_mate_links.py
```

Both passed.

## Cycle-numbered comparison

Run:

```text
python3 bench/summarize_terminal_carrier_mate_links.py \
  --case-summary work/cycle856_positive_case_scan/cycle809_conservative_near_below_summary.tsv \
  --edge-candidates work/cycle863_terminal_mate_edge_candidates/cycle856_terminal_mate_edge_candidates.tsv \
  --edge-fasta work/cycle863_terminal_mate_edge_candidates/cycle856_terminal_mate_edge_candidates.fa \
  --pair-combinations work/cycle864_terminal_mate_edge_pair_combinations/cycle856_terminal_mate_edge_pair_combinations.tsv \
  --carrier-intervals work/cycle866_terminal_carrier_intervals/cycle856_terminal_carrier_intervals.tsv \
  --out work/cycle868_terminal_carrier_mate_links/cycle856_terminal_carrier_mate_links.tsv \
  --summary-out work/cycle868_terminal_carrier_mate_links/cycle856_terminal_carrier_mate_links.summary.tsv \
  -k 25 --min-source-anchor-kmers 3 --min-carrier-anchor-kmers 3
```

Outputs:

```text
work/cycle868_terminal_carrier_mate_links/cycle856_terminal_carrier_mate_links.tsv
work/cycle868_terminal_carrier_mate_links/cycle856_terminal_carrier_mate_links.summary.tsv
```

Terminal-deficit progression:

| cycle | diagnostic/materializer | useful coverage | full conversions | key result |
|---:|---|---:|---:|---|
| 865 | remaining k-mer carriers | 3 / 3 targets have same-gene carriers | 0 | carrier records add missing k-mers but still do not close full |
| 866 | carrier interval boundedness | 3 / 3 carriers have single useful interval | 0 bounded intervals | useful intervals are not bounded by best-source k-mers |
| 867 | carrier interval read support | 3 / 3 intervals fully read-kmer-supported | not materialized | raw reads support all interval k-mers, but no single read spans the interval |
| 868 | source-to-carrier mate links | 3 / 3 targets have mate-pair links | not materialized | paired reads link best source candidates to carrier intervals |

Mate-link summary:

| cycle | target rows | targets with pair link | mean source-anchor reads | mean carrier-anchor reads | mean source-to-carrier pair reads | mean pair fraction | mean max source anchor kmers | mean max carrier anchor kmers |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 868 | 3 | 3 | 1787.7 | 580.3 | 526.3 | 0.00877 | 76.0 | 76.0 |

Target details:

| cycle | target | best source | carrier | source-anchor reads | carrier-anchor reads | source-to-carrier pair reads | mean source anchor in links | mean carrier anchor in links |
|---:|---|---|---|---:|---:|---:|---:|---:|
| 868 | c809_main_degraded_s6_seed7:MinTx_c5_g1:g5_i1 | terminal_mate_edge_pair_7 | MinTx_c5_g1_i6 | 1676 | 590 | 509 | 57.9 | 41.3 |
| 868 | c809_val_soft_degraded_s6_seed7:MinTx_c5_g1:g5_i1 | terminal_mate_edge_pair_6 | MinTx_c5_g1_i6 | 1676 | 590 | 509 | 57.9 | 41.3 |
| 868 | c809_val_skew64_s6_seed17:MinTx_c5_g1:g6_i1 | terminal_mate_edge_pair_10 | MinTx_c5_g1_i5 | 2011 | 561 | 561 | 65.9 | 49.9 |

## Interpretation

Cycle868 supplies the safety signal that Cycle867 was missing. The carrier
intervals are not just read-kmer-supported; they are also linked to the current
best source candidates by hundreds of paired reads. This is much closer to the
transcript-graph operation we want: the carrier interval is supported as part
of the same local molecule context, not merely as an isolated same-gene record.

The next implementation cycle should materialize only these carrier intervals,
with guards:

1. `fully_read_supported=1` from Cycle867;
2. `has_pair_link=1` from Cycle868;
3. materialize the carrier interval only, not the full carrier record;
4. replay as an assembly candidate and evaluate full/contained recall,
   uncontained contigs, and chimeric rate.

If the replay is clean, this becomes the first credible terminal-partial to
internal-carrier fullization path in the current branch.
