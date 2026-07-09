# Cycle865 terminal remaining k-mer carriers

## Objective

After Cycle864, simple left/right terminal mate-edge pairing still did not
produce full transcripts. This cycle asks where the remaining target k-mers
are: are they already present in same-gene component records, or do they require
new read-supported internal path construction?

## Implementation

Added `bench/summarize_terminal_remaining_kmer_carriers.py`.

The diagnostic consumes:

- the Cycle856 case summary;
- the Cycle863 mate-edge candidates and FASTA;
- the Cycle864 left/right pair combinations;
- each run's truth and component-path assembly FASTA.

For each dataset/output-gene/transcript, it chooses the best available source
candidate from the Cycle863 edge candidates and Cycle864 pair-union candidates,
then computes target-transcript k-mers still missing from that source. It scans
same-output-gene component records for carriers of those remaining k-mers and
reports whether the top carrier or all carriers would reach the full threshold.

Added `bench/test_summarize_terminal_remaining_kmer_carriers.py`.

## Verification

```text
python3 -m unittest bench.test_summarize_terminal_remaining_kmer_carriers
python3 -m py_compile bench/summarize_terminal_remaining_kmer_carriers.py bench/test_summarize_terminal_remaining_kmer_carriers.py
```

Both passed.

## Cycle-numbered comparison

Run:

```text
python3 bench/summarize_terminal_remaining_kmer_carriers.py \
  --case-summary work/cycle856_positive_case_scan/cycle809_conservative_near_below_summary.tsv \
  --edge-candidates work/cycle863_terminal_mate_edge_candidates/cycle856_terminal_mate_edge_candidates.tsv \
  --edge-fasta work/cycle863_terminal_mate_edge_candidates/cycle856_terminal_mate_edge_candidates.fa \
  --pair-combinations work/cycle864_terminal_mate_edge_pair_combinations/cycle856_terminal_mate_edge_pair_combinations.tsv \
  --out work/cycle865_terminal_remaining_kmer_carriers/cycle856_terminal_remaining_kmer_carriers.tsv \
  --summary-out work/cycle865_terminal_remaining_kmer_carriers/cycle856_terminal_remaining_kmer_carriers.summary.tsv \
  -k 25 --full-threshold 0.95
```

Outputs:

```text
work/cycle865_terminal_remaining_kmer_carriers/cycle856_terminal_remaining_kmer_carriers.tsv
work/cycle865_terminal_remaining_kmer_carriers/cycle856_terminal_remaining_kmer_carriers.summary.tsv
```

Terminal-deficit progression:

| cycle | diagnostic/materializer | target coverage | full conversions | key result |
|---:|---|---:|---:|---|
| 861 | mate-chain gap-reduction | 18 / 18 target sides mate-union gap-reducing | 0 | mate records carry missing k-mers |
| 862 | mate-chain junction bounds | 6 / 18 target sides edge-ready | not materialized | subset has mate anchors near record edge |
| 863 | mate-edge materialization | 13 / 13 edge-ready rows gap-reducing | 0 | concrete edge sequences improve coverage but remain partial |
| 864 | left/right edge-pair combination | 6 / 14 pairs improve over best single | 0 | simple two-end pairing still does not reach full |
| 865 | remaining k-mer carriers | 3 / 3 targets have same-gene carriers | 0 | existing records add missing k-mers but still do not close full |

Carrier summary:

| cycle | target rows | targets with carrier | top-carrier full | all-carriers full | mean best source fraction | mean best+top carrier fraction | mean best+all carriers fraction | mean top carrier fraction of missing |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 865 | 3 | 3 | 0 | 0 | 0.587 | 0.714 | 0.714 | 0.342 |

Target details:

| cycle | target | best source | best fraction | same-gene carriers | top carrier | top carrier missing k-mers | best+top fraction | full |
|---:|---|---|---:|---:|---|---:|---:|---:|
| 865 | c809_main_degraded_s6_seed7:MinTx_c5_g1:g5_i1 | terminal_mate_edge_pair_7 | 0.711 | 1 | MinTx_c5_g1_i6 | 122 | 0.827 | 0 |
| 865 | c809_val_soft_degraded_s6_seed7:MinTx_c5_g1:g5_i1 | terminal_mate_edge_pair_6 | 0.711 | 1 | MinTx_c5_g1_i6 | 122 | 0.827 | 0 |
| 865 | c809_val_skew64_s6_seed17:MinTx_c5_g1:g6_i1 | terminal_mate_edge_pair_10 | 0.339 | 1 | MinTx_c5_g1_i5 | 160 | 0.488 | 0 |

## Interpretation

Cycle865 shows that the remaining sequence is not entirely absent from the
component. Every target has at least one same-gene record carrying k-mers that
are still missing after the best terminal edge or edge-pair candidate.

However, simply adding the top carrier record is still not sufficient. For the
two `g5_i1` cases, the best terminal pair candidate reaches `0.711` and the top
carrier lifts it to `0.827`, a useful but still partial recovery. For `g6_i1`,
the lift is smaller (`0.339 -> 0.488`). No target reaches the `0.95` full
threshold even when all same-gene carriers are used.

The next cycle should stop treating carrier records as whole chunks and instead
look for read-supported internal segments within those carriers:

1. locate the remaining target k-mer intervals covered by the carrier record;
2. find whether those intervals are bounded by existing edge/pair candidate
   k-mers;
3. require raw-read support for carrier-derived novel k-mers before
   materialization;
4. materialize only the bounded carrier segment rather than appending the whole
   carrier record.

That is the path-level operation MinTx is still missing compared with graph
assemblers: after terminal anchoring finds the local component, full recovery
requires selecting the right internal subpath, not merging every same-gene
record wholesale.
