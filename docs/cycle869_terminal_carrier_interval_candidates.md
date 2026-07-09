# Cycle869 terminal carrier interval candidates

## Objective

Cycle869 materialized the terminal carrier intervals identified in Cycles 865-868
as concrete diagnostic candidate sequences. The aim was to test whether the
read-supported and mate-linked carrier intervals are sufficient to convert the
remaining terminal partials to full transcripts.

Because Cycle866 showed that the intervals are not bounded by source k-mers, the
materializer deliberately inserts an `N` spacer between the best current source
and the carrier interval. This prevents artificial cross-boundary k-mers from
counting as recovered sequence.

## Implementation

Added `bench/materialize_terminal_carrier_interval_candidates.py`.

The script:

- reconstructs best source sequences from Cycle863 mate-edge candidates and
  Cycle864 pair-union candidates;
- requires `fully_read_supported=1` from Cycle867 by default;
- requires `has_pair_link=1` from Cycle868 by default;
- appends the carrier interval after an `N` spacer;
- reports source and materialized transcript k-mer coverage, gap reduction,
  full conversion, support flags, mate-link counts, and optional FASTA records.

Added `bench/test_materialize_terminal_carrier_interval_candidates.py`.

The tests cover:

- a supported synthetic interval that raises recovery to full transcript k-mer
  coverage;
- filtering when required read support is absent.

## Verification

```bash
python3 -m py_compile \
  bench/materialize_terminal_carrier_interval_candidates.py \
  bench/test_materialize_terminal_carrier_interval_candidates.py

python3 -m unittest bench.test_materialize_terminal_carrier_interval_candidates
```

## Cycle869 run

```bash
python3 bench/materialize_terminal_carrier_interval_candidates.py \
  --case-summary work/cycle856_positive_case_scan/cycle809_conservative_near_below_summary.tsv \
  --edge-candidates work/cycle863_terminal_mate_edge_candidates/cycle856_terminal_mate_edge_candidates.tsv \
  --edge-fasta work/cycle863_terminal_mate_edge_candidates/cycle856_terminal_mate_edge_candidates.fa \
  --pair-combinations work/cycle864_terminal_mate_edge_pair_combinations/cycle856_terminal_mate_edge_pair_combinations.tsv \
  --carrier-intervals work/cycle866_terminal_carrier_intervals/cycle856_terminal_carrier_intervals.tsv \
  --carrier-read-support work/cycle867_terminal_carrier_read_support/cycle856_terminal_carrier_read_support.tsv \
  --carrier-mate-links work/cycle868_terminal_carrier_mate_links/cycle856_terminal_carrier_mate_links.tsv \
  --out work/cycle869_terminal_carrier_interval_candidates/cycle856_terminal_carrier_interval_candidates.tsv \
  --summary-out work/cycle869_terminal_carrier_interval_candidates/cycle856_terminal_carrier_interval_candidates.summary.tsv \
  --fasta-out work/cycle869_terminal_carrier_interval_candidates/cycle856_terminal_carrier_interval_candidates.fa \
  -k 25 --full-threshold 0.95 --spacer-bases 100
```

Outputs:

- `work/cycle869_terminal_carrier_interval_candidates/cycle856_terminal_carrier_interval_candidates.tsv`
- `work/cycle869_terminal_carrier_interval_candidates/cycle856_terminal_carrier_interval_candidates.summary.tsv`
- `work/cycle869_terminal_carrier_interval_candidates/cycle856_terminal_carrier_interval_candidates.fa`

## Cycle-numbered comparison

| Cycle | Probe | Rows / targets | Full conversions | Main signal |
|---:|---|---:|---:|---|
| 865 | remaining k-mer carriers | 3 / 3 targets with same-gene carrier | 0 | best source + carrier raises mean fraction to 0.714 |
| 866 | carrier intervals | 3 / 3 targets with one useful interval | 0 | intervals are not source-kmer bounded |
| 867 | carrier read support | 3 / 3 intervals fully supported | 0 | interval k-mers are read-supported, but no single spanning read |
| 868 | carrier mate links | 3 / 3 targets pair-linked | 0 | source-to-carrier mate links exist for all targets |
| 869 | materialized carrier interval candidates | 3 / 3 materialized and gap-reducing | 0 | mean fraction improves 0.587 -> 0.714, but no full conversion |

## Cycle869 summary

| group | input_rows | materialized_rows | gap_reducing_rows | full_rows | targets_with_gap_reduction | targets_with_full | mean_source_fraction | mean_materialized_fraction | mean_gap_reduction | max_gap_reduction | mean_interval_bases | fasta_records |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| all | 3 | 3 | 3 | 0 | 3 | 0 | 0.586989 | 0.713761 | 134.667 | 160 | 158.667 | 3 |

## Detail

| materialized_id | target_id | best_source_id | carrier_record | interval_bases | source_fraction | materialized_fraction | gap_reduction | full | pair_reads |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| terminal_carrier_interval_candidate_1 | c809_val_skew64_s6_seed17:MinTx_c5_g1:g6_i1 | terminal_mate_edge_pair_10 | MinTx_c5_g1_i5 | 184 | 0.338619 | 0.487873 | 160 | 0 | 561 |
| terminal_carrier_interval_candidate_2 | c809_main_degraded_s6_seed7:MinTx_c5_g1:g5_i1 | terminal_mate_edge_pair_7 | MinTx_c5_g1_i6 | 146 | 0.711174 | 0.826705 | 122 | 0 | 509 |
| terminal_carrier_interval_candidate_3 | c809_val_soft_degraded_s6_seed7:MinTx_c5_g1:g5_i1 | terminal_mate_edge_pair_6 | MinTx_c5_g1_i6 | 146 | 0.711174 | 0.826705 | 122 | 0 | 509 |

## Interpretation

Cycle869 confirms that the carrier interval signal is real but incomplete. The
safe materialized candidates recover additional target k-mers for all three
terminal partials, matching the Cycle865 carrier-union signal, yet none reaches
the 0.95 full threshold.

The next useful step is not to append more carrier sequence blindly. The missing
piece is the unresolved source-to-carrier placement: find read-pair or k-mer
walk evidence that explains the sequence between the best source and the carrier
interval, then materialize that bridge without an artificial spacer.
