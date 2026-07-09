# Cycle867 terminal carrier read support

## Objective

Cycle866 showed that the useful carrier intervals are not bounded by best-source
k-mers, so a simple internal subpath cut is not safe enough. This cycle checks
whether those unbounded carrier intervals are strongly supported by raw reads.

## Implementation

Added `bench/summarize_terminal_carrier_read_support.py`.

The diagnostic consumes:

- the Cycle856 case summary;
- the Cycle866 carrier interval TSV;
- each run's component-path assembly FASTA and raw reads.

For each carrier interval, it reports:

- interval bases and k-mers;
- how many interval k-mers are present in raw reads;
- minimum and mean read support per interval k-mer;
- whether a single read spans all interval k-mers;
- the largest fraction of the interval covered by any one read.

Added `bench/test_summarize_terminal_carrier_read_support.py`.

## Verification

```text
python3 -m unittest bench.test_summarize_terminal_carrier_read_support
python3 -m py_compile bench/summarize_terminal_carrier_read_support.py bench/test_summarize_terminal_carrier_read_support.py
```

Both passed.

## Cycle-numbered comparison

Run:

```text
python3 bench/summarize_terminal_carrier_read_support.py \
  --case-summary work/cycle856_positive_case_scan/cycle809_conservative_near_below_summary.tsv \
  --carrier-intervals work/cycle866_terminal_carrier_intervals/cycle856_terminal_carrier_intervals.tsv \
  --out work/cycle867_terminal_carrier_read_support/cycle856_terminal_carrier_read_support.tsv \
  --summary-out work/cycle867_terminal_carrier_read_support/cycle856_terminal_carrier_read_support.summary.tsv \
  -k 25 --min-kmer-support 1
```

Outputs:

```text
work/cycle867_terminal_carrier_read_support/cycle856_terminal_carrier_read_support.tsv
work/cycle867_terminal_carrier_read_support/cycle856_terminal_carrier_read_support.summary.tsv
```

Terminal-deficit progression:

| cycle | diagnostic/materializer | useful coverage | full conversions | key result |
|---:|---|---:|---:|---|
| 865 | remaining k-mer carriers | 3 / 3 targets have same-gene carriers | 0 | carrier records add missing k-mers but still do not close full |
| 866 | carrier interval boundedness | 3 / 3 carriers have single useful interval | 0 bounded intervals | useful carrier intervals are not bounded by best-source k-mers |
| 867 | carrier interval read support | 3 / 3 intervals fully read-kmer-supported | not materialized | raw reads support all interval k-mers, but no single read spans the whole interval |

Read support summary:

| cycle | target rows | fully read-supported rows | spanning-read rows | mean read-supported fraction | mean min k-mer support | mean max read-covered fraction |
|---:|---:|---:|---:|---:|---:|---:|
| 867 | 3 | 3 | 0 | 1.000 | 144.3 | 0.574 |

Target details:

| cycle | target | carrier | interval bases | interval k-mers | read-supported k-mers | min support | mean support | max read-covered fraction | spanning reads |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|
| 867 | c809_main_degraded_s6_seed7:MinTx_c5_g1:g5_i1 | MinTx_c5_g1_i6 | 146 | 122 | 122 | 157 | 210.3 | 0.623 | 0 |
| 867 | c809_val_soft_degraded_s6_seed7:MinTx_c5_g1:g5_i1 | MinTx_c5_g1_i6 | 146 | 122 | 122 | 157 | 210.3 | 0.623 | 0 |
| 867 | c809_val_skew64_s6_seed17:MinTx_c5_g1:g6_i1 | MinTx_c5_g1_i5 | 184 | 160 | 160 | 119 | 175.1 | 0.475 | 0 |

## Interpretation

Cycle867 adds an important safety signal. The carrier intervals are unbounded
with respect to the current best source candidate, but every interval k-mer is
supported by raw reads, and support is high. This means the carrier interval is
not a low-coverage artifact.

However, there are no single reads spanning the whole interval. That means a
production materializer should not require a spanning-read gate. A better next
gate is:

1. require every interval k-mer to have read support;
2. require high minimum k-mer support;
3. require mate-pair links from the best source candidate into the carrier
   interval;
4. materialize only the carrier interval, not the whole carrier record;
5. replay and evaluate full/contained recall, uncontained contigs, and chimeric
   rate before promoting the operation.

This matches the transcript-graph view: the segment is read-supported, but the
assembler still needs paired or graph linkage to prove that the segment belongs
to the current isoform path.
