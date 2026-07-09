# Cycle780 Primary Readext Guard

Cycle780 promotes the Cycle779 read-extension diagnostic into a guarded
benchmark path. The goal is to convert already recovered partial records toward
full isoforms without accepting the unsafe component-path extension behavior.

## Implementation

Two issues were fixed:

- `bench/extend_terminal_reads.py` now accepts
  `--min-total-added-bases`. A record whose attempted terminal extension adds
  fewer bases than this threshold is reverted to its original sequence.
- The per-record extension report now keeps both accepted and attempted
  extension quantities, plus `accepted` and `rejected_reason`.
- `bench/run_mintx_readext.py` now accepts
  `--readext-input component-paths|primary`. `primary` extends MinTx's primary
  output FASTA instead of raw component paths.
- `bench/compare.py` now forwards both
  `--mintx-readext-min-total-added-bases` and `--mintx-readext-input`.
- `bench/compare.py` now resolves the default component preset for
  `mintx_readext` the same way as `mintx`, instead of passing literal
  `--component-preset default`.

The important correction is the input choice. Extending raw component paths was
unsafe because those paths can contain truth-uncontained records before any
read-extension step. Extending MinTx primary output preserves the default safe
record set and lets the read-extension guard operate only on already selected
records.

## Final All-Tool Benchmark

Dataset: the Cycle775 seed773 isoform simulation. `mintx_readext` is
`--mintx-readext-input primary --mintx-readext-direction both
--mintx-readext-max-add-per-side 120 --mintx-readext-suffix-max-add-per-side 120
--mintx-readext-min-total-added-bases 20`.

| Cycle/run | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Uncontained | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 780-seed773 | mintx | ok | 0.908 | 16.3 MB | 48 | 0.125 | 0.125 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.500 | 1.000 | 0.792 | 0.375 | 0.809 |
| 780-seed773 | mintx_precise | ok | 0.921 | 16.2 MB | 16 | 0.000 | 0.000 | 0.708 | 0.000 | 0 | 1.000 | 0.000 | 0.125 | 1.000 | 0.500 | 0.125 | 0.750 |
| 780-seed773 | mintx_readext | ok | 7.173 | 32.6 MB | 48 | 0.167 | 0.167 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.500 | 1.000 | 0.917 | 0.625 | 0.809 |
| 780-seed773 | rnaspades | ok | 1.440 | 76.9 MB | 12 | 0.500 | 0.500 | 0.500 | 0.000 | 0 | 1.000 | 0.000 | 0.500 | 1.000 | 0.500 | 0.000 | 0.000 |
| 780-seed773 | trinity | ok | 42.273 | 628.6 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 780-seed773 | rnabloom | ok | 5.377 | 870.9 MB | 24 | 0.917 | 0.917 | 0.958 | 0.042 | 1 | 1.000 | 0.000 | 1.000 | 1.000 | 1.000 | 0.000 | 0.000 |
| 780-seed773 | translig | ok | 0.685 | 28.4 MB | 21 | 0.875 | 0.875 | 0.875 | 0.000 | 0 | 1.000 | 0.000 | 1.000 | 1.000 | 0.875 | 0.000 | 0.000 |

## Extra-Seed Check

Dataset: the Cycle775 seed7 isoform simulation, same `mintx_readext` settings.

| Cycle/run | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Uncontained | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 780-seed7 | mintx | ok | 0.913 | 16.3 MB | 43 | 0.000 | 0.000 | 0.958 | 0.000 | 0 | 1.000 | 0.000 | 0.625 | 1.000 | 0.750 | 0.250 | 0.764 |
| 780-seed7 | mintx_precise | ok | 0.863 | 16.2 MB | 18 | 0.000 | 0.000 | 0.708 | 0.000 | 0 | 1.000 | 0.000 | 0.286 | 0.875 | 0.542 | 0.000 | 0.737 |
| 780-seed7 | mintx_readext | ok | 8.148 | 32.6 MB | 43 | 0.042 | 0.042 | 0.917 | 0.000 | 0 | 1.000 | 0.000 | 0.625 | 1.000 | 0.750 | 0.250 | 0.764 |
| 780-seed7 | rnaspades | ok | 1.424 | 78.3 MB | 15 | 0.583 | 0.583 | 0.583 | 0.067 | 1 | 1.000 | 0.000 | 0.875 | 1.000 | 0.625 | 0.000 | 0.000 |
| 780-seed7 | trinity | ok | 42.740 | 628.5 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 780-seed7 | rnabloom | ok | 5.476 | 849.3 MB | 23 | 0.875 | 0.875 | 0.917 | 0.043 | 1 | 1.000 | 0.000 | 1.000 | 1.000 | 0.958 | 0.000 | 0.000 |
| 780-seed7 | translig | ok | 0.699 | 29.7 MB | 23 | 0.917 | 0.917 | 0.917 | 0.043 | 1 | 1.000 | 0.000 | 1.000 | 1.000 | 0.917 | 0.000 | 0.000 |

## Readext Guard Effects

| Cycle/run | Input | Changed records | Small-extension rejects | Rejected bases | Prefix added | Suffix added |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 780-seed773 | primary | 44 | 3 | 37 | 1529 | 1758 |
| 780-seed7 | primary | 42 | 1 | 19 | 1710 | 1288 |

## Interpretation

This is a real but incomplete improvement:

- On seed773, `mintx_readext` improves full recall `0.125 -> 0.167`,
  isoform recall `0.792 -> 0.917`, and complete multi-isoform gene recall
  `0.375 -> 0.625`.
- On seed7, it improves strict full recall `0.000 -> 0.042` while preserving
  zero chimeric and zero uncontained records.
- The guard avoids the unsafe Cycle779 support-1 behavior when applied to the
  selected primary output.

It is not ready as the default path. The Python wrapper is much slower than
MinTx default on these small simulations, and full recall remains far below
Trinity/RNA-Bloom/TransLiG. The next cycle should either port this guarded
primary-output extension into native MinTx or use the accepted/rejected record
report to learn a stricter source-aware guard that can safely recover more than
one to two full transcripts.

## Verification

```bash
python3 -m py_compile bench/extend_terminal_reads.py bench/run_mintx_readext.py bench/compare.py
python3 -m unittest bench.test_extend_terminal_reads bench.test_run_mintx_readext
python3 bench/compare.py ... --tools mintx,mintx_readext,mintx_precise,rnaspades,trinity,rnabloom,translig
```

All verification commands passed for the listed checks.
