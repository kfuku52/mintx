# Cycle781 Primary Readext Default

Cycle781 turns the safe Cycle780 primary-output read-extension operating point
into the default `mintx_readext` benchmark wrapper behavior. This does not make
MinTx itself SOTA yet, but it removes an unsafe default and makes the current
best guarded partial-to-full rescue reproducible without a long option bundle.

## Implementation

`bench/run_mintx_readext.py` defaults now use:

- `--readext-input primary`
- `--readext-direction both`
- `--readext-max-add-per-side 120`
- `--readext-suffix-max-add-per-side 120`
- `--readext-min-total-added-bases 20`

`bench/compare.py` uses the same defaults when running `--tools mintx_readext`.
The default component preset for `mintx_readext` remains resolved through the
same helper as `mintx`, so default means `degraded-recall-full-chase-noisy`
rather than the literal Rust `default` preset.

New tests cover:

- wrapper parser defaults for the guarded primary readext operating point
- compare-generated `mintx_readext` commands under `--check-tools-only`

## Guard Sweep

The Cycle781 sweep varied `max-add` values `80,120,180,240,360` and
`min-total-added-bases` values `0,10,20,40,80,120` on the Cycle775 seed773 and
seed7 primary MinTx FASTAs.

Best safe rows:

| Cycle/run | max-add | min-total-added | Full | Isoform recall | Complete multi-iso gene | Chimeric | Uncontained |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 781-sweep-seed773 | 80 | 20 | 0.167 | 0.917 | 0.625 | 0.000 | 0 |
| 781-sweep-seed773 | 120 | 20 | 0.167 | 0.917 | 0.625 | 0.000 | 0 |
| 781-sweep-seed7 | 80 | 0 | 0.042 | 0.750 | 0.250 | 0.000 | 0 |
| 781-sweep-seed7 | 120 | 20 | 0.042 | 0.750 | 0.250 | 0.000 | 0 |

Increasing `max-add` did not increase safe recall on these two seeds. The
`min-total-added-bases=20` guard is still preferred because it rejects the
known seed773 small unsafe extensions while preserving the observed recall
gain.

## Final All-Tool Benchmark

Dataset: the Cycle775 seed773 isoform simulation. `mintx_readext` uses its new
defaults without explicit readext options.

| Cycle/run | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Uncontained | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 781-seed773 | mintx | ok | 0.947 | 16.5 MB | 48 | 0.125 | 0.125 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.500 | 1.000 | 0.792 | 0.375 | 0.809 |
| 781-seed773 | mintx_precise | ok | 0.877 | 16.3 MB | 16 | 0.000 | 0.000 | 0.708 | 0.000 | 0 | 1.000 | 0.000 | 0.125 | 1.000 | 0.500 | 0.125 | 0.750 |
| 781-seed773 | mintx_readext | ok | 7.168 | 32.4 MB | 48 | 0.167 | 0.167 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.500 | 1.000 | 0.917 | 0.625 | 0.809 |
| 781-seed773 | rnaspades | ok | 1.336 | 76.8 MB | 12 | 0.500 | 0.500 | 0.500 | 0.000 | 0 | 1.000 | 0.000 | 0.500 | 1.000 | 0.500 | 0.000 | 0.000 |
| 781-seed773 | trinity | ok | 47.384 | 628.6 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 781-seed773 | rnabloom | ok | 5.497 | 911.5 MB | 24 | 0.917 | 0.917 | 0.958 | 0.042 | 1 | 1.000 | 0.000 | 1.000 | 1.000 | 1.000 | 0.000 | 0.000 |
| 781-seed773 | translig | ok | 0.725 | 29.3 MB | 21 | 0.875 | 0.875 | 0.875 | 0.000 | 0 | 1.000 | 0.000 | 1.000 | 1.000 | 0.875 | 0.000 | 0.000 |

## Extra-Seed Check

Dataset: the Cycle775 seed7 isoform simulation.

| Cycle/run | Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Uncontained | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Same-gene pair recall |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 781-seed7 | mintx | ok | 0.893 | 16.2 MB | 43 | 0.000 | 0.000 | 0.958 | 0.000 | 0 | 1.000 | 0.000 | 0.625 | 1.000 | 0.750 | 0.250 | 0.764 |
| 781-seed7 | mintx_precise | ok | 0.857 | 16.2 MB | 18 | 0.000 | 0.000 | 0.708 | 0.000 | 0 | 1.000 | 0.000 | 0.286 | 0.875 | 0.542 | 0.000 | 0.737 |
| 781-seed7 | mintx_readext | ok | 8.131 | 32.4 MB | 43 | 0.042 | 0.042 | 0.917 | 0.000 | 0 | 1.000 | 0.000 | 0.625 | 1.000 | 0.750 | 0.250 | 0.764 |
| 781-seed7 | rnaspades | ok | 1.300 | 78.2 MB | 15 | 0.583 | 0.583 | 0.583 | 0.067 | 1 | 1.000 | 0.000 | 0.875 | 1.000 | 0.625 | 0.000 | 0.000 |
| 781-seed7 | trinity | ok | 44.850 | 628.6 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 0 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 781-seed7 | rnabloom | ok | 5.496 | 898.7 MB | 22 | 0.875 | 0.875 | 0.917 | 0.000 | 0 | 1.000 | 0.000 | 1.000 | 1.000 | 0.917 | 0.000 | 0.000 |
| 781-seed7 | translig | ok | 0.649 | 29.8 MB | 23 | 0.917 | 0.917 | 0.917 | 0.043 | 1 | 1.000 | 0.000 | 1.000 | 1.000 | 0.917 | 0.000 | 0.000 |

## Interpretation

Cycle781 is mostly a reproducibility/default-safety cycle. The `mintx_readext`
default now represents the best currently observed safe partial-to-full rescue:
primary output only, bidirectional support-1 extension, small-extension reject.

The remaining gap is still large. `mintx_readext` improves MinTx default on
seed773 gene/isoform recall metrics, but it is slower than rnaSPAdes in this
Python-wrapper form and remains far behind Trinity/RNA-Bloom/TransLiG in full
recall. The next productive cycle should move beyond default wiring: either
native post-selection primary read extension for speed, or a stronger guard that
recovers more full transcripts without increasing uncontained/chimeric output.

## Verification

```bash
python3 -m py_compile bench/run_mintx_readext.py bench/compare.py
python3 -m unittest bench.test_run_mintx_readext bench.test_compare_mintx_profiles
python3 bench/compare.py ... --tools mintx,mintx_readext,mintx_precise,rnaspades,trinity,rnabloom,translig
```

All verification commands passed for the listed checks.
