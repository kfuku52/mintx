# Cycle904: high-error terminal extension

Cycle900 recovered high-error transcripts to at least 90% in one record, but
many records still stopped one to three bases before the true transcript end.
Cycle904 targets that remaining exact-recall gap without changing graph
construction, path selection, or ordinary-error output.

## Implementation

When continuous-full adaptive solid selection raises `min_count` to at least
eight, the continuous-full terminal consensus may now extend each side by up
to seven bases instead of four. Every added base still requires the existing
unique top read-supported nucleotide. A support tie stops extension; MinTx
does not guess a base.

The extension is disabled by default at lower error, with an explicit escape
hatch for controlled comparisons:

```text
mintx assemble --no-continuous-full-high-error-terminal-extension ...
mintx stitch --high-error-terminal-extension ...
```

The stitch summary records `high_error_terminal_extension` and the effective
`terminal_extension_max_bases`.

## Twelve-seed high-error panel

The locked simulation has eight genes, three isoforms per gene, 100 bp paired
reads, 6,000 fragments, geometric 8-fold expression range, and 1% substitution
error. Seeds 1905-1912 were generated after the implementation was fixed.

| Cycle | seed | mode | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 904 | 1901 | 7-base extension | 0.750 | 1.000 | 0.999578 | 0.000 |
| 900 | 1901 | 4-base extension | 0.500 | 1.000 | 0.998022 | 0.000 |
| 904 | 1902 | 7-base extension | 0.792 | 0.917 | 0.915368 | 0.042 |
| 900 | 1902 | 4-base extension | 0.500 | 0.917 | 0.914310 | 0.042 |
| 904 | 1903 | 7-base extension | 0.625 | 1.000 | 0.999201 | 0.000 |
| 900 | 1903 | 4-base extension | 0.500 | 1.000 | 0.998792 | 0.000 |
| 904 | 1904 | 7-base extension | 0.500 | 1.000 | 0.997578 | 0.000 |
| 900 | 1904 | 4-base extension | 0.375 | 1.000 | 0.994914 | 0.000 |
| 904 | 1905 | 7-base extension | 0.625 | 1.000 | 0.996919 | 0.000 |
| 900 | 1905 | 4-base extension | 0.375 | 1.000 | 0.993559 | 0.000 |
| 904 | 1906 | 7-base extension | 0.500 | 0.917 | 0.972023 | 0.000 |
| 900 | 1906 | 4-base extension | 0.375 | 0.917 | 0.969918 | 0.000 |
| 904 | 1907 | 7-base extension | 0.750 | 1.000 | 0.997162 | 0.000 |
| 900 | 1907 | 4-base extension | 0.500 | 1.000 | 0.995015 | 0.000 |
| 904 | 1908 | 7-base extension | 0.500 | 0.958 | 0.956010 | 0.042 |
| 900 | 1908 | 4-base extension | 0.125 | 0.958 | 0.953235 | 0.042 |
| 904 | 1909 | 7-base extension | 0.875 | 1.000 | 0.999791 | 0.000 |
| 900 | 1909 | 4-base extension | 0.500 | 1.000 | 0.998082 | 0.000 |
| 904 | 1910 | 7-base extension | 0.625 | 1.000 | 0.997713 | 0.000 |
| 900 | 1910 | 4-base extension | 0.500 | 1.000 | 0.996436 | 0.000 |
| 904 | 1911 | 7-base extension | 0.583 | 0.917 | 0.915067 | 0.083 |
| 900 | 1911 | 4-base extension | 0.583 | 0.917 | 0.912703 | 0.083 |
| 904 | 1912 | 7-base extension | 0.625 | 0.958 | 0.957016 | 0.000 |
| 900 | 1912 | 4-base extension | 0.375 | 0.958 | 0.955210 | 0.000 |

Aggregate exact recall improves from `125/288 = 0.434028` to
`186/288 = 0.645833`. Exact recall improves on 11 of 12 seeds and ties on the
remaining seed. The 90% recall (`280/288 = 0.972222`), record count (`288`),
chimeric rate (`4/288 = 0.013889`), and uncontained count (`4`) are unchanged.
Mean best one-record coverage improves from `0.973349614` to `0.975285568`.

## Matched Trinity row

Only seed1901 has a locked matched Trinity rerun in this high-error panel.

| Cycle | tool/mode | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | seconds | peak RSS bytes |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 904 | MinTx default | 24 | 0.750 | 1.000 | 0.999578 | 0.000 | 0.320 | 17,702,912 |
| 900 | MinTx 4-base extension | 24 | 0.500 | 1.000 | 0.998022 | 0.000 | 0.330 | 18,325,504 |
| 899 | Trinity | 23 | 0.875 | 0.958 | 0.958197 | 0.000 | 73.849 | 659,214,336 |

The release MinTx result is a three-run median and all three FASTAs are
byte-identical. MinTx remains below Trinity by three exact transcripts on this
seed, while exceeding Trinity at 90% and mean coverage. It is about 231 times
faster and uses 37 times less peak RSS in the matched run.

## Rejected tie handling

A diagnostic canonical tie-break raised seed1901 exact recall to `0.875`, but
the tied evidence was one read per nucleotide and the selected nucleotide was
not biologically justified. Emitting both supported terminal variants also
reached `0.875`, but increased records from 24 to 27, uncontained records from
zero to three, and chimeric rate from zero to `0.111`. Neither strategy is in
the implementation. Equal-support terminal evidence remains unresolved.

## Regression and verification

- `--no-continuous-full-high-error-terminal-extension` reproduces the Cycle900
  seed1901 FASTA byte-for-byte.
- Standard-error seed1901 and 150 bp seed1901 retain selected `min_count=4`,
  report the feature disabled, and reproduce Cycle903 FASTAs byte-for-byte.
- `cargo test` passes all 356 Rust tests.
- The continuous-full evaluator and runner suites pass all seven Python tests.
- Stitch summary headers and rows both contain 97 fields.

## Decision

Cycle904 keeps the seven-base high-error extension as the default because its
exact-recall gain is broad, deterministic, and free of panel-level precision
or chimeric regressions. It does not close the full exact gap to Trinity.
Cycle905 should return to the larger species/degradation gap, where 90% recall
is limited by component-spanning path generation rather than terminal bases.
