# Cycle918: support-dominated terminal containment

Cycle917 emitted 1,872 records from 309 gene-like groups while preserving
Trinity-level exact and 90% one-record recall. Cycle918 removes proper-mate
partials whose complete sequence is already present at one end of a much more
strongly supported proper-mate path in the same output gene.

## Diagnosis

Of the 1,872 Cycle917 records, 1,274 were proper-mate paths. A truth-only audit
found that 238 proper-mate records provided at least one transcript's best
one-record coverage, while 1,036 did not. A coverage-only oracle can preserve
every transcript's current best coverage with 284 records, below Trinity's 320
records. This does not prove that k-mer recall can also be preserved at 320,
but it shows that candidate generation is not the limiting factor for the
tracked one-record recall metrics.

The existing proper-mate score counts a read pair for every compatible
candidate. Shared fragments can therefore give strong support to several
terminally nested partials. Terminal containment plus a relative support ratio
provides a truth-independent dominance test.

## Ablation

The diagnostic removes a proper-mate query only when another proper-mate record
in the same gene-like group contains the query as a complete prefix or suffix.
Both orientations are checked. The table reports whether any of the 300 truth
transcripts loses its exact Cycle917 best one-record coverage.

| Cycle | container/query support ratio | records | removed | truth best changed | decision |
| ---: | ---: | ---: | ---: | ---: | --- |
| 918 | 1 | 1,101 | 771 | 16 | reject |
| 918 | 2 | 1,707 | 165 | 2 | reject |
| 918 | 3 | 1,755 | 117 | 0 | accept |
| 918 | 4 | 1,776 | 96 | 0 | safe, less compact |
| 917 | disabled | 1,872 | 0 | 0 | baseline |

At ratio two, Arabidopsis `AT4G29950.3` loses a 0.532-coverage provider with
support 86 to a longer container with support 229, and yeast `YER011W` loses a
0.508-coverage provider with support 5 to a container with support 11. Neither
container reaches the three-fold boundary. Ratio three preserves both and is
the smallest safe tested ratio.

## Implementation

The new default control is:

```text
--component-spanning-proper-mate-terminal-containment-min-support-ratio 3
```

Zero disables Cycle918 compaction. The selector runs after Cycle917 terminal
signature compaction and reports
`component_spanning_proper_mate_terminal_containment_filtered_candidates`.
Candidate indices are sorted by gene and compared only within one gene range,
avoiding a global quadratic scan. A removed sequence is exactly contained in a
retained sequence, so the assembly k-mer set cannot change.

## Tool comparison

All MinTx rows aggregate Arabidopsis and yeast seeds 1 to 3 with 300 truth
transcripts. Trinity 2.15.2 uses the same six simulations.

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 918 | MinTx terminal containment | 1,755 | 309 | 5.68 | 0.036667 | 0.560000 | 0.818279 | 195 | 0.111111 | 205 | 0.999314 | 0.859680 |
| 917 | MinTx terminal signatures | 1,872 | 309 | 6.06 | 0.036667 | 0.560000 | 0.818279 | 197 | 0.105235 | 207 | 0.999314 | 0.859680 |
| 918 | Trinity reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

Cycle918 removes 117 records, or 6.25% of Cycle917 output, without changing
exact recall, 90% recall, any transcript's best coverage, mean coverage, or
the assembly k-mer set. Two removed records are chimeric/uncontained; the
other 115 are truth-contained redundant partials. Consequently the absolute
chimeric count decreases from 197 to 195, while the smaller denominator raises
the chimeric rate from 0.105235 to 0.111111. It remains far below Trinity's
0.343750.

| Cycle | dataset | records | removed | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 918 | Arabidopsis seed1 | 285 | 16 | 6 | 30 | 0.815600 | 40 | 45 |
| 918 | Arabidopsis seed2 | 289 | 15 | 1 | 27 | 0.791577 | 42 | 43 |
| 918 | Arabidopsis seed3 | 284 | 16 | 3 | 27 | 0.806709 | 42 | 46 |
| 918 | yeast seed1 | 280 | 25 | 1 | 30 | 0.842296 | 23 | 23 |
| 918 | yeast seed2 | 327 | 16 | 0 | 26 | 0.824380 | 30 | 30 |
| 918 | yeast seed3 | 290 | 29 | 0 | 28 | 0.829115 | 18 | 18 |

The output remains 5.48 times Trinity's record count, so the goal is not
complete.

## Holdout and resources

GENCODE human and mouse seeds 2 and 3 retain 11/200 exact transcripts, 22/200
at 90%, mean coverage 0.248588, all k-mer metrics, 94 chimeric records, and 119
uncontained records. Records decrease from 321 to 317: one in human seed2 and
three in mouse seed2.

Five interleaved Arabidopsis seed1 runs with the final release binary give:

| Cycle | variant | median seconds | median peak RSS bytes | output SHA-256 |
| ---: | --- | ---: | ---: | --- |
| 918 | ratio 3 | 4.29 | 76,726,272 | `8c9475ca849eeaa6e616c064c5b737dd4a5e004d3607f0de3bc3eb8e9bf90f11` |
| 918 | same binary, disabled | 4.16 | 74,412,032 | `1cd36cc656b976fe3be4e5b60ececc068ba09d04502d1659e224817c0fddaad4` |

The 0.13-second and 2.3 MB median differences are within the observed run
variation. The compaction is not claimed as a speed or RAM improvement.

## Verification

- all 363 Rust tests pass, including the three-fold boundary, reverse
  orientation, same-gene, and proper-mate-container guards;
- `cargo fmt --check` and `git diff --check` pass;
- ratio zero reproduces the Cycle917 Arabidopsis seed1 FASTA byte-for-byte;
- all five enabled and five disabled resource outputs are deterministic;
- the final optimized release binary reproduces all six evaluated panel FASTAs
  and all four holdout FASTAs byte-for-byte;
- all six panel and four holdout evaluations preserve exact, 90%, mean
  one-record coverage, and k-mer metrics.

## Decision

Promote the three-fold support-dominated terminal-containment rule as the
Cycle918 default. It is a larger quality-neutral compaction than Cycles916 and
917 combined, but it still removes mostly redundant valid partials rather than
incorrect internal recombinations.

The next cycle should change proper-mate scoring itself. A read pair currently
increments every compatible candidate, allowing shared fragments to inflate
many recombined paths. Candidate-equivalence classes, unique-fragment support,
or fractional assignment should separate internally phased alternatives before
selection. Any such scorer must retain the low-expression support-5 provider
identified by the ratio-two rejection and be validated on all ten datasets.
