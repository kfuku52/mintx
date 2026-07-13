# Cycle919: fractional multi-terminal dominance

Cycle918 emitted 1,755 records from 309 gene-like groups while preserving all
tracked Trinity-parity recall metrics. Cycle919 measures how many candidate
paths share each proper read pair, then removes a terminally contained partial
only when two distinct, more strongly supported candidate paths dominate it in
both raw and fractional evidence.

## Multiplicity diagnosis

The historical proper-mate score adds one count to every compatible candidate.
Cycle919 also partitions compatible candidates by inferred output gene. A read
pair contributes `1/N` fixed-point credit to each of the `N` compatible
candidates in that gene and contributes unique support only when `N = 1`.
Raw support is retained unchanged for existing terminal-rescue behavior.

| Cycle | dataset | mapped proper pairs | gene-ambiguous pairs | ambiguous fraction | maximum candidates/pair |
| ---: | --- | ---: | ---: | ---: | ---: |
| 919 | Arabidopsis seed1 | 4,229 | 4,040 | 0.955309 | 309 |
| 919 | Arabidopsis seed2 | 4,201 | 3,900 | 0.928350 | 360 |
| 919 | Arabidopsis seed3 | 4,182 | 3,911 | 0.935198 | 278 |
| 919 | yeast seed1 | 3,581 | 2,633 | 0.735269 | 20 |
| 919 | yeast seed2 | 3,503 | 2,743 | 0.783043 | 19 |
| 919 | yeast seed3 | 3,557 | 2,984 | 0.838909 | 31 |

This confirms that raw support is mostly shared evidence, especially in the
Arabidopsis isoform/paralog panel.

## Ranking ablation

Directly replacing raw ranking with fractional ranking improves some targets
but is not safe across the panel.

| Cycle | selector | records | exact full | >=90% full | mean coverage | chimeric | k-mer precision | k-mer recall | decision |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 919 | fractional, cap 8 | 1,658 | 10 | 165 | 0.808299 | 170 | 0.999314 | 0.859642 | reject |
| 919 | fractional, cap 9 | 1,711 | 11 | 168 | 0.817902 | 182 | 0.999222 | 0.859680 | reject |
| 919 | fractional, cap 10 | 1,754 | 11 | 168 | 0.820887 | 194 | 0.999222 | 0.859680 | reject |
| 919 | k-mer-guarded fractional, cap 9 | 1,713 | 11 | 168 | 0.817954 | 183 | 0.999314 | 0.859680 | reject |
| 919 | anchored guarded fractional, cap 9 | 1,708 | 10 | 168 | 0.817648 | 179 | 0.999314 | 0.859680 | reject |
| 918 | raw, cap 10 | 1,755 | 11 | 168 | 0.818279 | 195 | 0.999314 | 0.859680 | baseline |

The rejected cap-nine run loses mean coverage for the low-expression yeast
`YER011W` support-five provider. The anchored prototype then loses an exact
Arabidopsis provider. The production default therefore keeps raw ranking.
Fractional and unique rank modes remain explicit diagnostic options.

## Accepted selector

After Cycle918 compaction, a proper-mate query is removed only when at least two
distinct `original_candidate` paths in the same gene-like group satisfy every
condition below:

- the query is a complete prefix or suffix of the container in either
  orientation;
- the container is longer than the query;
- container raw support is at least 150% of query raw support; and
- container gene-local fractional support is at least 125% of query fractional
  support.

Requiring two distinct candidate paths prevents one long recombination or
multiple terminal variants of one candidate from suppressing a valid isoform
partial. The defaults are:

```text
--component-spanning-proper-mate-rank-mode raw
--component-spanning-proper-mate-multi-terminal-containment-min-containers 2
--component-spanning-proper-mate-multi-terminal-containment-min-raw-support-percent 150
--component-spanning-proper-mate-multi-terminal-containment-min-fractional-support-percent 125
```

Setting the minimum container count to zero disables Cycle919 compaction and
omits the additional support metadata from raw-ranked output.

## Tool comparison

All rows aggregate Arabidopsis and yeast seeds 1 to 3 with 300 truth
transcripts. Trinity 2.15.2 uses the same six simulations.

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 919 | MinTx multi-terminal dominance | 1,713 | 309 | 5.54 | 0.036667 | 0.560000 | 0.818279 | 195 | 0.113835 | 205 | 0.999314 | 0.859680 |
| 918 | MinTx terminal containment | 1,755 | 309 | 5.68 | 0.036667 | 0.560000 | 0.818279 | 195 | 0.111111 | 205 | 0.999314 | 0.859680 |
| 919 | Trinity reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

Cycle919 removes 42 records, or 2.39% of Cycle918 output. All 42 are exact
truth-contained redundant partials. Exact recall, 90% recall, every
transcript's best coverage, mean coverage, the complete assembly k-mer set,
and absolute chimeric/uncontained counts are unchanged. Because only valid
redundant partials are removed, the smaller denominator raises the chimeric
rate from 0.111111 to 0.113835.

| Cycle | dataset | records | removed | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 919 | Arabidopsis seed1 | 282 | 3 | 6 | 30 | 0.815600 | 40 | 45 |
| 919 | Arabidopsis seed2 | 282 | 7 | 1 | 27 | 0.791577 | 42 | 43 |
| 919 | Arabidopsis seed3 | 278 | 6 | 3 | 27 | 0.806709 | 42 | 46 |
| 919 | yeast seed1 | 274 | 6 | 1 | 30 | 0.842296 | 23 | 23 |
| 919 | yeast seed2 | 320 | 7 | 0 | 26 | 0.824380 | 30 | 30 |
| 919 | yeast seed3 | 277 | 13 | 0 | 28 | 0.829115 | 18 | 18 |

The aggregate output is still 5.35 times Trinity's record count, so the goal
is not complete. Since Cycle915, the quality-neutral compaction cycles have
reduced output from 1,915 to 1,713 records, or 10.55%.

## Holdout and resources

GENCODE human and mouse seeds 2 and 3 preserve 11/200 exact transcripts,
22/200 at 90%, mean coverage 0.248588, all k-mer metrics, 94 chimeric records,
and 119 uncontained records. Records decrease from 317 to 313.

Five interleaved Arabidopsis seed1 runs with the final release binary give:

| Cycle | variant | median seconds | median peak RSS bytes | output SHA-256 |
| ---: | --- | ---: | ---: | --- |
| 919 | multi-terminal dominance | 4.03 | 68,042,752 | `13d9c7d80ac0275f73dccb37212605874bd305f9487027bed569856f2557af2b` |
| 919 | same binary, compaction disabled | 4.02 | 71,053,312 | `8c9475ca849eeaa6e616c064c5b737dd4a5e004d3607f0de3bc3eb8e9bf90f11` |

The 0.01-second difference is negligible. The final A/B does not show a peak
RSS increase from fractional scoring and compaction.

## Verification

- all 364 Rust tests pass, including gene-local fractional credit, support
  percentage boundaries, reverse orientation, distinct-candidate counting,
  and two-container dominance;
- `cargo fmt --check` and `git diff --check` pass;
- disabling the multi-container rule reproduces Cycle918 Arabidopsis seed1
  byte-for-byte;
- all five enabled and five disabled resource outputs are deterministic;
- the final release binary reproduces all six evaluated panel FASTAs and all
  four holdout FASTAs byte-for-byte;
- all panel and holdout evaluations preserve exact, 90%, mean one-record
  coverage, and k-mer metrics.

## Decision

Promote fractional multi-terminal dominance with raw ranking as the Cycle919
default. Fractional support is useful as corroborating evidence, but direct
fractional ranking is not yet robust enough to replace raw support.

The next cycle should score candidate-specific junction evidence rather than
whole-path fragment compatibility. Gene-local ambiguity reaches 93% to 96% in
Arabidopsis, so even fractional whole-path credit remains broadly shared.
Sparse junction signatures or fragment equivalence classes are the next route
to distinguish internal recombinations while preserving the low-expression
providers exposed by this cycle.
