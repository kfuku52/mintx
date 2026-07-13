# Cycle920: internal containment compaction

Cycle919 emitted 1,713 records from 309 gene-like groups. Cycle920 removes a
proper-mate partial only when its complete sequence occurs strictly inside
three independently selected, more strongly supported paths in the same
gene-like group. This targets redundant internal partials without treating a
single longer recombination as a valid replacement.

## Record inflation diagnosis

The six Arabidopsis and yeast datasets contain 300 truth transcripts from 240
truth genes. MinTx's record-count excess is concentrated within groups:

| Cycle | tool | records | inferred groups | records/group | groups/truth gene |
| ---: | --- | ---: | ---: | ---: | ---: |
| 920 | MinTx | 1,700 | 309 | 5.50 | 1.29 |
| 920 | Trinity reference | 320 | 251 | 1.27 | 1.05 |

Thus MinTx emits 5.31 times as many records as Trinity, but only 1.23 times as
many inferred groups. The primary excess is multiple terminal, internal
partial, and alternative candidate paths within one group. The group labels
remain assembler-inferred clusters, not validated gene calls; MinTx also
over-splits the 240 truth genes by 69 groups, versus 11 for Trinity.

The reported exact-full metric requires the complete reference transcript to
occur contiguously and without a mismatch in one record, although that record
may have extra flanking sequence. A missing terminal base, one substitution,
or an unresolved distant isoform branch fails the metric. The degraded,
short-read panel therefore gives only 11/300 exact-full transcripts for both
MinTx and Trinity, while both recover 168/300 at at least 90% one-record
coverage. This low exact count is mainly a strict endpoint and sequence test,
not evidence that only 11 transcripts were partially assembled.

## Internal dominance rule

After the Cycle919 terminal rules, a proper-mate query is removed when all of
the following hold:

- its sequence, or reverse complement, is a strict internal substring of each
  container and is neither a prefix nor a suffix;
- all records belong to the same inferred gene-like group;
- at least three distinct `original_candidate` paths provide containers;
- every container has at least 125% of the query's raw proper-mate support;
  and
- every container has at least 125% of the query's gene-local fractional
  support.

The defaults are:

```text
--component-spanning-proper-mate-multi-internal-containment-min-containers 3
--component-spanning-proper-mate-multi-internal-containment-min-raw-support-percent 125
--component-spanning-proper-mate-multi-internal-containment-min-fractional-support-percent 125
```

Setting the minimum container count to zero disables Cycle920 compaction.

## Ablation

All rows aggregate the same six datasets and compare against Cycle919.

| Cycle | internal rule | records | removed | exact full | >=90% full | mean coverage | chimeric | best providers changed | decision |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 920 | 3 containers, raw 125%, fractional 125% | 1,700 | 13 | 11 | 168 | 0.818279 | 195 | 0 | accept |
| 920 | 2 containers, raw 125%, fractional 125% | 1,666 | 47 | 11 | 168 | 0.817115 | 193 | 1 | reject |
| 920 | 2 containers, raw 100%, fractional 100% | 1,624 | 89 | 11 | 168 | 0.817115 | 191 | 1 | reject |
| 919 | disabled | 1,713 | 0 | 11 | 168 | 0.818279 | 195 | 0 | baseline |

Both two-container variants remove the best partial for Arabidopsis
`AT4G29950.3`; its best one-record coverage falls from 0.532074 to 0.182677.
Three independent containers are therefore the smallest safe tested count.
All 13 records removed by the accepted rule are truth-contained redundant
partials and none provides any transcript's Cycle919 best coverage.

## Tool comparison

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 920 | MinTx internal dominance | 1,700 | 309 | 5.50 | 0.036667 | 0.560000 | 0.818279 | 195 | 0.114706 | 205 | 0.999314 | 0.859680 |
| 919 | MinTx terminal dominance | 1,713 | 309 | 5.54 | 0.036667 | 0.560000 | 0.818279 | 195 | 0.113835 | 205 | 0.999314 | 0.859680 |
| 920 | Trinity reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

Exact recall, 90% recall, every transcript's best one-record coverage, and the
complete assembly k-mer set are unchanged. Removing only valid redundant
partials leaves the absolute chimeric count unchanged and raises its rate by
the smaller denominator.

| Cycle | dataset | records | removed | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 920 | Arabidopsis seed1 | 281 | 1 | 6 | 30 | 0.815600 | 40 | 45 |
| 920 | Arabidopsis seed2 | 281 | 1 | 1 | 27 | 0.791577 | 42 | 43 |
| 920 | Arabidopsis seed3 | 276 | 2 | 3 | 27 | 0.806709 | 42 | 46 |
| 920 | yeast seed1 | 272 | 2 | 1 | 30 | 0.842296 | 23 | 23 |
| 920 | yeast seed2 | 315 | 5 | 0 | 26 | 0.824380 | 30 | 30 |
| 920 | yeast seed3 | 275 | 2 | 0 | 28 | 0.829115 | 18 | 18 |

## Holdout and resources

GENCODE human and mouse seeds 2 and 3 decrease from 313 to 311 records while
preserving 11/200 exact full, 22/200 at 90%, mean coverage 0.248588, all k-mer
metrics, 94 chimeric records, 119 uncontained records, and every transcript's
best coverage.

Five interleaved Arabidopsis seed1 release runs give:

| Cycle | variant | median seconds | median peak RSS bytes | output SHA-256 |
| ---: | --- | ---: | ---: | --- |
| 920 | internal dominance | 4.29 | 72,925,184 | `a1d634cab1afa844c787341925623f7f053c2abf89a4df25a8d9c35d37dfd543` |
| 920 | same binary, rule disabled | 4.13 | 72,359,936 | `13d9c7d80ac0275f73dccb37212605874bd305f9487027bed569856f2557af2b` |

The small runtime and RSS differences are run variation; Cycle920 is not
claimed as a resource improvement.

## Verification

- all 365 Rust tests pass, including internal-only containment, exact support
  boundaries, same-gene grouping, and distinct-candidate counting;
- `cargo fmt --check` and `git diff --check` pass;
- disabling the new rule reproduces Cycle919 Arabidopsis seed1 byte-for-byte;
- all five enabled and five disabled resource outputs are deterministic;
- all six panel and four holdout runs use the final release binary and preserve
  exact, 90%, best-coverage, mean-coverage, and k-mer metrics.

## Decision

Promote three-container internal dominance as the Cycle920 default. It is a
small but general quality-neutral reduction. The output remains 5.31 times
Trinity's record count, so the goal is not complete. Further large reductions
need candidate-specific junction or equivalence-class evidence; exact
containment alone has now exhausted the safely supported terminal and internal
partials visible under current whole-path scoring.
