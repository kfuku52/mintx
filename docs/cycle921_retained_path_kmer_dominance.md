# Cycle921: retained path-kmer dominance

Cycle920 emitted 1,700 records from 309 gene-like groups. Cycle921 removes a
lower-supported proper-mate candidate only when every canonical path k-mer is
already present in four independently retained, more strongly supported
candidates in the same gene-like group. The retained-only ordering prevents
discarded candidates from circularly justifying one another.

## Residual diagnosis

Of the 1,700 Cycle920 records, 1,102 are selected proper-mate paths but only
238 are named as a best k-mer provider for any truth transcript. The six-panel
class counts are:

| class | records | named best providers |
| --- | ---: | ---: |
| proper-mate path | 1,102 | 238 |
| read-thread path | 240 | 8 |
| exact-overlap path | 218 | 10 |
| source or other incumbent | 140 | 23 |

The provider column names one tie-broken provider per transcript and is only a
diagnostic, not a selector input. It nevertheless confirms that candidate
multiplicity remains the main record-count source.

The first prototype grouped proper-mate paths by their ordered native source
members after removing virtual bridges and read unitigs. This is unsafe because
different virtual connectors between the same source members can carry a real
isoform phase:

| Cycle | source-skeleton cap | records | exact full | >=90% full | mean coverage | decision |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 921 | 1 | 1,522 | 10 | 160 | 0.794815 | reject |
| 921 | 2 | 1,663 | 10 | 163 | 0.807477 | reject |
| 921 | 3 | 1,689 | 10 | 166 | 0.814319 | reject |
| 920 | disabled | 1,700 | 11 | 168 | 0.818279 | baseline |

Cycle921 therefore uses sequence-level path k-mers rather than source labels.

## Retained dominance rule

Proper-mate records sharing an `original_candidate` are one unit. Within each
inferred gene, units are ordered by:

1. higher raw proper-mate support;
2. higher gene-local fractional support;
3. longer maximum variant length; and
4. deterministic original-candidate order.

A unit is removed only when all conditions hold:

- every canonical 25-mer from every variant in the unit occurs in at least
  four distinct units already retained earlier in the ordering;
- each covering unit has at least 116% of the query's raw support; and
- each covering unit has at least 100% of the query's fractional support.

Removed units are never allowed to cover later queries. A candidate-specific
junction k-mer therefore protects the complete candidate, while shared exon
k-mers alone cannot. Group-local units are built and released one gene at a
time to bound temporary memory.

The defaults are:

```text
--component-spanning-proper-mate-path-kmer-dominance-min-coverers 4
--component-spanning-proper-mate-path-kmer-dominance-min-raw-support-percent 116
--component-spanning-proper-mate-path-kmer-dominance-min-fractional-support-percent 100
```

Setting the minimum coverer count to zero disables Cycle921 compaction.

## Ablation

All rows aggregate Arabidopsis and yeast seeds 1 to 3 with 300 truth
transcripts. `best changed` counts transcripts whose exact Cycle920 best
one-record coverage changes.

| Cycle | coverers | raw % | fractional % | records | exact full | >=90% full | mean coverage | best changed | decision |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 921 | 4 | 100 | 100 | 1,559 | 11 | 168 | 0.815273 | 3 | reject |
| 921 | 4 | 115 | 100 | 1,660 | 11 | 168 | 0.817115 | 1 | reject |
| 921 | 4 | 116 | 100 | 1,667 | 11 | 168 | 0.818279 | 0 | accept |
| 921 | 4 | 125 | 100 | 1,685 | 11 | 168 | 0.818279 | 0 | safe, less compact |
| 920 | disabled | - | - | 1,700 | 11 | 168 | 0.818279 | 0 | baseline |

At 115%, Arabidopsis `AT4G29950.3` loses its support-86 provider to four
coverers whose weakest raw support is 99. Since 99/86 is 115.12%, raising the
integer threshold to 116% protects it. This data-derived boundary is a
generalization risk, so the independent human/mouse holdout is retained as a
required promotion gate.

## Tool comparison

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 921 | MinTx retained path-kmer dominance | 1,667 | 309 | 5.39 | 0.036667 | 0.560000 | 0.818279 | 190 | 0.113977 | 200 | 0.999314 | 0.859680 |
| 920 | MinTx internal dominance | 1,700 | 309 | 5.50 | 0.036667 | 0.560000 | 0.818279 | 195 | 0.114706 | 205 | 0.999314 | 0.859680 |
| 921 | Trinity reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

Cycle921 removes 33 records, or 1.94% of Cycle920 output. Exact recall, 90%
recall, every transcript's best coverage, mean coverage, and the complete
assembly k-mer set are unchanged. Five removed records are chimeric and
uncontained; the other 28 are truth-contained redundant paths. The output is
still 5.21 times Trinity's record count, so the goal is not complete.

| Cycle | dataset | records | removed | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 921 | Arabidopsis seed1 | 279 | 2 | 6 | 30 | 0.815600 | 40 | 45 |
| 921 | Arabidopsis seed2 | 272 | 9 | 1 | 27 | 0.791577 | 42 | 43 |
| 921 | Arabidopsis seed3 | 274 | 2 | 3 | 27 | 0.806709 | 42 | 46 |
| 921 | yeast seed1 | 264 | 8 | 1 | 30 | 0.842296 | 20 | 20 |
| 921 | yeast seed2 | 310 | 5 | 0 | 26 | 0.824380 | 28 | 28 |
| 921 | yeast seed3 | 268 | 7 | 0 | 28 | 0.829115 | 18 | 18 |

## Holdout and resources

GENCODE human and mouse seeds 2 and 3 decrease from 311 to 304 records while
preserving 11/200 exact full, 22/200 at 90%, mean coverage 0.248588, all k-mer
metrics, and every transcript's best coverage. Chimeric records decrease from
94 to 92 and uncontained records from 119 to 117.

Ten interleaved Arabidopsis seed1 release runs give:

| Cycle | variant | median seconds | median peak RSS bytes | output SHA-256 |
| ---: | --- | ---: | ---: | --- |
| 921 | retained path-kmer dominance | 4.010 | 75,991,040 | `23f427001510e2f650ec04979205d2cff466542d535cee5c94ec57fd3842bfc9` |
| 921 | same binary, rule disabled | 4.045 | 74,326,016 | `a1d634cab1afa844c787341925623f7f053c2abf89a4df25a8d9c35d37dfd543` |

Runtime is unchanged within run variation. Gene-local streaming limits the
median peak-RSS increase to about 1.7 MB.

## Verification

- all 366 Rust tests pass, including four-coverer, retained-only, 116%
  boundary, insufficient-coverer, and support-failure cases;
- `cargo fmt --check` and `git diff --check` pass;
- disabling path-kmer dominance reproduces Cycle920 Arabidopsis seed1
  byte-for-byte;
- all ten enabled and ten disabled resource outputs are deterministic;
- the final release binary reproduces all six evaluated panel FASTAs and all
  four evaluated holdout FASTAs byte-for-byte after the streaming refactor.

## Decision

Promote retained path-kmer dominance as the Cycle921 default. It is a larger
quality-neutral reduction than Cycle920 and also removes five chimeric paths,
but most proper-mate multiplicity remains. The next cycle should use paired
fragment equivalence classes spanning candidate-specific junctions, because a
path can still be the only correct ordering even when every local k-mer is
shared by several alternatives.
