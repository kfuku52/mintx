# Cycle923: final-output bounded containment

Cycle922 reduced the six-panel output to 1,648 records, but its final
fragment-equivalent pass only inspected proper-mate candidates. Cycle923 runs
a second bounded exact-containment pass across every final output class after
read-thread terminal variants have been materialized.

## Diagnosis

The Cycle922 six-panel output consists of:

| output class | records |
| --- | ---: |
| proper-mate candidate | 1,050 |
| read-thread path | 240 |
| exact-overlap path | 218 |
| retained source or other | 140 |
| total | 1,648 |

An output-only prototype grouped variants from one proper-mate candidate as an
indivisible unit and treated every other record as its own unit. It then
removed a unit only when four already-retained units in the same inferred gene
contained all of its variants within a bounded amount of extra sequence.

| Cycle | maximum added bases | records | exact full | >=90% full | mean coverage | best changed | chimeric | decision |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 923 | 50 | 1,646 | 11 | 168 | 0.818279 | 0 | 190 | safe, little effect |
| 923 | 100 | 1,640 | 11 | 168 | 0.818279 | 0 | 189 | safe |
| 923 | 150 | 1,637 | 11 | 168 | 0.818279 | 0 | 189 | safe |
| 923 | 200 | 1,615 | 11 | 168 | 0.818279 | 0 | 188 | accept |
| 923 | 250 | 1,595 | 11 | 168 | 0.815473 | 1 | 188 | reject |
| 922 | disabled | 1,648 | 11 | 168 | 0.818279 | 0 | 190 | baseline |

At 250 bases, Arabidopsis seed2 loses the clean `AT3G48330.1` partial and its
best coverage falls from 0.841797 to zero. The 200-base boundary preserves it
and also passes the independent human/mouse holdout.

## Final-output rule

Cycle923 runs after all proper-mate, read-thread, exact-overlap, source, and
long-terminal variants have been assembled. Records sharing a proper-mate
`original_candidate` are one unit; every other record is one unit. Units are
processed one inferred gene at a time and ordered by:

1. maximum variant length, descending;
2. proper-mate support when present, descending; and
3. deterministic unit order.

A query unit is removed only when four already-retained units each satisfy:

- every query variant is an exact forward or reverse-complement substring of
  a variant in the coverer unit; and
- the coverer adds no more than 200 bases relative to the query unit.

Removed units cannot cover later units. Exact containment means any ordered
read pair supported by the query sequence is inherited by the container at
the same span, so this pass needs no additional read remap. The short flank
bound protects clean partial records from being replaced by long noisy
containers.

The defaults are:

```text
--component-spanning-final-containment-min-coverers 4
--component-spanning-final-containment-max-coverer-added-bases 200
```

Setting the minimum coverer count to zero disables Cycle923 compaction.

## Tool comparison

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 923 | MinTx final-output containment | 1,615 | 309 | 5.23 | 0.036667 | 0.560000 | 0.818279 | 188 | 0.116409 | 198 | 0.999314 | 0.859680 |
| 922 | MinTx fragment-equivalent containment | 1,648 | 309 | 5.33 | 0.036667 | 0.560000 | 0.818279 | 190 | 0.115291 | 200 | 0.999314 | 0.859680 |
| 923 | Trinity reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

The chimeric rate rises slightly because the denominator shrinks, while the
absolute chimeric count decreases by two. MinTx still emits 5.05 times as many
records as Trinity, although its inferred gene count is only 1.23 times as
large. The goal is therefore not complete.

| Cycle | dataset | records | Cycle922 reduction | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 923 | Arabidopsis seed1 | 271 | 5 | 6 | 30 | 0.815600 | 39 | 44 |
| 923 | Arabidopsis seed2 | 267 | 3 | 1 | 27 | 0.791577 | 41 | 42 |
| 923 | Arabidopsis seed3 | 270 | 3 | 3 | 27 | 0.806709 | 42 | 46 |
| 923 | yeast seed1 | 254 | 6 | 1 | 30 | 0.842296 | 20 | 20 |
| 923 | yeast seed2 | 296 | 11 | 0 | 26 | 0.824380 | 28 | 28 |
| 923 | yeast seed3 | 257 | 5 | 0 | 28 | 0.829115 | 18 | 18 |

The 33 removed records comprise 28 proper-mate, three read-thread, and two
exact-overlap outputs. Evaluation classifies 31 as redundant truth-contained
partials and two as uncontained chimeric paths. Every transcript's best
coverage and the complete assembly k-mer set remain unchanged.

## Holdout and resources

GENCODE human and mouse seeds 2 and 3 decrease from 302 to 299 records while
preserving 11/200 exact full, 22/200 at 90%, mean coverage 0.248588, all k-mer
metrics, every transcript's best coverage, 91 chimeric records, and 116
uncontained records.

Ten interleaved Arabidopsis seed1 release runs give:

| Cycle | variant | median seconds | median peak RSS bytes | output SHA-256 |
| ---: | --- | ---: | ---: | --- |
| 923 | final-output containment enabled | 4.010 | 73,885,696 | `2e5e875c15a44d88aa82b16d0b697140cfb6aa69df2d68d017fe0c0c68384087` |
| 923 | same binary, feature disabled | 4.015 | 73,000,960 | `8448afbb34c79a3581517b5cd557b2a643c5abfecdc7c0cae7b593809bcf3273` |

Runtime is unchanged within run variation. Median peak RSS increases by about
0.9 MB. All enabled and disabled outputs are deterministic, and disabling the
pass reproduces the Cycle922 Arabidopsis seed1 FASTA byte-for-byte.

## Verification

- all 368 Rust tests pass, including cross-class containment, proper-mate unit
  atomicity, and long-flank protection;
- `cargo fmt --check` and `git diff --check` pass;
- the Rust release output matches the independent prototype sequence-for-
  sequence on all six panel datasets;
- all six panel datasets and four independent holdouts preserve every
  transcript's best single-record coverage;
- every panel dataset preserves its complete assembly k-mer set.

## Decision

Promote bounded final-output containment as the Cycle923 default. It removes
2.00% of Cycle922 output without a measured quality or runtime regression, but
the remaining 5.23 records per inferred gene show that exact containment alone
cannot close the gap to Trinity. The next cycle should build paired-fragment
incidence signatures for the small final-output set and compact candidates
with equivalent fragment columns while preserving distinct ordered-junction
and terminal signatures.
