# Cycle922: fragment-equivalent containment

Cycle921 retained 1,667 records from 309 gene-like groups. Cycle922 records
the gene-local candidate equivalence class supported by each proper read pair,
then removes a short proper-mate path only when several already-retained paths
both contain it and explain all of its paired-fragment evidence.

## Diagnosis

Proper-mate scoring previously collapsed every read pair directly into raw,
unique, and fractional candidate support. Cycle922 additionally aggregates the
sorted candidate set for each gene hit by a pair. Across the six-panel test,
23,253 mapped pairs produce 1,454 distinct gene-local equivalence classes and
25,136 class pair credits. Pair credits exceed mapped pairs because one pair
can map to candidates assigned to more than one inferred gene.

The first prototype relaxed Cycle921 path-kmer dominance from 116% to 100%
raw support and used zero residual pair support as a protection gate. It was
unsafe: all 86 pairs supporting the useful Arabidopsis `AT4G29950.3` partial
were also explained by an earlier candidate, but removing that clean 1,634 bp
record reduced its best single-record coverage from 0.532074 to 0.182677.
The same sequence remained embedded in eight longer outputs, but their extra
flanks made the whole records unsuitable as clean partials.

A one-stage exact-containment replacement was also rejected:

| Cycle | prototype | records | exact full | >=90% full | mean coverage | chimeric | decision |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | --- |
| 922 | one-stage, max 400 added bases | 1,657 | 11 | 168 | 0.816584 | 195 | reject |
| 922 | one-stage, max 600 added bases | 1,614 | 11 | 168 | 0.816584 | 194 | reject |
| 921 | retained path-kmer dominance | 1,667 | 11 | 168 | 0.818279 | 190 | baseline |

Both one-stage settings lost the 389 bp yeast `YER011W_mRNA` partial. Its
fourth close container had 273 extra bases. This shows why fragment evidence
cannot replace the Cycle921 long-range phase safeguard and why clean partials
need an explicit flank bound.

## Two-stage rule

Cycle922 keeps Cycle921 path-kmer dominance unchanged, then applies a second,
strict fragment-equivalent containment pass. Proper-mate records sharing an
`original_candidate` remain one indivisible unit. Units within one inferred
gene are ordered by raw support, fractional support, maximum variant length,
and deterministic candidate order.

A query unit is removed only when:

1. four already-retained units each have at least 100% of its raw and
   fractional proper-mate support;
2. every query variant is an exact forward or reverse-complement substring of
   a variant in each coverer;
3. every coverer adds at most 250 bases relative to the query unit; and
4. no proper pair supporting the query belongs to an equivalence class that
   contains none of the already-retained candidate indices.

Discarded units never explain later units. The defaults are:

```text
--component-spanning-proper-mate-fragment-equivalent-containment-min-coverers 4
--component-spanning-proper-mate-fragment-equivalent-containment-min-raw-support-percent 100
--component-spanning-proper-mate-fragment-equivalent-containment-min-fractional-support-percent 100
--component-spanning-proper-mate-fragment-equivalent-containment-max-coverer-added-bases 250
--component-spanning-proper-mate-fragment-equivalent-containment-max-residual-pair-support 0
```

Setting the minimum coverer count to zero disables both equivalence-class
collection and this compaction pass.

## Ablation

All rows aggregate Arabidopsis and yeast seeds 1 to 3, with 300 truth
transcripts. `best changed` compares every transcript's exact Cycle921 best
single-record coverage.

| Cycle | max added bases | records | added-stage filtered | exact full | >=90% full | mean coverage | best changed | decision |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 922 | 200 | 1,654 | 13 | 11 | 168 | 0.818279 | 0 | safe, less compact |
| 922 | 250 | 1,648 | 19 | 11 | 168 | 0.818279 | 0 | accept |
| 921 | disabled | 1,667 | 0 | 11 | 168 | 0.818279 | 0 | baseline |

All 19 removed panel records are truth-contained redundant partials. The
assembly k-mer set is unchanged in every dataset, as are k-mer precision and
recall.

## Tool comparison

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 922 | MinTx fragment-equivalent containment | 1,648 | 309 | 5.33 | 0.036667 | 0.560000 | 0.818279 | 190 | 0.115291 | 200 | 0.999314 | 0.859680 |
| 921 | MinTx retained path-kmer dominance | 1,667 | 309 | 5.39 | 0.036667 | 0.560000 | 0.818279 | 190 | 0.113977 | 200 | 0.999314 | 0.859680 |
| 922 | Trinity reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

MinTx remains 5.15 times Trinity's record count, while its gene-like group
count is only 1.23 times Trinity's. The remaining gap is still predominantly
within-group candidate multiplicity, so the goal is not complete.

| Cycle | dataset | records | Cycle921 reduction | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 922 | Arabidopsis seed1 | 276 | 3 | 6 | 30 | 0.815600 | 40 | 45 |
| 922 | Arabidopsis seed2 | 270 | 2 | 1 | 27 | 0.791577 | 42 | 43 |
| 922 | Arabidopsis seed3 | 273 | 1 | 3 | 27 | 0.806709 | 42 | 46 |
| 922 | yeast seed1 | 260 | 4 | 1 | 30 | 0.842296 | 20 | 20 |
| 922 | yeast seed2 | 307 | 3 | 0 | 26 | 0.824380 | 28 | 28 |
| 922 | yeast seed3 | 262 | 6 | 0 | 28 | 0.829115 | 18 | 18 |

## Holdout and resources

GENCODE human and mouse seeds 2 and 3 decrease from 304 to 302 records while
preserving 11/200 exact full, 22/200 at 90%, mean coverage 0.248588, all k-mer
metrics, and every transcript's best coverage. Chimeric records decrease from
92 to 91 and uncontained records from 117 to 116.

Ten interleaved Arabidopsis seed1 release runs give:

| Cycle | variant | median seconds | median peak RSS bytes | output SHA-256 |
| ---: | --- | ---: | ---: | --- |
| 922 | equivalence collection and compaction enabled | 4.015 | 73,838,592 | `8448afbb34c79a3581517b5cd557b2a643c5abfecdc7c0cae7b593809bcf3273` |
| 922 | same binary, feature disabled | 4.055 | 75,569,152 | `b14cbe674d880feed119a7784d89353b11e27374c56e37fa5f8dbd1760784597` |

The feature has no measurable runtime or peak-RSS penalty within run
variation. Enabled and disabled outputs are deterministic. The disabled
output's ordered sequence list is identical to Cycle921; headers differ only
because Cycle922 records the numeric proper-mate candidate index.

## Verification

- all 367 Rust tests pass, including equivalence aggregation disablement,
  residual-pair protection, long-flank protection, and the unchanged Cycle921
  four-coverer behavior;
- `cargo fmt --check` and `git diff --check` pass;
- the final release binary reproduces all six evaluated panel FASTAs and all
  four evaluated holdout FASTAs byte-for-byte;
- disabling the feature reproduces Cycle921 Arabidopsis seed1 sequences in the
  same order;
- all ten enabled and ten disabled resource outputs are deterministic.

## Decision

Promote fragment-equivalent containment as the Cycle922 default. It makes a
quality-neutral 1.14% reduction from Cycle921 and removes one additional
chimeric holdout path, but it is intentionally conservative because short
fragments cannot resolve long-range phase. The next cycle should remap the
much smaller final candidate set and apply the same residual-plus-flank logic
across proper-mate, read-thread, and exact-overlap output classes instead of
limiting equivalence evidence to generated proper-mate candidates.
