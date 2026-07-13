# Cycle926: cross-gene singleton containment

Cycle925 reduced the six-panel output from 1,615 to 864 records without losing
exact or >=90% single-record full recall, but all 309 inferred gene groups
remained. Cycle926 targets gene groups that contain only one final record and
are exactly explained by a retained record from another inferred gene.

## Diagnosis

Across Arabidopsis and yeast seeds 1-3, 72 of 309 Cycle925 groups supplied no
best k-mer record for any truth transcript. Those 72 groups contained 119
records, of which 73 were nevertheless truth-contained partials. Removing
small or non-best groups directly is therefore unsafe.

Sixty-nine records were exact forward or reverse-complement substrings of a
record in another inferred gene. Removing every such record reduced output to
795, but lost one >=90% transcript and reduced mean best single-record coverage
to 0.782450. The failures included shared paralog sequence where a longer path
from one gene contained a clean terminal from another gene. Complete k-mer
preservation alone does not protect copy- or isoform-specific terminals.

Restricting the operation to singleton inferred genes isolates the over-split
case. Requiring the retained container to have an equal or higher Cycle925
confidence tier additionally prevents a low-confidence extension from
replacing a high-confidence partial.

## Rule

The new final pass runs after same-gene path-kmer family compaction. A record is
removed only when:

1. it is the sole final record in its inferred gene;
2. a longer or equal retained record in another inferred gene contains its
   complete sequence in forward or reverse-complement orientation;
3. the container's evidence tier is at least the query's tier; and
4. the configured number of distinct retained container genes is reached.

Evidence tiers reuse the Cycle925 fractional/raw proper-mate thresholds:
read-thread or <1% is very low, 1%-<10% is low, and source, exact-overlap, or
>=10% is high. The default is:

```text
--component-spanning-final-cross-gene-singleton-containment-min-coverers 1
```

Zero disables the pass. To avoid quadratic sequence comparisons, the pass
indexes one canonical query k-mer per singleton and scans each possible
container's unique canonical k-mers once. Exact sequence containment remains
the final decision.

## Pareto sweep

The six-panel set has 300 reference transcripts.

| Cycle | variant | records | gene groups | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 925 | disabled baseline | 864 | 309 | 11 | 168 | 0.790462 | 163 | 173 |
| 926 | synthetic singleton only | 850 | 295 | 11 | 168 | 0.790462 | 162 | 172 |
| 926 | singleton, confidence tier | 829 | 274 | 11 | 168 | 0.790247 | 162 | 172 |
| 926 | singleton, no confidence tier | 827 | 272 | 11 | 168 | 0.790247 | 161 | 171 |
| 926 | whole dominated gene | 809 | - | 11 | 168 | 0.786088 | 162 | 172 |
| 926 | every dominated record | 802 | - | 11 | 167 | 0.782808 | 160 | 170 |

The confidence-tier singleton point removes 35 records and 35 gene groups.
Exact and >=90% recall are unchanged. Mean coverage decreases by 0.000215, or
0.027% relative, because one 84-base yeast fragment no longer supplies 6.4%
coverage for one transcript. Absolute chimeric and uncontained counts each
decrease by one. The no-tier point is slightly smaller on this panel, but can
replace a high-confidence source with a low-confidence extension and is not
selected as the general default.

## Tool comparison

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 926 | MinTx cross-gene singleton default | 829 | 274 | 3.03 | 0.036667 | 0.560000 | 0.790247 | 162 | 0.195416 | 172 | 0.999314 | 0.859680 |
| 925 | MinTx tiered family default | 864 | 309 | 2.80 | 0.036667 | 0.560000 | 0.790462 | 163 | 0.188657 | 173 | 0.999314 | 0.859680 |
| 924 | MinTx three-coverer default | 1,228 | 309 | 3.97 | 0.036667 | 0.556667 | 0.805498 | 154 | 0.125407 | 164 | 0.999314 | 0.859680 |
| 923 | MinTx compaction disabled | 1,615 | 309 | 5.23 | 0.036667 | 0.560000 | 0.818279 | 188 | 0.116409 | 198 | 0.999314 | 0.859680 |
| 923 | Trinity reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

Cycle926 brings inferred gene count to 1.09 times Trinity, down from 1.23
times, but still emits 2.59 times as many records. The remaining gap is now
mostly records within retained multi-record genes rather than singleton
over-split genes.

Truth-assisted gene/isoform calling confirms that the lower group count is not
coming from a measured loss of called genes or isoforms:

| scope | Cycle | output groups | truth gene recall | truth transcript recall | group purity | truth-gene split rate | transcript overcall rate | multi-isoform complete recall |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| six-panel | 925 | 309 | 1.000000 | 0.956667 | 1.000000 | 0.220833 | 0.797909 | 0.481481 |
| six-panel | 926 | 274 | 1.000000 | 0.956667 | 1.000000 | 0.116667 | 0.759582 | 0.481481 |
| human/mouse holdout | 925 | 53 | 0.850000 | 0.260000 | 0.981132 | 0.700000 | 0.673077 | 0.000000 |
| human/mouse holdout | 926 | 43 | 0.850000 | 0.260000 | 0.976744 | 0.650000 | 0.634615 | 0.000000 |

The panel split rate nearly halves while recall and purity remain unchanged.
The holdout keeps the same called genes, transcripts, and multi-isoform score;
its one already-merged output group remains one, so the merge rate rises only
because the denominator decreases from 53 to 43 groups.

## Per-dataset results

| Cycle | dataset | records | gene groups | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 926 | Arabidopsis seed1 | 142 | 36 | 6 | 30 | 0.796574 | 37 | 42 |
| 926 | Arabidopsis seed2 | 139 | 41 | 1 | 27 | 0.755844 | 41 | 42 |
| 926 | Arabidopsis seed3 | 142 | 37 | 3 | 27 | 0.753232 | 38 | 42 |
| 926 | yeast seed1 | 126 | 51 | 1 | 30 | 0.836241 | 11 | 11 |
| 926 | yeast seed2 | 132 | 55 | 0 | 26 | 0.770475 | 20 | 20 |
| 926 | yeast seed3 | 148 | 54 | 0 | 28 | 0.829115 | 15 | 15 |

## Holdout and resources

The independent GENCODE human/mouse seeds 2 and 3 show the intended
trade-off:

| Cycle | variant | records | gene groups | exact full | >=90% full | mean coverage | chimeric | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 925 | disabled baseline | 194 | 53 | 11 | 22 | 0.239017 | 77 | 102 | 0.998485 | 0.808622 |
| 926 | singleton, confidence tier | 184 | 43 | 11 | 22 | 0.235163 | 76 | 101 | 0.998485 | 0.808622 |

The pass removes ten records and ten groups while preserving both full counts
and the complete assembly k-mer set. Mean coverage decreases by 1.61%
relative, while absolute chimeric and uncontained counts each decrease by one.
This is accepted as the small-recall-loss Pareto point permitted by the
over-split goal, not as a lossless compaction.

Ten interleaved Arabidopsis seed1 release runs isolate the new pass after
Cycle925 output; prior final compactions and pack generation are disabled in
both rows:

| Cycle | variant | median seconds | median peak RSS bytes | output SHA-256 |
| ---: | --- | ---: | ---: | --- |
| 926 | cross-gene singleton enabled | 0.23 | 20,609,024 | `01e3abc0e8d2072f727f07cc063854280c7b8da322b6a8019f4b24598c9cc73e` |
| 926 | same binary, pass disabled | 0.21 | 20,099,072 | `c2bba60a8ff433d180c646faa0f7b477104fd1a12c553e858b37b6e4ceaf24dd` |

The isolated cost is about 0.02 seconds and 0.51 MB peak RSS. Both modes are
deterministic over all ten runs, and disabled output reproduces Cycle925
byte-for-byte.

## Verification and next step

- all 375 Rust tests pass, including singleton scope, confidence ordering, and
  distinct-container-gene counting;
- release Rust output matches the independent prototype in record order,
  headers, and sequences on all six panel datasets and all four holdouts;
- exact and >=90% single-record full counts are unchanged on panel and holdout;
- k-mer precision and recall are unchanged on panel and holdout;
- gene and transcript call recall are unchanged, while truth-gene split and
  transcript overcall rates decrease on both panel and holdout;
- `cargo fmt --check` and `git diff --check` pass.

Promote confidence-tier cross-gene singleton containment as the Cycle926
default. Large record-count reductions are now harder: 274 inferred genes are
already close to Trinity's 251, while 555 records exceed one record per MinTx
gene. The next cycle should replace fixed family backup budgets with distinct
ordered-junction and terminal-signature backups inside multi-record genes.
That can target records/group without collapsing paralogs or paying the steep
full-recall loss observed when every cross-gene-contained record is removed.
