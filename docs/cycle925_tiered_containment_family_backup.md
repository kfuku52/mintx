# Cycle925: tiered containment-family backup

Cycle924 path-kmer containment established a useful Pareto sweep, but its
three-coverer default still emitted 1,228 records. The one-coverer aggressive
point emitted 453 records while losing 15 of 168 transcripts at >=90%
single-record coverage. Cycle925 diagnoses those losses and retains a bounded
number of backups only where the family root is likely to be unreliable.

## Diagnosis

The 15 lost >=90% transcripts were not primarily caused by canonical k-mer
order or orientation collisions. Raising the diagnostic path-k-mer length from
25 to 101 increased output only from 453 to 481 records. Most lost providers
were exact substrings of a slightly longer path, so longer k-mers could not
distinguish them.

The strict single-record evaluator classifies a correct partial as contained,
but a one-base overextension can make the longer path uncontained. Longest-
first one-coverer compaction therefore sometimes kept a synthesized extension
and removed its clean partial. Of the 15 lost >=90% providers:

- 11 were under a root whose fractional proper-mate credit per raw pair was
  below 10%;
- four were under a higher-confidence root but within 104 bases of it; and
- the required provider ranked between second and sixth in its containment
  family.

Replacing every family root with a support-ranked representative was rejected.
At the same 453 records, the best tested proxy reduced exact full from 11 to 7,
>=90% from 153 to 118, and k-mer recall from 0.859680 to 0.811331. Even a
truth-assisted one-representative-per-family oracle reached only 162 >=90%
transcripts, proving that some families need multiple isoform-like paths.

## Tiered family rule

Cycle925 first builds the Cycle924 one-coverer containment families within each
inferred gene. Proper-mate variants sharing one `original_candidate` remain an
indivisible unit. Units are ordered by maximum length, proper-mate support, and
deterministic unit order. A query joins the first retained root that contains
all of its canonical k=25 path k-mers.

The root then determines the family budget:

| root confidence | evidence | retained family units |
| --- | --- | ---: |
| very low | read-thread path, or fractional/raw proper-mate support <1% | at most 6 |
| low | fractional/raw proper-mate support from 1% to <10% | at most 5 |
| high | source, exact-overlap, or proper-mate support >=10% | every unit within 105 bases of the longest root |

The root is always retained. Removed units cannot cover another unit, and every
removed path-kmer set is contained by its family root, so the complete assembly
k-mer set remains unchanged. The defaults are:

```text
--component-spanning-final-path-kmer-containment-min-coverers 1
--component-spanning-final-path-kmer-containment-very-low-confidence-fractional-per-raw-percent 1
--component-spanning-final-path-kmer-containment-very-low-confidence-max-family-units 6
--component-spanning-final-path-kmer-containment-low-confidence-fractional-per-raw-percent 10
--component-spanning-final-path-kmer-containment-low-confidence-max-family-units 5
--component-spanning-final-path-kmer-containment-high-confidence-max-length-delta 105
```

Setting the minimum coverer count to zero disables the pass. Setting both
family-unit limits to one and the high-confidence delta to zero gives the raw
one-coverer aggressive behavior.

## Pareto sweep

The six-panel set contains Arabidopsis and yeast seeds 1-3 and 300 reference
transcripts.

| Cycle | variant | records | exact full | >=90% full | mean coverage | chimeric | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 924 | raw one-coverer | 453 | 11 | 153 | 0.731314 | 77 | 86 | 0.999314 | 0.859680 |
| 925 | low-confidence cap 4 | 847 | 11 | 168 | 0.785048 | 159 | 169 | 0.999314 | 0.859680 |
| 925 | tiered default, cap 5 | 864 | 11 | 168 | 0.790462 | 163 | 173 | 0.999314 | 0.859680 |
| 925 | untiered low-confidence cap 6 | 889 | 11 | 168 | 0.790982 | 171 | 181 | 0.999314 | 0.859680 |
| 924 | three-coverer default | 1,228 | 11 | 167 | 0.805498 | 154 | 164 | 0.999314 | 0.859680 |
| 923 | compaction disabled | 1,615 | 11 | 168 | 0.818279 | 188 | 198 | 0.999314 | 0.859680 |

The selected cap-five point spends 17 records for 0.005414 mean coverage over
the cap-four point. Relative to Cycle923, it removes 751 records (46.50%),
preserves exact and >=90% full counts, and reduces mean coverage by 0.027818
(3.40% relative). Absolute chimeric and uncontained counts both decrease by 25.
Relative to the Cycle924 default, it removes 364 records and restores the one
lost >=90% transcript, while mean coverage decreases by 0.015036 and chimeric
and uncontained counts each increase by nine.

## Tool comparison

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 925 | MinTx tiered default | 864 | 309 | 2.80 | 0.036667 | 0.560000 | 0.790462 | 163 | 0.188657 | 173 | 0.999314 | 0.859680 |
| 924 | MinTx aggressive, no backups | 453 | 309 | 1.47 | 0.036667 | 0.510000 | 0.731314 | 77 | 0.169978 | 86 | 0.999314 | 0.859680 |
| 924 | MinTx three-coverer default | 1,228 | 309 | 3.97 | 0.036667 | 0.556667 | 0.805498 | 154 | 0.125407 | 164 | 0.999314 | 0.859680 |
| 923 | MinTx precise, disabled | 1,615 | 309 | 5.23 | 0.036667 | 0.560000 | 0.818279 | 188 | 0.116409 | 198 | 0.999314 | 0.859680 |
| 923 | Trinity reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

Cycle925 matches Trinity's exact and >=90% single-record full recall and remains
well above it in mean best coverage. It emits 2.70 times as many records, down
from 3.84 times in Cycle924 and 5.05 times in Cycle923. The Trinity-parity goal
is therefore not complete.

## Per-dataset results

| Cycle | dataset | records | Cycle923 reduction | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 925 | Arabidopsis seed1 | 147 | 124 | 6 | 30 | 0.796574 | 37 | 42 |
| 925 | Arabidopsis seed2 | 141 | 126 | 1 | 27 | 0.755844 | 41 | 42 |
| 925 | Arabidopsis seed3 | 149 | 121 | 3 | 27 | 0.753232 | 38 | 42 |
| 925 | yeast seed1 | 137 | 117 | 1 | 30 | 0.836241 | 12 | 12 |
| 925 | yeast seed2 | 140 | 156 | 0 | 26 | 0.771763 | 20 | 20 |
| 925 | yeast seed3 | 150 | 107 | 0 | 28 | 0.829115 | 15 | 15 |

Across the panel, 19 nontrivial families are classified very low confidence and
55 low confidence. Backups preserve 411 records that raw one-coverer compaction
would remove; 751 records are filtered.

## Holdout and resources

The independent GENCODE human/mouse seeds 2 and 3 support the same rule:

| Cycle | variant | records | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 923 | compaction disabled | 299 | 11 | 22 | 0.248588 | 91 | 116 |
| 924 | three-coverer default | 235 | 11 | 22 | 0.238091 | 81 | 104 |
| 925 | tiered default | 194 | 11 | 22 | 0.239017 | 77 | 102 |

Cycle925 removes another 41 records from Cycle924 while slightly improving mean
coverage and reducing chimeric and uncontained counts. Mean per-dataset k-mer
precision and recall remain 0.998356 and 0.805926.

Ten interleaved Arabidopsis seed1 release runs isolate the final postprocess:

| Cycle | variant | median seconds | median peak RSS bytes | output SHA-256 |
| ---: | --- | ---: | ---: | --- |
| 925 | tiered default | 0.11 | 24,731,648 | `c2bba60a8ff433d180c646faa0f7b477104fd1a12c553e858b37b6e4ceaf24dd` |
| 925 | same binary, pass disabled | 0.06 | 23,740,416 | `2e5e875c15a44d88aa82b16d0b697140cfb6aa69df2d68d017fe0c0c68384087` |

The isolated selector costs about 0.05 seconds and 0.99 MB peak RSS. These are
not full-assembly resource numbers. Both modes are deterministic across all ten
runs, and disabled output reproduces Cycle923 byte-for-byte.

## Verification and decision

- all 373 Rust tests pass, including independent coverers, proper-mate
  atomicity, very-low/low family budgets, and high-confidence length backups;
- release Rust output matches the independent prototype byte-for-byte on all
  six panel datasets and all four holdouts;
- every panel and holdout preserves its complete assembly k-mer set;
- the default CLI reports 1/6/5/105 for the coverer and family budgets;
- `cargo fmt --check` and `git diff --check` pass.

Promote tiered one-coverer containment-family backup as the Cycle925 default.
The next reduction should target the 66 inferred genes that supplied no
truth-oracle record in Cycle924, using cross-gene equivalence plus ordered
junction and anti-chimera evidence. Tightening the family budgets further is
unlikely to reach Trinity parity without losing isoforms.
