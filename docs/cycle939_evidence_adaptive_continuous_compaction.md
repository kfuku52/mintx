# Cycle939: evidence-adaptive continuous compaction

Cycle938 used a low-penalty final-path selection as a reference and restored
each reference record unless a selected same-gene sequence contained it with
at most 50 added bases. Cycle939 extends that substitution window to 500
bases, but requires source-path and paired-fragment evidence outside the old
50-base boundary. The selected default removes 29 of 581 six-panel records
and five of 146 human/mouse records without changing any of the 500 measured
per-transcript single-record or k-mer coverages.

## Failure diagnosis

A plain wider containment window is not safe under the simulator metric. A
longer record may continuously contain a useful partial transcript record but
also extend beyond the truth transcript. The contained partial is then lost
as a valid truth-contained interval provider.

Yeast `YMR139W` exposed the first boundary. Its Cycle938 provider is a
1,030-base four-record exact-overlap path with minimum pair support 10. A
1,102-base selected proper-mate path contains it with 72 added bases, but its
terminal overhang lies outside the truth and changes best one-record coverage
from 0.9254 to zero. A plain 500-base window produces the broader loss below.

| Cycle | six-panel probe | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 938 | 50-base reference guard | 581 | 0.036667 | 0.556667 | 0.787108 | 107 | 117 | 0.999314 | 0.859604 |
| 939 | plain 500-base substitution | 543 | 0.036667 | 0.546667 | 0.777696 | 100 | 110 | 0.999314 | 0.859604 |
| 939 | **evidence-adaptive 500-base substitution** | **552** | **0.036667** | **0.556667** | **0.787108** | **102** | **112** | **0.999314** | **0.859604** |

The selected rule recovers all losses from the plain window while retaining
29 of its 38 record removals.

## Implementation

Substitutions adding at most 50 bases retain the Cycle938 behavior. Between
51 and 500 added bases, a selected same-gene container is accepted only when:

- its ordered native source path contains no member assigned to another
  MinTx gene-like group;
- the reference query is not a materialized path with at least four source
  records and positive minimum pair support; and
- when source paths are not ordered-compatible, a proper-mate query has less
  than 92% of the container's raw proper-mate support.

Ordered compatibility accepts a query source path as a subsequence of the
container path in either whole-path orientation. Reversing a path also flips
every member orientation. Missing source-path metadata is treated as
incompatible for the support guard.

The new defaults are:

```text
--component-spanning-final-fragment-pattern-continuous-cover-max-added-bases 500
--component-spanning-final-fragment-pattern-continuous-cover-unconditional-max-added-bases 50
--component-spanning-final-fragment-pattern-continuous-cover-min-incompatible-support-percent 92
```

Setting the maximum added bases to 50 reproduces Cycle938 byte-for-byte. The
summary reports both new configuration fields and foreign-source, phased,
and support-protected reference-record counts. Coverer metadata is parsed
once and coverers are indexed by gene before reference queries are scanned.

Across the six-panel run, the guard protects one reference record due to a
foreign source, two due to strong path phasing, and six due to the support
ratio. The human/mouse run protects two records by support ratio.

## Six-dataset result

The development panel contains 50 truth transcripts and 10,000 degraded
paired-end fragments for Arabidopsis and yeast seeds 1, 2, and 3.

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 939 | **MinTx evidence-adaptive default** | **552** | **273** | **2.02** | **0.036667** | **0.556667** | **0.787108** | **102** | **0.184783** | **112** | **0.999314** | **0.859604** |
| 938 | MinTx 50-base reference guard | 581 | 273 | 2.13 | 0.036667 | 0.556667 | 0.787108 | 107 | 0.184165 | 117 | 0.999314 | 0.859604 |
| 923 | Trinity 2.15.2 reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | not measured | 0.995871 | 0.924182 |

Cycle939 removes 4.99% of Cycle938 records, five chimeric records, and five
uncontained records. All 300 per-transcript single-record coverages and all
300 transcript k-mer coverages are exactly unchanged. Gene groups also remain
unchanged, so the gain is entirely within-group isoform-path compaction.

| Cycle | dataset | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 939 | Arabidopsis seed1 | 92 | 36 | 0.120000 | 0.600000 | 0.796342 | 28 | 0.304348 | 33 | 0.999934 | 0.860903 |
| 939 | Arabidopsis seed2 | 94 | 41 | 0.020000 | 0.540000 | 0.738672 | 24 | 0.255319 | 25 | 0.999754 | 0.840492 |
| 939 | Arabidopsis seed3 | 89 | 37 | 0.060000 | 0.520000 | 0.749370 | 22 | 0.247191 | 26 | 0.999446 | 0.849587 |
| 939 | yeast seed1 | 82 | 50 | 0.020000 | 0.600000 | 0.836241 | 6 | 0.073171 | 6 | 0.999452 | 0.868072 |
| 939 | yeast seed2 | 91 | 55 | 0.000000 | 0.520000 | 0.773194 | 13 | 0.142857 | 13 | 0.997300 | 0.858340 |
| 939 | yeast seed3 | 104 | 54 | 0.000000 | 0.560000 | 0.828831 | 9 | 0.086538 | 9 | 0.999978 | 0.880547 |

The residual Trinity gap falls from 261 to 232 records. MinTx now emits 1.73
times Trinity's six-panel records, down from 1.82 times in Cycle938.

## Human and mouse holdout

The frozen holdout contains GENCODE human and mouse seeds 2 and 3, with 200
truth transcripts total.

| Cycle | variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 939 | **evidence-adaptive default** | **141** | **43** | **3.28** | **0.055000** | **0.110000** | **0.235163** | **57** | **0.404255** | **72** | **0.998481** | **0.806610** |
| 938 | 50-base reference guard | 146 | 43 | 3.40 | 0.055000 | 0.110000 | 0.235163 | 59 | 0.404110 | 74 | 0.998481 | 0.806610 |

All 200 per-transcript coverage pairs are exactly unchanged. The candidate
removes five records, two chimeric records, and two uncontained records.

## Independent validation

The 92% boundary was selected after the frozen mouse result exposed a 92.5%
query/container support ratio. It was therefore tested on two separate
192-isoform, 160,000-pair seed59 simulations that were not used to select the
rule. One has 64-fold skewed expression and the other uniform expression.

| Cycle | independent dataset | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 938 | skew64 seed59 | 300 | 0.468750 | 0.651042 | 0.676598 | 123 | 0.410000 | 123 | 0.962519 | 0.982653 |
| 939 | **skew64 seed59** | **295** | **0.468750** | **0.651042** | **0.676598** | **121** | **0.410169** | **121** | **0.962519** | **0.982653** |
| 938 | uniform seed59 | 308 | 0.729167 | 0.848958 | 0.856914 | 111 | 0.360390 | 111 | 0.963600 | 0.991897 |
| 939 | **uniform seed59** | **307** | **0.729167** | **0.848958** | **0.856914** | **111** | **0.361564** | **111** | **0.963600** | **0.991897** |

All 384 independent single-record and k-mer transcript coverages are exactly
unchanged. Cycle939 removes six records and two absolute chimeric/uncontained
records. A second independent fresh/uniform Arabidopsis and yeast panel is
byte-identical between Cycle938 and Cycle939; it contains no eligible wide
substitution and confirms no-op behavior outside the target boundary.

## Direct all-tool comparison

The direct comparison uses Arabidopsis seed1 plus yeast seed1. Cycle939 MinTx
was freshly evaluated. Trinity, rnaSPAdes, and RNA-Bloom are sequence-verified
locked Cycle768 runs on the same truth and reads.

| Cycle | tool | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 939 | **MinTx default** | **174** | **86** | **2.02** | **0.070000** | **0.600000** | **0.816292** | **34** | **0.195402** | **39** | **0.999693** | **0.864488** |
| 768 | Trinity 2.15.2 | 111 | 88 | 1.26 | 0.040000 | 0.570000 | 0.655744 | 34 | 0.306306 | 37 | 0.997426 | 0.917397 |
| 768 | rnaSPAdes | 93 | 93 | 1.00 | 0.020000 | 0.530000 | 0.579178 | 29 | 0.311828 | 30 | 0.995749 | 0.933730 |
| 768 | RNA-Bloom | 97 | 6 | 16.17 | 0.030000 | 0.510000 | 0.662064 | 19 | 0.195876 | 21 | 0.997853 | 0.857934 |

MinTx retains the best exact, >=90%, mean-coverage, and k-mer-precision values
in this scope. It emits 1.57 times Trinity's records, down from 1.68 times in
Cycle938. RNA-Bloom's six parsed groups remain an ID-parser limitation rather
than six biological gene calls.

## Resources and verification

Ten interleaved Arabidopsis seed1 runs per mode use the same final release
binary. The starting mode alternates by run.

| Cycle | mode | records | median seconds | median peak RSS bytes | deterministic SHA-256 |
| ---: | --- | ---: | ---: | ---: | --- |
| 938 | explicit 50-base behavior | 102 | 4.940 | 73,650,176 | `5ab1ba05ed37adc3322acdb97ed968b26d3f6cb929f5565c9356d7138c9595d0` |
| 939 | **evidence-adaptive default** | **92** | **4.990** | **74,805,248** | `b4d7e837108cfc91262202d7933c696da78f75342b9b8b48f47ed68d4aa51bc2` |

The wider evidence check costs 1.0% median wall time and 1.6% median peak RSS
on this input. Retired instructions increase by 0.2%. Every FASTA is
byte-identical within its mode.

Verification completed:

- all 404 Rust tests pass, including ordered orientation, 92% support,
  foreign-source, phased-path, and 50-base compatibility tests;
- all 13 simulator and gene/isoform evaluator tests pass;
- all 500 tuned-panel/holdout and 384 independent-large per-transcript
  single-record and k-mer coverages match Cycle938 exactly;
- explicit maximum-added-bases 50 reproduces the Cycle938 Arabidopsis seed1
  FASTA byte-for-byte;
- release Thin-LTO build, `cargo fmt --check`, and `git diff --check` pass; and
- summary header and value rows both contain 211 fields.

## Decision and remaining boundary

Promote evidence-adaptive continuous substitution as the Cycle939 default. It
is a strict absolute-metric Pareto improvement on the six-dataset panel,
human/mouse holdout, and independent skewed simulation. The uniform
independent simulation removes one record with unchanged absolute metrics.

Cycle939 still emits 232 more six-panel records than Trinity. The remaining
gap is 22 gene groups but 232 records, so it is still dominated by alternatives
within gene-like groups. Further threshold or containment widening is unlikely
to remove hundreds of records safely. The next substantial cycle should fit a
gene-local transcript mixture against paired-fragment equivalence classes and
select the smallest path set that explains the observed classes, while keeping
this evidence-adaptive reference layer as a recall guard.
