# Cycle934: adaptive gene-local source-path replacement

Cycle933 reduced the six-panel output from the 661-record production default
to 640 records without losing exact or >=90% single-record recovery. It was
not promoted because the frozen human/mouse set grew from 157 to 160 records
and one mouse transcript fell from 0.632629 single-record coverage to zero.

Cycle934 replaces the fixed source-family budget with a bounded gene-local
exchange. The selected point emits 639 panel records and 157 human/mouse
records. It preserves all exact, >=90%, k-mer, and gene/isoform metrics of the
Cycle933 candidate while restoring the lost mouse coverage and reducing
absolute artifacts. It is the new production default.

## Failure diagnosis

The lost mouse seed2 transcript was `ENSMUST00000027036.11`. Its 1,586-base
provider, `MinTx_c0_g5_i42`, has four ordered local source members. The fixed
two-family Cycle933 selector protected a 1,639-base one-member path instead;
that path's fragment classes were already completely explained by another
retained record. The length difference was only 53 bases.

A second mouse path, `MinTx_c0_g8_i25`, mixed two local and two foreign-gene
source members and was protected only because all source paths were treated
as equivalent families. In contrast, the panel provider of `AT3G48330.3`
contains one foreign source member and is valid. Rejecting every foreign path
therefore loses recall; the useful boundary is zero or one versus two or more
foreign members on these data.

An initial adaptive third slot restored the mouse provider but expanded an
eight-unit Arabidopsis gene by three selected paths. Cycle934 consequently
uses replacement, not addition, and evaluates both choices through the full
likelihood plus single-cover pipeline before accepting the adaptive result.

## Implementation

The new protection mode is:

```text
--component-spanning-final-fragment-pattern-protection-mode adaptive-source-path
```

For each called gene it:

1. parses every ordered `proper_mate_source_path` member back to its MinTx gene;
2. excludes paths with more than one foreign-gene member from preferential
   protection, while leaving them available to the likelihood model;
3. starts from the same two diversified source-path representatives as
   Cycle933;
4. when there are at least four strictly local source families, identifies an
   unprotected local path with at least four source members;
5. replaces the shortest simpler protected path when the complex path is no
   more than 75 bases shorter; and
6. runs both adaptive and Cycle933 source-path selection, including
   single-cover rescue, and falls back gene-locally if adaptive selection emits
   more units.

The non-expansion gate is important: it rejects the three-record Arabidopsis
expansion while retaining the one-record panel reduction and three-record
mouse reduction. Summary output reports adaptive genes and non-expansion
fallback genes. The summary schema grows from 188 to 194 rectangular columns.

The new default is:

```text
selection mode                    likelihood
likelihood penalty                100/1000
minimum single-unit cover         1000/1000
protection mode                   adaptive-source-path
base protected source paths       2
minimum local families            4
minimum rescue source members     4
maximum protected foreign members 1
maximum replacement length delta  75 bases
protected length-cluster gap      0 bases
```

The `evidence` and `source-path` modes remain available explicitly.

## Six-panel comparison

The panel contains 300 Arabidopsis and yeast truth transcripts over six
seeds. `exact full 1-record` counts a truth transcript contained in one output
record; output overhang is allowed.

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 934 | **MinTx adaptive default** | **639** | **274** | **2.33** | **0.036667** | **0.556667** | **0.783998** | **120** | **0.187793** | **130** | **0.999314** | **0.859563** |
| 933 | MinTx source-path candidate | 640 | 274 | 2.34 | 0.036667 | 0.556667 | 0.783998 | 120 | 0.187500 | 130 | 0.999314 | 0.859563 |
| 932 | previous production default | 661 | 274 | 2.41 | 0.036667 | 0.556667 | 0.783838 | 128 | 0.193646 | 138 | 0.999314 | 0.859582 |
| 933 | source-path aggressive, protected 1 | 576 | 273 | 2.11 | 0.036667 | 0.546667 | 0.774058 | 112 | 0.194444 | 122 | 0.999314 | 0.859455 |
| 923 | Trinity 2.15.2 reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

Relative to the previous production default, Cycle934 removes 22 records,
eight chimeric records, and eight uncontained records. Exact and >=90% counts
are unchanged and mean coverage improves by 0.000160. K-mer recall decreases
by 0.000019. Relative to Cycle933, one record is removed with every reported
quality count unchanged; the chimeric rate rises only because its denominator
is smaller.

Cycle934 still emits 319 more records than Trinity. The gene-group gap is only
23, so the remaining gap remains overwhelmingly within retained genes.

## Per-dataset panel

| Cycle | dataset | records | gene groups | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 934 | Arabidopsis seed1 | 107 | 36 | 6 | 30 | 0.796224 | 31 | 36 |
| 934 | Arabidopsis seed2 | 103 | 41 | 1 | 27 | 0.738454 | 29 | 30 |
| 934 | Arabidopsis seed3 | 106 | 37 | 3 | 26 | 0.733986 | 27 | 31 |
| 934 | yeast seed1 | 102 | 51 | 1 | 30 | 0.836241 | 8 | 8 |
| 934 | yeast seed2 | 104 | 55 | 0 | 26 | 0.770251 | 14 | 14 |
| 934 | yeast seed3 | 117 | 54 | 0 | 28 | 0.828831 | 11 | 11 |

## Human and mouse validation

The frozen set contains 200 GENCODE human and mouse transcripts over four
seeds. Because the Cycle933 mouse failure was used to design Cycle934, this is
now a diagnostic validation set rather than a fully untouched holdout. The
other three datasets are unchanged by the selected rule.

| Cycle | variant | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 934 | **adaptive default** | **157** | **43** | **0.055000** | **0.110000** | **0.235155** | **63** | **0.401274** | **80** | **0.998481** | **0.806610** |
| 933 | source-path candidate | 160 | 43 | 0.055000 | 0.110000 | 0.231992 | 65 | 0.406250 | 84 | 0.998481 | 0.806610 |
| 932 | previous production default | 157 | 43 | 0.055000 | 0.110000 | 0.235163 | 66 | 0.420382 | 82 | 0.998485 | 0.808374 |

Against Cycle933, Cycle934 removes three records, two chimeric records, and
four uncontained records while raising mean coverage by 0.003163. Against the
previous production default it keeps the same record and full counts, removes
three chimeric and two uncontained records, and changes mean coverage by
-0.000008.

The remaining k-mer recall difference versus production comes from removing
the 766-base `MinTx_c0_g12_i4`. It is not contained in any truth transcript,
its pair classes are completely explained by a retained record, and restoring
it would add one record and one uncontained artifact. Its removal is retained
as the better artifact-aware Pareto point.

## Gene and isoform calls

| Cycle | scope / variant | output groups | truth gene recall | truth transcript recall | group purity | truth-gene split rate | transcript overcall rate | multi-isoform complete recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 934 | panel adaptive default | 274 | 1.000000 | 0.953333 | 1.000000 | 0.116667 | 0.709790 | 0.444444 |
| 933 | panel source-path candidate | 274 | 1.000000 | 0.953333 | 1.000000 | 0.116667 | 0.709790 | 0.444444 |
| 934 | human/mouse adaptive default | 43 | 0.850000 | 0.255000 | 0.976744 | 0.650000 | 0.607843 | 0.000000 |
| 933 | human/mouse source-path candidate | 43 | 0.850000 | 0.255000 | 0.976744 | 0.650000 | 0.607843 | 0.000000 |

All gene and isoform metrics are unchanged from Cycle933.

## Direct all-tool context

Arabidopsis and yeast seed1 use the same truth and reads as the locked
Cycle768 comparison. MinTx was freshly evaluated; the external assemblies are
the sequence-verified locked runs.

| Cycle | tool | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 934 | **MinTx adaptive default** | **209** | **87** | **2.40** | **0.070000** | **0.600000** | **0.816232** | **39** | **0.186603** | **44** | **0.999693** | **0.864467** |
| 768 | Trinity 2.15.2 | 111 | 88 | 1.26 | 0.040000 | 0.570000 | 0.655744 | 34 | 0.306306 | 37 | 0.997426 | 0.917397 |
| 768 | rnaSPAdes | 93 | 93 | 1.00 | 0.020000 | 0.530000 | 0.579178 | 29 | 0.311828 | 30 | 0.995749 | 0.933730 |
| 768 | RNA-Bloom | 97 | 6 | 16.17 | 0.030000 | 0.510000 | 0.662064 | 19 | 0.195876 | 21 | 0.997853 | 0.857934 |

MinTx leads this scope in exact, >=90%, mean coverage, and k-mer precision,
but still emits 1.88 times Trinity's records.

## Resources and verification

Ten interleaved Arabidopsis seed1 runs compare the old production settings and
new default in the same release binary.

| Cycle | mode | records | median seconds | median peak RSS bytes | deterministic SHA-256 |
| ---: | --- | ---: | ---: | ---: | --- |
| 934 | old production settings | 114 | 4.685 | 75,798,528 | `48fe3fbbb50430279c31a8a0e628c2f5a4600d386e86dfd87cbb6e76009f537b` |
| 934 | **new adaptive default** | **107** | **4.850** | **74,541,056** | `2b0581392840870d76daf85b45f0b5c40a6824dde880729f5e9f6ed461a3cf7d` |

The adaptive comparison costs 3.5% wall time and uses 1.7% less peak RSS on
this small input. All ten outputs in each mode are byte-identical. An explicit
Cycle934 candidate run and an option-free default run also have identical
SHA-256 output.

Verification completed:

- all 397 Rust tests pass, including local/foreign family replacement and the
  post-rescue non-expansion gate;
- all six gene-joint-selector Python tests pass;
- release Thin-LTO build succeeds;
- all ten panel/validation summaries have 194 rectangular columns;
- six panel and four validation continuous, artifact, k-mer, and gene/isoform
  evaluations were freshly rerun;
- the direct two-seed MinTx all-tool scope was freshly aggregated;
- new-default output matches the explicit selected configuration; and
- `cargo fmt --check` and `git diff --check` pass.

## Next boundary

Cycle934 fixes the Cycle933 panel/validation reversal and makes the
source-path Pareto point safe enough to become default, but it removes only 22
records from the previous production default. Reaching Trinity's 320 records
still requires 319 more records to be removed. Further protection heuristics
will not close that gap. The next cycle should move gene-local comparison into
candidate-set construction and collapse equivalence-class-indistinguishable
paths before combinatorial final expansion.
