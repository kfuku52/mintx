# Cycle933: source-path-diverse final protection

## Objective and decision

Cycle932 retained 661 records while preserving 11 exact-full and 167 >=90%
single-record providers on the six-dataset panel. Its next aggressive frontier
had 640 records but lost one provider that was 100% pair-class-covered by a
false alternative. Cycle933 corrects the diagnosis, separates source-path
identity from fragment support, and adds a source-path-diverse protection mode.

The new mode finds a full-preserving 640-record panel point. Relative to the
production default it removes 21 records, eight chimeric records, and eight
uncontained records while slightly increasing mean best-record coverage.
However, the independently frozen human/mouse holdout grows by three records
and loses 0.003171 mean coverage. The existing evidence mode therefore remains
the production default; the 640-record setting is an explicit Pareto candidate.

## Corrected boundary diagnosis

The Cycle932 document attributed the remaining no-cluster loss to an
`AT5G62260` provider. A candidate-level rerun corrected that attribution:

- the actual lost transcript is `AT4G25880.3` in Arabidopsis seed2;
- its 2,940-base provider is `MinTx_c0_g2_i25`, with source path
  `MinTx_c0_g2_i9+`;
- the retained `i21` has the same source path, is 18 bases longer, and is
  uncontained;
- `i25` has five pair-equivalence classes, all fully covered by one retained
  alternative, so the Cycle932 single-cover guard cannot rescue it; and
- rescored support made the old top-three protection choose three paths from
  the same source family before final source-path compaction could compare
  `i21` with `i25`.

The selector was therefore losing representative identity before the existing
post-selector source-path pass. This is not a missing-k-mer or union-coverage
problem.

## Implementation

The new option is:

```text
--component-spanning-final-fragment-pattern-protection-mode source-path
```

`evidence` remains the default. In `source-path` mode the likelihood selector:

1. groups proper-mate units by ordered `proper_mate_source_path`;
2. chooses the shortest representative from each source path's longest
   terminal-length cluster;
3. fills the fixed protection budget from different source-path
   representatives before reusing a source path; and
4. within the existing 35-base length slack, prefers fewer native source
   members before rescored pair evidence.

Only the protection set changes. Non-representative units remain available to
the likelihood objective and single-cover rescue. Units without source-path
metadata remain independently eligible. The summary records the selected
protection mode and now has a rectangular 188-column schema.

The full-preserving panel candidate uses:

```text
selection mode                 likelihood
likelihood penalty             100/1000
minimum single-unit cover      1000/1000
protection mode                source-path
protected source paths         2
protected length-cluster gap   0 bases
```

## Six-panel Pareto comparison

The panel contains 300 Arabidopsis and yeast truth transcripts. `exact full
1-record` counts a truth transcript contained exactly within one output record;
output overhang is allowed.

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 933 | **MinTx source-path Pareto, protected 2** | **640** | **274** | **2.34** | **0.036667** | **0.556667** | **0.783998** | **120** | **0.187500** | **130** | **0.999314** | **0.859563** |
| 933 | MinTx production default | 661 | 274 | 2.41 | 0.036667 | 0.556667 | 0.783838 | 128 | 0.193646 | 138 | 0.999314 | 0.859582 |
| 933 | MinTx source-path aggressive, protected 1 | 576 | 273 | 2.11 | 0.036667 | 0.546667 | 0.774058 | 112 | 0.194444 | 122 | 0.999314 | 0.859455 |
| 932 | MinTx likelihood without single-cover rescue | 660 | 274 | 2.41 | 0.036667 | 0.550000 | 0.780099 | 128 | 0.193939 | 138 | 0.999314 | 0.859582 |
| 923 | Trinity 2.15.2 reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

The protected-two point is a panel Pareto improvement over production: exact
and >=90% counts are unchanged, mean coverage improves by 0.000160, and k-mer
recall decreases by 0.000019. It still emits exactly twice Trinity's records,
so the goal is not complete. The protected-one point removes another 64 records
but loses three >=90% providers and is retained only as a more aggressive
research point.

## Per-dataset panel results

| Cycle | dataset | records | gene groups | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 933 | Arabidopsis seed1 | 108 | 36 | 6 | 30 | 0.796224 | 31 | 36 |
| 933 | Arabidopsis seed2 | 103 | 41 | 1 | 27 | 0.738454 | 29 | 30 |
| 933 | Arabidopsis seed3 | 106 | 37 | 3 | 26 | 0.733986 | 27 | 31 |
| 933 | yeast seed1 | 102 | 51 | 1 | 30 | 0.836241 | 8 | 8 |
| 933 | yeast seed2 | 104 | 55 | 0 | 26 | 0.770251 | 14 | 14 |
| 933 | yeast seed3 | 117 | 54 | 0 | 28 | 0.828831 | 11 | 11 |

The source-path rule restores `AT4G25880.3` from zero to 0.996948
single-record coverage. A second failure, `AT2G43120.2`, requires its simple
one-source 1,280-base provider to be protected over a 1,283-base two-source
alternative. The path-simplicity tie-break restores it without increasing the
two-unit protection budget.

## Independent holdout

The holdout contains 200 GENCODE human and mouse transcripts over four frozen
seeds. Settings selected on the panel were applied without adjustment.

| Cycle | variant | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 933 | production default | 157 | 43 | 0.055000 | 0.110000 | 0.235163 | 66 | 0.420382 | 82 | 0.998485 | 0.808374 |
| 933 | source-path Pareto, protected 2 | 160 | 43 | 0.055000 | 0.110000 | 0.231992 | 65 | 0.406250 | 84 | 0.998481 | 0.806610 |

Exact and >=90% counts stay fixed, but the candidate adds three records, adds
two uncontained records, and loses 0.003171 mean coverage and 0.001765 k-mer
recall. Most of the continuous loss is one mouse seed2 transcript that changes
from 0.632629 coverage to zero. This negative holdout result prevents promotion
to the default.

## Gene and isoform calls

| Cycle | scope / variant | output groups | truth gene recall | truth transcript recall | group purity | truth-gene split rate | transcript overcall rate | multi-isoform complete recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 933 | panel production default | 274 | 1.000000 | 0.953333 | 1.000000 | 0.116667 | 0.706294 | 0.444444 |
| 933 | panel source-path Pareto | 274 | 1.000000 | 0.953333 | 1.000000 | 0.116667 | 0.709790 | 0.444444 |
| 933 | holdout production default | 43 | 0.850000 | 0.260000 | 0.976744 | 0.650000 | 0.615385 | 0.000000 |
| 933 | holdout source-path Pareto | 43 | 0.850000 | 0.255000 | 0.976744 | 0.650000 | 0.607843 | 0.000000 |

Panel gene, transcript, purity, split, and complete multi-isoform metrics are
preserved, while overcall worsens slightly. Holdout transcript recall loses one
of 200 truth transcripts under the k-mer assignment metric.

## Direct all-tool context

Arabidopsis and yeast seed1 use the same truth and read sequences as the locked
Cycle768 external-tool comparison. MinTx was rerun with the Cycle933 Pareto
configuration; external assemblies are the sequence-verified locked runs.

| Cycle | tool | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 933 | MinTx source-path Pareto | 210 | 87 | 2.41 | 0.070000 | 0.600000 | 0.816232 | 39 | 0.185714 | 44 | 0.999693 | 0.864467 |
| 933 | MinTx production default | 217 | 87 | 2.49 | 0.070000 | 0.600000 | 0.816292 | 41 | 0.188940 | 46 | 0.999693 | 0.864467 |
| 768 | Trinity 2.15.2 | 111 | 88 | 1.26 | 0.040000 | 0.570000 | 0.655744 | 34 | 0.306306 | 37 | 0.997426 | 0.917397 |
| 768 | rnaSPAdes | 93 | 93 | 1.00 | 0.020000 | 0.530000 | 0.579178 | 29 | 0.311828 | 30 | 0.995749 | 0.933730 |
| 768 | RNA-Bloom | 97 | 6 | 16.17 | 0.030000 | 0.510000 | 0.662064 | 19 | 0.195876 | 21 | 0.997853 | 0.857934 |

MinTx retains the leading exact, >=90%, mean-coverage, and k-mer-precision
values in this scope, but still emits about twice the records of all three
external tools. RNA-Bloom's six parser groups reflect its naming convention,
not six biological genes.

## Resources and verification

Ten interleaved Arabidopsis seed1 runs compare the unchanged production default
with the Cycle933 Pareto setting in the same release binary.

| Cycle | mode | records | median seconds | median peak RSS bytes | deterministic SHA-256 |
| ---: | --- | ---: | ---: | ---: | --- |
| 933 | production default | 114 | 4.620 | 73,500,672 | `48fe3fbbb50430279c31a8a0e628c2f5a4600d386e86dfd87cbb6e76009f537b` |
| 933 | source-path Pareto | 108 | 4.575 | 74,948,608 | `8b1626f7853edd5028f10763de81a3a82ede052f10293bc8b93b9718dad6cef9` |

The timing difference is within run noise. The Pareto setting uses about 1.45
MB more peak RSS on this input. All ten outputs in each mode are byte-identical,
and the production hash matches Cycle932.

Verification completed:

- all 394 Rust tests pass;
- all three positional/single-cover probe tests pass;
- release Thin-LTO build succeeds;
- all ten panel/holdout summaries have the expected rectangular 188 columns;
- six panel and four holdout continuous, artifact, k-mer, and gene/isoform
  evaluations were rerun;
- the direct all-tool scope was reevaluated for Cycle933 MinTx; and
- `cargo fmt --check` and `git diff --check` pass.

## Next boundary

Source-path identity can exchange false and true fully single-covered
representatives, but a global two-source protection budget does not generalize
cleanly to the holdout. The next selector should estimate a gene-local source
family budget from fragment-supported internal transitions instead of using a
fixed global count. Closing the remaining 320-record gap to Trinity will require
that adaptive phasing signal; further global threshold tightening is already
past the validated holdout knee.
