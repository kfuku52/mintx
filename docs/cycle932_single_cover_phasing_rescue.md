# Cycle932: single-cover phasing rescue

## Objective and result

Cycle931's paired-class likelihood selector reduced the six-panel output from
691 to 660 records, but lost two of 167 transcripts at >=90% single-record
coverage. Cycle932 identifies why those candidates looked redundant and adds a
targeted guard for isoforms that are explained only by a union of other paths.

The selected point is promoted to the production default. Across 300
Arabidopsis and yeast truth transcripts it emits 661 records, preserves the
Cycle929 exact and >=90% counts, reduces chimeric and uncontained records by ten
each, and changes mean best-record coverage by only -0.000214 absolute. On the
independent 200-transcript human/mouse holdout it preserves exact, >=90%, mean,
gene, and isoform metrics while removing eight records and eight artifacts.

## Diagnosis

The exact mapper already retained candidate-local read starts, so an initial
probe measured proper-pair support across 50-base candidate boundaries. This
found one useful case: the lost Arabidopsis seed2 provider had support across
every boundary while a retained alternative had an unsupported boundary.
However, the seed1 provider and its alternatives all had complete positional
coverage and nearly identical lower-tail support. Fixed positional bins were
therefore not promoted as a production rule.

The sharper signal is candidate-by-equivalence-class incidence. For each
likelihood-pruned candidate, Cycle932 asks how much of its weighted pair-class
credit can be explained by one selected unit:

| Cycle | dataset | lost provider | best one-unit pair-class cover |
| ---: | --- | --- | ---: |
| 932 | Arabidopsis seed1 | `MinTx_c0_g22_i24` / `AT5G62260.1` | 0.991111 |
| 932 | Arabidopsis seed2 | `MinTx_c0_g13_i33` / `AT5G62260.3` | 0.991266 |

Both candidates have zero unique proper-pair classes and zero novel canonical
25-mers, but no single retained path explains all their observations. Their
classes are covered only by combining different alternatives. This is the
short-read phasing pattern that the Cycle931 union likelihood treated as
redundant.

## Implementation

The likelihood selector now supports:

```text
--component-spanning-final-fragment-pattern-likelihood-min-single-cover-milli 992
```

After subset selection, a removed atomic `original_candidate` unit is rescued
when no one selected unit explains at least 992/1000 of its pair-class credits.
The check uses the original selected set for every candidate, so rescue order
cannot change later decisions. Units without pair classes stay conservative,
and `0` disables the guard.

The summary reports the threshold, rescued units, and rescued records. Two Rust
tests fix the weighted 99/1 boundary and the fully redundant 100% case. A
truth-free benchmark probe records positional support and single-cover
fractions for diagnosis.

The production defaults are now:

```text
selection mode                 likelihood
likelihood penalty             200/1000
minimum single-unit cover      992/1000
protected longest units        3
protected length-cluster gap   75 bases
```

Explicit `greedy` mode remains available. Reproducing the Cycle929 conservative
point also requires six protected longest units.

## Threshold discovery

The two discovery datasets contain 100 truth transcripts. A threshold of 992
is the first integer-milli point that restores both lost >=90% providers.

| Cycle | gap | threshold | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 932 | 50 | 990 | 218 | 7 | 55 | 0.755537 |
| 932 | 50 | **992** | **221** | **7** | **57** | **0.766916** |
| 932 | 50 | 995 | 221 | 7 | 57 | 0.766916 |
| 932 | 50 | 1000 | 221 | 7 | 57 | 0.766916 |

Increasing the threshold above 992 adds nothing on discovery. Removing length
clusters gives a smaller output but leaves the seed2 provider 100% covered by
one false alternative, so the single-cover guard cannot distinguish it. A
75-base cluster gap gives the best validated full-preserving frontier.

## Six-panel comparison

The panel contains 300 truth transcripts over six seeds. `exact full 1-record`
counts a truth transcript contained in one output record; output overhang is
allowed.

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 932 | **MinTx production default** | **661** | **274** | **2.41** | **0.036667** | **0.556667** | **0.783838** | **128** | **0.193646** | **138** | **0.999314** | **0.859582** |
| 932 | likelihood, gap 50 | 664 | 274 | 2.42 | 0.036667 | 0.556667 | 0.783892 | 129 | 0.194277 | 139 | 0.999314 | 0.859582 |
| 931 | likelihood without single-cover rescue | 660 | 274 | 2.41 | 0.036667 | 0.550000 | 0.780099 | 128 | 0.193939 | 138 | 0.999314 | 0.859582 |
| 929 | previous production default | 691 | 274 | 2.52 | 0.036667 | 0.556667 | 0.784052 | 138 | 0.199711 | 148 | 0.999314 | 0.859582 |
| 927 | terminal-cluster default | 719 | 274 | 2.62 | 0.036667 | 0.556667 | 0.784286 | 148 | 0.205841 | 158 | 0.999314 | 0.859680 |
| 923 | compaction disabled | 1,615 | 309 | 5.23 | 0.036667 | 0.560000 | 0.818279 | 188 | 0.116409 | 198 | 0.999314 | 0.859680 |
| 923 | Trinity 2.15.2 reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

Relative to Cycle929, Cycle932 removes 30 records (4.34%), preserves all exact
and >=90% providers, and loses 0.027% relative mean coverage. The nine panel
single-cover rescues are enough to restore Cycle931's two lost providers while
retaining most of the likelihood compaction.

MinTx still emits 2.07 times as many records as Trinity. The group count is only
1.09 times Trinity, leaving roughly 341 excess records inside retained groups.

## Independent holdout

| Cycle | variant | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 932 | **production default** | **157** | **43** | **0.055000** | **0.110000** | **0.235163** | **66** | **0.420382** | **82** | **0.998485** | **0.808374** |
| 932 | gap 50 | 161 | 43 | 0.055000 | 0.110000 | 0.235163 | 68 | 0.422360 | 84 | 0.998485 | 0.808374 |
| 929 | previous production default | 165 | 43 | 0.055000 | 0.110000 | 0.235163 | 74 | 0.448485 | 90 | 0.998485 | 0.808536 |

One holdout record is rescued. Exact, >=90%, and mean coverage are unchanged;
k-mer recall changes by -0.000161 absolute while artifacts improve.

## Gene and isoform calls

| Cycle | scope / variant | output groups | truth gene recall | truth transcript recall | group purity | truth-gene split rate | transcript overcall rate | multi-isoform complete recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 932 | panel production default | 274 | 1.000000 | 0.953333 | 1.000000 | 0.116667 | 0.706294 | 0.444444 |
| 929 | panel previous default | 274 | 1.000000 | 0.953333 | 1.000000 | 0.116667 | 0.723776 | 0.444444 |
| 932 | holdout production default | 43 | 0.850000 | 0.260000 | 0.976744 | 0.650000 | 0.615385 | 0.000000 |
| 929 | holdout previous default | 43 | 0.850000 | 0.260000 | 0.976744 | 0.650000 | 0.615385 | 0.000000 |

The rescued seed2 provider restores the called transcript and complete
multi-isoform gene lost in Cycle931. Panel overcall improves without changing
gene recall, transcript recall, purity, or split rate.

## Direct external-tool context

The Arabidopsis and yeast seed1 truth sequences and reads are identical to the
locked Cycle768 all-tool comparison. Cycle932 MinTx was evaluated on its new
default output; the other tool assemblies are the locked runs, with gene groups
parsed again in Cycle932. This is a direct 100-transcript comparison, separate
from the six-seed table above.

| Cycle | tool | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 932 | MinTx default | 217 | 87 | 2.49 | 0.070000 | 0.600000 | 0.816292 | 41 | 0.188940 | 46 | 0.999693 | 0.864467 |
| 768 | Trinity 2.15.2 | 111 | 88 | 1.26 | 0.040000 | 0.570000 | 0.655744 | 34 | 0.306306 | 37 | 0.997426 | 0.917397 |
| 768 | rnaSPAdes | 93 | 93 | 1.00 | 0.020000 | 0.530000 | 0.579178 | 29 | 0.311828 | 30 | 0.995749 | 0.933730 |
| 768 | RNA-Bloom | 97 | 6 | 16.17 | 0.030000 | 0.510000 | 0.662064 | 19 | 0.195876 | 21 | 0.997853 | 0.857934 |

MinTx leads this scope in exact, >=90%, mean coverage, and k-mer precision, but
still emits about twice as many records. RNA-Bloom's parser-defined six groups
reflect its output naming and should not be interpreted as six biological
genes.

## Resources and verification

Ten interleaved Arabidopsis seed1 runs compare the new default with the
Cycle929-equivalent greedy configuration in the same release binary.

| Cycle | mode | records | median seconds | median peak RSS bytes | deterministic SHA-256 |
| ---: | --- | ---: | ---: | ---: | --- |
| 932 | previous greedy configuration | 119 | 4.715 | 75,233,280 | `8f4d8469e21556a0f374725d87462bf27f7e08211ae7fc94373dd9cf949c8e04` |
| 932 | **new production default** | **114** | **4.780** | **75,018,240** | `48fe3fbbb50430279c31a8a0e628c2f5a4600d386e86dfd87cbb6e76009f537b` |

The timing difference is within run noise and peak RSS is unchanged. All ten
outputs in each mode are byte-identical.

Verification completed:

- all 393 Rust tests pass;
- all three positional/single-cover probe tests pass;
- release Thin-LTO build succeeds;
- all six panel and four holdout default FASTAs match the explicit selected
  configuration byte-for-byte;
- the release help reports `likelihood`, 200, 992, 3, and 75 as defaults;
- every summary has the expected rectangular 187-column schema;
- all panel, holdout, artifact, k-mer, gene/isoform, and external-context
  evaluations were rerun; and
- `cargo fmt --check` and `git diff --check` pass.

## Remaining boundary

Cycle932 converts Cycle931's lossy 660-record point into a full-preserving
661-record default, so the recent plateau was not absolute. The next boundary
is harder: in the no-cluster 640-record region, the missing seed2 truth provider
is 100% single-covered by one retained false path. Neither class incidence,
k-mer content, nor local positional continuity can separate them.

Cycle933 should compare candidate source-path order and terminal choices before
final expansion. The useful features are ordered source-member transitions,
pair support specifically across transitions that differ between alternatives,
and a path-simplicity prior when short reads leave distant variants unphased.
Further global threshold tightening is unlikely to close the remaining
341-record gap without representative-identity losses.
