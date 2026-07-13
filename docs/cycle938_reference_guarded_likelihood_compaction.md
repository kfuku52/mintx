# Cycle938: reference-guarded likelihood compaction

## Objective and result

Cycle938 increases the gene-local likelihood penalty to remove more ambiguous
final paths, while using the Cycle937 low-penalty output as a truth-free
sequence-preservation reference. The unguarded high-penalty probe reduced the
six-panel output from 602 to 540 records, but lost three >=90% single-record
transcripts. The selected reference guard restores every low-penalty final
record that is not continuously represented by one selected same-gene record.

The new default emits 581 records over the six Arabidopsis and yeast datasets,
21 fewer than Cycle937. All 300 single-record and k-mer transcript coverages
are exactly unchanged. Exact and >=90% recall, mean best one-record coverage,
chimeric count, uncontained count, k-mer precision, and k-mer recall are all
preserved. The human/mouse holdout also preserves all 200 transcript
coverages and all aggregate metrics.

## Pareto probes

The existing selector's minimum single-cover threshold was already at its
strict boundary. Lowering it below 1000 removed more records but lost an A1
>=90% transcript. Raising only the likelihood penalty exposed the useful
tradeoff below.

| Cycle | six-panel probe | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 937 | low-penalty reference | 602 | 0.036667 | 0.556667 | 0.787108 | 107 | 117 | 0.999314 | 0.859604 |
| 938 | penalty 500, unguarded | 584 | 0.036667 | 0.553333 | 0.781535 | 104 | 114 | 0.999314 | 0.859604 |
| 938 | penalty 5000, unguarded | 540 | 0.036667 | 0.546667 | 0.774685 | 97 | 107 | 0.999314 | 0.859601 |
| 938 | **penalty 5000 plus final reference guard** | **581** | **0.036667** | **0.556667** | **0.787108** | **107** | **117** | **0.999314** | **0.859604** |

Penalties 5000, 10000, 20000, and 100000 all converge to the same 581
canonical final sequences after reference protection. The weakest converged
penalty, 5000, is therefore selected.

Length-cluster probes could restore individual lost paths but exchanged one
Arabidopsis partial for another. Candidate-level continuous guards also
over-rescued paths that Cycle937 never emitted. Those variants were rejected.

## Selected rule

Paired-fragment classes are scored once. The final path stage then evaluates
two selectors over the same evidence:

1. the production candidate uses likelihood penalty 5000;
2. the preservation reference uses likelihood penalty 100;
3. cross-gene singleton and ordered source-path compaction run independently
   on both outputs;
4. a reference final record is rescued unless one selected same-gene record
   continuously contains it in either orientation with at most 50 added
   bases; and
5. a selected-only record is removed when an emitted reference-backed record
   continuously contains it.

The last step removes selector substitutions that become redundant after a
reference record is restored. It removed five records in the six-panel run.
Because every reference final sequence remains emitted or continuously
contained in an emitted sequence, the guard preserves the complete Cycle937
sequence evidence without using truth annotations.

The Cycle938 defaults are:

```text
--component-spanning-final-fragment-pattern-likelihood-penalty-milli 5000
--component-spanning-final-fragment-pattern-continuous-cover-reference-penalty-milli 100
--component-spanning-final-fragment-pattern-continuous-cover-max-added-bases 50
```

Setting the likelihood penalty to `100` and the maximum added bases to `0`
reproduces Cycle937 byte-for-byte.

## Six-panel comparison

The panel contains 300 Arabidopsis and yeast truth transcripts over six
seeds. `exact full 1-record` allows assembly overhang but requires one
continuous record to contain the complete truth transcript.

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 938 | **MinTx reference-guarded default** | **581** | **273** | **2.13** | **0.036667** | **0.556667** | **0.787108** | **107** | **0.184165** | **117** | **0.999314** | **0.859604** |
| 937 | MinTx guarded-subset default | 602 | 273 | 2.21 | 0.036667 | 0.556667 | 0.787108 | 107 | 0.177741 | 117 | 0.999314 | 0.859604 |
| 923 | Trinity 2.15.2 reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | not measured | 0.995871 | 0.924182 |

Cycle938 removes 3.49% of Cycle937 records and closes the Trinity gap from
282 to 261 records. The chimeric rate increases only because its denominator
shrinks; the absolute chimeric and uncontained counts remain unchanged. Gene
groups remain 22 above Trinity, so the residual gap is still dominated by
within-group alternatives rather than gene-group creation.

## Per-dataset results

| Cycle | dataset | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 938 | Arabidopsis seed1 | 102 | 36 | 0.120000 | 0.600000 | 0.796342 | 29 | 0.284314 | 34 | 0.999934 | 0.860903 |
| 938 | Arabidopsis seed2 | 99 | 41 | 0.020000 | 0.540000 | 0.738672 | 26 | 0.262626 | 27 | 0.999754 | 0.840492 |
| 938 | Arabidopsis seed3 | 95 | 37 | 0.060000 | 0.520000 | 0.749370 | 24 | 0.252632 | 28 | 0.999446 | 0.849587 |
| 938 | yeast seed1 | 84 | 50 | 0.020000 | 0.600000 | 0.836241 | 6 | 0.071429 | 6 | 0.999452 | 0.868072 |
| 938 | yeast seed2 | 95 | 55 | 0.000000 | 0.520000 | 0.773194 | 13 | 0.136842 | 13 | 0.997300 | 0.858340 |
| 938 | yeast seed3 | 106 | 54 | 0.000000 | 0.560000 | 0.828831 | 9 | 0.084906 | 9 | 0.999978 | 0.880547 |

## Human and mouse validation

The diagnostic holdout contains 200 GENCODE human and mouse transcripts over
four seeds. No parameter was adjusted for this validation.

| Cycle | variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 938 | **reference-guarded default** | **146** | **43** | **3.40** | **0.055000** | **0.110000** | **0.235163** | **59** | **0.404110** | **74** | **0.998481** | **0.806610** |
| 937 | guarded-subset default | 146 | 43 | 3.40 | 0.055000 | 0.110000 | 0.235163 | 59 | 0.404110 | 74 | 0.998481 | 0.806610 |

All 200 per-transcript single-record and k-mer coverage values are exactly
unchanged. The guard is conservative on this holdout: high-penalty removals
without a <=50-base continuous substitute are restored.

## Gene and isoform calls

| Cycle | scope | output groups | truth gene recall | truth transcript recall | group purity | truth-gene split rate | transcript overcall rate | multi-isoform complete recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 938 | six-panel default | 273 | 1.000000 | 0.953333 | 1.000000 | 0.112500 | 0.615385 | 0.444444 |
| 937 | six-panel default | 273 | 1.000000 | 0.953333 | 1.000000 | 0.112500 | 0.667832 | 0.444444 |
| 938 | human/mouse default | 43 | 0.850000 | 0.255000 | 0.976744 | 0.650000 | 0.588235 | 0.000000 |
| 937 | human/mouse default | 43 | 0.850000 | 0.255000 | 0.976744 | 0.650000 | 0.588235 | 0.000000 |

Cycle938 lowers panel transcript overcall while preserving gene recall,
transcript recall, purity, split rate, and multi-isoform complete-call recall.

## Direct all-tool context

Arabidopsis seed1 and yeast seed1 use the same truth and read sequences as the
locked Cycle768 comparison. Cycle938 MinTx was freshly evaluated; the three
external assemblies are sequence-verified locked runs.

| Cycle | tool | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 938 | **MinTx reference-guarded default** | **186** | **86** | **2.16** | **0.070000** | **0.600000** | **0.816292** | **35** | **0.188172** | **40** | **0.999693** | **0.864488** |
| 768 | Trinity 2.15.2 | 111 | 88 | 1.26 | 0.040000 | 0.570000 | 0.655744 | 34 | 0.306306 | 37 | 0.997426 | 0.917397 |
| 768 | rnaSPAdes | 93 | 93 | 1.00 | 0.020000 | 0.530000 | 0.579178 | 29 | 0.311828 | 30 | 0.995749 | 0.933730 |
| 768 | RNA-Bloom | 97 | 6 | 16.17 | 0.030000 | 0.510000 | 0.662064 | 19 | 0.195876 | 21 | 0.997853 | 0.857934 |

MinTx retains the best exact, >=90%, mean-coverage, chimeric-rate, and k-mer
precision values in this direct scope. It now emits 1.68 times Trinity's
records, down from 1.77 times in Cycle937. RNA-Bloom's six parsed groups remain
an ID-parser limitation rather than six biological gene calls.

## Resources and verification

Ten interleaved Arabidopsis seed1 runs compare explicit Cycle937 behavior and
the option-free Cycle938 default in the same release binary. Run order was
alternated between modes.

| Cycle | mode | records | median seconds | median peak RSS bytes | deterministic SHA-256 |
| ---: | --- | ---: | ---: | ---: | --- |
| 937 | explicit low-penalty behavior | 103 | 5.075 | 76,791,808 | `15e7ce9839c1d8b550ae443f78bdbfa07bd8585cc07dc688ba0690dd0301f863` |
| 938 | **reference-guarded default** | **102** | **5.095** | **72,996,864** | `5ab1ba05ed37adc3322acdb97ed968b26d3f6cb929f5565c9356d7138c9595d0` |

The selected rule costs 0.4% median wall time and uses 4.9% less median peak
RSS on this input. All ten outputs in each mode are byte-identical.

Verification completed:

- all 402 Rust tests pass, including final-record continuous-cover and
  same-gene guards;
- all six gene-joint-selector Python tests pass;
- release Thin-LTO build succeeds;
- all ten panel/validation summaries have 206 rectangular columns;
- six panel and four human/mouse continuous, artifact, k-mer, and gene/isoform
  evaluations were freshly run;
- all 500 reference-versus-Cycle938 transcript coverage comparisons are
  exactly unchanged;
- option-free output matches the selected candidate, while explicit penalty
  100 and continuous-cover zero reproduce Cycle937 byte-for-byte;
- ten interleaved resource runs per mode are deterministic; and
- `cargo fmt --check` and `git diff --check` pass.

## Remaining boundary

Cycle938 is a strict absolute-metric Pareto improvement over Cycle937, but it
still emits 261 more records than Trinity in the six-panel comparison. The
reference guard has extracted the safe gain available from a stronger count
penalty. Penalties above 5000 do not reduce the final sequence set because
additional removals are restored by the same reference proof.

The next substantial reduction therefore requires stronger evidence that a
reference path is not a distinct isoform, rather than another penalty sweep.
A gene-local transcript mixture model should combine paired-fragment
exclusivity, path abundance, terminal alternatives, and source-path families
so that fewer paths can explain the observed fragment classes without relying
on sequence containment alone.
