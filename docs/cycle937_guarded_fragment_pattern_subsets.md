# Cycle937: guarded fragment-pattern subset compaction

## Objective and result

Cycle937 tests whether pre-materialization candidates supported by a strict
subset of another candidate's paired-fragment equivalence classes can be
removed before terminal materialization and final gene-local selection.

The unrestricted prototype was not safe. It removed clean partial paths and
the inputs from which terminal-bubble full paths are generated. The selected
rule therefore compacts only gene-local candidates whose emitted sequence is
the candidate sequence itself. With this guard, the six-dataset default moves
from 606 to 602 records while exact and >=90% recall remain fixed. Mean best
single-record coverage increases, and both absolute chimeric and uncontained
counts decrease by one. The human/mouse holdout moves from 147 to 146 records
with all 200 transcript coverages unchanged.

## Failure diagnosis

Cycle936 groups exact paired-fragment incidence patterns. A broader subset
test initially appeared attractive because many contained paths were
supported by no paired-fragment class absent from a higher-ranked container.
The Pareto probes showed two distinct failure modes.

1. A selected candidate can be transformed after ranking. In Arabidopsis
   seed2, pre-materialization removal of the source for
   `MinTx_c0_g21_i19` prevented a terminal-bubble variant that exactly
   recovered `AT3G48330.2`.
2. A contained foreign-source path can be a cleaner cross-gene partial than
   its longer container. In Arabidopsis seed3, removing
   `MinTx_c0_g42_i5` lost 0.881166 single-record coverage for
   `AT2G43120.2`, even though a longer sequence container remained.

| Cycle | probe | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 937 | unrestricted native-source subset prototype | 573 | 272 | 2.11 | 0.033333 | 0.546667 | 0.776213 | 100 | 0.174520 | 109 | 0.999314 | 0.859638 |
| 937 | native sources <=1, before materialization guards | 598 | 272 | 2.20 | 0.033333 | 0.553333 | 0.780838 | 106 | 0.177258 | 115 | 0.999314 | 0.859604 |
| 937 | **guarded selected default** | **602** | **273** | **2.21** | **0.036667** | **0.556667** | **0.787108** | **107** | **0.177741** | **117** | **0.999314** | **0.859604** |
| 936 | exact-pattern default | 606 | 273 | 2.22 | 0.036667 | 0.556667 | 0.784127 | 108 | 0.178218 | 118 | 0.999314 | 0.859604 |

The unrestricted 573-record point is useful as an aggressive diagnostic, but
its 1 exact-full and 3 >=90% transcript losses are too large for the default.
The intermediate 598-record point also loses one exact-full and one >=90%
transcript. Neither failed prototype is promoted.

## Selected rule

Cycle937 runs after Cycle936 exact-pattern compaction and before terminal
materialization. A lower-ranked query is removed only when one already
retained candidate satisfies every condition below.

- the retained sequence continuously contains the query in either
  orientation;
- every paired-fragment equivalence class supporting the query also supports
  the container, and the query has at least one observed class;
- the container has no more path members or native source members than the
  query;
- the query has at most one native source member;
- the query has no source member assigned to another gene-like group; and
- the query does not produce a terminal-bubble variant, dominant terminal
  completion, or unsupported-prefix quartet.

The last two conditions make the proof boundary explicit: sequence
containment is used only when the candidate sequence is also the emitted
sequence and when a gene-local replacement is being made.

The production defaults are:

```text
--component-spanning-proper-mate-fragment-pattern-subset-compaction true
--component-spanning-proper-mate-fragment-pattern-subset-max-native-sources 1
```

Setting the boolean option to `false` reproduces Cycle936 output. Setting the
native-source limit to zero restricts the rule to read-graph-only paths.

## Six-panel comparison

The panel contains 300 Arabidopsis and yeast truth transcripts over six
seeds. `exact full 1-record` permits output overhang but requires one
continuous output record to contain the complete truth transcript.

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 937 | **MinTx guarded subset default** | **602** | **273** | **2.21** | **0.036667** | **0.556667** | **0.787108** | **107** | **0.177741** | **117** | **0.999314** | **0.859604** |
| 936 | MinTx exact-pattern default | 606 | 273 | 2.22 | 0.036667 | 0.556667 | 0.784127 | 108 | 0.178218 | 118 | 0.999314 | 0.859604 |
| 933 | MinTx aggressive protected-1 candidate | 576 | 273 | 2.11 | 0.036667 | 0.546667 | 0.774058 | 112 | 0.194444 | 122 | 0.999314 | 0.859455 |
| 923 | Trinity 2.15.2 reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | not measured | 0.995871 | 0.924182 |

Cycle937 filters 124 subset-dominated pre-materialization candidates across
the panel. Diversity refill and downstream generation replace most of them,
so the final reduction is four records. Arabidopsis seed3 gains 0.758621
coverage for `AT5G07360.3`, and yeast seed2 gains 0.135936 coverage for
`YLR466W_mRNA`. No transcript loses coverage.

The remaining gap to Trinity is 282 records. Output gene groups differ by
only 22, while records per group remain 2.21 versus 1.27. This again locates
the residual over-split primarily inside gene-like groups rather than in gene
group creation.

## Per-dataset results

| Cycle | dataset | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 937 | Arabidopsis seed1 | 103 | 36 | 0.120000 | 0.600000 | 0.796342 | 29 | 0.281553 | 34 | 0.999934 | 0.860903 |
| 937 | Arabidopsis seed2 | 100 | 41 | 0.020000 | 0.540000 | 0.738672 | 26 | 0.260000 | 27 | 0.999754 | 0.840492 |
| 937 | Arabidopsis seed3 | 96 | 37 | 0.060000 | 0.520000 | 0.749370 | 24 | 0.250000 | 28 | 0.999446 | 0.849587 |
| 937 | yeast seed1 | 93 | 50 | 0.020000 | 0.600000 | 0.836241 | 6 | 0.064516 | 6 | 0.999452 | 0.868072 |
| 937 | yeast seed2 | 102 | 55 | 0.000000 | 0.520000 | 0.773194 | 13 | 0.127451 | 13 | 0.997300 | 0.858340 |
| 937 | yeast seed3 | 108 | 54 | 0.000000 | 0.560000 | 0.828831 | 9 | 0.083333 | 9 | 0.999978 | 0.880547 |

## Human and mouse validation

The diagnostic holdout contains 200 GENCODE human and mouse transcripts over
four seeds. The selected rule was applied without adjustment.

| Cycle | variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 937 | **guarded subset default** | **146** | **43** | **3.40** | **0.055000** | **0.110000** | **0.235163** | **59** | **0.404110** | **74** | **0.998481** | **0.806610** |
| 936 | exact-pattern default | 147 | 43 | 3.42 | 0.055000 | 0.110000 | 0.235163 | 59 | 0.401361 | 74 | 0.998481 | 0.806610 |

Mouse seed3 loses one record. All 200 per-transcript single-record and k-mer
coverages are unchanged. The chimeric rate rises only because its denominator
is one record smaller; the absolute chimeric count remains 59.

## Gene and isoform calls

| Cycle | scope | output groups | truth gene recall | truth transcript recall | group purity | truth-gene split rate | transcript overcall rate | multi-isoform complete recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 937 | six-panel default | 273 | 1.000000 | 0.953333 | 1.000000 | 0.112500 | 0.667832 | 0.444444 |
| 936 | six-panel default | 273 | 1.000000 | 0.953333 | 1.000000 | 0.112500 | 0.674825 | 0.444444 |
| 937 | human/mouse default | 43 | 0.850000 | 0.255000 | 0.976744 | 0.650000 | 0.588235 | 0.000000 |
| 936 | human/mouse default | 43 | 0.850000 | 0.255000 | 0.976744 | 0.650000 | 0.588235 | 0.000000 |

The panel transcript overcall rate improves while all gene recall, transcript
recall, purity, splitting, and multi-isoform complete-call metrics remain
fixed. Holdout gene/isoform metrics are unchanged.

## Direct all-tool context

Arabidopsis seed1 and yeast seed1 use the same truth and read sequences as the
locked Cycle768 comparison. Cycle937 MinTx was freshly evaluated; external
assemblies are the sequence-verified locked runs.

| Cycle | tool | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 937 | **MinTx guarded subset default** | **196** | **86** | **2.28** | **0.070000** | **0.600000** | **0.816292** | **35** | **0.178571** | **40** | **0.999693** | **0.864488** |
| 768 | Trinity 2.15.2 | 111 | 88 | 1.26 | 0.040000 | 0.570000 | 0.655744 | 34 | 0.306306 | 37 | 0.997426 | 0.917397 |
| 768 | rnaSPAdes | 93 | 93 | 1.00 | 0.020000 | 0.530000 | 0.579178 | 29 | 0.311828 | 30 | 0.995749 | 0.933730 |
| 768 | RNA-Bloom | 97 | 6 | 16.17 | 0.030000 | 0.510000 | 0.662064 | 19 | 0.195876 | 21 | 0.997853 | 0.857934 |

MinTx remains best in this direct scope for exact, >=90%, mean coverage,
chimeric rate, and k-mer precision, but emits 1.77 times Trinity's records.
RNA-Bloom's six groups remain a parser limitation rather than six biological
gene calls.

## Resources and verification

Ten interleaved Arabidopsis seed1 runs compare explicit Cycle936 behavior and
the new option-free Cycle937 default in the same release binary.

| Cycle | mode | records | median seconds | median peak RSS bytes | deterministic SHA-256 |
| ---: | --- | ---: | ---: | ---: | --- |
| 936 | subset compaction disabled | 104 | 4.850 | 75,110,400 | `325b1a163ecf6386f4dbff163b47f6262c00fbedad03a9fc33e5b35f1cf8de6a` |
| 937 | **guarded subset default** | **103** | **4.875** | **73,086,976** | `15e7ce9839c1d8b550ae443f78bdbfa07bd8585cc07dc688ba0690dd0301f863` |

The selected pass costs 0.5% median wall time and uses 2.7% less median peak
RSS on this input. All ten outputs in each mode are byte-identical.

Verification completed:

- all 401 Rust tests pass, including sequence containment, paired-fragment
  subset, nonidentity-materialization, and foreign-source guards;
- all six gene-joint-selector Python tests pass;
- release Thin-LTO build succeeds;
- all ten panel/validation summaries have 201 rectangular columns;
- six panel and four human/mouse continuous, artifact, k-mer, and gene/isoform
  evaluations were freshly run;
- option-free output matches the selected candidate, while explicit disable
  matches Cycle936 byte-for-byte;
- ten interleaved resource runs per mode are deterministic; and
- `cargo fmt --check` and `git diff --check` pass.

## Remaining boundary

Cycle937 is a strict Pareto improvement, but it removes only four of the 282
records separating MinTx from Trinity on the six-panel comparison. Candidate
subset pruning is now bounded by downstream diversity refill: removing 124
pre-materialization candidates changes only four final records.

The next useful target is therefore the refill objective itself. A gene-local
joint selector should penalize output count while preserving observed
paired-fragment classes, terminal alternatives, and source-path families. A
small threshold change to the current local containment rules is unlikely to
produce a large additional reduction without repeating the recall losses
demonstrated by the 573- and 598-record Cycle937 probes.
