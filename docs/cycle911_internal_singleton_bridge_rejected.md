# Cycle911: internal singleton bridge rejected

Cycle909 still trails Trinity by three exact full transcripts and five
90%-covered transcripts on the six-dataset panel. This cycle tests whether
count-one read-graph gaps inside otherwise solid component-spanning paths are
the missing candidate-generation mechanism.

## Global count-one graph

Lowering `--component-spanning-min-count` from two to one is not viable even
on Arabidopsis seed1. Candidate generation expands from 749 records and
0.97 Mb to 14,940 records and 92.4 Mb, exceeds 1.1 GB RSS, and takes more
than two minutes. Candidate-level exact full recall falls from 0.10 to 0.06,
90% recall falls from 0.60 to 0.56, and chimeric rate rises from 0.555 to
0.983. The global relaxation is rejected.

## Bounded prototype

The bounded prototype permits at most one unique count-one bridge only when a
solid beam state has no solid successor. It must rejoin a count-two node or a
known target within the existing edge limit. Normal count-two candidates keep
their original identities and selection path.

This creates 771 Arabidopsis seed1 candidates instead of 749. One candidate
raises `AT4G25880.3` to 92.5% single-record coverage, but its four internal
branch combinations have nearly indistinguishable read evidence. The useful
combination ranks last among the four by both total proper-mate support and
fractionally weighted proper-mate support:

| candidate | length | proper-mate support | fractional support | read k-mers with count 1 |
| --- | ---: | ---: | ---: | ---: |
| 274 | 2,730 | 304 | 8,182,500 | 2 |
| 273 | 2,747 | 297 | 7,849,167 | 2 |
| 276 | 2,712 | 296 | 7,801,548 | 2 |
| 275, useful | 2,729 | 289 | 7,468,215 | 2 |

Neither total pairs, inverse-multimapping weighted pairs, nor read-k-mer
support identifies the useful path. Selecting only the leader misses it;
retaining a bounded ambiguity bundle recovers it at the cost of extra records.

## Six-dataset trial

The ambiguity-bundle trial retains up to three terminal signatures and four
near-tied paths per signature, while honoring the existing ten-path group cap.
All rows aggregate Arabidopsis and yeast seeds 1 to 3, with 300 truth
transcripts.

| Cycle | variant | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 911 | ambiguity-bundle trial | 1,998 | 0.026667 | 0.556667 | 0.817763 | 280 | 0.140140 | 288 | 0.998756 | 0.863934 |
| 909 | retained production | 1,922 | 0.026667 | 0.543333 | 0.809628 | 240 | 0.124870 | 248 | 0.999263 | 0.859626 |
| 909 | Trinity | 320 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

The trial gains four 90%-covered transcripts across four datasets and reaches
167/300, one below Trinity's 168/300. Exact full recovery remains 8/300 versus
Trinity's 11/300. The gain costs 76 records, 40 chimeric records, and 40
uncontained records.

## Human and mouse holdout

The same fixed rule is evaluated without tuning on GENCODE human and mouse
seeds 2 and 3.

| Cycle | variant | truth | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 911 | ambiguity-bundle trial | 200 | 415 | 0.055 | 0.110 | 0.251449 | 176 | 0.424096 | 205 |
| 909 | retained production | 200 | 335 | 0.055 | 0.110 | 0.245459 | 109 | 0.325373 | 136 |

No holdout gains an exact or 90%-covered transcript. The trial adds 80 records,
67 chimeric records, and 69 uncontained records. Its small mean-coverage gain
does not justify that error increase.

## Decision

Reject the internal singleton bridge and ambiguity-bundle implementation.
`src/stitch.rs` is restored byte-for-byte to Cycle909, so the retained MinTx
performance remains the Cycle909 row. The experiment shows that the remaining
short-panel gap can be exposed by enumerating low-count bubbles, but current
short reads do not phase the useful combination. The next cycle should target
exact/full recovery with locally phased junction evidence or source-path
completion, rather than emitting unphased combinations.
