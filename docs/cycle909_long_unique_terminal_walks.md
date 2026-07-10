# Cycle909: longer unique terminal walks

Cycle908 showed that the selected output still trailed Trinity by four exact
full transcripts and eight 90%-covered transcripts on the six-dataset panel.
Cycle909 separates candidate generation from proper-mate selection, rejects a
record-heavy selector expansion, and extends only topology-unambiguous graph
terminals far enough to recover longer degraded boundaries.

## Diagnosis

The Cycle908 final outputs recover 160 of 300 truth transcripts at 90%. The
union of the final and diagnostic candidate FASTAs reaches 165. Five
recoverable candidates are therefore lost by the ten-path proper-mate quota,
while the remaining three-transcript gap to Trinity is already a generation
deficit.

Increasing the proper-mate quota demonstrates the selector upper bound but is
not an acceptable production fix:

| Cycle | dataset | paths/group | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 909 | Arabidopsis seed2 | 10 | 322 | 0.000 | 0.520 | 0.768236 | 0.158 |
| 909 | Arabidopsis seed2 | 20 | 428 | 0.000 | 0.560 | 0.803814 | 0.217 |
| 909 | Arabidopsis seed2 | 40 | 530 | 0.000 | 0.560 | 0.841426 | 0.262 |
| 909 | Arabidopsis seed3 | 10 | 333 | 0.040 | 0.460 | 0.750309 | 0.159 |
| 909 | Arabidopsis seed3 | 20 | 430 | 0.040 | 0.500 | 0.807835 | 0.184 |
| 909 | Arabidopsis seed3 | 40 | 514 | 0.040 | 0.520 | 0.844293 | 0.208 |

A fixed ten-record prototype that reserves five path signatures and fills the
remaining quota by within-signature k-mer novelty recovers all three seed3
selector opportunities. It also loses four 90%-covered seed1 transcripts and
reduces six-dataset 90% recall from 0.533 to 0.530. This selector is rejected;
path diversity cannot replace support-ranked candidates wholesale.

The generation audit instead finds many high partials with 128 to 655 missing
terminal bases. The Cycle908 terminal walk is still bounded to 400 added bases
per side even after graph uniqueness is established.

## Implementation

`--component-spanning-singleton-terminal-max-bases` now defaults to 1,600
instead of 400. The walk itself remains explicit. Normal assembly and stitch
output are unchanged unless
`--component-spanning-singleton-terminal-walk` is enabled.

The longer bound does not relax graph safety. Each extension still:

- follows one solid predecessor or successor;
- permits only one unambiguous singleton bridge of at most 80 edges;
- stops at a branch, ambiguity, cycle, or graph dead end; and
- is selected only through the existing ordered proper-mate path selector.

Thus the change extends a previously accepted unique path; it does not choose
among ambiguous branches.

## Base-cap sweep

All rows aggregate Arabidopsis and yeast seeds 1 to 3, with 300 truth
transcripts total. The 2,400-base row is byte- and metric-identical to 1,600,
which establishes the plateau.

| Cycle | max bases/side | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | k-mer precision | k-mer recall |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 909 | 400 | 2,021 | 0.023333 | 0.533333 | 0.800651 | 242 | 0.119743 | 0.999259 | 0.855933 |
| 909 | 800 | 1,956 | 0.026667 | 0.533333 | 0.805199 | 242 | 0.123722 | 0.999262 | 0.859424 |
| 909 | 1,200 | 1,928 | 0.026667 | 0.543333 | 0.809513 | 240 | 0.124481 | 0.999263 | 0.859560 |
| 909 | 1,600 | 1,922 | 0.026667 | 0.543333 | 0.809628 | 240 | 0.124870 | 0.999263 | 0.859626 |
| 909 | 2,400 | 1,922 | 0.026667 | 0.543333 | 0.809628 | 240 | 0.124870 | 0.999263 | 0.859626 |

The rate denominator shrinks because 99 redundant records disappear. The
absolute chimeric count decreases from 242 to 240, although chimeric rate rises
from 0.120 to 0.125.

## Per-dataset comparison

| Cycle | species | seed | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | k-mer precision |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 908 | Arabidopsis | 1 | 314 | 0.080 | 0.600 | 0.799616 | 0.156 | 1.000000 |
| 909 | Arabidopsis | 1 | 310 | 0.100 | 0.600 | 0.808816 | 0.158 | 1.000000 |
| 908 | Arabidopsis | 2 | 322 | 0.000 | 0.520 | 0.768236 | 0.158 | 0.999753 |
| 909 | Arabidopsis | 2 | 313 | 0.000 | 0.520 | 0.771577 | 0.166 | 0.999754 |
| 908 | Arabidopsis | 3 | 333 | 0.040 | 0.460 | 0.750309 | 0.159 | 0.999071 |
| 909 | Arabidopsis | 3 | 311 | 0.040 | 0.500 | 0.784709 | 0.167 | 0.999071 |
| 908 | yeast | 1 | 337 | 0.020 | 0.600 | 0.837879 | 0.074 | 0.999451 |
| 909 | yeast | 1 | 309 | 0.020 | 0.600 | 0.842296 | 0.081 | 0.999452 |
| 908 | yeast | 2 | 364 | 0.000 | 0.520 | 0.823835 | 0.102 | 0.997295 |
| 909 | yeast | 2 | 346 | 0.000 | 0.520 | 0.824235 | 0.101 | 0.997300 |
| 908 | yeast | 3 | 351 | 0.000 | 0.500 | 0.824031 | 0.077 | 0.999978 |
| 909 | yeast | 3 | 333 | 0.000 | 0.520 | 0.826132 | 0.081 | 0.999978 |

Exact and 90% counts never decrease at the dataset level, and mean best
coverage improves on all six members. At transcript level there is one seed1
churn: `AT4G03450.2` moves from 0.047 coverage to exact full, while
`AT4G25880.3` falls below 90%. The seed1 90% count is therefore unchanged.
New 90% recoveries also include both `AT4G25880` isoforms in Arabidopsis seed3
and `YPL208W_mRNA` in yeast seed3.

## Trinity comparison

| Cycle | tool | datasets | truth | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 909 | Trinity | 6 | 300 | 320 | 0.036667 | 0.560000 | 0.624426 | 0.343750 | 0.995871 | 0.924182 |
| 909 | MinTx Cycle909 | 6 | 300 | 1,922 | 0.026667 | 0.543333 | 0.809628 | 0.124870 | 0.999263 | 0.859626 |
| 908 | MinTx Cycle908 | 6 | 300 | 2,021 | 0.023333 | 0.533333 | 0.800651 | 0.119743 | 0.999259 | 0.855933 |

Cycle909 narrows the gap to three exact full transcripts and five
90%-covered transcripts. It remains far ahead of Trinity in mean one-record
coverage, chimeric rate, and k-mer precision, but does not yet meet the stated
Trinity-parity target for exact and 90% recovery.

## Verification

- All 359 Rust tests pass.
- Five simulator evaluator tests and three continuous-full evaluator tests
  pass.
- Three release runs emit byte-identical FASTAs.
- The no-override release output is byte-identical to the explicit 1,600-base
  sweep, with SHA-256
  `41eebd6b1161140cbcc6fa1b97918c21b53c9aff020b390c12dc652f2a35ad98`.
- The three-run degraded Arabidopsis seed1 median is 4.24 seconds and
  73,723,904 bytes peak RSS.
- Summary header and value rows both contain 117 fields.
- `cargo fmt --check` and `git diff --check` pass.

## Decision

Cycle909 promotes the 1,600-base bound for the explicit singleton terminal
walk. The next cycle should retain both the 400-base and 1,600-base terminal
variants before proper-mate selection. This multiscale candidate set should
preserve the one seed1 90% record displaced by the long walk while retaining
the new exact and seed3 gains. Branch-relaxed generation remains deferred
until that safer no-ambiguity combination is exhausted.
