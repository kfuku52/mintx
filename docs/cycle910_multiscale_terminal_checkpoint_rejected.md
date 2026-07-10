# Cycle910: rejected multiscale terminal checkpoints

Cycle909's 1,600-base unique terminal walk gains one exact full transcript and
three 90%-covered transcripts on the six-dataset panel, but displaces one
Arabidopsis seed1 90% record that was present with the earlier 400-base bound.
Cycle910 tests whether retaining both terminal scales can preserve both sets.

## Prototype

The prototype clones each component-spanning candidate before terminal
extension. One copy is extended to the Cycle909 1,600-base limit and the other
to a 400-base checkpoint. Both copies retain the same branch, ambiguity,
cycle, singleton-edge, and proper-mate guards.

Putting both copies into the same ten-path proper-mate quota fails immediately:
checkpoint records displace the long candidates and reduce six-dataset 90%
recovery from 163 to 162 transcripts. A second prototype therefore fixes the
long-candidate selection first and adds checkpoint records through a separate
quota.

The supplementary checkpoint quota is reduced from ten to four records per
gene. Checkpoints must also have at least 97% of the best checkpoint proper-pair
support in that gene. The 97% boundary is the most compact tested point that
retains the displaced seed1 record; 98% excludes it.

## Development panel

All rows aggregate Arabidopsis and yeast seeds 1 to 3, with 300 truth
transcripts total.

| Cycle | mode | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 909 | long 1,600 only | 1,922 | 0.026667 | 0.543333 | 0.809628 | 0.124870 | 248 | 0.999263 | 0.859626 |
| 910 | shared ten-path quota | 2,035 | 0.026667 | 0.540000 | 0.807776 | 0.118428 | 249 | 0.999263 | 0.859626 |
| 910 | separate checkpoint quota 10 | 2,214 | 0.026667 | 0.546667 | 0.813850 | 0.126016 | 287 | 0.999263 | 0.859676 |
| 910 | quota 4, relative support 97% | 2,051 | 0.026667 | 0.546667 | 0.813850 | 0.123842 | 262 | 0.999263 | 0.859676 |
| 909 | Trinity | 320 | 0.036667 | 0.560000 | 0.624426 | 0.343750 | 120 | 0.995871 | 0.924182 |

The guarded supplemental design recovers one additional 90% transcript and
raises mean coverage, but exact full recall is unchanged. It adds 129 records
and 14 uncontained records relative to Cycle909. It still trails Trinity by
three exact full and four 90%-covered transcripts.

| Cycle | species | seed | records | exact count | >=90% count | mean best 1-record coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 909 | Arabidopsis | 1 | 310 | 5 | 30 | 0.808816 | 0.1581 | 54 |
| 910 | Arabidopsis | 1 | 330 | 5 | 31 | 0.828796 | 0.1515 | 55 |
| 909 | Arabidopsis | 2 | 313 | 0 | 26 | 0.771577 | 0.1661 | 52 |
| 910 | Arabidopsis | 2 | 336 | 0 | 26 | 0.771577 | 0.1577 | 53 |
| 909 | Arabidopsis | 3 | 311 | 2 | 25 | 0.784709 | 0.1672 | 55 |
| 910 | Arabidopsis | 3 | 333 | 2 | 25 | 0.786752 | 0.1622 | 57 |
| 909 | yeast | 1 | 309 | 1 | 30 | 0.842296 | 0.0809 | 25 |
| 910 | yeast | 1 | 333 | 1 | 30 | 0.842296 | 0.0841 | 28 |
| 909 | yeast | 2 | 346 | 0 | 26 | 0.824235 | 0.1012 | 35 |
| 910 | yeast | 2 | 365 | 0 | 26 | 0.827547 | 0.1041 | 38 |
| 909 | yeast | 3 | 333 | 0 | 26 | 0.826132 | 0.0811 | 27 |
| 910 | yeast | 3 | 354 | 0 | 26 | 0.826132 | 0.0876 | 31 |

The only 90% count gain is the already observed Arabidopsis seed1 checkpoint
record. This concentration requires a species holdout before promotion.

## Human and mouse holdout

The holdout uses previously unused degraded GENCODE human and mouse seeds 2
and 3, with 50 truth transcripts and 10,000 read pairs per dataset. Each mode
uses the same newly generated ordinary m4 source. `cap400` isolates the
Cycle908 terminal bound, `long1600` is committed Cycle909, and `checkpoint` is
the proposed Cycle910 quota-4, 97%-support design.

| Cycle | dataset | mode | records | exact count | >=90% count | mean best 1-record coverage | chimeric records | uncontained |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 910 | human seed2 | cap400 | 46 | 4 | 6 | 0.369563 | 3 | 14 |
| 910 | human seed2 | long1600 | 43 | 4 | 6 | 0.369563 | 3 | 14 |
| 910 | human seed2 | checkpoint | 50 | 4 | 6 | 0.369563 | 7 | 18 |
| 910 | human seed3 | cap400 | 36 | 5 | 7 | 0.193786 | 2 | 12 |
| 910 | human seed3 | long1600 | 29 | 5 | 7 | 0.193786 | 2 | 12 |
| 910 | human seed3 | checkpoint | 34 | 5 | 7 | 0.193786 | 4 | 14 |
| 910 | mouse seed2 | cap400 | 135 | 1 | 4 | 0.204926 | 41 | 45 |
| 910 | mouse seed2 | long1600 | 126 | 1 | 4 | 0.205515 | 41 | 45 |
| 910 | mouse seed2 | checkpoint | 136 | 1 | 4 | 0.210690 | 43 | 47 |
| 910 | mouse seed3 | cap400 | 138 | 1 | 5 | 0.208188 | 66 | 68 |
| 910 | mouse seed3 | long1600 | 137 | 1 | 5 | 0.212973 | 63 | 65 |
| 910 | mouse seed3 | checkpoint | 151 | 1 | 5 | 0.225191 | 69 | 71 |

| Cycle | holdout mode | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 910 | cap400 | 355 | 0.055 | 0.110 | 0.244116 | 112 | 0.315493 | 139 | 0.998813 |
| 909 | long1600 | 335 | 0.055 | 0.110 | 0.245459 | 109 | 0.325373 | 136 | 0.998817 |
| 910 | checkpoint | 371 | 0.055 | 0.110 | 0.249808 | 123 | 0.331536 | 150 | 0.998817 |

The committed long walk generalizes: relative to cap400 it improves mean
coverage and k-mer precision while reducing records, absolute chimeric count,
and uncontained records. The checkpoint supplement adds no exact or 90%
holdout recovery. Relative to long1600 it adds 36 records, 14 chimeric records,
and 14 uncontained records. Its mean-coverage gain is therefore not enough to
justify promotion.

## Verification

- The multiscale implementation was tested in release mode on six development
  datasets and four independent species/seed holdouts.
- All 359 Rust tests and eight relevant Python evaluator tests pass after the
  rejected implementation is removed.
- `src/stitch.rs` is byte-identical to committed Cycle909 after removal.
- The release binary was rebuilt from the restored Cycle909 source.
- `cargo fmt --check` and `git diff --check` pass.

## Decision

Cycle910 rejects multiscale checkpoint retention. No production code or
default changes remain from the prototype; Cycle909 is still the active
implementation. The next cycle should target candidate generation that raises
exact and 90% recall on multiple species, rather than adding shorter variants
that recover one development transcript while increasing holdout noise.
