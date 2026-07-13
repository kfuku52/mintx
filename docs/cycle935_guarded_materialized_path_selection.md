# Cycle935: guarded gene-local materialized-path selection

Cycle934 made proper-mate path selection adaptive, but generated exact-overlap
and read-thread paths were still fixed before the final likelihood selector.
Cycle935 lets that selector remove a generated path only when one retained path
individually explains both its paired-fragment evidence and its complete
canonical k-mer set. It is a strict Pareto improvement and is the new default.

## Diagnosis and failed candidates

The six-panel Cycle934 output contained 424 proper-mate records and 215 fixed
generated or native records. Further tuning of proper-path protection could
therefore reach only a shrinking part of the remaining within-gene excess.

The first joint selector reduced the panel to 589 records, but >=90%
single-record recovery fell from 167 to 165 and mean best-record coverage fell
from 0.783998 to 0.777420. Protecting paths with no observed pair class produced
594 records, 166 >=90% transcripts, and 0.783317 mean coverage. A pair-class
guard recovered the panel but failed badly on the human/mouse validation set.
Applying sequence protection to every selectable path instead caused output
expansion. All of these candidates were rejected.

## Selected implementation

The final selector keeps Cycle934's proper-mate result exactly and makes only
generated `exact_overlap_path=1` and `read_thread_path=1` units variable. A
generated unit may be removed only when:

1. one retained path covers all of its paired-fragment equivalence-class
   credits at the configured 1000/1000 threshold; and
2. one retained path contains every canonical k-mer in the generated unit.

Paths without pair classes or k-mers remain protected. Requiring one complete
substitute prevents a union of mutually incompatible partial paths from
collectively deleting a full provider. Native input and non-generated final
records remain fixed. Summary output reports both the configuration and the
number of generated records removed, growing from 194 to 196 rectangular
columns.

The option is enabled by default:

```text
--component-spanning-final-fragment-pattern-select-materialized-paths true
```

Cycle934 behavior remains available with the same option set to `false`.

## Six-panel comparison

The panel contains 300 Arabidopsis and yeast truth transcripts over six seeds.
`exact full 1-record` allows output overhang but requires one continuous output
record to contain the truth transcript.

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 935 | **MinTx guarded generated-path default** | **616** | **274** | **2.25** | **0.036667** | **0.556667** | **0.783998** | **108** | **0.175325** | **118** | **0.999314** | **0.859563** |
| 934 | MinTx adaptive default | 639 | 274 | 2.33 | 0.036667 | 0.556667 | 0.783998 | 120 | 0.187793 | 130 | 0.999314 | 0.859563 |
| 933 | MinTx aggressive protected-1 candidate | 576 | 273 | 2.11 | 0.036667 | 0.546667 | 0.774058 | 112 | 0.194444 | 122 | 0.999314 | 0.859455 |
| 923 | Trinity 2.15.2 reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

Cycle935 removes 23 records, 12 chimeric records, and 12 uncontained records
from Cycle934. All 300 per-transcript best single-record coverages are exactly
unchanged, as are exact, >=90%, mean coverage, gene groups, and aggregate k-mer
metrics. Each new FASTA is a strict record-name subset of its Cycle934 FASTA.

The output is still 296 records above Trinity, but the gene-group difference
is only 23. The remaining excess is predominantly multiple paths within a
called gene, not excess gene calls.

## Per-dataset panel

| Cycle | dataset | records | gene groups | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 935 | Arabidopsis seed1 | 104 | 36 | 6 | 30 | 0.796224 | 29 | 34 |
| 935 | Arabidopsis seed2 | 99 | 41 | 1 | 27 | 0.738454 | 26 | 27 |
| 935 | Arabidopsis seed3 | 101 | 37 | 3 | 26 | 0.733986 | 25 | 29 |
| 935 | yeast seed1 | 98 | 51 | 1 | 30 | 0.836241 | 6 | 6 |
| 935 | yeast seed2 | 101 | 55 | 0 | 26 | 0.770251 | 13 | 13 |
| 935 | yeast seed3 | 113 | 54 | 0 | 28 | 0.828831 | 9 | 9 |

All six datasets reduce records without adding a record or changing any truth
transcript's best single-record coverage.

## Human and mouse validation

The diagnostic validation set contains 200 GENCODE human and mouse transcripts
over four seeds. Human seed2 and seed3 outputs are byte-identical to Cycle934;
mouse seed2 and seed3 remove three and four records respectively without a
coverage change.

| Cycle | variant | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 935 | **guarded generated-path default** | **150** | **43** | **0.055000** | **0.110000** | **0.235155** | **59** | **0.393333** | **76** | **0.998481** | **0.806610** |
| 934 | adaptive default | 157 | 43 | 0.055000 | 0.110000 | 0.235155 | 63 | 0.401274 | 80 | 0.998481 | 0.806610 |

All 200 transcript coverages and all reported k-mer and gene/isoform metrics
are unchanged. This independent response on mouse data supports generalization
beyond the Arabidopsis/yeast selection panel.

## Gene and isoform calls

| Cycle | scope | output groups | truth gene recall | truth transcript recall | group purity | truth-gene split rate | transcript overcall rate | multi-isoform complete recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 935 | six-panel default | 274 | 1.000000 | 0.953333 | 1.000000 | 0.116667 | 0.688811 | 0.444444 |
| 934 | six-panel default | 274 | 1.000000 | 0.953333 | 1.000000 | 0.116667 | 0.709790 | 0.444444 |
| 935 | human/mouse default | 43 | 0.850000 | 0.255000 | 0.976744 | 0.650000 | 0.607843 | 0.000000 |
| 934 | human/mouse default | 43 | 0.850000 | 0.255000 | 0.976744 | 0.650000 | 0.607843 | 0.000000 |

The panel transcript overcall rate improves because redundant records are
removed while assignments and grouping remain unchanged.

## Direct all-tool context

Arabidopsis seed1 and yeast seed1 use the same truth and reads as the locked
Cycle768 comparison. Cycle935 MinTx was freshly evaluated; external assemblies
are the sequence-verified locked runs.

| Cycle | tool | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 935 | **MinTx guarded generated-path default** | **202** | **87** | **2.32** | **0.070000** | **0.600000** | **0.816232** | **35** | **0.173267** | **40** | **0.999693** | **0.864488** |
| 768 | Trinity 2.15.2 | 111 | 88 | 1.26 | 0.040000 | 0.570000 | 0.655744 | 34 | 0.306306 | 37 | 0.997426 | 0.917397 |
| 768 | rnaSPAdes | 93 | 93 | 1.00 | 0.020000 | 0.530000 | 0.579178 | 29 | 0.311828 | 30 | 0.995749 | 0.933730 |
| 768 | RNA-Bloom | 97 | 6 | 16.17 | 0.030000 | 0.510000 | 0.662064 | 19 | 0.195876 | 21 | 0.997853 | 0.857934 |

MinTx continues to lead this scope in exact, >=90%, mean coverage, chimeric
rate, and k-mer precision, but emits 1.82 times Trinity's records. RNA-Bloom's
six parser groups are a naming-parser limitation rather than six biological
gene calls.

## Resources and verification

Ten interleaved Arabidopsis seed1 runs compare Cycle934 behavior and the new
default in the same release binary.

| Cycle | mode | records | median seconds | median peak RSS bytes | deterministic SHA-256 |
| ---: | --- | ---: | ---: | ---: | --- |
| 935 | Cycle934 selection | 107 | 4.750 | 74,332,160 | `2b0581392840870d76daf85b45f0b5c40a6824dde880729f5e9f6ed461a3cf7d` |
| 935 | **new guarded default** | **104** | **5.080** | **75,321,344** | `42c578d3c03c1e7240a6e7d34fdc4166b650eccf0156d002340387819550e80d` |

The selected guard costs 6.9% wall time and 1.3% peak RSS on this small input.
All ten outputs in each mode are byte-identical. An option-free default run
matches the selected candidate hash; explicitly disabling the option matches
Cycle934.

Verification completed:

- all 399 Rust tests pass, including generated-path selection and the
  one-complete-k-mer-substitute guard;
- all six gene-joint-selector Python tests pass;
- release build succeeds;
- all ten panel/validation summaries have 196 rectangular columns;
- all six panel and two changed mouse continuous, artifact, k-mer, and
  gene/isoform evaluations were freshly run;
- human outputs were verified byte-for-byte against Cycle934;
- ten interleaved resource runs per mode are deterministic; and
- `cargo fmt --check` and `git diff --check` pass.

## Remaining boundary

Cycle935 is a real but incremental Pareto improvement. The easy final-stage
duplicates are being exhausted: stronger deletion thresholds already lose
full providers on both the panel and validation data. Reaching Trinity's output
count is therefore unlikely through more final-filter tuning alone.

The next high-leverage step is to collapse gene-local, fragment-class-
indistinguishable paths before generated path expansion. That changes the size
of the candidate space rather than trying to recognize every redundant record
after materialization. It must preserve splice-junction and terminal evidence
explicitly, because the remaining alternatives increasingly include real
isoforms as well as redundant partial paths.
