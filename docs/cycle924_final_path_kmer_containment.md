# Cycle924: final path k-mer containment

Cycles920-923 reduced the six-panel output from 1,700 to 1,615 records, but
local sequence-containment rules were approaching saturation. Cycle924 tests
whether redundant final paths can be removed by their complete path k-mer
content while preserving independent alternatives.

## Diagnosis

A truth-assisted oracle that retains the best single record for each reference
transcript needs only 288 unique records to preserve Cycle923's 11 exact-full
transcripts, 168 transcripts at >=90% coverage, and 0.818279 mean best coverage.
The oracle is not deployable, but it shows that a Trinity-sized high-quality
subset exists in the current output.

Of 309 inferred MinTx genes, 216 supply one oracle record, 27 supply two or
more, and 66 supply none. Consequently, a fixed per-gene record cap wastes
budget on redundant groups and removes necessary isoforms from complex groups.
Caps of four through ten records per gene reduced output, but all regressed
>=90% recall and mean coverage more than the accepted Cycle924 setting.

A global paired-fragment set-cover prototype was also rejected. A few long
chimeric paths absorb many fragment signatures and make the objective prefer
only three records. Read-pair incidence is therefore unsafe as a standalone
global dominance rule.

## Final path rule

Cycle924 runs after every proper-mate, read-thread, exact-overlap, source, and
long-terminal output has been materialized. Proper-mate variants sharing one
`original_candidate` form an indivisible unit; every other record is a unit.
Within each inferred gene, units are processed by:

1. maximum sequence length, descending;
2. proper-mate support, descending; and
3. deterministic unit order.

A query unit is removed only if three already-retained independent units each
contain every canonical k=25 path k-mer in the query unit. Removed units cannot
cover later units. This keeps the assembly-wide k-mer set exactly unchanged,
does not rescan reads, and prevents one duplicate from being counted as several
independent alternatives.

The new option is:

```text
--component-spanning-final-path-kmer-containment-min-coverers 3
```

Three coverers is the Cycle924 default. Zero reproduces the Cycle923 output;
one is the aggressive low-record setting.

## Pareto sweep

The six-panel set contains Arabidopsis and yeast seeds 1-3, with 300 reference
transcripts in total.

| Cycle | minimum coverers | records | exact full | >=90% full | mean coverage | chimeric | uncontained | k-mer precision | k-mer recall |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 924 | 1 | 453 | 11 | 153 | 0.731314 | 77 | 86 | 0.999314 | 0.859680 |
| 924 | 2 | 898 | 11 | 164 | 0.791188 | 123 | 133 | 0.999314 | 0.859680 |
| 924 | 3, default | 1,228 | 11 | 167 | 0.805498 | 154 | 164 | 0.999314 | 0.859680 |
| 924 | 4 | 1,401 | 11 | 168 | 0.812125 | 169 | 179 | 0.999314 | 0.859680 |
| 923 | disabled | 1,615 | 11 | 168 | 0.818279 | 188 | 198 | 0.999314 | 0.859680 |

The default removes 387 records (23.96%) while preserving exact full recall and
losing one of 300 transcripts at >=90% coverage. Mean coverage decreases by
0.012781 (1.56% relative). Absolute chimeric and uncontained record counts fall
by 34 each. The chimeric rate rises from 0.116409 to 0.125407 because the total
record denominator shrinks faster than the chimeric numerator.

## Tool comparison

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 924 | MinTx default, 3 coverers | 1,228 | 309 | 3.97 | 0.036667 | 0.556667 | 0.805498 | 154 | 0.125407 | 164 | 0.999314 | 0.859680 |
| 924 | MinTx aggressive, 1 coverer | 453 | 309 | 1.47 | 0.036667 | 0.510000 | 0.731314 | 77 | 0.169978 | 86 | 0.999314 | 0.859680 |
| 923 | MinTx precise, disabled | 1,615 | 309 | 5.23 | 0.036667 | 0.560000 | 0.818279 | 188 | 0.116409 | 198 | 0.999314 | 0.859680 |
| 923 | Trinity reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

The default still emits 3.84 times as many records as Trinity. The aggressive
setting approaches Trinity at 1.42 times its record count, but loses 15
transcripts at >=90% coverage and is not suitable as the default.

## Per-dataset results

| Cycle | dataset | records | Cycle923 reduction | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 924 | Arabidopsis seed1 | 193 | 78 | 6 | 30 | 0.808612 | 34 | 39 |
| 924 | Arabidopsis seed2 | 195 | 72 | 1 | 27 | 0.771178 | 36 | 37 |
| 924 | Arabidopsis seed3 | 211 | 59 | 3 | 26 | 0.771494 | 37 | 41 |
| 924 | yeast seed1 | 200 | 54 | 1 | 30 | 0.839365 | 13 | 13 |
| 924 | yeast seed2 | 224 | 72 | 0 | 26 | 0.814210 | 21 | 21 |
| 924 | yeast seed3 | 205 | 52 | 0 | 28 | 0.828131 | 13 | 13 |

The only >=90% loss is Arabidopsis seed3. The same default was selected from
the aggregate Pareto tradeoff, not from a species-specific threshold.

## Holdout and resources

On independent GENCODE human and mouse seeds 2 and 3, Cycle924 reduces records
from 299 to 235 (21.4%) while preserving 11/200 exact full and 22/200 at >=90%.
Mean coverage changes from 0.248588 to 0.238091, chimeric records from 91 to 81,
and uncontained records from 116 to 104. K-mer precision and recall remain
0.998356 and 0.805926.

Ten interleaved Arabidopsis seed1 release runs isolate this final postprocess:

| Cycle | variant | median seconds | median peak RSS bytes | output SHA-256 |
| ---: | --- | ---: | ---: | --- |
| 924 | default, 3 coverers | 0.27 | 24,596,480 | `15c75d11fe25c98eb9d5caaada0c35443b014714b679955ad55575bbbcf1fc96` |
| 924 | disabled, Cycle923 behavior | 0.22 | 23,664,640 | `2e5e875c15a44d88aa82b16d0b697140cfb6aa69df2d68d017fe0c0c68384087` |

The isolated postprocess costs about 0.05 seconds and 0.93 MB peak RSS. These
numbers are not a full assembly resource measurement. Enabled and disabled
outputs are deterministic, and explicit zero reproduces Cycle923 byte-for-byte.

## Verification and decision

- both focused containment tests pass, including same-gene independent
  coverers and proper-mate variant atomicity;
- all six panel datasets and four independent holdouts preserve the complete
  assembly k-mer set;
- `--help` reports three as the default and the default output matches explicit
  `--component-spanning-final-path-kmer-containment-min-coverers 3`;
- explicit zero reproduces the Cycle923 output byte-for-byte.

Promote three-coverer final path k-mer containment as the Cycle924 default. It
is the first recent cycle to remove hundreds of records for a one-transcript
>=90% recall loss, but it does not complete the Trinity-parity goal. Further
dramatic reduction requires a variable cross-group evidence budget or better
gene grouping. Naive global pair set cover should not be retried without a
strong anti-chimera and ordered-junction constraint.
