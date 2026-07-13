# Cycle940: adaptive final evidence budget

Cycle939 emitted 552 records for 273 MinTx gene groups, versus 320 records for
the six-panel Trinity reference. Cycle940 diagnoses the remaining within-gene
redundancy and adds a guarded post-selection budget. The selected default emits
407 records while preserving all 11 exact and all 167 >=90% single-record truth
recoveries. Mean best one-record coverage changes from 0.787108 to 0.785010.

## Oracle and selector diagnosis

A truth-assisted integer program retained at least one unit per MinTx gene and
preserved every Cycle939 exact and >=90% provider. It found a 320-record subset
with unchanged headline single-record metrics. This proves that the candidate
set itself contains a Trinity-count solution; truth-free record selection is
the limiting step.

| Cycle | six-panel selector | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 940 | truth-assisted 320-record oracle, diagnostic only | 320 | 273 | 0.036667 | 0.556667 | 0.787108 | 14 | 0.043750 | 23 | 0.999637 | 0.844148 |
| 940 | raw-support 320-record prototype | 320 | 273 | 0.030000 | 0.490000 | 0.709610 | 43 | 0.134375 | 51 | 0.999488 | 0.844044 |
| 940 | 140% adaptive threshold prototype | 403 | 273 | 0.033333 | 0.550000 | 0.778646 | 83 | 0.205955 | 92 | 0.999398 | 0.848507 |
| 940 | **selected 130% adaptive threshold** | **407** | **273** | **0.036667** | **0.556667** | **0.785010** | **84** | **0.206388** | **94** | **0.999398** | **0.848507** |
| 939 | evidence-adaptive continuous compaction | 552 | 273 | 0.036667 | 0.556667 | 0.787108 | 102 | 0.184783 | 112 | 0.999314 | 0.859604 |
| 923 | Trinity 2.15.2 reference | 320 | 251 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | not measured | 0.995871 | 0.924182 |

The unguarded 320-record selector loses two exact and 20 >=90% recoveries. Its
main failure is selecting almost only proper-mate paths: it retains four
materialized paths, whereas the oracle uses 25. Six of the eight >=90% losses
at a 400-record raw-support budget are supplied by phased read-thread or exact
overlap paths. The remaining losses identify earlier recall features that must
remain atomic or protected: long-terminal variants, dominant terminal
extensions, and source-less proper candidates.

## Implementation

The new selector runs after Cycle939 continuous-cover rescue when final
fragment-pattern likelihood selection is active. Proper candidates generated
from one `original_candidate` remain an atomic unit. For each eligible output:

- retain the highest-ranked unit in every MinTx gene;
- retain every proper unit whose raw support is at least 130% of the median
  per-gene maximum proper support;
- retain source-less proper candidates;
- retain dominant-terminal extensions and long-terminal variants; and
- retain materialized paths with at least four members and positive minimum
  pair or thread support.

Primary ranking is raw support, fractional support, unique support, phase
support, length, and deterministic record name. The threshold uses integer
arithmetic, including half-integer medians.

Two complexity guards avoid applying a low-isoform budget where the support
model is not representative:

- fewer than 30 output genes: no-op;
- more than four records per output gene: no-op.

The latter protects isoform-rich assemblies. The former protects small
human/mouse panels where weak native and materialized records contribute much
of the partial-coverage metric. Ten new summary fields report the constants,
eligibility, median support, threshold, protected and retained units, and
filtered records.

## Six-dataset result

The development panel contains 50 truth transcripts and 10,000 degraded
paired-end fragments for Arabidopsis and yeast seeds 1, 2, and 3.

| Cycle | dataset | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 940 | Arabidopsis seed1 | 77 | 36 | 0.120000 | 0.600000 | 0.789072 | 24 | 0.311688 | 29 | 0.999934 | 0.858644 |
| 940 | Arabidopsis seed2 | 80 | 41 | 0.020000 | 0.540000 | 0.738672 | 21 | 0.262500 | 22 | 0.999753 | 0.838665 |
| 940 | Arabidopsis seed3 | 74 | 37 | 0.060000 | 0.520000 | 0.749370 | 19 | 0.256757 | 23 | 0.999443 | 0.844860 |
| 940 | yeast seed1 | 52 | 50 | 0.020000 | 0.600000 | 0.835767 | 3 | 0.057692 | 3 | 1.000000 | 0.851655 |
| 940 | yeast seed2 | 60 | 55 | 0.000000 | 0.520000 | 0.769995 | 9 | 0.150000 | 9 | 0.997233 | 0.837447 |
| 940 | yeast seed3 | 64 | 54 | 0.000000 | 0.560000 | 0.827183 | 8 | 0.125000 | 8 | 0.999978 | 0.859806 |
| 940 | **aggregate** | **407** | **273** | **0.036667** | **0.556667** | **0.785010** | **84** | **0.206388** | **94** | **0.999398** | **0.848507** |

Cycle940 removes 145 records, or 26.27%, from Cycle939. It removes 18
chimeric and 18 uncontained records in absolute terms. Chimeric rate rises
from 18.48% to 20.64% because the denominator falls faster than the chimeric
count. K-mer recall falls by 0.011097 absolute. This is therefore a selected
Pareto trade rather than a strict all-metric improvement.

The residual six-panel gap to Trinity is 87 records, down from 232. MinTx now
emits 1.27 times Trinity's records rather than 1.73 times.

## Human and mouse holdout

The four GENCODE runs contain only 5 to 16 final MinTx genes each. The minimum
gene guard disables the selector. All four Cycle940 FASTAs are byte-identical
to Cycle939.

| Cycle | variant | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 940 | **guarded default** | **141** | **43** | **0.055000** | **0.110000** | **0.235163** | **57** | **0.404255** | **72** | **0.998481** | **0.806610** |
| 939 | prior default | 141 | 43 | 0.055000 | 0.110000 | 0.235163 | 57 | 0.404255 | 72 | 0.998481 | 0.806610 |

## Independent isoform-rich validation

The independent seed59 simulations contain 192 truth isoforms and 160,000
pairs. Their Cycle939 outputs have 5.90 and 6.40 records per gene, so the
high-multiplicity guard disables the selector. Both Cycle940 FASTAs are
byte-identical to Cycle939.

| Cycle | independent dataset | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 940 | skew64 seed59 | 295 | 50 | 0.468750 | 0.651042 | 0.676598 | 121 | 0.410169 | 121 | 0.962519 | 0.982653 |
| 940 | uniform seed59 | 307 | 48 | 0.729167 | 0.848958 | 0.856914 | 111 | 0.361564 | 111 | 0.963600 | 0.991897 |

An unguarded 130% selector would reduce these outputs to 239 and 210 records,
but would lose three and 17 exact transcripts respectively. This rejected
prototype is the evidence for the multiplicity guard.

## Direct all-tool comparison

The direct comparison uses Arabidopsis seed1 plus yeast seed1. Cycle940 MinTx
was freshly run and evaluated. Trinity, rnaSPAdes, and RNA-Bloom are
sequence-verified locked Cycle768 runs on the same truth and reads.

| Cycle | tool | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 940 | **MinTx default** | **129** | **86** | **0.070000** | **0.600000** | **0.812419** | **27** | **0.209302** | **32** | **0.999967** | **0.855169** |
| 768 | Trinity 2.15.2 | 111 | 88 | 0.040000 | 0.570000 | 0.655744 | 34 | 0.306306 | 37 | 0.997426 | 0.917397 |
| 768 | rnaSPAdes | 93 | 93 | 0.020000 | 0.530000 | 0.579178 | 29 | 0.311828 | 30 | 0.995749 | 0.933730 |
| 768 | RNA-Bloom | 97 | 6 | 0.030000 | 0.510000 | 0.662064 | 19 | 0.195876 | 21 | 0.997853 | 0.857934 |

MinTx retains the best exact, >=90%, mean-coverage, and k-mer-precision values
in this scope. Its record count is now 1.16 times Trinity, down from 1.57 times
in Cycle939. RNA-Bloom's six parsed groups remain an ID-parser limitation.

## Resources and verification

Ten Arabidopsis seed1 release runs use the same source assembly and reads as
Cycle939. Each mode is deterministic across all ten runs.

| Cycle | mode | records | median seconds | median peak RSS bytes | deterministic SHA-256 |
| ---: | --- | ---: | ---: | ---: | --- |
| 939 | evidence-adaptive continuous default | 92 | 4.990 | 74,805,248 | `b4d7e837108cfc91262202d7933c696da78f75342b9b8b48f47ed68d4aa51bc2` |
| 940 | **adaptive final evidence budget** | **77** | **5.015** | **75,206,656** | `6dfda9b3b3553e15d941b9baee61cfca6cee817a615b704185a65940015b7f00` |

The added pass costs 0.5% median wall time and 0.5% median peak RSS on this
input. Verification completed:

- all 406 Rust tests pass, including atomic candidates, recall-feature guards,
  the minimum-gene guard, and the high-multiplicity guard;
- all 13 simulator and gene/isoform evaluator tests pass;
- six fresh panel runs reproduce the truth-free prototype's selected ID sets;
- all four human/mouse and both independent large FASTAs match Cycle939 by
  SHA-256;
- ten release runs produce one deterministic FASTA hash;
- summary header and value rows both contain 221 fields; and
- release build, `cargo fmt --check`, and `git diff --check` pass.

## Decision and next boundary

Promote the guarded 130% adaptive evidence budget as the Cycle940 default. It
trades 1.11 points of k-mer recall for a 26.3% record reduction while preserving
exact and >=90% single-record recall, nearly preserving mean coverage, and
reducing absolute chimeric and uncontained counts.

The truth-assisted oracle shows that another 87 records can be removed without
headline single-record loss on this panel. The next cycle should replace the
remaining support threshold with a gene-local fragment-equivalence mixture or
utility selector that allocates alternate paths within each gene while
explicitly preserving assembly k-mer union. High-multiplicity outputs must
remain behind the current no-op guard until that selector is independently
validated.
