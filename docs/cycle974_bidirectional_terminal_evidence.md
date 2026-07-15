# Cycle 974: bidirectional terminal evidence

## Objective

Cycle 973 exhausted the final selector's existing strict-full candidates. Cycle
974 therefore returns to candidate generation and tests whether terminal read
evidence is being lost before selection. The target is a truth-free,
orientation-invariant extension that improves partial transcript completion
without increasing chimeras or uncontained output.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Metric and input audit

`path_full_recall` is the strict full metric: one assembly record must contain
the complete truth sequence. `full_interval_or_truth_contained_recall` is the
broader full+contained metric: it accepts either that strict containment or at
least 90% aggregate exact interval coverage from assembly records contained in
the truth, potentially supplied by multiple records. These metrics are
deliberately reported separately.

The external-tool audit found that
`work/current-tool-comparison-default-rerun/` does not use the current common
panel inputs. Its read checksums differ, so it is not used here. The valid
same-input outputs are under `work/cycle944-generalization/external/`.
On those outputs, MinTx and Trinity recover identical strict-full truth sets:
all six Arabidopsis truths and all 13 yeast truths overlap. There is therefore
no Trinity-only common-panel strict-full path to imitate; the current tie is a
tie on the same transcripts, not merely the same count.

## Rejected graph threshold change

A global reduction of graph `min_count` is not viable. On common Arabidopsis,
the current count of four gives full 1-record recall 0.12, full+contained 0.60,
mean transcript coverage 0.613366, and k-mer recall 0.854595. Count three
reduces these to 0.06, 0.36, 0.507333, and 0.790009. Count two reduces them to
0.00, 0.02, 0.216890, and 0.217184. Lowering the threshold globally destroys
graph specificity and continuity instead of exposing useful low-count tails.

## Implementation

Raw paired reads are normalized to transcript direction, but final assembly
records may use either strand. The terminal-overhang stages previously indexed
only the final record's stored orientation while scanning each normalized read
once. Reverse-oriented records could consequently miss valid terminal evidence.

Cycle 974 makes both the generic final-incumbent overhang collector and the
long-prefix phased overhang collector orientation invariant:

- both orientations of each target are indexed;
- normalized reads are still scanned only once;
- reverse-target hits map terminal side and reverse-complement the extension
  back into the final record's orientation;
- a proper-mate phased overhang whose distal suffix has support one is trimmed
  to the longest nested extension with support at least two.

The nested-support trim preserves corroborated sequence while preventing one
read from adding an otherwise compatible distal tail. The first bidirectional
prototype scanned both read orientations and was correct but slower. The final
one-pass target-index design is byte-identical to it across all 18 panel cases
and all ten holdouts.

## Current performance

All rows below are current Cycle 974 results. Each case contains 100 truth
transcripts. Resource values are measured on common A1+Y1 and are therefore
shown only on the aggregate row as the controlled common workload.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | common seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 974 | common A1+Y1 | 0.140000 | 0.190000 | 0.760000 | 0.750000 | 0.785167 | 0.802835 | 189 | 100 | 10 | 0.052910 | 16 | 0.999835 | 0.889415 | n/m | n/m |
| 974 | core seeds 1-3 | 0.140000 | 0.183333 | 0.773333 | 0.750000 | 0.797559 | 0.809363 | 529 | 294 | 35 | 0.066163 | 49 | 0.999719 | 0.889232 | n/m | n/m |
| 974 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.743333 | 0.726667 | 0.799440 | 0.809641 | 574 | 298 | 42 | 0.073171 | 54 | 0.999511 | 0.892866 | n/m | n/m |
| 974 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.756667 | 0.736667 | 0.805882 | 0.832313 | 579 | 300 | 49 | 0.084629 | 66 | 0.999162 | 0.903729 | n/m | n/m |
| 974 | **all 18** | **0.128889** | **0.174444** | **0.757778** | **0.737778** | **0.800960** | **0.817106** | 1,682 | 892 | 126 | **0.074911** | 169 | **0.999464** | **0.895276** | **5.75** | **74.94** |

Across 900 truths, exact, strict full, and >=90% single-record recall are
unchanged. Full+contained gains one truth, mean transcript coverage gains
0.001199, mean best one-record coverage gains 0.001159, and k-mer recall gains
0.001359. One output record is removed. Gene groups, chimeric count, and
uncontained count are unchanged; the tiny chimeric-rate increase is only the
effect of the smaller record denominator. K-mer precision also rises by
0.0000009. No case-level quality metric regresses.

## Current tool comparison

This table combines the verified current Cycle 974 MinTx result with the
established same-input external-tool reruns. Every row is labeled Cycle 974 to
identify the comparison cycle; external binaries and outputs are unchanged.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 974 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.760000** | **0.750000** | **0.785167** | **0.802835** | 189 | 100 | 10 | 0.052910 | 16 | **0.999835** | 0.889415 | **5.75** | **74.94** |
| 974 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 974 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 974 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 974 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its gene
group count is a file-level parser grouping rather than a biological gene-call
count.

MinTx default ties Trinity on exact and strict-full recall. It leads all three
external assemblers on full+contained recall, >=90% single-record recall, both
coverage means, k-mer precision, chimeric rate, uncontained count, speed, and
RAM. It is 1.40x faster and uses 35% less peak RAM than rnaSPAdes. This is not
yet across-the-board SOTA: strict full remains a tie, and MinTx k-mer recall
0.889415 trails the external range 0.942979-0.959734.

## Generalization and holdouts

Seven of ten broader holdout FASTA files are byte-identical: fresh
Arabidopsis, human seed 2, mouse seeds 1-3, and both precise-profile cases. The
three changed holdouts all improve without a chimeric, uncontained, or k-mer
precision regression:

- fresh yeast: mean transcript coverage 0.967259 to 0.967557, mean best
  one-record coverage 0.903182 to 0.903481, and k-mer recall 0.939340 to
  0.939607;
- human seed 1: mean transcript coverage 0.133325 to 0.134891 and mean best
  one-record coverage 0.137340 to 0.139039;
- human seed 3: full+contained recall 0.04 to 0.06, mean transcript coverage
  0.144546 to 0.147352, and mean best one-record coverage 0.130141 to 0.132549.

The holdout read counts, read bases, distinct k-mers, and solid k-mers exactly
match the prior input reports. This supports an orientation-invariance fix
rather than a panel-specific selector adjustment.

## Determinism and resources

Nine fixed-binary core yeast reruns produced one FASTA SHA-256 and one summary
SHA-256. Eight resource reruns per version also produced one output hash per
species and version. The optimized one-pass implementation is byte-identical
to the simpler consensus prototype across all 28 panel and holdout cases.

Eight interleaved fixed-binary measurements on common A1+Y1 give a Cycle 974
median combined wall time of 5.750 seconds, maximum peak RSS of 74.94 MB, and
median RSS of 67.28 MB. The wall-time cost of bidirectional evidence is 2.2%.
Maximum RSS is slightly lower and median RSS drops from 69.62 MB. MinTx remains
faster and lower-RAM than rnaSPAdes on the same workload.

## Verification

- all 18 panel cases and all ten holdouts completed with the fixed release
  binary;
- no panel or holdout quality regression was observed;
- optimized and simple bidirectional implementations are byte-identical on all
  28 outputs;
- full Rust tests: 450/450 passed;
- the discovered Python benchmark test suite passed;
- `cargo fmt --check`, `cargo check --all-targets`, and `git diff --check`
  passed.

Artifacts:

- `work/cycle944-generalization/cycle974-common-diagnosis-correct/`
- `work/cycle944-generalization/cycle974-mincount/`
- `work/cycle944-generalization/cycle974-rust-consensus-final/`
- `work/cycle944-generalization/cycle974-one-pass-all18/`
- `work/cycle944-generalization/cycle974-holdout-final/`
- `work/cycle944-generalization/cycle974-one-pass-holdout/`
- `work/cycle944-generalization/cycle974-determinism/`
- `work/cycle944-generalization/cycle974-resource-ab/`
- `work/cycle944-generalization/cycle974-bin/mintx-cycle974-one-pass`

## Decision and next boundary

Promote orientation-invariant terminal evidence with nested-support tail
trimming. It improves broad completion and k-mer recovery, removes one record,
and generalizes to fresh yeast and human holdouts without a measured quality
regression. The small wall-time cost preserves the speed/RAM Pareto lead over
rnaSPAdes.

The common strict-full audit rules out a hidden Trinity-only transcript on the
current common inputs. The next cycle should target the remaining k-mer-recall
gap by localizing external-only, read-supported k-mers to specific truth ends
and graph branches. Candidate generation should admit low-count sequence only
locally, under paired-read and nested-prefix corroboration, because the global
low-count experiment is decisively harmful.
