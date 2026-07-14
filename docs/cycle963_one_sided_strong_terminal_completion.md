# Cycle 963: one-sided strong terminal completion

## Goal

Recover exact transcript ends that have at least two independent raw-read
observations, including the common case where only one terminal side is
missing. Preserve output count and the Cycle 962 artifact boundary. `MinTx
default` remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile, formerly called risky. It is
separate from conservative `MinTx precise` (`--component-preset
degraded-recall`). Swiss-Prot guidance remains off.

## Residual diagnosis

Cycle 962 left 507 transcripts with at least 90% single-record coverage but no
truth-containing record across Arabidopsis and yeast degraded seeds 1-9: 168
core, 167 independent, and 172 previously unseen. Existing iterative
incumbent extension was inapplicable to 285 of these records. Proper-mate
records were the largest excluded class, but allowing their support-1
overhangs was unsafe in every panel and was rejected.

The all-record exact 50-base terminal probe instead exposed one transferable
boundary in a plain selected record. In previously unseen yeast seed 8,
`MinTx_c0_g40_i1` covered bases 2-414 of the 414-base `YCR031C_mRNA` truth.
Two independent reads proposed the same missing two-base prefix, both paired
mates matched a source-record k-mer, and no incompatible overhang was seen.
The completed 414-base record is exact.

A support-2 selected-record counterfactual was frozen and applied to all 18
seed 1-9 cases. It improved coverage in all three panels, made the unseen
record exact/full, and changed no record, gene-group, chimeric, or uncontained
count. This positive result did not require selecting a threshold around a
development truth: raw support two was already the artifact-neutral boundary
identified in Cycle 962, while support one was already known to regress.

## Truth-free gate

The new gate uses the existing Cycle 961/962 rolling packed-`u128` terminal
scan; no FASTQ pass or read index is added. It requires:

- an untransformed `component_spanning_selected=1` record;
- an exact 50-base terminal anchor on one or both sides;
- raw support at least two for each accepted side;
- compatible nested-family support at least two;
- a selected representative whose mate shares a source-record k-mer;
- compatible support at least twice incompatible support when conflicts
  exist; and
- at most 15 added bases in total.

The Cycle 962 asymmetric two-sided gate is evaluated first, preserving its
support-1 prefix conversion. Only records that fail that gate are considered
for the new strong-side gate. Accepted sequences replace their source record
in place and are rejected when another output already contains them in either
orientation.

Across the 18 cases, the new gate found 142 candidates, applied 49, and
filtered 93 as redundant. Applied records gained 26 prefix and 126 suffix
bases:

| Cycle | panel | candidates | applied | redundant | applied prefix bases | applied suffix bases |
|---:|---|---:|---:|---:|---:|---:|
| 963 | core seeds 1-3 | 53 | 22 | 31 | 8 | 51 |
| 963 | independent seeds 4-6 | 41 | 12 | 29 | 14 | 18 |
| 963 | unseen seeds 7-9 | 48 | 15 | 33 | 4 | 57 |

Nine new stitch-summary fields report the gate constants, candidates,
replacements, redundancy, and added bases. FASTA headers preserve side-specific
raw, compatible, and mate support.

## Fixed-panel result

Rates and coverage values are macro-averaged over equal 50-transcript cases.
Counts are summed. Core runtime is six serial release runs and RAM is the
largest peak RSS.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 962 | core seeds 1-3 | 0.140000 | 0.170000 | 0.753333 | 0.730000 | 0.795521 | 0.798418 | 525 | 294 | 36 | 0.068571 | 47 | 0.999718 | 0.887651 | 15.46 | 71.45 |
| 963 | **core seeds 1-3** | 0.140000 | 0.170000 | 0.753333 | 0.730000 | **0.795663** | **0.798528** | 525 | 294 | 36 | 0.068571 | 47 | **0.999718** | **0.887781** | **14.95** | **67.38** |
| 962 | independent seeds 4-6 | 0.126667 | 0.150000 | 0.730000 | 0.706667 | 0.797622 | 0.799376 | 567 | 298 | 42 | 0.074074 | 49 | 0.999599 | 0.890742 | n/a | n/a |
| 963 | **independent seeds 4-6** | 0.126667 | 0.150000 | 0.730000 | 0.706667 | **0.797732** | **0.799464** | 567 | 298 | 42 | 0.074074 | 49 | **0.999599** | **0.890793** | n/a | n/a |

The standalone six-run resource result is favorable, but it is subject to
normal run-to-run noise. A same-session interleaved A/B test is the stricter
resource comparison: four measured runs per common dataset after warm-up gave
Cycle 962 `5.17 s / 67.2 MB` and Cycle 963 `5.31 s / 67.6 MB`. The controlled
cost is therefore about 2.8% time and 0.6% RAM.

## Unseen-seed result

Seeds 7-9 were generated only after the Cycle 962 thresholds were frozen and
were not used to design the new gate. Cycle 963 improves one of 300 unseen
truths from a 412-base partial to the exact 414-base transcript.

| Cycle | unseen panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 962 | Arabidopsis + yeast seeds 7-9 | 0.113333 | 0.143333 | 0.736667 | 0.716667 | 0.804428 | 0.814440 | 574 | 299 | 50 | 0.087108 | 61 | 0.999159 | 0.898172 | n/a | n/a |
| 963 | **Arabidopsis + yeast seeds 7-9** | **0.116667** | **0.146667** | 0.736667 | 0.716667 | **0.804601** | **0.814595** | 574 | 299 | 50 | 0.087108 | 61 | **0.999159** | **0.898318** | n/a | n/a |

Across all 18 cases, exact recall rises `0.126667 -> 0.127778`, strict-full
recall `0.154444 -> 0.155556`, mean transcript coverage `0.799190 ->
0.799332`, mean best one-record coverage `0.804078 -> 0.804196`, and k-mer
recall `0.892189 -> 0.892297`. Full+contained and >=90% recall remain 0.740000
and 0.717778. Records remain 1,666, gene groups 891, chimeric records 128,
and uncontained records 157.

Human seeds 1-3, mouse seeds 1-3, fresh-RNA Arabidopsis and yeast, and the two
common precise runs are sequence-multiset identical to Cycle 962. Thus all ten
species/condition/profile holdouts are exact no-ops.

## Current tool comparison

This table combines common Arabidopsis seed 1 and yeast seed 1 reads. Cycle
963 MinTx quality and resources are current release reruns. Precise and
external rows are unchanged locked same-read artifacts. MinTx resource values
use the same-session controlled measurement above.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 963 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.750000** | **0.750000** | **0.782520** | **0.799882** | 189 | 100 | 10 | 0.052910 | 16 | **0.999835** | 0.887093 | **5.31** | 67.6 |
| 963 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | 2.85 | **52.6** |
| 963 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 963 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 963 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

MinTx default still ties Trinity on exact and strict-full recall and leads the
external tools on full+contained, >=90% one-record recall, both coverage
means, k-mer precision, and artifact counts/rates. It remains 1.52x faster and
about 41% lower-RAM than rnaSPAdes. Broad k-mer recall remains the main deficit
against external assemblers.

## Verification

- Rust release outputs match the accepted Python counterfactual sequence
  multiset in all 18 seed 1-9 cases;
- five A1 and five Y1 release outputs are deterministic by sequence digest;
- ten species/condition/profile holdouts are exact no-ops;
- the stitch summary has 377 fields in both header and data row;
- `cargo fmt --check` and `cargo check --all-targets` passed;
- full Rust tests: 433/433 passed;
- selected evaluator, gene/isoform, profile, aggregation, leaderboard,
  rendering, failure-summary, and overhang-materializer tests: 50/50 passed;
- release build passed; and
- strict clippy still reports 82 pre-existing production-target warnings; no
  Cycle 963 line is reported.

Artifacts:

- `work/cycle944-generalization/cycle963-residual-classes/`
- `work/cycle944-generalization/cycle963-one-sided-s2/`
- `work/cycle944-generalization/cycle963-rust/`
- `work/cycle944-generalization/cycle963-holdout/`
- `work/cycle944-generalization/cycle963-resource/`
- `work/cycle944-generalization/cycle963-resource-ab/`

## Decision and next boundary

Promote the gate. It is a bounded Pareto improvement with positive strict-full
transfer on a previously unseen seed, no artifact/count regression, and only
a small controlled resource cost. The evidence is still modest: the strict
gain is one of 900 truths across all 18 cases. The next cycle should not lower
raw support below two or tune the 15-base cap around `YCR031C_mRNA`.

The remaining high-value boundary is no longer a short exact terminal
overhang. Most near-full misses are transformed proper-mate or terminal-
replacement records, and broad support-1 extension is unsafe. The next probe
should require insert-consistent multi-read chains or graph consensus that can
cross a longer terminal gap while proving phase against the source record and
an independent mate path.
