# Cycle 994: one-base overhang preflight

## Objective

Cycle 994 first tests whether residual partial transcripts can be completed by
ordered terminal reads, solid terminal walks, singleton reads, or a second
`k=21` assembly. None produces a new assembly-level exact or full transcript
without a substantial noise cost. The promoted change therefore targets the
Pareto front: preserve every Cycle 993 sequence while reducing the cost of its
final one-base proper-mate overhang pass.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Implementation

Cycle 993 used the general phased-overhang collector for its final one-base
pass. That collector rolls a 50-base anchor over every position in every paired
read. A one-base proposal, however, can only come from two positions:

- the record prefix anchor at read offset one; or
- the record suffix anchor immediately before the final read base.

Cycle 994 adds a fixed-position preflight over those two positions. A record is
sent to the general collector only when a fixed-position hit also has a proper
mate sharing a source-record k-mer. The preflight rejects a prefix anchor also
seen at offset zero and a suffix anchor also seen at the final offset, preserving
the original first/last-occurrence semantics. The general collector still makes
all extension, conflict, support, orientation, and redundancy decisions.

This is an exact optimization, not a changed recovery gate. Candidate-bearing
records receive the old full validation; records skipped by the preflight cannot
meet the existing one-base and mate-support requirements.

## Current performance

Each case contains 50 truth transcripts. Rates and coverage means are
macro-averaged; counts are summed. Resource values apply only to common A1+Y1.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 994 | common A1+Y1 | 0.140000 | 0.190000 | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 210 | 107 | 10 | 0.047619 | 16 | **0.999850** | **0.946681** | **7.350** | **68.81** |
| 994 | core seeds 1-3 | **0.143333** | **0.190000** | 0.823333 | 0.770000 | 0.827371 | 0.832472 | 596 | 331 | 34 | 0.057047 | 49 | 0.999744 | 0.946665 | n/m | n/m |
| 994 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.800000 | 0.756667 | 0.823220 | 0.825887 | 640 | 333 | 42 | 0.065625 | 54 | 0.999539 | 0.948413 | n/m | n/m |
| 994 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.816667 | 0.756667 | 0.827455 | 0.845254 | 649 | 333 | 49 | 0.075501 | 66 | 0.999190 | 0.948620 | n/m | n/m |
| 994 | **all 18** | **0.130000** | **0.176667** | **0.813333** | **0.761111** | **0.826016** | **0.834538** | 1,885 | 997 | 125 | **0.066313** | 169 | **0.999491** | **0.947899** | n/m | n/m |

All 18 default-panel FASTAs and all ten species, condition, and precise-profile
holdout FASTAs are byte-identical to Cycle 993. The evaluator values above are
therefore exactly unchanged, including all record-level and transcript-level
assignments.

## Resource A/B

The Cycle 993 commit and Cycle 994 candidate were built as separate release
binaries and run in alternating order. Each replicate is the sum of A1 and Y1;
maximum RSS is the largest individual process.

| Cycle | implementation | paired times, seconds | median seconds | max RSS MB | FASTA deterministic |
|---:|---|---|---:|---:|---:|
| 993 | general collector for every eligible record | 7.030, 7.420, 8.310, 7.410, 7.180, 7.490, 7.590, 8.340 | 7.455 | 72.45 | yes |
| 994 | fixed-position preflight, then general collector | 7.100, 7.290, 7.680, 7.350, 7.130, 7.930, 7.350, 7.890 | **7.350** | **68.81** | yes |

Median runtime falls by 0.105 seconds, or 1.4%. The eight paired deltas are
`+0.070, -0.130, -0.630, -0.060, -0.050, +0.440, -0.240, -0.450` seconds, so
six of eight favor Cycle 994. The measured maximum RSS falls by 3.64 MB in the
same A/B run. Runtime noise remains larger than the median gain, but the change
removes work by construction and cannot add work after a negative preflight.

## Multi-k boundary

The earlier `-k 21` probe had been silently reset to `k=25` by the default
preset. Cycle 994 temporarily built a true `k=21` full-profile binary and reran
the standard common panel with `--revcomp-right -l 80`.

| Cycle | common profile | exact | full 1-record | full+contained | >=90% | mean transcript coverage | mean best 1-record | records | chimeric | uncontained | k-mer precision | k-mer recall |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 994 | default `k=25` | **0.140000** | **0.190000** | **0.830000** | **0.790000** | 0.822125 | 0.834429 | 210 | **10** | **16** | **0.999850** | 0.946681 |
| 994 | full profile `k=21` | 0.130000 | 0.170000 | 0.790000 | 0.750000 | 0.801508 | 0.805079 | **209** | 20 | 25 | 0.999330 | 0.943359 |
| 994 | `k=25` plus noncontained `k=21` union | **0.140000** | **0.190000** | **0.830000** | **0.790000** | **0.823558** | **0.835604** | 234 | 23 | 30 | 0.999333 | **0.948846** |

The union buys 0.00143 mean transcript coverage and 0.00217 k-mer recall, but
adds 24 records, 13 chimeras, 14 uncontained records, a second assembly pass,
and lower precision. It does not improve exact or full recall and is rejected.

The other rejected recovery probes were consistent with this boundary:

- ordered terminal read paths produced no common candidates;
- short branch-free solid walks produced no new assembly-level full truth;
- raw singleton terminal carriers were dominated by artifacts; and
- appended `k=21` unitigs changed k-mer recall only marginally and did not add
  an exact or full transcript.

These results move the remaining full-recall bottleneck upstream of terminal
extension: the required sequence generally is not present as a safe terminal
carrier in the current candidate surfaces.

## Current tool comparison

The comparison uses the same common Arabidopsis seed 1 plus yeast seed 1
inputs. External and precise rows remain the locked same-input runs. MinTx
default uses Cycle 994 output and the new eight-replicate resource result.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 994 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 210 | 107 | 10 | 0.047619 | 16 | **0.999850** | 0.946681 | **7.350** | **68.81** |
| 994 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 994 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 994 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 994 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its group
count is parser-derived.

MinTx remains the external-tool leader for full+contained recall, single-record
90% recall, both coverage means, k-mer precision, chimeric rate, speed, and RAM.
It is now 1.10x faster than rnaSPAdes and uses 40% less peak RAM in this locked
comparison. This is still not across-the-board SOTA: exact and strict full only
tie Trinity, Trinity leads k-mer recall, and MinTx emits more records than every
external tool.

## Verification and artifacts

Verification completed:

- all 18 core, independent, and unseen cases were freshly assembled and are
  byte-identical to Cycle 993;
- all ten holdout/profile FASTAs are byte-identical to Cycle 993;
- the candidate and Cycle 993 control were measured for eight alternating A/B
  replicates and were deterministic;
- the one-base extension and repeated-anchor preflight tests passed;
- full Rust tests: 474/474 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed; and
- `cargo fmt --check`, release build, and `git diff --check` passed.

Artifacts:

- `work/cycle944-generalization/cycle994-final/`
- `work/cycle944-generalization/cycle994-holdout/`
- `work/cycle944-generalization/cycle994-resource-ab/`
- `work/cycle944-generalization/cycle994-k21-full-correct/`
- `work/cycle944-generalization/cycle994-k21-full-correct-union/`
- `work/cycle944-generalization/cycle994-aggregate.tsv`

## Decision and next boundary

Promote the fixed-position preflight. It preserves every tested sequence and
metric while improving the measured speed/RAM Pareto point.

The terminal-carrier and multi-k probes do not support further blind extension.
The next recall cycle should inspect candidate generation for residual truths
whose missing sequence is read-supported but absent from every current path,
then add a bounded local graph reconstruction only for those structurally
underrepresented components.
