# Cycle 948: additive singleton-tip completion

## Decision

Cycle 948 adds a bounded terminal completion pass to the paired-end MinTx
product default. The pass targets proper-mate-selected partial paths whose
remaining terminal sequence is present in the read k-mer graph but starts with
one singleton k-mer. It is enabled only for the recall-oriented
`degraded-recall-full-chase-noisy` profile. `MinTx precise` remains separate
and unchanged.

The pass runs after the Cycle 947 proper-mate support and native-source gates
have selected their final additive records. For each selected record and each
end, it requires all of the following:

- no count-2-or-higher extension is already available at the boundary;
- one or two count-1 initial extensions are available;
- the continuation is unique or has at least a 4x count advantage;
- the continuation reaches a dead end within 31 added bases;
- the completed sequence is not already contained in the final output in
  either orientation.

At most one shortest deterministic variant is appended per selected record.
The parent partial record is always retained. This makes the feature additive:
an incorrect terminal hypothesis cannot replace an already useful partial.
The feature can be disabled independently with
`--no-continuous-full-proper-mate-singleton-tip-variants`.

## Aggregate quality

The fixed panel contains Arabidopsis and yeast, simulation seeds 1-3. Seeds
2-3 were not used to choose the topology or length bounds. Recovery and k-mer
rates are macro-averaged; count columns are summed and chimeric rate is
record-weighted.

| Cycle | scope/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 947 | all 6, singleton-tip OFF | 0.116667 | 0.136667 | 0.633333 | 0.603333 | 0.778215 | 0.770442 | 485 | 294 | 35 | 0.072165 | 43 | 0.999740 | 0.857267 | 16.59 | 70.2 |
| 948 | all 6, **default singleton-tip ON** | **0.133333** | **0.153333** | 0.633333 | 0.603333 | **0.778771** | **0.770990** | 517 | 294 | 36 | **0.069632** | 44 | 0.999708 | **0.857801** | 15.88 | 69.7 |
| 947 | holdout 4, singleton-tip OFF | 0.120000 | 0.140000 | 0.635000 | 0.590000 | 0.783873 | 0.774672 | 316 | 194 | 25 | 0.079114 | 30 | 0.999695 | 0.856169 | 10.63 | 69.4 |
| 948 | holdout 4, **default singleton-tip ON** | **0.135000** | **0.155000** | 0.635000 | 0.590000 | **0.784339** | **0.775139** | 333 | 194 | 26 | **0.078078** | 31 | 0.999647 | **0.856539** | 10.11 | 69.7 |

Across all six cases, exact and strict full-one-record recall each rise by
`0.016666`. Full+contained and >=90% recall do not fall because every parent
record is protected. Both coverage means and k-mer recall improve. The pass
adds 32 records without adding gene groups; 31 are truth-contained and one is
chimeric/uncontained. K-mer precision falls by `0.000032`, while the weighted
chimeric rate falls from `0.072165` to `0.069632` because useful records grow
faster than artifacts.

The four untouched seed2-3 cases reproduce the gain: exact and strict full
recall each rise by `0.015`, both coverage means improve, and full+contained
and >=90% remain unchanged. This is evidence that the rule is not specific to
the seed1 discovery cases.

## Current tool comparison

The common comparison panel is Arabidopsis seed1 plus yeast seed1. External
assembler outputs are the fresh common-input reruns retained from Cycle 947;
their inputs and evaluator are unchanged. MinTx default resources are the
median of three new Cycle 948 repeats. `MinTx default` means the current
recall-oriented product default, formerly called risky; `MinTx precise` is the
separate `degraded-recall` profile.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 948 | **MinTx default (recall-oriented)** | 0.130000 | 0.150000 | **0.630000** | **0.630000** | **0.767636** | **0.762693** | 184 | 100 | **10** | **0.054348** | **13** | **0.999829** | 0.860325 | **5.16** | **67.1** |
| 948 | MinTx precise | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | 5 | 0.042017 | 5 | 1.000000 | 0.820913 | 2.85 | 52.6 |
| 948 | MinTx default, singleton-tip OFF | 0.110000 | 0.130000 | **0.630000** | **0.630000** | 0.766899 | 0.761980 | 169 | 100 | **10** | 0.059172 | **13** | **0.999829** | 0.859463 | 4.87 | 65.4 |
| 948 | rnaSPAdes | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | 85 | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 948 | Trinity | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 948 | RNA-Bloom | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1391.6 |

Cycle 948 raises MinTx default above RNA-Bloom on exact and strict full recall
while preserving its lead on full+contained, >=90%, both coverage means,
artifact rates, speed, and RAM. Trinity still leads exact recall by `0.01`,
strict full recall by `0.04`, and k-mer recall. Therefore this is a strong
Pareto improvement, but not yet an overall SOTA claim.

## Resource tradeoff

| Cycle | paired seed1 MinTx profile | repeated runs | median seconds | median max RSS MB | speed vs rnaSPAdes | RAM vs rnaSPAdes |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 947 | default, singleton-tip OFF | 3 | 4.87 | 65.4 | 1.65x faster | 43% lower |
| 948 | **default, singleton-tip ON** | 3 | 5.16 | 67.1 | 1.56x faster | 42% lower |

The bounded graph walk adds about 6% elapsed time and 3% peak RSS relative to
Cycle 947 on this small paired panel. All three repeats produced identical
Arabidopsis and yeast FASTA hashes.

## Verification

- `cargo fmt --check`
- `git diff --check`
- `cargo test --release`: 414 passed
- selected Python evaluator and leaderboard suites: 34 passed
- `cargo build --release`
- six release assemblies and truth evaluations completed successfully
- three fresh paired seed1 resource repeats produced identical FASTA hashes
- explicit singleton-tip opt-out hashes match Cycle 947 default for both
  Arabidopsis and yeast
- `MinTx precise` hashes match Cycle 947 for both species
- single-end summary reports proper-mate selection, additive rescue, and
  singleton-tip completion all disabled

## Artifacts

- accepted six-case outputs: `work/cycle944-generalization/cycle948-final-accepted/`
- repeated resource runs: `work/cycle944-generalization/cycle948-perf/`
- precise, opt-out, and single-end checks:
  `work/cycle944-generalization/cycle948-profile-check/`
- exploratory and ordering checks:
  `work/cycle944-generalization/cycle948-additive-tip/` and
  `work/cycle944-generalization/cycle948-final-verified/`
