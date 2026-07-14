# Cycle 949: final-incumbent terminal completion

## Decision

Cycle 949 adds a bounded, additive terminal-completion pass for records that
survive final compaction as incumbents. It is enabled only for paired-end
`MinTx default`, the recall-oriented
`degraded-recall-full-chase-noisy` profile. `MinTx precise` remains the
separate conservative `degraded-recall` profile and is unchanged.

The pass examines each final incumbent against the canonical read k-mer graph.
It appends a completed variant only when all of the following hold:

- exactly one end has an extension and the other is already a dead end;
- every added k-mer has count at least two;
- every branch is unique or the best branch has at least four times the
  support of the runner-up;
- the path is acyclic, reaches a dead end, and adds 32-128 bases;
- the completed sequence is not already contained in the output in either
  orientation.

The incumbent parent is retained, so a terminal hypothesis cannot remove an
already recovered partial isoform. Use
`--no-continuous-full-final-incumbent-dominant-terminal-variants` to restore
Cycle 948 behavior.

## Generalization decision

An initially tested second-source proper-mate rescue improved Arabidopsis
seed1, but it was rejected before commit. On the independent mouse seed1
holdout it added one 2,171-base record without changing any recovery or
coverage metric: records rose `36 -> 37`, chimeric records `12 -> 13`, and
uncontained records `12 -> 13`. Adding a length or one-base-tip threshold
after seeing that counterexample would merely fit another panel boundary, so
the entire source2 feature was removed.

The accepted final-incumbent rule emits three records across the six-case
Arabidopsis/yeast panel: Arabidopsis seed1 adds a 32-base prefix,
Arabidopsis seed3 adds a 54-base prefix, and yeast seed1 adds an 80-base
suffix. All three completed records are truth-contained; the yeast record is
an exact full transcript. It emits no record on Arabidopsis seed2, yeast
seed2/3, human seed1, or mouse seed1.

## Aggregate quality

The fixed panel contains Arabidopsis and yeast simulation seeds 1-3. Seeds
2-3 and the human/mouse cases were not used to select the 32-128-base topology.
Recovery and k-mer rates are macro-averaged; count columns are summed and
chimeric rate is record-weighted. Times are summed and RSS is the maximum
across the included runs.

| Cycle | scope/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 948 | all 6, completion OFF | 0.133333 | 0.153333 | 0.633333 | 0.603333 | 0.778771 | 0.770990 | 517 | 294 | 36 | 0.069632 | 44 | **0.999708** | 0.857801 | 15.88 | 69.7 |
| 949 | all 6, **default completion ON** | **0.136667** | **0.156667** | **0.640000** | **0.610000** | **0.779812** | **0.772031** | 520 | 294 | 36 | **0.069231** | 44 | **0.999708** | **0.858325** | **15.29** | **68.7** |
| 948 | holdout 4, completion OFF | **0.135000** | **0.155000** | **0.635000** | **0.590000** | 0.784339 | 0.775139 | **333** | 194 | 26 | 0.078078 | 31 | **0.999647** | 0.856539 | 10.11 | 69.7 |
| 949 | holdout 4, **default completion ON** | **0.135000** | **0.155000** | **0.635000** | **0.590000** | **0.784638** | **0.775438** | 334 | 194 | 26 | **0.077844** | 31 | **0.999648** | **0.856793** | **9.84** | **68.7** |

Across all six cases, exact, strict full, full+contained, >=90% recovery,
both coverage means, and k-mer recall improve. Chimeric and uncontained counts
remain exactly unchanged. The seed2-3 holdout independently gains both
coverage means and k-mer recall without adding an artifact. Runtime changes
are within small-panel noise rather than evidence of a speed improvement.

## Current tool comparison

The common comparison panel is Arabidopsis seed1 plus yeast seed1. External
assembler rows reuse the fresh common-input Cycle 947 runs because the inputs
and evaluator are unchanged. MinTx default resources are medians of three new
Cycle 949 repeats. `MinTx default` below is the current recall-oriented product
default, formerly called risky; `MinTx precise` is a distinct conservative
profile.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 949 | **MinTx default (recall-oriented)** | **0.140000** | 0.160000 | **0.650000** | **0.650000** | **0.770159** | **0.765215** | 186 | 100 | **10** | **0.053763** | **13** | **0.999830** | 0.861388 | **5.15** | **66.1** |
| 949 | MinTx precise | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | 5 | 0.042017 | 5 | **1.000000** | 0.820913 | 2.85 | 52.6 |
| 949 | rnaSPAdes | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 949 | Trinity | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 949 | RNA-Bloom | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1391.6 |

`*` RNA-Bloom headers do not expose Trinity-style gene groups; `5` is the
available component-like fallback and is not directly comparable.

MinTx now ties Trinity for the best exact-sequence recall and remains the
leader in full+contained, >=90% single-record recall, both coverage means,
artifact counts/rates, speed, and RAM. Trinity still leads strict full recall
by `0.03` and k-mer recall by `0.098346`; therefore an overall SOTA claim is
still not justified. Relative to rnaSPAdes, MinTx default is 1.57x faster and
uses about 43% less peak RAM on this panel.

## External holdout audit

Human and mouse seed1 are from the pre-existing four-species panel and were
not used to design the accepted rule. The default and explicit completion-OFF
FASTA hashes are identical for both because the rule emits zero records.

| Cycle | holdout | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 949 | human seed1 | 0.000000 | 0.020000 | 0.080000 | 0.060000 | 0.133325 | 0.137340 | 25 | 10 | 6 | 0.240000 | 7 | **1.000000** | **0.874856** | 21.59 | 111.0 |
| 949 | mouse seed1 | 0.000000 | 0.000000 | 0.040000 | 0.020000 | **0.220234** | **0.202243** | 36 | 15 | 12 | 0.333333 | 12 | 0.999292 | 0.737849 | **5.32** | **70.9** |

These low absolute human/mouse recovery values are properties of this older
quick panel and are not used for the tool leaderboard. Their role here is an
out-of-design-distribution false-positive check.

## Verification

- `cargo fmt --check`
- `git diff --check`
- `cargo test --release`: 415 passed
- selected Python evaluator/profile/leaderboard suites: 34 passed
- `cargo build --release`
- six release assemblies and truth evaluations completed successfully
- human and mouse external-holdout assemblies and evaluations completed
- three fresh paired seed1 resource repeats produced identical FASTA hashes
- explicit completion opt-out hashes match Cycle 948 default for both species
- `MinTx precise` hashes match Cycle 948 for both species
- single-end hash matches Cycle 948 and reports the completion pass disabled

## Artifacts

- accepted six-case outputs:
  `work/cycle944-generalization/cycle949-final-accepted/`
- repeated resource runs: `work/cycle944-generalization/cycle949-perf/`
- precise, opt-out, and single-end checks:
  `work/cycle944-generalization/cycle949-profile-check/`
- human/mouse external holdout:
  `work/cycle944-generalization/cycle949-external-holdout/`
- rejected source2 exploration:
  `work/cycle944-generalization/cycle949-corroborated-source2-tip/`
