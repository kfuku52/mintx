# Cycle 959: complete long tails past short opposite tips

## Goal

Convert already selected partial transcripts into more complete records without
increasing output count or admitting new unphased combinations. `MinTx default`
is the recall-first `degraded-recall-full-chase-noisy` product profile, formerly
called risky. It is separate from conservative `MinTx precise`
(`degraded-recall`). Swiss-Prot guidance is off throughout.

## Diagnosis and counterfactual

Cycle 958 left 13 final native incumbents for which a count-supported dominant
walk reached a dead end on both sides, but the existing two-sided completion
rules did not apply. Twelve of the 13 possible long-side completions were
truth-contained. The one artifact was the broadest opposite-tip case.

A 420-variant append/replacement counterfactual sweep selected the narrow
`min100-opp24-replace` boundary at `k=25`:

- the useful side adds at least `4*k` and at most 300 bases;
- the opposite dead-end tip has 1 through `k-1` bases;
- both walks retain the existing count >=2 and 4:1 branch-dominance rule; and
- only the long side is used to replace the incumbent in place.

The selected counterfactual produced ten nonredundant completions, all
truth-contained. Appending those completions gave identical quality but added
ten records, so append was Pareto-dominated by replacement.

An initial implementation before the final output filters lost records in
yeast seeds 2 and 3 because downstream family filters reinterpreted the longer
records. That placement was rejected. The promoted implementation runs only
after every existing rejection and read-overhang stage.

## Implementation

The final-incumbent dominant-terminal stage now performs one additional,
profile-gated pass:

- only native selected incumbents with `selection_source=incumbent` qualify;
- both terminal walks must end unambiguously under the existing graph rule;
- one side must satisfy the `4*k` through 300-base long-tail range;
- the opposite side must be a 1 through `k-1`-base short tip;
- the short tip is not joined;
- the long completion replaces its source record and preserves its ID; and
- a completion already represented by another output, its reverse complement,
  or an identical sequence is rejected.

The FASTA header records the side, added bases, opposite-tip length, and
original record. Stitch summaries expose candidate, replacement, and redundant
counts. The existing dominant-terminal flag is off in `MinTx precise`, so this
new pass affects current default only.

## Six-case result

The Arabidopsis/yeast three-seed aggregate uses six equal 50-transcript truth
sets. Rates and coverage values are macro-averaged; counts are summed. Runtime
is the sum of six serial release runs and RAM is their largest peak RSS.

| Cycle | profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 959 | **MinTx default (recall-first; formerly risky)** | 0.140000 | 0.170000 | **0.740000** | **0.716667** | **0.793419** | **0.794311** | 525 | 294 | 36 | 0.068571 | 47 | 0.999715 | **0.881871** | 15.03 | 71.1 |

Relative to Cycle 958, full+contained rises by 0.003333, >=90% single-record
recall by 0.006667, mean transcript coverage by 0.000928, mean best one-record
coverage by 0.001195, and k-mer recall by 0.001928. Exact and strict-full
recall are unchanged. Records, gene groups, chimeric count/rate, uncontained
count, and effectively k-mer precision are unchanged.

Across the six cases, the pass saw 20 raw candidates, replaced ten records, and
rejected ten redundant completions. The release Rust sequence multiset exactly
matches the accepted counterfactual in every case. All ten emitted replacement
records are truth-contained.

## Generalization checks

The following eight independent default cases emit zero candidate and are
sequence-multiset identical to Cycle 958:

- human seeds 1 through 3;
- mouse seeds 1 through 3;
- fresh-RNA Arabidopsis; and
- fresh-RNA yeast.

Common-panel Arabidopsis and yeast `MinTx precise` reruns also emit zero
candidate and are sequence-multiset identical to Cycle 958. These are no-op
checks, not evidence that the positive conversion rate transfers to every
species; they do show that the narrow trigger did not perturb ten independent
default/precise outputs.

## Current tool comparison

This fixed panel combines common Arabidopsis seed 1 and yeast seed 1. Cycle 959
default is a fresh release-binary rerun. Precise and external-tool quality
results are retained from unchanged fixed artifacts. Resource values are the
sum of three-run mean times and the larger three-run mean peak RSS. RNA-Bloom
gene groups are parser-derived and not directly comparable with native IDs.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 959 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.740000** | **0.740000** | **0.780184** | **0.795372** | 189 | 100 | 10 | 0.052910 | 16 | 0.999833 | 0.882851 | **5.16** | **66.1** |
| 959 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 959 | rnaSPAdes | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 959 | Trinity | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 959 | RNA-Bloom | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1391.6 |

On this panel, MinTx default ties Trinity for exact and strict-full recall and
leads all compared tools in full+contained, >=90% one-record recall, and both
coverage means. It also remains faster and lower-RAM than rnaSPAdes while
keeping far fewer chimeric and uncontained records than every external tool.
Its clear remaining deficit is broad sequence recovery: k-mer recall is
0.882851 versus 0.942979 through 0.959734 for the external assemblers.

Default runtime is 2.76 seconds for Arabidopsis and 2.40 seconds for yeast,
summed to 5.16 seconds. The larger three-run mean peak RSS is 66.1 MB. This is
0.23 seconds slower than the Cycle 958 measurement, but still 1.56x faster and
1.74x lower-RAM than rnaSPAdes on the same resource panel.

## Verification

- `cargo fmt --check`
- `cargo check --all-targets`
- full Rust tests: 425/425 passed
- selected evaluator/profile/aggregation/leaderboard/failure Python tests:
  61/61 passed
- release build succeeded
- release Rust output matches the accepted counterfactual in all six core cases
- all eight default holdouts and both precise reruns are sequence-identical to
  Cycle 958
- three common-panel resource runs per dataset have one deterministic FASTA
  hash
- `git diff --check`

Artifacts:

- `work/cycle944-generalization/cycle959-failure-surface/`
- `work/cycle944-generalization/cycle959-branch-walk-diagnostic/`
- `work/cycle944-generalization/cycle959-opposite-short-tip-probe/`
- `work/cycle944-generalization/cycle959-short-tip-counterfactual/`
- `work/cycle944-generalization/cycle959-final-post/`
- `work/cycle944-generalization/cycle959-final-holdout/`
- `work/cycle944-generalization/cycle959-final-expanded-holdout/`
- `work/cycle944-generalization/cycle959-six-perf/`
- `work/cycle944-generalization/cycle959-default-perf/`

## Decision and next boundary

Promote the final in-place short-opposite-tip completion. It converts ten
already selected partials, improves full+contained and >=90% recall, and does
not change output count or measured artifact counts. Its narrow gate also
leaves all available default holdouts and the precise profile untouched.

The next boundary should target k-mer recall and strict full recovery without
relaxing this gate. Candidate directions are fragment-phased terminal recovery
and sequence-supported replacement of partials that do not expose this
specific short-opposite-tip topology.
