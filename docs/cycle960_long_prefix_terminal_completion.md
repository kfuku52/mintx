# Cycle 960: long 5-prime terminal completion

## Goal

Convert selected partial transcripts whose missing degraded 5-prime sequence is
longer than the Cycle 959 terminal limit, while preserving output count and the
artifact Pareto position. `MinTx default` means the option-free recall-first
`degraded-recall-full-chase-noisy` product profile, formerly called risky. It
is separate from conservative `MinTx precise` (`degraded-recall`). Swiss-Prot
guidance remains off.

## Diagnosis and independent gate validation

The Cycle 959 final records were walked in the canonical read-k-mer graph under
the existing truth-free count >=2 and 4:1 branch-dominance rule. The probe
searched 301 through 1,000 bases beyond selected native incumbents and required
both graph walks to reach a dead end with at most `k-1` bases on the opposite
side.

The first broad probe found eight nonredundant 5-prime candidates in the six
development cases; all eight were contained in a truth transcript. One
nonredundant 3-prime candidate contained a full truth transcript plus extra
sequence and was therefore unsafe. Cycle 960 consequently permits only
5-prime completion. This direction is mechanistically tied to the simulated
3-prime degradation rather than chosen from the identity of a recovered truth.

The simulation command was then reproduced from the fixed seed 1 panel. Its
FASTQ and truth SHA-256 hashes matched exactly with 50 transcripts, 10,000
fragments, 150 bp reads, fragment mean 260, error 0.003, exponential 3-prime
degradation strength 3, and seed 1. Previously unused seeds 4 through 6 were
generated for Arabidopsis and yeast. Three additional nonredundant 5-prime
candidates activated, and all three were truth-contained.

The final truth-free gate is:

- final record is a native selected incumbent;
- source length is at least four observed read lengths;
- the dominant 5-prime walk adds 301 through 1,000 bases;
- the opposite dead-end walk has zero through `k-1` bases;
- every traversed k-mer has read count at least two;
- every branch winner is at least four times the runner-up count; and
- the completed sequence is not already represented by another output or its
  reverse complement.

The four-read-length source floor excludes a 207-base independent yeast source
that otherwise produces only a redundant low-coverage completion. It is a
read-length-relative guard and was fixed before release evaluation.

## Counterfactual result

The in-place replacement counterfactual accepted 11 candidates across the 12
Arabidopsis/yeast cases. Every accepted sequence was truth-contained. It did
not change records, gene groups, chimeric records, or uncontained records in
any case.

| Cycle | panel | cases | replacements | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records delta | chimeric delta | uncontained delta | k-mer precision delta | k-mer recall delta |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 960 | seeds 1-3 | 6 | 8 | +0.000000 | +0.000000 | **+0.010000** | **+0.010000** | +0.001748 | +0.003733 | 0 | 0 | 0 | +0.000003 | **+0.004980** |
| 960 | independent seeds 4-6 | 6 | 3 | +0.000000 | +0.000000 | **+0.003333** | **+0.003333** | +0.000577 | +0.001305 | 0 | 0 | 0 | +0.000001 | **+0.001648** |

The positive transfer to unused seeds is important: the promotion is not based
only on a no-regression holdout. Exact and strict full recall do not move; this
cycle converts partial records across the 90% boundary and recovers missing
sequence without yet reaching either transcript end exactly.

## Implementation

The final incumbent stage now runs a second sequential replacement after the
Cycle 959 short-opposite-tip pass. It follows only the long 5-prime path, keeps
the existing record ID, and records the added length, opposite-tip length, and
original record in the FASTA header. The stitch summary reports gate bounds,
candidate count, replacement count, and redundant-filter count. The stage is
controlled by the existing dominant-terminal profile flag, so `MinTx precise`
does not run it.

The Rust release output sequence multiset matches the accepted Python
counterfactual in all 12 cases. Core runs replace eight records and independent
runs replace three. No candidate activates in human seeds 1-3, mouse seeds
1-3, fresh-RNA Arabidopsis, fresh-RNA yeast, or either common-panel precise
run; all ten outputs are sequence-multiset identical to Cycle 959.

## Six-case result

The fixed six-case aggregate contains Arabidopsis and yeast seeds 1-3. Rates
and coverage means are macro-averaged, counts are summed, runtime is the sum of
six serial release runs, and RAM is the largest peak RSS.

| Cycle | profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 960 | **MinTx default (recall-first; formerly risky)** | 0.140000 | 0.170000 | **0.750000** | **0.726667** | **0.795167** | **0.798045** | 525 | 294 | 36 | 0.068571 | 47 | 0.999718 | **0.886850** | 14.81 | 72.5 |

Relative to Cycle 959, full+contained and >=90% recall each rise by 0.010000,
mean transcript coverage by 0.001748, mean best one-record coverage by
0.003733, and k-mer recall by 0.004980. Exact/full recall, output count, groups,
chimeric count/rate, and uncontained count are unchanged.

## Current tool comparison

This table combines common Arabidopsis seed 1 and yeast seed 1. Cycle 960
default and precise quality are current-release reruns. Precise is
sequence-identical to its Cycle 959 fixed output. External quality rows come
from the unchanged fixed same-read artifacts generated for the current tool
comparison; their resource rows are likewise retained. Default resources are
new three-run means per dataset: seconds are summed and the larger dataset mean
RSS is reported. RNA-Bloom gene groups remain parser-derived.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 960 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.750000** | **0.750000** | **0.782062** | **0.799458** | 189 | 100 | 10 | 0.052910 | 16 | **0.999835** | 0.886325 | **5.01** | 70.6 |
| 960 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | 2.85 | **52.6** |
| 960 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 960 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 960 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

MinTx default ties Trinity for exact and strict-full recall and leads every
compared tool in full+contained recall, >=90% one-record recall, and both
coverage means. It is 1.61x faster and 1.63x lower-RAM than rnaSPAdes while
emitting less than half as many chimeric records. The remaining non-SOTA axis
is broad sequence recovery: MinTx k-mer recall is 0.886325 versus
0.942979-0.959734 for the external assemblers. Precise remains the
low-artifact/low-RAM operating point rather than a synonym for default.

## Verification

- `cargo fmt --check`
- `cargo check --all-targets`
- full Rust tests: 427/427 passed
- selected evaluator, gene/isoform, profile, aggregation, leaderboard,
  rendering, and failure-summary Python tests: 49/49 passed
- release build succeeded
- release output matches the counterfactual in all 12 degraded cases
- all ten human/mouse/fresh/precise checks are sequence-multiset no-ops
- six serial core outputs match the evaluated outputs
- three common-panel resource runs per dataset have one deterministic FASTA
  hash
- `git diff --check`

Artifacts:

- `work/cycle944-generalization/cycle960-long-terminal-probe/`
- `work/cycle960-independent-seeds/`
- `work/cycle944-generalization/cycle960-long-prefix-counterfactual/`
- `work/cycle944-generalization/cycle960-final/`
- `work/cycle944-generalization/cycle960-holdout/`
- `work/cycle944-generalization/cycle960-resource/`
- `work/cycle944-generalization/cycle960-six-resource/`

## Decision and next boundary

Promote the long 5-prime in-place completion. It is a positive-transfer Pareto
improvement: 11 safe replacements across development and independent seeds,
better partial-to-near-full recall and k-mer recall, unchanged output count and
artifact counts, and no changes in ten broader holdouts.

Strict full recall is still unchanged. The next boundary should target the
remaining 5-prime terminal offset after these long completions, but require
fragment-phased or multi-record corroboration rather than relaxing direction,
branch dominance, or source-length guards. The suffix candidate failure shows
that symmetric long extension is not ready for promotion.
