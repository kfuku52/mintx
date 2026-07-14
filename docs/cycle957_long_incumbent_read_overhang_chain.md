# Cycle 957: length-gated long-incumbent read-overhang chains

## Goal

Convert retained terminal partials with 112--291 missing bases without adding
records or relaxing the exact raw-read overlap evidence. The actual MinTx
default is the recall-first profile formerly called risky
(`degraded-recall-full-chase-noisy`). `MinTx precise` remains the separate
conservative `degraded-recall` profile. Swiss-Prot guidance is off throughout.

## Diagnosis

The Cycle 956 failure surface contains 21 high-coverage or near-full partials
across the six core cases. Most are one-sided terminal truncations rather than
internal gaps. Two plausible boundaries were tested from the output immediately
before the final incumbent read-overhang stage.

Allowing one mismatch in the 50-base overlap anchor, only when the selected
read's mate shared a source-record canonical k-mer, admitted eight extensions.
It changed no exact, strict-full, full+contained, or >=90% recalls. Across the
six cases it added only 0.000153 mean transcript coverage, 0.000177 mean best
single-record coverage, and 0.000193 k-mer recall, so it was rejected.

The existing exact chain instead had a hard 100-base per-side addition cap.
Raising it to 300 bases without another gate recovered one full+contained and
two >=90% transcripts, but turned a short Arabidopsis record into one additional
chimeric and uncontained record. Requiring paired-mate evidence after 100 bases
did not reject that artifact and also removed the full+contained gain.

The useful long chains began from 707--2,345-base incumbents; the observed
artifact began from a 427-base record. Restricting the larger cap to records
whose initial length is at least four observed read lengths kept every useful
core gain while rejecting the artifact. Four read lengths is 600 bases for the
150-base core reads, leaving margin on both sides of the observed separation.

## Implementation

The default noisy paired-end profile now gives a longest native incumbent a
300-base per-side exact-overhang budget only when its initial sequence length is
at least `4 * observed_read_length`. Other records retain the 100-base cap.

The extension still requires all existing evidence:

- a 50-base exact terminal anchor and at most 140-base exact overlap;
- the existing support and conflicting-branch margin;
- count >=2 for every raw-read k-mer crossing the added sequence;
- at most four sparse read scans; and
- paired-mate source corroboration before a short incumbent is activated.

The stage edits records in place and cannot increase record count. Disable only
the larger long-record budget with
`--no-continuous-full-final-incumbent-long-read-overhangs`. Direct `mintx
stitch` use is explicit with
`--component-spanning-final-incumbent-long-read-overhangs`.

The stitch summary reports the feature state, four-read minimum, 300-base cap,
eligible long records, records that actually crossed 100 bases, and additional
prefix/suffix bases beyond 100. FASTA headers mark affected records with
`read_overhang_long_chain=1`.

## Core result

The six-case 50-transcript/10,000-fragment aggregate is below. Rates and means
are macro-averaged over the six equal-sized truth sets; counts are summed.

| Cycle | profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 957 | **MinTx default (recall-first; formerly risky)** | 0.140000 | 0.170000 | **0.733333** | **0.703333** | **0.792044** | **0.792283** | 523 | 294 | 36 | 0.068834 | 47 | 0.999714 | **0.879923** |

Relative to the input behavior, full+contained rises by 0.003333, >=90%
single-record recall by 0.006667, mean transcript coverage by 0.000315, mean
best single-record coverage by 0.001085, and k-mer recall by 0.001399. Exact,
strict full, records, gene groups, chimeric count/rate, and uncontained count do
not change.

One to three records cross the old 100-base cap per case. The Rust output
sequences match the accepted Python counterfactual in all six cases. The
dedicated opt-out is byte-identical to Cycle 956 in all six cases.

## Generalization checks

Human, mouse, an independent fresh-RNA Arabidopsis simulation, and an
independent fresh-RNA yeast simulation each have zero applicable long-chain
extension and remain byte-identical. The two common precise-profile reruns are
also byte-identical, confirming that the change is confined to the noisy
recall-first product profile.

## Current tool comparison

This is the fixed common Arabidopsis seed1 plus yeast seed1 panel. Cycle 957
MinTx default is a fresh release-binary rerun. Resource values are the sum of
three-run mean times and the larger three-run mean peak RSS. The current precise
profile was rerun and is byte-identical; its fixed resource measurement and the
unchanged external-tool artifacts are retained. RNA-Bloom gene groups are
parser-derived and are not directly comparable with native gene IDs.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 957 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.730000** | **0.730000** | **0.778211** | **0.793551** | 189 | 100 | 10 | 0.052910 | 16 | 0.999833 | 0.878977 | **5.25** | **64.9** |
| 957 | MinTx precise | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 957 | rnaSPAdes | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 957 | Trinity | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 957 | RNA-Bloom | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1391.6 |

MinTx default still ties Trinity for exact and strict-full recall and leads the
common panel in full+contained, >=90% recall, both coverage means, artifact
rate, speed, and RAM among the recall-oriented rows. Its main remaining deficit
is broad sequence recovery: k-mer recall is 0.878977 versus 0.942979--0.959734
for the external assemblers.

## Verification

- `cargo fmt --check`
- `cargo check --all-targets`
- full Rust tests: 422/422 passed
- evaluator/profile/aggregation/leaderboard/failure-summary Python tests:
  31/31 passed
- `git diff --check`
- final Rust sequences match the accepted prototype in all six core cases
- dedicated opt-out is byte-identical to Cycle 956 in all six core cases
- human, mouse, fresh Arabidopsis, fresh yeast, and both precise reruns are
  byte-identical
- three resource runs per common dataset have one deterministic FASTA hash

Artifacts:

- `work/cycle944-generalization/cycle957-failure-surface/`
- `work/cycle944-generalization/cycle957-exact300-long4-from-pre/`
- `work/cycle944-generalization/cycle957-final-native/`
- `work/cycle944-generalization/cycle957-long-optout/`
- `work/cycle944-generalization/cycle957-native-holdout/`
- `work/cycle944-generalization/cycle957-default-perf/`

## Decision and next boundary

Promote the length-gated exact long-incumbent chain. It converts one additional
full+contained transcript and two additional >=90% transcripts on the broad
core panel without changing observed artifact counts or any independent
holdout. Approximate overlap remains rejected.

The remaining near-full surface is no longer explained by iteration count,
short-record eligibility, exact-anchor mismatch, or the 100-base cap. The next
cycle should target terminal sequence for which no retained record has a raw
read that crosses its current boundary, using bounded mate-thread or graph-walk
evidence rather than relaxing sequence identity.
