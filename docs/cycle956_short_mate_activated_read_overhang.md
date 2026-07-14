# Cycle 956: mate-activated short-incumbent read overhangs

## Goal

Convert already retained short partial records toward full transcripts without
adding output records or admitting the unsafe short extensions exposed by the
Cycle 954 loose-incumbent probe.

The actual MinTx default remains the recall-first profile formerly called
risky (`degraded-recall-full-chase-noisy`). `MinTx precise` remains the
separate conservative `degraded-recall` profile. Swiss-Prot guidance is off in
every comparison row.

## Diagnosis

Increasing the Cycle 955 sparse read-overhang iteration cap from four to eight
did not improve exact, strict-full, full+contained, or >=90% recall. It only
added 0.000142 mean transcript coverage, 0.000286 mean best-record coverage,
and 0.000035 k-mer recall across the six degraded core cases, so the larger
cap was rejected.

The earlier loose selector admitted 24 additional short native incumbents.
Only five had an overhang read whose paired mate also shared a source-record
canonical k-mer. This separated the useful yeast seed3 completion from the
known yeast seed2 loose-selector artifact. A prototype that required this
mate evidence only for the first extension, then resumed the existing strict
read-overhang chain, improved four of six cases without changing artifact
counts.

## Implementation

The default noisy profile now admits a native-incumbent record shorter than
`observed_read_length + 50` bases only when all of the following hold:

- it is at least the 50-base exact-overlap anchor length;
- it is a longest record in its inferred gene group;
- an exact terminal-overhang read passes the existing support, conflict, solid
  raw-read k-mer, and 100-base-per-side limits; and
- that read's paired mate shares at least one canonical assembly-k k-mer with
  the unextended source record.

After this first mate-backed activation, the record can continue through the
same maximum-four-pass exact-overhang chain used for long incumbents. This is
important because the first read frequently exposes the anchor needed by the
next read. The stage changes sequences in place and never adds a record or
changes a MinTx gene/isoform ID.

The assembler default can be disabled with
`--no-continuous-full-final-incumbent-short-mate-read-overhangs`. Direct
`mintx stitch` use remains explicit through
`--component-spanning-final-incumbent-short-mate-read-overhangs`. Stitch
summaries report whether the feature was enabled and the short eligible and
mate-activated record counts.

## Generalization result

Five records activate across the six 50-transcript, 10,000-fragment degraded
core cases. The final Rust sequences match the accepted Python full-chain
prototype in every case.

| Cycle | dataset | short eligible | mate activated | activated record(s) and total extension |
|---:|---|---:|---:|---|
| 956 | Arabidopsis seed1 | 6 | 0 | none |
| 956 | Arabidopsis seed2 | 5 | 2 | `g35`: 112 bp; `g38`: 110 bp |
| 956 | Arabidopsis seed3 | 4 | 1 | `g37`: 85 bp |
| 956 | yeast seed1 | 4 | 1 | `g53`: 52 bp |
| 956 | yeast seed2 | 2 | 0 | none |
| 956 | yeast seed3 | 4 | 1 | `g58`: 72 bp |

Across all six cases, exact sequence and strict full recall remain 0.140000
and 0.170000. Full+contained improves from 0.726667 to 0.730000, mean
transcript coverage from 0.791217 to 0.791729, and k-mer recall from 0.877776
to 0.878524. Mean best single-record coverage remains 0.791198 because the
yeast seed3 gain completes a multi-record interval rather than one record.
Records (523), gene groups (294), chimeric records (36), chimeric rate
(0.068834), and uncontained records (47) are unchanged. K-mer precision moves
from 0.999713764 to 0.999714064.

The two GENCODE holdouts are exact no-ops: human and mouse each have zero
short eligible records and remain byte-identical to Cycle 955. Two independent
fresh-RNA Arabidopsis and yeast cases also have zero short eligible records and
are byte-identical with the feature enabled or disabled.

## Current tool comparison

This is the fixed common Arabidopsis seed1 plus yeast seed1 panel. Cycle 956
MinTx default is a current release-binary rerun. Its resource values are the
sum of three-run mean times and the larger three-run mean peak RSS. MinTx
precise was rerun and is byte-identical to Cycle 955; its fixed resource
measurement and the unaffected external-tool artifacts are retained.
RNA-Bloom gene groups are parser-derived and are not directly comparable with
native gene IDs.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 956 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.730000** | **0.730000** | **0.778035** | **0.792867** | 189 | 100 | 10 | 0.052910 | 16 | 0.999833 | 0.877999 | 5.11 | 61.0 |
| 956 | MinTx precise | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 956 | rnaSPAdes | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 956 | Trinity | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 956 | RNA-Bloom | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1391.6 |

MinTx default still ties Trinity for exact and strict full recall while leading
full+contained, >=90% single-record recall, both coverage means, artifact
rate, speed, and RAM among the recall-oriented rows. Its remaining material
deficit is k-mer recall: 0.877999 versus 0.945043-0.959734 for the external
assemblers. Cycle 956 is therefore a small Pareto improvement in partial
completion, not a solution to the missing-sequence surface.

## Verification

- `cargo fmt --check`
- `cargo check --all-targets`
- `git diff --check`
- full Rust tests: 421/421 passed
- selected evaluator/profile/aggregation/leaderboard/render Python tests:
  32/32 passed
- final Rust output sequence-identical to the accepted Python prototype in all
  six core cases
- dedicated opt-out output byte-identical to Cycle 955 in all six core cases
- MinTx precise byte-identical to Cycle 955 in both common cases
- human, mouse, fresh Arabidopsis, and fresh yeast external checks are exact
  no-ops
- three repeated resource runs per common dataset have one deterministic FASTA
  hash per dataset

Artifacts:

- `work/cycle944-generalization/cycle956-max8/`
- `work/cycle944-generalization/cycle956-short-mate-activated-fullchain/`
- `work/cycle944-generalization/cycle956-final-native/`
- `work/cycle944-generalization/cycle956-short-mate-optout/`
- `work/cycle944-generalization/cycle956-profile-check/`
- `work/cycle944-generalization/cycle956-fresh-holdout/`
- `work/cycle944-generalization/cycle956-default-perf/`

## Decision and next boundary

Promote mate-activated short-incumbent completion in the default noisy profile.
It recovers one additional full+contained transcript and raises coverage and
k-mer recall without adding records or observed artifacts across the tested
panel. The next cycle should target missing sequence that has no exact raw-read
overhang onto a retained record, because iteration count and short-record
eligibility are no longer the dominant boundary.
