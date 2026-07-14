# Cycle 952: second-order singleton rejoin

## Objective

Cycle 951 left Arabidopsis seed1 transcript `AT4G29950.3` split across a
low-support same-gene branch and a retained cross-group path. This cycle tests
whether MinTx can reconnect that evidence through a unique read-k-mer walk,
without using the truth sequence and without broadly admitting ambiguous
paths.

The actual MinTx default remains the recall-first profile formerly called
risky (`degraded-recall-full-chase-noisy`). `MinTx precise` remains the
separate conservative `degraded-recall` profile. Swiss-Prot guidance is off in
all results below.

## Implementation

The default paired noisy profile now considers a second-order singleton
rejoin only when all of the following truth-free gates hold:

- the extension candidate has raw proper-mate support at least `4`, exactly
  one native source record, and no foreign-gene source;
- the retained cross-group container has raw support at least `32`, at least
  eight times the extension support, exactly two native sources, and exactly
  one foreign-gene source;
- extension and container have the same inferred gene and component and share
  the extension source at the container terminal;
- the shared terminal is at least 100 bases, the extension contributes at
  least 50 new bases, and the remaining container contributes at least 500;
- a nonbranching read-k-mer walk reaches the container remainder within 80
  edges, uses at most 31 singleton edges, and contains at least one singleton
  edge.

Only one proposal may be emitted per retained container. Existing sequence
containment and canonical deduplication still apply, and the low-support raw
parent is not emitted. The direct ablation is
`--no-continuous-full-proper-mate-second-order-singleton-rejoins`.

## Targeted Result

For `AT4G29950.3`, the extension candidate has raw support `4`; the retained
container has support `128`. They share 427 terminal bases, the extension adds
155 bases, and a unique 35-edge walk with 23 singleton edges reconnects the
remaining container. The emitted 3,329-base `MinTx_c0_g1_i3` contains the
complete 3,071-base truth at offset 60 and has a 198-base right overhang.

On Arabidopsis seed1, strict full, full+contained, and 90% single-record
recall each gain `0.02`; mean best single-record coverage gains `0.017219`.
Chimeric count remains `10`. Records and truth-supported uncontained records
each increase by one, while k-mer precision changes from `0.999660` to
`0.999662` and k-mer recall gains `0.005046`. Disabling only the new rule
restores the Cycle 951 FASTA byte for byte.

Across the eight evaluated cases, extension candidates / eligible pairs /
accepted rejoins / emitted records are:

- Arabidopsis seeds 1/2/3: `155/1/1/1`, `117/0/0/0`, `119/0/0/0`;
- yeast seeds 1/2/3: `72/0/0/0`, `81/0/0/0`, `73/0/0/0`;
- human seed1: `252/0/0/0`;
- mouse seed1: `505/0/0/0`.

The other five core cases and both mammalian holdouts are byte-identical to
Cycle 951. Arabidopsis and yeast precise outputs are also byte-identical.

## Six-case Default Panel

This is Cycle 952 MinTx default over three Arabidopsis and three yeast seeds.
Seconds are summed single-run wall times; RSS is the largest single-case peak.

| Cycle | profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 952 | MinTx default (recall-first; formerly risky) | 0.136667 | 0.166667 | 0.650000 | 0.620000 | 0.779812 | 0.779217 | 523 | 294 | 36 | 0.068834 | 47 | 0.999709 | 0.859354 | 14.46 | 71.2 |

## Current Tool Comparison

The common comparison panel is Arabidopsis seed1 plus yeast seed1. MinTx
default quality comes from fresh Cycle 952 final-binary runs. Its resource row
uses the sum of per-species medians from three fresh repeats and the larger
median RSS. Precise and external assemblies are unchanged on the same inputs;
their current evaluator/resource rows are retained.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 952 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.680000** | **0.680000** | **0.770159** | **0.786774** | 189 | 100 | 10 | 0.052910 | 16 | 0.999831 | 0.864476 | 4.62 | 69.5 |
| 952 | MinTx precise | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 952 | rnaSPAdes | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 952 | Trinity | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 952 | RNA-Bloom | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1391.6 |

`*` RNA-Bloom headers do not expose Trinity-style gene groups; `5` is the
available component-like fallback and is not directly comparable.

MinTx default now ties Trinity on exact sequence and strict full recall, while
leading full+contained recall, 90% single-record recall, both coverage means,
chimeric artifacts, uncontained artifacts, speed, and RAM. Trinity still has
substantially higher global truth k-mer recall. MinTx precise remains a
separate lower-artifact, lower-resource point rather than the default.

## Mammalian Holdouts

Neither holdout emits a second-order rejoin, and both FASTAs are unchanged.

| Cycle | external case | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 952 | human seed1 | 0.000000 | 0.020000 | 0.080000 | 0.060000 | 0.133325 | 0.137340 | 25 | 10 | 6 | 0.240000 | 7 | 1.000000 | 0.874856 | 21.14 | 118.7 |
| 952 | mouse seed1 | 0.000000 | 0.000000 | 0.040000 | 0.020000 | 0.220234 | 0.202243 | 36 | 15 | 12 | 0.333333 | 12 | 0.999292 | 0.737849 | 5.52 | 70.4 |

## Pareto Decision

The new default point is accepted. It closes the common-panel strict-full gap
to Trinity with no added chimeric record or meaningful runtime cost, while its
latest measured RAM remains well below every external tool. The price is one
extra truth-supported uncontained record. Seven independent cases do not fire,
but one positive case is still limited evidence of sensitivity and
generalization; broader panels remain necessary before calling the rule
broadly validated. The precise point remains unchanged.

## Verification

- `cargo fmt --check`
- `cargo check`
- `git diff --check`
- full `cargo test --release`: 417/417 passed
- selected Python evaluator/profile/leaderboard/render tests: 31/31 passed
- six final-binary core assemblies and truth evaluations
- human and mouse final-binary assemblies and truth evaluations
- three fresh common-panel resource repeats with deterministic FASTA hashes
- direct opt-out restores the Cycle 951 Arabidopsis seed1 FASTA byte for byte
- all non-target core/holdout outputs and both precise outputs match Cycle 951

## Artifacts

- final core and holdout runs:
  `work/cycle944-generalization/cycle952-final-candidate/`
- three-repeat resource runs:
  `work/cycle944-generalization/cycle952-perf/`
- opt-out and targeted diagnostics:
  `work/cycle944-generalization/cycle952-second-order-singleton-native/`
- precise profile checks:
  `work/cycle944-generalization/cycle952-profile-check/`
