# Cycle 950: multi-corroborated source2 terminal rescue

## Decision

Cycle 950 promotes a narrowly gated terminal rescue for a proper-mate path
that uses exactly two native source records. The rescue is enabled only in the
paired-end, recall-oriented `MinTx default`
(`degraded-recall-full-chase-noisy`). `MinTx precise` remains the separate
conservative `degraded-recall` profile and is byte-identical to Cycle 949.

The first source2 prototype was too permissive: it completed one useful
Arabidopsis path, but also added a 2,171-base mouse record that improved no
recovery metric and increased both chimeric and uncontained counts. The new
rule moves corroboration before final candidate compaction and accepts a raw
candidate only when all of the following truth-free conditions hold:

- fractional proper-mate support is at least 30,000,000;
- the path has exactly two native source records and a bounded singleton-tip
  completion;
- at least two distinct, shorter, sequence-contained raw candidates from the
  same inferred gene have at least 95% of the target support;
- the target and corroborators represent at least two orientation-canonical
  native source paths; and
- the selected output candidate produces the same completed sequence that was
  approved on the raw candidate surface.

The completed record is additive to the compacted baseline. Use
`--no-continuous-full-proper-mate-singleton-tip-source2-ladders` to disable
only this Cycle 950 rescue while retaining the older source1 singleton-tip
completion. `--continuous-full-candidates-out` writes the pre-compaction
component-spanning candidate FASTA with candidate index, inferred gene,
proper-mate support, and source-path members for future residual diagnosis.

## Positive record

Only Arabidopsis seed1 passes the new gate. Raw candidate 109 is supported by
two shorter nested candidates, including a second native source path. Its
one-base completion converts `AT3G48330.1` from a terminal partial to strict
full recovery.

The emitted record is 1,033 bases and contains the complete 1,023-base truth.
All 1,009 canonical record k-mers are truth-supported, k-mer precision is
`1.0`, and it has zero novel k-mers. Because it has ten bases of truth-backed
overhang, the evaluator labels the record `contains_truth` rather than
`truth_contained`; this raises the broad `uncontained` count by one while
leaving the chimeric count unchanged.

## Aggregate quality

The fixed six-case panel contains Arabidopsis and yeast seeds 1-3. Recovery
and k-mer rates are macro-averaged, count columns are summed, chimeric rate is
record-weighted, seconds are summed, and RSS is the maximum single run.

| Cycle | scope/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 949 | all 6, source2 OFF | **0.136667** | 0.156667 | 0.640000 | 0.610000 | **0.779812** | 0.772031 | **520** | 294 | 36 | 0.069231 | **44** | **0.999708** | 0.858325 | 15.29 | **68.7** |
| 950 | all 6, **source2 ON** | **0.136667** | **0.160000** | **0.643333** | **0.613333** | **0.779812** | **0.773014** | 521 | 294 | 36 | **0.069098** | 45 | **0.999708** | **0.858337** | **14.88** | 69.2 |
| 949 | holdout 4, source2 OFF | **0.135000** | **0.155000** | **0.635000** | **0.590000** | **0.784638** | **0.775438** | **334** | 194 | 26 | **0.077844** | **31** | **0.999648** | **0.856793** | 9.84 | **68.7** |
| 950 | holdout 4, **source2 ON** | **0.135000** | **0.155000** | **0.635000** | **0.590000** | **0.784638** | **0.775438** | **334** | 194 | 26 | **0.077844** | **31** | **0.999648** | **0.856793** | 9.98 | 69.2 |

The four seed2-3 holdouts are byte-identical to Cycle 949. The new rule
therefore changes only its intended seed1 residual on this panel. The full
six-case trade is `+0.003333` strict full, full+contained, and >=90% recall,
plus `+0.000983` mean best-record coverage, for one truth-containing
overhang record. Mean transcript coverage, exact recall, chimeric count, and
k-mer precision do not regress.

## Current tool comparison

The common comparison panel is Arabidopsis seed1 plus yeast seed1. MinTx
default quality comes from fresh final-binary Cycle 950 runs; its resource
figures are the sum of per-species medians from three fresh repeats and the
larger median RSS. MinTx precise was rerun and re-evaluated with the final
binary; its unchanged Cycle 949 resource medians are reused. External rows
reuse the fresh common-input assemblies because their inputs and evaluator
are unchanged.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 950 | **MinTx default (recall-oriented)** | **0.140000** | 0.170000 | **0.660000** | **0.660000** | **0.770159** | **0.768165** | 187 | 100 | **10** | **0.053476** | **14** | **0.999830** | 0.861426 | **5.14** | **66.7** |
| 950 | MinTx precise | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | 5 | 0.042017 | 5 | **1.000000** | 0.820913 | 2.85 | 52.6 |
| 950 | rnaSPAdes | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 950 | Trinity | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 950 | RNA-Bloom | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1391.6 |

`*` RNA-Bloom headers do not expose Trinity-style gene groups; `5` is the
available component-like fallback and is not directly comparable.

MinTx default now closes its strict-full gap to Trinity from `0.03` to `0.02`.
It leads full+contained recall, >=90% single-record recall, both coverage
means, artifact counts/rates, speed, and RAM, and ties Trinity on exact
sequence recall. Trinity still leads strict full and k-mer recall, so the
overall SOTA objective remains open.

## Generalization audit

Arabidopsis seed1 was the positive design case, and mouse seed1 supplied the
known negative counterexample; mouse is therefore a regression target rather
than an independent holdout. Arabidopsis/yeast seeds 2-3 and human seed1 were
not used to design the nested-ladder rule. No source2 record is emitted on any
of them. Mouse exposes four raw source2 singleton-tip candidates, but none has
the required two-candidate, multi-path ladder, so its output is byte-identical
to Cycle 949.

| Cycle | external case | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 950 | human seed1 | 0.000000 | 0.020000 | 0.080000 | 0.060000 | 0.133325 | 0.137340 | 25 | 10 | 6 | 0.240000 | 7 | **1.000000** | **0.874856** | 20.98 | 116.1 |
| 950 | mouse seed1 | 0.000000 | 0.000000 | 0.040000 | 0.020000 | 0.220234 | 0.202243 | 36 | 15 | 12 | 0.333333 | 12 | 0.999292 | 0.737849 | **5.36** | **63.4** |

## Verification

- `cargo fmt --check`
- `cargo check`
- `git diff --check`
- targeted singleton-tip and default-profile Rust tests
- full `cargo test --release`
- selected Python evaluator/profile/leaderboard tests
- six final-binary panel assemblies and truth evaluations
- human and mouse final-binary assemblies and truth evaluations
- three fresh common-panel resource repeats with deterministic FASTA hashes
- source2 opt-out restores the Cycle 949 Arabidopsis FASTA byte for byte
- default and source2-off mouse FASTAs both match Cycle 949 byte for byte
- precise and single-end outputs match Cycle 949 byte for byte

## Artifacts

- final six-case and human/mouse outputs:
  `work/cycle944-generalization/cycle950-final-candidate/`
- three-repeat resource runs:
  `work/cycle944-generalization/cycle950-perf/`
- default, source2-off, precise, and single-end checks:
  `work/cycle944-generalization/cycle950-profile-check/`
- candidate-surface and rejected-prototype diagnostics:
  `work/cycle944-generalization/cycle950-candidate-surface/` and
  `work/cycle944-generalization/cycle950-nested-ladder-prototype/`
