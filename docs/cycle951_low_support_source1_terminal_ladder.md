# Cycle 951: low-support source1 terminal ladder

## Objective

Cycle 950 left `AT4G03450.2` almost complete in Arabidopsis seed1. The best
final record missed three annotated 5-prime bases, while two raw same-gene
proper-mate candidates represented nested versions of the same terminal path.
This cycle tests whether that raw evidence can safely promote a completed
record without emitting the low-support parent candidate.

The actual MinTx default remains the recall-first profile formerly called
risky (`degraded-recall-full-chase-noisy`). `MinTx precise` remains the
separate conservative `degraded-recall` profile.

## Implementation

The default paired noisy profile now admits a raw source1 singleton-tip
completion only when all of the following hold:

- fractional proper-mate support is in `[15,000,000, 20,000,000)`;
- the candidate has exactly one native source and no foreign-gene source;
- the read graph reaches a singleton-tip dead end within 31 added bases;
- at least one shorter same-gene candidate is nested in the target at at least
  95% of its support;
- target and corroborator expose at least two distinct canonical source paths.

The raw low-support parent is not emitted. MinTx materializes only the
terminal-completed sequence and still applies final sequence containment and
deduplication. The direct ablation is
`--no-continuous-full-proper-mate-singleton-tip-source1-short-ladders`.

`--continuous-full-candidates-out` now annotates diagnostic candidates with
`foreign_source_records`, `singleton_tip_variant`, `singleton_tip_side`, and
`singleton_tip_added_bases`. These annotations are diagnostic-only and add no
work to normal runs.

## Targeted result

Arabidopsis seed1 candidate 142 has raw support `59`, fractional support
`16,249,974`, source path `MinTx_c0_g6_i1+`, and a 30-base prefix dead-end
walk. Candidate 188 supplies the nested independent path
`MinTx_c0_g6_i2-` at the same support. The completed candidate contains the
full 2,088-base `AT4G03450.2` truth.

The rule emits one 2,126-base record. On this case, strict full,
full+contained, and 90% single-record recall each improve by `0.02`, mean best
single-record coverage improves by `0.02`, chimeric count stays at `10`, and
the cost is one truth-k-mer-supported uncontained record. Disabling only the
new rule restores the Cycle 950 FASTA byte for byte.

Across all eight evaluated cases, the raw candidate / accepted / emitted
counts are:

- Arabidopsis seeds 1/2/3: `7/1/1`, `8/0/0`, `8/0/0`;
- yeast seeds 1/2/3: `8/0/0`, `19/0/0`, `8/0/0`;
- human seed1: `0/0/0`;
- mouse seed1: `3/0/0`.

The other five core cases and both mammalian holdouts are byte-identical to
Cycle 950. Arabidopsis and yeast precise outputs are also byte-identical.

## Six-case default panel

This is the current Cycle 951 MinTx default over three Arabidopsis and three
yeast seeds. Seconds are summed single-run wall times; RSS is the largest
single-case peak.

| Cycle | profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 951 | MinTx default (recall-first; formerly risky) | 0.136667 | 0.163333 | 0.646667 | 0.616667 | 0.779812 | 0.776347 | 522 | 294 | 36 | 0.068966 | 46 | 0.999708 | 0.858513 | 13.70 | 67.6 |

Relative to Cycle 950, strict full, full+contained, and 90% single-record
recall each gain `0.003333`; mean best single-record coverage gains
`0.003333`; k-mer recall gains `0.000176`. Exact recall, mean transcript
coverage, gene groups, and chimeric count are unchanged. Records and
uncontained records each increase by one.

## Current tool comparison

The common comparison panel is Arabidopsis seed1 plus yeast seed1. MinTx
default quality comes from fresh Cycle 951 final-binary runs. Its resource row
uses the sum of per-species medians from three fresh repeats and the larger
median RSS. Precise and external assemblies are unchanged on the same inputs;
their current evaluator/resource rows are retained. Swiss-Prot is off.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 951 | **MinTx default (recall-first; formerly risky)** | **0.140000** | 0.180000 | **0.670000** | **0.670000** | **0.770159** | **0.778165** | 188 | 100 | 10 | 0.053191 | 15 | 0.999830 | 0.861953 | 5.03 | 63.2 |
| 951 | MinTx precise | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 951 | rnaSPAdes | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 951 | Trinity | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 951 | RNA-Bloom | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1391.6 |

`*` RNA-Bloom headers do not expose Trinity-style gene groups; `5` is the
available component-like fallback and is not directly comparable.

MinTx default is now only `0.01` behind Trinity in strict full recall, ties it
on exact sequence recall, and leads full+contained recall, 90% single-record
recall, both coverage means, chimeric artifacts, uncontained artifacts, speed,
and RAM. Trinity still leads strict full and k-mer recall, so the overall SOTA
goal remains open.

## Mammalian holdouts

Neither holdout emits a source1 ladder record, and both FASTAs are unchanged.

| Cycle | external case | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 951 | human seed1 | 0.000000 | 0.020000 | 0.080000 | 0.060000 | 0.133325 | 0.137340 | 25 | 10 | 6 | 0.240000 | 7 | 1.000000 | 0.874856 | 21.62 | 120.1 |
| 951 | mouse seed1 | 0.000000 | 0.000000 | 0.040000 | 0.020000 | 0.220234 | 0.202243 | 36 | 15 | 12 | 0.333333 | 12 | 0.999292 | 0.737849 | 5.59 | 67.1 |

## Pareto decision

The new default point is accepted. It converts an already near-full supported
partial into a full record, leaves chimeric count and k-mer precision intact,
does not fire on seven independent cases, and costs one truth-supported
overhang record. The precise point remains available unchanged for users who
prefer minimum artifacts.

## Verification

- `cargo fmt --check`
- `cargo check`
- `git diff --check`
- targeted singleton-tip, candidate-diagnostic, and default-profile tests
- full `cargo test --release`: 416/416 passed
- selected Python evaluator/profile/leaderboard/render tests: 26/26 passed
- six final-binary core assemblies and truth evaluations
- human and mouse final-binary assemblies and truth evaluations
- three fresh common-panel resource repeats with deterministic FASTA hashes
- source1 opt-out restores the Cycle 950 Arabidopsis FASTA byte for byte
- all non-target core/holdout outputs and both precise outputs match Cycle 950

## Artifacts

- final core and holdout runs:
  `work/cycle944-generalization/cycle951-final-candidate/`
- three-repeat resource runs:
  `work/cycle944-generalization/cycle951-perf/`
- opt-out, precise, and candidate diagnostics:
  `work/cycle944-generalization/cycle951-source1-short-ladder/` and
  `work/cycle944-generalization/cycle951-profile-check/`
