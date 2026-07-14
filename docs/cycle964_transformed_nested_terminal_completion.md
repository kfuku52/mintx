# Cycle 964: transformed nested terminal completion

## Goal

Complete short terminal gaps that remain after a record has already been
transformed by the terminal-replacement stages. Preserve output count and all
artifact guardrails while accepting a raw-support-one terminal only when a
three-observation nested family and mate evidence independently corroborate it.

`MinTx default` is still the option-free recall-first
`degraded-recall-full-chase-noisy` profile, formerly called risky. It is
separate from conservative `MinTx precise` (`--component-preset
degraded-recall`). Swiss-Prot guidance remains off.

## Residual diagnosis

The Cycle 963 all-record 50-base terminal probe was stratified by record
provenance over Arabidopsis and yeast degraded seeds 1-9. No proper-mate
candidate had raw support two, and broad proper-mate support-one completion was
unsafe. That boundary remains closed.

The transferable residual class was instead records already produced by the
short-opposite-tip or candidate-terminal replacement stages. Fifteen such
records had a terminal proposal satisfying all of the following truth-free
conditions:

- raw support at least one;
- compatible nested-family support at least three;
- a selected representative whose mate shares a source-record k-mer;
- compatible support at least twice incompatible support when conflicts exist;
- at most 15 added bases in total; and
- no prior long-prefix replacement on the target record.

This reuses the existing rolling packed-`u128` read scan and does not add a
FASTQ pass or persistent read index. The selector is symmetric, although all
observed accepted candidates were suffix completions. Accepted sequences
replace their transformed source record in place and are rejected when another
output already contains them in either orientation.

Across all 18 cases, 136 records were eligible, 15 passed the gate, all 15 were
applied, and none was redundancy-filtered. They added 83 suffix bases and no
prefix bases:

| Cycle | panel | eligible | candidates | applied | redundant | prefix bases | suffix bases |
|---:|---|---:|---:|---:|---:|---:|---:|
| 964 | core seeds 1-3 | 50 | 4 | 4 | 0 | 0 | 15 |
| 964 | independent seeds 4-6 | 43 | 7 | 7 | 0 | 0 | 40 |
| 964 | unseen seeds 7-9 | 43 | 4 | 4 | 0 | 0 | 28 |
| 964 | all 18 cases | 136 | 15 | 15 | 0 | 0 | 83 |

One unseen Arabidopsis seed-9 target remains unsupported by the truth-aware
candidate audit. Truth is not used by the gate; the complete evaluator shows
that this application changes no record, gene-group, chimeric, or uncontained
count and does not reduce any aggregate quality metric.

## Current panel result

Rates and coverage values are macro-averaged over equal 50-transcript cases;
counts are summed. Core resources are six serial release runs. Common resources
are the mean of four interleaved post-warm-up measurements per organism, with
the two organism runtimes summed.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 964 | common A1 + Y1 | 0.140000 | 0.190000 | 0.750000 | 0.750000 | 0.782520 | 0.799929 | 189 | 100 | 10 | 0.052910 | 16 | 0.999835 | 0.887093 | 5.12 | 65.0 |
| 964 | core seeds 1-3 | 0.140000 | 0.170000 | 0.753333 | 0.730000 | 0.795665 | 0.798563 | 525 | 294 | 36 | 0.068571 | 47 | 0.999718 | 0.887784 | 16.07 | 72.0 |
| 964 | independent seeds 4-6 | 0.126667 | 0.150000 | 0.730000 | 0.706667 | 0.797785 | 0.799537 | 567 | 298 | 42 | 0.074074 | 49 | 0.999599 | 0.890890 | n/a | n/a |
| 964 | unseen seeds 7-9 | 0.116667 | 0.146667 | 0.736667 | 0.716667 | 0.804618 | 0.814624 | 574 | 299 | 50 | 0.087108 | 61 | 0.999159 | 0.898365 | n/a | n/a |
| 964 | all 18 cases | 0.127778 | 0.155556 | 0.740000 | 0.717778 | 0.799356 | 0.804241 | 1,666 | 891 | 128 | 0.076831 | 157 | 0.999492 | 0.892347 | n/a | n/a |

Strict exact/full, full+contained, and >=90% recall are unchanged. Across all
18 cases, mean transcript coverage increases by 0.000024, mean best one-record
coverage by 0.000046, and k-mer recall by 0.000049. Records, gene groups,
chimeric records, and uncontained records are unchanged. This is a small but
strictly positive coverage Pareto movement, not a strict-full breakthrough.

Human seeds 1-3, mouse seeds 1-3, fresh-RNA Arabidopsis and yeast, and the two
common precise runs are sequence-multiset identical to the frozen baseline.
All ten species/condition/profile holdouts are exact no-ops.

## Current tool comparison

This table uses the common Arabidopsis seed-1 and yeast seed-1 reads. Cycle 964
MinTx default is a current release rerun. Precise and external rows are locked
same-read artifacts. The default resource values come from the controlled
measurement described above.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 964 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.750000** | **0.750000** | **0.782520** | **0.799929** | 189 | 100 | 10 | 0.052910 | 16 | 0.999835 | 0.887093 | 5.12 | 65.0 |
| 964 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 964 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 964 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 964 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so this is a
file-level parser grouping rather than a biological gene-call count.

MinTx default ties Trinity on exact and strict-full recall and leads the three
external assemblers on full+contained recall, >=90% one-record recall, both
coverage means, k-mer precision, and every listed artifact measure. It is
about 1.58x faster and uses about 44% less RAM than rnaSPAdes in this common
panel. Broad k-mer recall remains the main quality deficit against all three
external assemblers.

The same-session resource baseline measured 5.265 seconds and 66.758 MB;
Cycle 964 measured 5.115 seconds and 65.011 MB. The apparent 2.8% runtime and
2.6% RAM improvements are within ordinary run-to-run variation, but they rule
out a measurable resource regression from the new gate. The standalone six
core runs total 16.07 seconds with a 72.05 MB largest peak RSS.

## Verification

- Rust release outputs match the accepted Python counterfactual sequence
  multiset in all 18 seed 1-9 cases;
- common A1 and Y1 FASTA and summary outputs are byte-identical over three
  independent release runs each;
- ten species/condition/profile holdouts are sequence-multiset exact no-ops;
- the stitch summary has 387 fields in both header and data row;
- `cargo fmt --check`, `cargo check --all-targets`, and release build passed;
- full Rust tests: 435/435 passed;
- selected evaluator, gene/isoform, profile, aggregation, leaderboard,
  rendering, failure-summary, and overhang-materializer tests: 51/51 passed;
- `git diff --check` passed; and
- strict clippy still reports 82 pre-existing production-target errors, with
  no Cycle 964 line reported.

Artifacts:

- `work/cycle944-generalization/cycle964-transformed-c3/`
- `work/cycle944-generalization/cycle964-rust/`
- `work/cycle944-generalization/cycle964-holdout/`
- `work/cycle944-generalization/cycle964-determinism/`
- `work/cycle944-generalization/cycle964-resource/`
- `work/cycle944-generalization/cycle964-resource-ab/`

## Decision and next boundary

Promote the transformed nested-family gate. It adds no output records, changes
no artifact count, transfers across core, independent, and unseen strata, and
is an exact no-op on ten broader holdouts. The effect is nevertheless modest:
no additional truth crosses the strict exact/full boundary.

The next cycle should not broaden raw-support-one extension to proper-mate
records. The next high-value boundary is a longer terminal gap requiring an
insert-consistent multi-read chain or graph consensus, with phase proven
against both the source record and an independent mate path.
