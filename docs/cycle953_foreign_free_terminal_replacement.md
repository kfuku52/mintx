# Cycle 953: Foreign-free terminal replacement

## Objective

Convert already recovered high-coverage partial transcripts into fuller single
records without increasing record count or admitting cross-gene terminal joins.
The implementation targets a narrow Pareto improvement in recall while keeping
the current speed, memory, and artifact profile.

The actual MinTx default is the recall-first profile formerly called risky
(`degraded-recall-full-chase-noisy`). `MinTx precise` is the separate
conservative `degraded-recall` profile. Swiss-Prot guidance is off in all rows.

## Implementation

The final stitch stage may replace the longest retained record of a gene with a
longer continuous-full candidate. It replaces the parent instead of appending a
new record, and only when all of these truth-free gates pass:

- proper-mate raw support is at least 16;
- candidate and parent have the same inferred component and gene;
- the candidate has at least one native same-gene source and no foreign source;
- the candidate contains the longest final record in the gene after orientation;
- the contained anchor is at least 800 bases;
- total terminal addition is 50-200 bases;
- the secondary-side overhang is at most 16 bases;
- at most one replacement is selected per gene.

Candidates are ranked deterministically by sequence length, unique support,
fractional support, and raw support. The feature is enabled only by the paired,
additive current default profile. A direct opt-out restores the prior output,
and the precise profile is unaffected.

Across the six core panels, 64 candidates passed the gates and 40 genes were
replaced, adding 4,167 terminal bases: 3,659 prefix bases and 508 suffix bases.
All 40 selected replacements were truth-supported in the post-hoc evaluator.
The human and mouse holdouts had zero eligible replacements.

## Six-panel result

Fresh Cycle 953 default results over three Arabidopsis and three yeast seeds:

| Cycle | profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 953 | MinTx default (recall-first; formerly risky) | 0.136667 | 0.166667 | 0.723333 | 0.693333 | 0.788737 | 0.788142 | 523 | 294 | 36 | 0.068834 | 47 | 0.999712 | 0.872316 | 14.32 | 71.3 |

The accepted point raises full+contained recall by 0.073333, >=90% single-record
recall by 0.073333, mean transcript coverage by 0.008925, and k-mer recall by
0.012962 relative to Cycle 952. Exact/full recall, records, gene groups,
chimeric calls, and uncontained records are unchanged. Requiring a native source
gives up only 0.000021 mean coverage and 0.000028 k-mer recall relative to the
less guarded prototype, with no strict recall or artifact change.

## Common-panel tool comparison

The common Arabidopsis seed 1 plus yeast seed 1 panel uses fresh Cycle 953 MinTx
default output. Precise and external-tool rows retain their verified frozen
artifacts because this cycle does not change them. Runtime is summed across the
two datasets; RSS is the larger peak. RNA-Bloom gene groups are parser-derived
and are not directly comparable with native gene IDs.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 953 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.730000** | **0.730000** | **0.775245** | **0.791861** | 189 | 100 | 10 | 0.052910 | 16 | 0.999832 | 0.871713 | 4.78 | 66.7 |
| 953 | MinTx precise | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 953 | rnaSPAdes | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 953 | Trinity | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 953 | RNA-Bloom | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1391.6 |

MinTx default ties Trinity for exact and strict full recall, leads this panel in
full+contained recall, >=90% single-record recall, both mean coverage metrics,
chimeric rate among recall-oriented rows, and runtime. Trinity still leads in
global truth k-mer recall. The overall SOTA goal therefore remains open.

## Holdouts

Both outputs are byte-identical to Cycle 952, confirming that the new gate does
not activate merely because long partial records exist.

| Cycle | dataset | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 953 | human holdout | 0.000000 | 0.020000 | 0.080000 | 0.060000 | 0.133325 | 0.137340 | 25 | 10 | 6 | 0.240000 | 7 | 1.000000 | 0.874856 | 21.08 | 119.7 |
| 953 | mouse holdout | 0.000000 | 0.000000 | 0.040000 | 0.020000 | 0.220234 | 0.202243 | 36 | 15 | 12 | 0.333333 | 12 | 0.999292 | 0.737849 | 5.64 | 67.4 |

## Verification

- Rust release tests: 418/418 passed
- selected evaluator/profile/leaderboard/render tests: 31/31 passed
- six core panels and two species holdouts evaluated
- three final-binary resource repeats per common-panel dataset
- deterministic output hashes across all resource repeats
- direct opt-out restores Cycle 952 output byte-for-byte
- precise Arabidopsis and yeast outputs remain byte-identical

Artifacts:

- `work/cycle944-generalization/cycle953-final-candidate/`
- `work/cycle944-generalization/cycle953-perf/`
- `work/cycle944-generalization/cycle953-profile-check/`
- `work/cycle944-generalization/cycle953-candidate-surface/`
- `work/cycle944-generalization/cycle953-terminal-replacement-prototype/`
