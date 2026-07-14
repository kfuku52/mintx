# Cycle 955: Iterative incumbent read-overhang extension

## Objective

Continue terminal completion from already retained partial records without
adding records, changing inferred genes, increasing artifacts, or giving up the
speed/RAM advantage over rnaSPAdes.

The actual MinTx default is the recall-first profile formerly called risky
(`degraded-recall-full-chase-noisy`). `MinTx precise` remains the separate
conservative `degraded-recall` profile. Swiss-Prot guidance is off in every row.

## Implementation

Cycle 954 performed one sparse raw-read scan after final record selection. A
single scan could expose a new terminal anchor that was itself extendable by a
second read, but the stage stopped before following that chain. Cycle 955 keeps
the same truth-free eligibility and evidence gates while iterating the sparse
scan:

- eligibility is fixed before the first scan to longest native
  `selection_source=incumbent` records;
- the current 50-base endpoint anchor is rebuilt after each accepted extension;
- reads are rescanned without retaining the read set in RAM;
- every new k-mer must still have raw count at least two;
- conflicting overhangs still require a twofold winning support margin;
- cumulative additions remain capped at 100 bases on each side;
- scanning stops after a no-change pass or four passes;
- no record, gene-like group, or synthetic target is added.

The recall-first default uses four passes. The new
`--continuous-full-final-incumbent-read-overhang-max-iterations` option selects
the bound; `1` exposes the one-pass operating point and `0` disables the stage.
The direct stitch command has the corresponding
`--component-spanning-final-incumbent-read-overhang-max-iterations` option.
Summary output records the configured maximum and actual scan count.

Across the six core cases, 145 records were eligible and 58 were extended,
adding 2,230 prefix and 992 suffix bases. The fixed eligible set, per-side cap,
native-incumbent requirement, and early stop prevent iterative expansion onto
newly synthesized or shorter shared-isoform records.

## Six-panel result

Fresh Cycle 955 default results over three Arabidopsis and three yeast seeds:

| Cycle | profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 955 | MinTx default (recall-first; formerly risky) | 0.140000 | 0.170000 | 0.726667 | 0.696667 | 0.791217 | 0.791198 | 523 | 294 | 36 | 0.068834 | 47 | 0.999714 | 0.877776 | 16.13 | 67.5 |

Relative to the one-pass operating point, exact, strict full,
full+contained, >=90%, records, gene groups, chimeric records, and uncontained
records are unchanged. Mean transcript coverage gains 0.000621, mean best
single-record coverage gains 0.000981, k-mer precision gains 0.000000176, and
k-mer recall gains 0.001292. K-mer recall is non-degraded in every core case:
Arabidopsis seeds 1/2/3 gain 0.001036, 0.000377, and 0.000151; yeast seeds
1/2/3 gain 0.002076, 0.002800, and 0.001314.

This is real partial extension but not yet partial-to-strict-full conversion.
The remaining strict-full deficit therefore stays open for the next cycle.

## Common-panel tool comparison

The common panel is Arabidopsis seed 1 plus yeast seed 1. MinTx default uses
fresh Cycle 955 output and three-run medians. Precise and external-tool outputs
remain their verified frozen artifacts because this cycle does not alter them.
RNA-Bloom gene groups are parser-derived and are not directly comparable with
native gene IDs.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 955 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.730000** | **0.730000** | **0.777355** | **0.792867** | 189 | 100 | 10 | 0.052910 | 16 | 0.999833 | 0.877504 | 5.07 | 61.9 |
| 955 | MinTx precise | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 955 | rnaSPAdes | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 955 | Trinity | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 955 | RNA-Bloom | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1391.6 |

MinTx default ties Trinity for exact and strict full recall and leads the tool
panel in full+contained recall, >=90% single-record recall, and both coverage
metrics. It is faster and lower-RAM than every external assembler and also has
substantially fewer artifacts than the other recall-oriented assemblers.
Trinity still leads global truth k-mer
recall by 0.082230, so the overall SOTA objective remains open.

The one-pass option reproduced Cycle 954 names and sequences exactly; only the
new iteration annotation differs. Its current three-run medians are 5.06
seconds and 62.5 MB, versus 5.07 seconds and 61.9 MB for four passes. The
0.01-second difference is negligible, while four passes improve both coverage
metrics and k-mer recall, so four remains the recall-first default. Setting the
bound to zero restores Cycle 953 byte-for-byte. Precise output is also
byte-identical to its prior conservative artifact.

## Holdouts

No human or mouse holdout record passed the fixed eligibility gates. Their
FASTA hashes and every quality metric are unchanged.

| Cycle | dataset | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 955 | human holdout | 0.000000 | 0.020000 | 0.080000 | 0.060000 | 0.133325 | 0.137340 | 25 | 10 | 6 | 0.240000 | 7 | 1.000000 | 0.874856 | 21.37 | 109.7 |
| 955 | mouse holdout | 0.000000 | 0.000000 | 0.040000 | 0.020000 | 0.220234 | 0.202243 | 36 | 15 | 12 | 0.333333 | 12 | 0.999292 | 0.737849 | 5.22 | 69.1 |

## Verification

- `cargo fmt --check`
- `cargo check`
- `git diff --check`
- full Rust release tests: 420/420 passed
- selected Python evaluator/profile/aggregation/leaderboard/render tests:
  32/32 passed
- six core and two holdout assemblies with the final release binary
- final-binary output byte-identical to the accepted native output in all eight
  cases
- iterative Rust output sequence-identical to the four-pass Python prototype
  in all eight cases
- default and one-pass resource measurements repeated three times per common
  dataset with deterministic hashes
- one-pass names/sequences match Cycle 954 in both common cases
- zero-pass output matches Cycle 953 byte-for-byte in both common cases
- precise output matches the prior conservative artifact byte-for-byte in both
  common cases

Artifacts:

- `work/cycle944-generalization/cycle954-final-read-overhang-selectors/incumbent-read-anchor/`
- `work/cycle944-generalization/cycle955-native-check/`
- `work/cycle944-generalization/cycle955-final-native/`
- `work/cycle944-generalization/cycle955-final-binary-recheck/`
- `work/cycle944-generalization/cycle955-profile-check-final/`
- `work/cycle944-generalization/cycle955-default-perf-final/`
- `work/cycle944-generalization/cycle955-onepass-perf/`
