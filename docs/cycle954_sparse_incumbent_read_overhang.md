# Cycle 954: Sparse incumbent read-overhang extension

## Objective

Improve exact/full recovery and truth k-mer recall from already retained partial
records without adding records, increasing artifact counts, or losing the
speed/RAM advantage over rnaSPAdes.

The actual MinTx default remains the recall-first profile formerly called risky
(`degraded-recall-full-chase-noisy`). `MinTx precise` is the separate
conservative `degraded-recall` profile. Swiss-Prot guidance is off in every row.

## Diagnosis and rejected counterfactuals

Most remaining >=90% single-record partials were missing a short terminal
interval rather than an internal block. Lowering the Cycle 953 terminal-container
minimum addition from 50 to 1 base did not recover any additional exact or full
transcript. Across the six core cases it reduced full+contained and >=90% recall
by 0.006667, added two chimeric and two uncontained records, and gained only
0.001985 k-mer recall. The 50-base lower gate is therefore retained.

An unrestricted final-record raw-read overhang prototype looked beneficial on
the common panel but failed the full panel. It extended shorter isoforms through
shared exon anchors, adding seven chimeric and eight uncontained core records.
Restricting the operation to the longest record per gene reduced but did not
eliminate this failure. The remaining failures were synthetic proper-mate or
cross-group records, a 168-base incumbent, and a 157-base raw unitig.

The accepted truth-free rule operates only on a longest native incumbent whose
length is at least the observed read length plus the 50-base endpoint anchor.
This removed every observed artifact regression and made the operation a no-op
on both species holdouts.

## Implementation

The final stitch stage performs one additional sparse read scan:

- eligible records must be native `selection_source=incumbent` paths;
- only a longest final record within each inferred gene is eligible;
- record length must be at least `observed_read_length + 50` bases;
- a read must match 50 terminal bases and an exact 50-140 base overlap;
- compatible overhangs are aggregated by sequence and raw support;
- a competing branch is rejected unless its winner has at least twice the
  conflicting support;
- every newly introduced k-mer must have raw count at least two;
- at most 100 bases may be added to either side;
- only one extension iteration is performed, and the record is replaced rather
  than appended.

The implementation indexes eligible endpoint anchors with compact 100-bit
keys, scans reads once, and stores only matching overhangs. It does not retain
the read set in memory. The operation is default-on only for the paired noisy
profile and has a direct opt-out. Precise and the parent read-unitig opt-out do
not enable it.

Across the six core panels, 145 records were eligible and 58 were extended,
adding 1,566 prefix and 552 suffix bases. Rust output matched the selected
one-pass Python prototype sequence-for-sequence in all six core and two holdout
cases.

## Six-panel result

Fresh Cycle 954 default results over three Arabidopsis and three yeast seeds:

| Cycle | profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 954 | MinTx default (recall-first; formerly risky) | 0.140000 | 0.170000 | 0.726667 | 0.696667 | 0.790596 | 0.790218 | 523 | 294 | 36 | 0.068834 | 47 | 0.999714 | 0.876484 | 15.69 | 67.3 |

All measured quality directions improve or remain unchanged: exact, strict
full, full+contained, and >=90% recall each gain 0.003333; mean transcript
coverage gains 0.001859; mean best-record coverage gains 0.002076; k-mer recall
gains 0.004168; and k-mer precision gains 0.000002. Record count, gene groups,
chimeric records, and uncontained records are unchanged.

## Common-panel tool comparison

The common Arabidopsis seed 1 plus yeast seed 1 panel uses fresh Cycle 954 MinTx
default output. Precise and external-tool rows retain their verified frozen
artifacts because this cycle does not alter them. Runtime is the sum of the
per-dataset three-run medians; RSS is the larger median peak. RNA-Bloom gene
groups are parser-derived and not directly comparable with native gene IDs.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 954 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.730000** | **0.730000** | **0.776913** | **0.792690** | 189 | 100 | 10 | 0.052910 | 16 | 0.999833 | 0.875948 | 4.77 | 63.4 |
| 954 | MinTx precise | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 954 | rnaSPAdes | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 954 | Trinity | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 954 | RNA-Bloom | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1391.6 |

MinTx default ties Trinity for exact and strict full recall, leads in
full+contained recall, >=90% single-record recall, both mean coverage metrics,
artifact rate among recall-oriented rows, speed, and RAM. Trinity still leads
global truth k-mer recall, so the overall SOTA goal remains open.

## Holdouts

No holdout record passed all extension gates. Both FASTAs and every quality
metric are unchanged.

| Cycle | dataset | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 954 | human holdout | 0.000000 | 0.020000 | 0.080000 | 0.060000 | 0.133325 | 0.137340 | 25 | 10 | 6 | 0.240000 | 7 | 1.000000 | 0.874856 | 21.16 | 109.6 |
| 954 | mouse holdout | 0.000000 | 0.000000 | 0.040000 | 0.020000 | 0.220234 | 0.202243 | 36 | 15 | 12 | 0.333333 | 12 | 0.999292 | 0.737849 | 5.42 | 63.1 |

## Verification

- `cargo fmt --check`
- `cargo check`
- `git diff --check`
- full Rust release tests: 420/420 passed
- selected Python evaluator/profile/leaderboard/render tests: 31/31 passed
- six final-binary core assemblies and truth evaluations
- human and mouse final-binary assemblies and truth evaluations
- Rust/prototype sequence equality in all eight cases
- three resource repeats per common-panel dataset with deterministic hashes
- direct feature opt-out restores Cycle 953 output byte-for-byte
- precise Arabidopsis and yeast outputs remain byte-identical

Artifacts:

- `work/cycle944-generalization/cycle954-short-terminal-prototype/`
- `work/cycle944-generalization/cycle954-final-read-overhang-prototype/`
- `work/cycle944-generalization/cycle954-final-read-overhang-selectors/`
- `work/cycle944-generalization/cycle954-native-check/`
- `work/cycle944-generalization/cycle954-final-native/`
- `work/cycle944-generalization/cycle954-profile-check/`
- `work/cycle944-generalization/cycle954-perf/`
