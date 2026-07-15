# Cycle 992: deferred family-overhang evidence

## Objective

Cycle 991 recovered one additional strict-full transcript by rescanning paired
reads after every final filtering and recovery stage. That conservative
placement avoided intermediate-record side effects, but raised common-panel
runtime from 7.080 to 7.530 seconds. Cycle 992 removes the extra FASTQ pass
while requiring byte-identical Cycle 991 output.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Implementation

The existing long-prefix phased-overhang scan now also indexes Cycle 991's
same-gene-source proper-mate family candidates. A family candidate still must
meet all Cycle 991 gates: exact agreement across at least two isoforms, one
source-matching mate, zero conflicting observations, one side only, and an 80
to 100-base extension.

Instead of modifying the intermediate record, the scanner stores a deferred
proposal containing:

- record name and its complete original sequence;
- MinTx gene and exact `proper_mate_source_path`;
- extension side and bytes; and
- raw, compatible, conflicting, and mate-support evidence.

After all existing final filters and recoveries, MinTx resolves each proposal
against the final record by name. It requires the complete sequence, gene,
source path, and eligibility markers to remain unchanged. Surviving proposals
are regrouped by gene, source path, side, and exact extension, and the family
must still contain at least two records. If one family member disappeared or
changed, no remaining member is extended. Only then is the Cycle 991 in-place
replacement applied.

This preserves the important semantic distinction: evidence is collected
during an existing read pass, while acceptance is decided on the final output
state. No final FASTQ file is reopened.

## Output equivalence

Cycle 992 output is byte-identical to Cycle 991 for all tested inputs:

- 18/18 core, independent, and unseen Arabidopsis/yeast panel cases;
- fresh Arabidopsis and fresh yeast;
- human seeds 1-3 and mouse seeds 1-3; and
- precise Arabidopsis and precise yeast.

The two accepted families, four replaced records, 186 prefix bases, and 190
suffix bases are unchanged. FASTA headers and summary values are also
unchanged. Therefore every recall, coverage, safety, record-count, and k-mer
metric below is inherited from the evaluated Cycle 991 FASTAs.

## Current performance

Each case contains 50 truth transcripts. Rates and coverage means are
macro-averaged; counts are summed. Resource values apply only to common A1+Y1.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 992 | common A1+Y1 | 0.140000 | 0.190000 | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 210 | 107 | 10 | 0.047619 | 16 | **0.999850** | **0.946681** | **7.370** | **74.94** |
| 992 | core seeds 1-3 | 0.140000 | 0.186667 | 0.823333 | 0.770000 | 0.827362 | 0.832462 | 596 | 331 | 34 | 0.057047 | 49 | 0.999744 | 0.946662 | n/m | n/m |
| 992 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.800000 | 0.756667 | 0.823210 | 0.825876 | 640 | 333 | 42 | 0.065625 | 54 | 0.999539 | 0.948407 | n/m | n/m |
| 992 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.816667 | 0.756667 | 0.827455 | 0.845254 | 649 | 333 | 49 | 0.075501 | 66 | 0.999190 | 0.948620 | n/m | n/m |
| 992 | **all 18** | **0.128889** | **0.175556** | **0.813333** | **0.761111** | **0.826009** | **0.834531** | 1,885 | 997 | 125 | **0.066313** | 169 | **0.999491** | **0.947896** | n/m | n/m |

## Current tool comparison

The comparison uses the same common Arabidopsis seed 1 plus yeast seed 1
inputs. External and precise rows remain the locked same-input runs. MinTx
default is freshly resource-measured with the Cycle 992 release binary.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 992 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 210 | 107 | 10 | 0.047619 | 16 | **0.999850** | 0.946681 | **7.370** | **74.94** |
| 992 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 992 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 992 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 992 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its group
count is parser-derived.

MinTx default remains the external-tool leader for full+contained recall,
single-record >=90% recall, both coverage means, k-mer precision, chimeric
rate, speed, and RAM. It is 1.09x faster than rnaSPAdes and uses 35% less peak
RAM. It exceeds rnaSPAdes and RNA-Bloom in k-mer recall. It is not
across-the-board SOTA: Trinity still leads k-mer recall, exact and strict-full
only tie Trinity on the common panel, and MinTx emits more records than every
external tool.

## Resources and verification

Eight fixed-binary common A1+Y1 runs give paired wall times of 7.280, 6.670,
7.680, 6.860, 7.460, 8.010, 7.530, and 7.120 seconds. The median is 7.370
seconds, the range is 6.670 to 8.010 seconds, and maximum peak RSS is 74.94 MB.
The median is 0.160 seconds lower than Cycle 991. Maximum RSS is 2.10 MB higher
than Cycle 991's measured maximum, so Cycle 992 does not claim a RAM
improvement. The code removes a complete read scan but retains a small number
of deferred sequence copies; the observed RSS difference is within run-level
variation and remains far below rnaSPAdes.

Every A1 FASTA has one SHA-256 and every Y1 FASTA has one SHA-256 across all
eight runs, matching Cycle 991. Verification completed:

- all 18 panel and 10 holdout/profile FASTAs are byte-identical to Cycle 991;
- a focused test rejects the whole family if one deferred record changes;
- full Rust tests: 472/472 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed; and
- `cargo fmt --check`, `cargo check`, release build, and `git diff --check`
  passed.

Artifacts:

- `work/cycle944-generalization/cycle992-final/`
- `work/cycle944-generalization/cycle992-holdout/`
- `work/cycle944-generalization/cycle992-resource/`

## Decision and next boundary

Promote deferred evidence. It preserves every Cycle 991 sequence and metric,
removes one full paired-read scan, and lowers measured median runtime while
remaining faster and lower-RAM than rnaSPAdes.

The next recall boundary remains the 418 residual truths missing sequence on
both ends. Single-read terminal carriers are sparse. The next cycle should
prototype a multi-read phased terminal path that requires consistent overlap
order, mate-source support, and agreement across isoforms before attempting a
two-ended partial-to-full conversion.
