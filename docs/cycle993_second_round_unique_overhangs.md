# Cycle 993: second-round unique overhangs

## Objective

Cycle 993 targets transcripts that Cycle 990's unique proper-mate overhang
already extended to within one base of an exact full sequence. The new pass
must improve exact and strict-full recall without adding records, chimeras, or
unsupported sequence.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Implementation

Only final records carrying
`component_spanning_final_proper_mate_unique_phased_overhang=1` are eligible.
For those records, MinTx scans the paired reads in the complementary forward
orientation after all filtering and recovery stages. A proposal is accepted
only when all of the following hold:

- exactly one terminal side has a proposal;
- the extension is exactly one base;
- at least one raw read observation supports it;
- at least one proper mate shares a source-record k-mer;
- no incompatible extension is observed; and
- the resulting sequence is not already represented by another final record.

The accepted base is applied in place, so record and gene-group counts cannot
increase. The FASTA header records the second-round evidence, and the stitch
summary reports thresholds, eligible records, candidates, replacements,
redundancy rejections, and bases added.

Across the 18-case panel, 29 records were eligible, seven had a one-sided
candidate, five were replaced, and two were rejected as redundant. Exactly
five prefix bases and no suffix bases were added. All five modified records
remain truth-contained with 100% truth k-mer precision.

## Current performance

Each case contains 50 truth transcripts. Rates and coverage means are
macro-averaged; counts are summed. Resource values apply only to common A1+Y1.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 993 | common A1+Y1 | 0.140000 | 0.190000 | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 210 | 107 | 10 | 0.047619 | 16 | **0.999850** | **0.946681** | **7.430** | **65.83** |
| 993 | core seeds 1-3 | **0.143333** | **0.190000** | 0.823333 | 0.770000 | 0.827371 | 0.832472 | 596 | 331 | 34 | 0.057047 | 49 | 0.999744 | 0.946665 | n/m | n/m |
| 993 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.800000 | 0.756667 | 0.823220 | 0.825887 | 640 | 333 | 42 | 0.065625 | 54 | 0.999539 | 0.948413 | n/m | n/m |
| 993 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.816667 | 0.756667 | 0.827455 | 0.845254 | 649 | 333 | 49 | 0.075501 | 66 | 0.999190 | 0.948620 | n/m | n/m |
| 993 | **all 18** | **0.130000** | **0.176667** | **0.813333** | **0.761111** | **0.826016** | **0.834538** | 1,885 | 997 | 125 | **0.066313** | 169 | **0.999491** | **0.947899** | n/m | n/m |

Relative to Cycle 992, all-18 exact recall rises from 0.128889 to 0.130000
and strict full 1-record recall rises from 0.175556 to 0.176667. One additional
truth, Arabidopsis `AT5G41908.1` in core seed 2, becomes exact and strict-full.
Record count, groups, chimeras, uncontained records, full+contained recall, and
90%-covered recall are unchanged. The ten species, condition, and profile
holdouts are byte-identical to Cycle 992; all have zero second-round
candidates.

## Current tool comparison

The comparison uses the same common Arabidopsis seed 1 plus yeast seed 1
inputs. External and precise rows remain the locked same-input runs. MinTx
default is freshly measured with the Cycle 993 release binary.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 993 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 210 | 107 | 10 | 0.047619 | 16 | **0.999850** | 0.946681 | **7.430** | **65.83** |
| 993 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 993 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 993 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 993 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its group
count is parser-derived.

MinTx default remains the external-tool leader for full+contained recall,
single-record >=90% recall, both coverage means, k-mer precision, chimeric
rate, speed, and RAM. It is 1.08x faster than rnaSPAdes and uses 43% less peak
RAM. It also exceeds rnaSPAdes and RNA-Bloom in k-mer recall. This is still not
an across-the-board SOTA result: common-panel exact and strict-full only tie
Trinity, Trinity leads k-mer recall, and MinTx emits more records than every
external tool.

## Resources and verification

Eight fixed-binary common A1+Y1 runs give paired wall times of 7.710, 7.470,
7.370, 6.820, 7.490, 7.000, 7.480, and 7.390 seconds. The median is 7.430
seconds, the range is 6.820 to 7.710 seconds, and maximum peak RSS is 65.83 MB.
Every A1 FASTA and every Y1 FASTA has one SHA-256 across all eight runs.

Verification completed:

- all 18 core, independent, and unseen panel cases were freshly assembled and evaluated;
- all 10 holdout/profile FASTAs are byte-identical to Cycle 992;
- the focused second-round extension test passed;
- full Rust tests: 473/473 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed; and
- `cargo fmt --check`, `cargo check`, release build, and `git diff --check` passed.

Artifacts:

- `work/cycle944-generalization/cycle993-final/`
- `work/cycle944-generalization/cycle993-holdout/`
- `work/cycle944-generalization/cycle993-resource/`
- `work/cycle944-generalization/cycle993-aggregate.tsv`

## Decision and next boundary

Promote the second-round one-base extension. It converts one partial to exact
and strict-full across the 18-case panel with no safety or output-size loss,
and the default remains faster and lower-RAM than rnaSPAdes.

The remaining exact/strict gap is no longer dominated by single missing terminal
bases. The next cycle should target ordered multi-read terminal paths for the
418 residual truths missing sequence at both ends, while retaining mate-source,
branch-conflict, and cross-seed holdout gates.
