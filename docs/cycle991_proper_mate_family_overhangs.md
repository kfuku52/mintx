# Cycle 991: proper-mate family terminal consensus

## Objective

Cycle 990 left many records with high transcript coverage but incomplete
terminal sequence. Cycle 991 tests whether the same raw-read overhang observed
independently on multiple isoforms of one MinTx gene can recover a long missing
end without accepting the broad single-record overhang candidates that were
previously unsafe.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Calibration and rejected routes

A final-record overhang audit found 576 truths at at least 80% single-record
coverage but not strict full, including 527 at at least 90%. Missing sequence
was present on both ends for 418 truths, on the left only for 146, and on the
right only for 12. The residual problem is therefore dominated by terminal
completion rather than discovery of wholly absent transcripts.

Three broader routes were rejected:

1. Adding short 1 to 15-base selected-record overhangs produced only redundant
   exact records: all affected truths were already exact in another isoform
   record. Aggregate exact and strict-full recall did not change.
2. Same-gene exact-overlap unions generated 146 candidates. Only 84 were
   truth-contained and 58 were artifacts; even overlaps of at least 100 bases
   did not add a new full truth. Sequence overlap alone remains unsafe.
3. Applying family consensus before all final filters changed several short
   singleton-tip records and altered later selection. Those 3 to 44-base
   extensions did not add full transcripts and sometimes reduced the affected
   record's best-truth fraction. The feature was moved after every existing
   final recovery/filter stage and given an 80-base minimum.

The accepted truth-free rule operates only on final records. A record must be a
same-gene-source `component_spanning_proper_mate_selected=1` path with
`proper_mate_unique_support=0`. A 50-base terminal anchor is scanned against
paired reads in both configured orientations. An overhang is accepted only
when:

1. it adds 80 to 100 bases on exactly one side;
2. its selected sequence has at least one raw-read observation and one
   source-matching mate observation;
3. no incompatible overhang observation exists; and
4. at least two final records with the same gene, source path, side, and exact
   extension independently choose it.

This retained two families and four records across the 18-case panel. Core-A2
adds the same 93-base prefix to two isoforms; one formerly uncontained record
now contains transcript `AT5G07360.2`. Independent-A5 adds the same 95-base
suffix to two already truth-contained isoforms and improves their continuous
coverage. All four resulting records are truth-supported. Shorter candidate
families were rejected.

## Implementation

The final family pass reuses the existing fixed-anchor phased-overhang scanner
and extension ranking. It groups the selected overhang by MinTx gene, exact
`proper_mate_source_path`, side, and extension bytes. Both family members are
replaced in place, so output IDs, record count, component count, and gene-group
count do not change.

The output marker is
`component_spanning_final_proper_mate_family_phased_overhang=1`. Headers record
family size, anchor length, added bases, raw support, compatible support, and
mate support. Twelve summary fields expose the five fixed guards and eligible,
candidate-family, candidate-record, replacement, redundancy, prefix-base, and
suffix-base counts.

The pass runs only with the default recall-first terminal-variant feature.
Precise mode does not scan or apply this recovery.

## Current performance

Each case contains 50 truth transcripts. Rates and coverage means are
macro-averaged; counts are summed. Resource values apply only to common A1+Y1.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 991 | common A1+Y1 | 0.140000 | 0.190000 | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 210 | 107 | 10 | 0.047619 | 16 | **0.999850** | **0.946681** | **7.530** | **72.84** |
| 991 | core seeds 1-3 | 0.140000 | 0.186667 | 0.823333 | 0.770000 | 0.827362 | 0.832462 | 596 | 331 | 34 | 0.057047 | 49 | 0.999744 | 0.946662 | n/m | n/m |
| 991 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.800000 | 0.756667 | 0.823210 | 0.825876 | 640 | 333 | 42 | 0.065625 | 54 | 0.999539 | 0.948407 | n/m | n/m |
| 991 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.816667 | 0.756667 | 0.827455 | 0.845254 | 649 | 333 | 49 | 0.075501 | 66 | 0.999190 | 0.948620 | n/m | n/m |
| 991 | **all 18** | **0.128889** | **0.175556** | **0.813333** | **0.761111** | **0.826009** | **0.834531** | 1,885 | 997 | 125 | **0.066313** | 169 | **0.999491** | **0.947896** | n/m | n/m |

Across all 18 cases, strict one-record full recall rises from 0.174444 to
0.175556, full+contained from 0.812222 to 0.813333, single-record >=90% recall
from 0.760000 to 0.761111, mean transcript coverage from 0.825900 to 0.826009,
mean best one-record coverage from 0.833312 to 0.834531, and k-mer recall from
0.947699 to 0.947896. Chimeric records fall from 126 to 125. Exact recall,
records, groups, and uncontained records are unchanged.

## Current tool comparison

The comparison uses the same common Arabidopsis seed 1 plus yeast seed 1
inputs. External and precise rows remain the locked same-input runs because
their FASTAs are unchanged. MinTx default is freshly resource-measured with the
Cycle 991 release binary.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 991 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 210 | 107 | 10 | 0.047619 | 16 | **0.999850** | 0.946681 | **7.530** | **72.84** |
| 991 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 991 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 991 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 991 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its group
count is parser-derived.

MinTx default remains the external-tool leader for full+contained recall,
single-record >=90% recall, both coverage means, k-mer precision, chimeric
rate, speed, and RAM. It is 1.07x faster than rnaSPAdes and uses 37% less peak
RAM. It exceeds rnaSPAdes and RNA-Bloom in k-mer recall. It is not
across-the-board SOTA: Trinity still leads k-mer recall, exact and strict-full
only tie Trinity on the common panel, and MinTx emits more records than every
external tool.

## Resources and verification

Eight fixed-binary common A1+Y1 runs give paired wall times of 7.660, 7.300,
7.320, 7.500, 7.600, 7.760, 7.560, and 7.130 seconds. The median is 7.530
seconds, the range is 7.130 to 7.760 seconds, and maximum peak RSS is 72.84 MB.
Every A1 FASTA has one SHA-256 and every Y1 FASTA has one SHA-256 across all
eight runs. Resource FASTAs are byte-identical to the evaluated Cycle 991
outputs.

Verification completed:

- all 18 panel cases completed with Cycle 991 code;
- all four accepted family-overhang records are truth-supported;
- fresh Arabidopsis/yeast, human seeds 1-3, mouse seeds 1-3, and precise
  Arabidopsis/yeast are byte-identical Cycle 990 no-ops;
- full Rust tests: 472/472 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed; and
- `cargo fmt --check`, `cargo check`, release build, and `git diff --check`
  passed.

Repository-wide clippy remains blocked by pre-existing warnings under
`-D warnings`; no Cycle 991 clippy regression was used as an acceptance gate.

Artifacts:

- `work/cycle944-generalization/cycle991-final/`
- `work/cycle944-generalization/cycle991-holdout/`
- `work/cycle944-generalization/cycle991-resource/`
- `work/cycle944-generalization/cycle991-aggregate.tsv`

## Decision and next boundary

Promote the long proper-mate family consensus. It adds one strict-full truth,
improves continuous coverage and k-mer recall on an independent seed, reduces
one chimeric record, and adds no records or uncontained contigs. The 10 holdout
no-ops support the intended conservative scope.

The added final read scan costs about 0.45 seconds on the common panel while
MinTx remains faster and lower-RAM than rnaSPAdes. The next cycle should merge
this terminal-evidence collection with an existing final FASTQ pass or defer
eligible evidence from the earlier phased scan, requiring byte-identical Cycle
991 output. Recovered time can then be spent on multi-read phased bridges for
the remaining two-ended terminal gaps.
