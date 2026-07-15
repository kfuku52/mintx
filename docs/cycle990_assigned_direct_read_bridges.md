# Cycle 990: direct-read bridges for retained assigned unitigs

## Objective

Cycle 989 exposed assigned read unitigs that survived graph construction but
disappeared during final path selection. Cycle 990 asks whether a raw read can
physically connect one of those independent fragments to a record in its
provisional source component. A successful bridge replaces the fragment in
place: record count, component ID, and gene-group count do not change.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Calibration and rejected route

An exact suffix-prefix overlap was tested first. At a minimum overlap of 25
bases, the panel and holdouts had 17 unique unions: 13 were truth-contained and
four were uncontained. Raising the threshold to 80 bases still left two false
unions among 14 candidates. The failures included 810-base and 796-base
Arabidopsis/yeast isoform mosaics with no false k-mers. K-mer precision and a
long overlap therefore cannot distinguish these wrong joins. The only common
case passing this route did not add productive continuity. Exact-overlap union
was rejected and is not implemented.

The accepted route requires a single raw read to contain both a 16-base suffix
anchor from one side and a 16-base prefix anchor from the other side. Candidate
and target order, strand, and reverse complement are all considered. The
inter-anchor connector may contain at most 100 bases. Evidence is counted once
per read pair and requires:

1. at least two distinct supporting read pairs;
2. a unique highest-support reconstructed sequence for the candidate;
3. a target in the candidate's recorded source component;
4. neither sequence to contain the other; and
5. no 6 to 24-base suffix-prefix overlap already handled by the overlap route.

The truth-free rule selected ten bridges across the 18-case panel. All ten are
fully contained in a truth transcript. The common, independent, and unseen
subpanels contribute two, five, and two bridges respectively, with one
additional core seed bridge. Fresh Arabidopsis/yeast, human seeds 1-3, and
mouse seeds 1-3 produce no bridge, so those eight holdout FASTAs are byte-identical
to Cycle 989. Precise Arabidopsis and yeast are also byte-identical no-ops.

## Implementation

After Cycle 989 appends an unselected assigned read unitig, MinTx now:

1. reads its `unselected_assigned_read_unitig_source_component` provenance;
2. indexes candidate/target endpoint anchors within that source component;
3. streams the paired FASTQ files once and reconstructs directly observed
   candidate-connector-target sequences;
4. applies the support and unique-best rules above; and
5. replaces the independent candidate sequence without changing its
   `MinTx_cN_g1_i1` identity.

The output marker is
`component_spanning_final_unselected_assigned_direct_read_bridge=1`. The header
also records target ID, pair support, and connector length. Eleven summary
fields expose constants and candidate, target-pair, observed, supported,
unique-best, replacement, sequence-base, and connector-base counts.

The ten replacements expand 1,908 fragment bases to 10,049 continuous bases,
a net gain of 8,141 bases including 436 directly observed connector bases.
Every reconstructed sequence is truth-contained. Candidate IDs remain
independent because the provisional component is sufficient to search for a
physical bridge but is not reliable enough to assert a gene assignment.

The first implementation copied both full endpoint sequences into every
candidate-target-orientation entry. The final implementation stores only
record indices and orientation bits, with one reverse-complement cache per
record. Common-panel maximum RSS fell from 81.36 MB in the prototype to 71.03
MB with byte-identical output.

## Current performance

Each case contains 50 truth transcripts. Rates and coverage means are
macro-averaged; counts are summed. Resource values apply only to common A1+Y1.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 990 | common A1+Y1 | 0.140000 | 0.190000 | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 210 | 107 | 10 | 0.047619 | 16 | **0.999850** | **0.946681** | **7.080** | **71.03** |
| 990 | core seeds 1-3 | 0.140000 | 0.183333 | 0.820000 | 0.766667 | 0.827237 | 0.829004 | 596 | 331 | 35 | 0.058725 | 49 | 0.999743 | 0.946370 | n/m | n/m |
| 990 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.800000 | 0.756667 | 0.823006 | 0.825677 | 640 | 333 | 42 | 0.065625 | 54 | 0.999539 | 0.948109 | n/m | n/m |
| 990 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.816667 | 0.756667 | 0.827455 | 0.845254 | 649 | 333 | 49 | 0.075501 | 66 | 0.999190 | 0.948620 | n/m | n/m |
| 990 | **all 18** | **0.128889** | **0.174444** | **0.812222** | **0.760000** | **0.825900** | **0.833312** | 1,885 | 997 | 126 | **0.066844** | 169 | **0.999491** | **0.947699** | n/m | n/m |

Across all 18 cases, full+contained rises from 0.810000 to 0.812222,
single-record >=90% recall from 0.754444 to 0.760000, mean best one-record
coverage from 0.832057 to 0.833312, and k-mer recall from 0.947288 to 0.947699.
Records, groups, chimeric records, and uncontained records are unchanged.

Mean transcript coverage decreases by 0.000226. One core-A3 bridge selects a
continuous truth-contained isoform sequence but no longer lets its short shared
fragment contribute interval-union coverage to several related isoforms. This
is a measured small Pareto tradeoff rather than a hidden sequence error. Exact
sequence and strict one-record full recall do not change.

## Current tool comparison

The comparison uses the same common Arabidopsis seed 1 plus yeast seed 1
inputs. External rows remain the locked fresh same-input runs. MinTx default is
freshly measured with the final Cycle 990 release binary. Precise output is
byte-identical to Cycle 989; its locked resource measurement is inherited.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 990 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 210 | 107 | 10 | 0.047619 | 16 | **0.999850** | 0.946681 | **7.080** | **71.03** |
| 990 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 990 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 990 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 990 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its group
count is parser-derived.

MinTx default remains the external-tool leader for full+contained recall,
single-record >=90% recall, both coverage means, k-mer precision, chimeric
rate, speed, and RAM. It is 1.14x faster than rnaSPAdes and uses 38% less peak
RAM. It exceeds rnaSPAdes and RNA-Bloom in k-mer recall. It is not
across-the-board SOTA: Trinity still leads k-mer recall, exact and strict-full
only tie Trinity, and MinTx emits more records than every external tool.

## Resources and verification

Eight fixed-binary common A1+Y1 runs give paired wall times of 7.020, 7.040,
6.820, 7.620, 7.120, 7.030, 7.720, and 7.600 seconds. The median is 7.080
seconds, the range is 6.820 to 7.720 seconds, and maximum peak RSS is 71.03
MB. Every A1 FASTA has one SHA-256 and every Y1 FASTA has one SHA-256 across
all eight runs. Resource FASTAs are byte-identical to the evaluated Cycle 990
outputs.

Verification completed:

- all 18 panel cases completed with Cycle 990 code;
- all 18 compact-index FASTAs are byte-identical to the evaluated outputs;
- all eight holdout and two precise FASTAs are byte-identical Cycle 989 no-ops;
- all ten selected direct-read bridges are truth-contained;
- full Rust tests: 470/470 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed; and
- `cargo fmt --check`, `cargo check`, release build, and `git diff --check`
  passed.

Repository-wide clippy remains blocked by 112 pre-existing `error:` lines
under `-D warnings`; none point to a Cycle 990 line or symbol.

Artifacts:

- `work/cycle944-generalization/cycle990-final/`
- `work/cycle944-generalization/cycle990-holdout/`
- `work/cycle944-generalization/cycle990-resource-compact/`
- `work/cycle944-generalization/cycle990-aggregate.tsv`

## Decision and next boundary

Promote the direct-read bridge. It converts retained partial fragments into
longer continuous truth-contained records, improves four recall/coverage
metrics, adds no record or safety-count burden, and reduces measured runtime
and RAM after compact indexing.

The next boundary is strict full recovery. Cycle 990 confirms that ordinary
exact overlaps are unsafe even when hundreds of bases long, while directly
spanning reads are safe but sparse. The next cycle should target the residual
terminal gaps with multi-read phased paths or paired-end insert constraints,
requiring independent support on both sides before any union.
