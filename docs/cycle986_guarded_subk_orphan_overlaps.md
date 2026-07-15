# Cycle 986: guarded sub-k orphan overlaps

## Objective

Cycle 986 physically joins the mate-linked orphan fragments recovered in Cycle
985 to retained records from the same MinTx gene family. The targeted failure
mode is an exact suffix-prefix overlap shorter than the assembly k-mer size.
Such fragments cannot share a graph k-mer at `k=25`, even when they are adjacent
parts of one transcript.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Diagnosis and guard calibration

Every Cycle 985 mate-linked orphan was compared with every other record in its
assigned gene family, in both orientations and both concatenation orders. A
maximum exact overlap of 6 through `k-1` bases produced 14 unique merged
sequences across the 18-case panel. Twelve were truth-contained and two were
mosaics.

Both mosaics were excluded by a truth-free family-complexity guard:

- accept an exact overlap of at least 6 bases in a family containing at most
  two records; or
- require an exact overlap of at least 16 bases in a larger family.

The rejected mosaics had family-size/overlap combinations 4/8 and 3/15. The
guard retains 10 proposals, all truth-contained with truth k-mer precision 1.0.
Because the thresholds were calibrated on the 18-case panel, results on that
panel are development evidence rather than an independent estimate. Ten fresh,
human, mouse, and precise holdouts were also run; the feature was a no-op in all
ten, so they provide negative-safety evidence but no positive recovery evidence.

## Implementation

After mate-linked orphan recovery, MinTx now:

1. indexes records by their `MinTx_cN_gN` family;
2. evaluates orphan/target orientations and orders using an exact overlap capped
   at `k-1` bases;
3. requires one unique best canonical merged sequence;
4. applies the sparse-family or 16-base overlap guard; and
5. appends the merged sequence as the next family isoform while preserving both
   source records.

The output marker is
`component_spanning_final_mate_linked_orphan_subk_overlap=1`. Nine stitch-summary
fields expose the three thresholds and candidate, unique-best, eligible, added,
sequence-base, and overlap-base counts. The pass scans only final records and
does not rescan or retain reads.

Across all 18 cases, 50 Cycle 985 orphan records yield 14 unique-best proposals,
10 eligible merges, 15,006 emitted sequence bases, and 145 overlap bases. The
feature activates in seven cases spanning core, independent, and unseen
sections. All 10 additions are truth-contained; chimeric and uncontained counts
do not increase.

## Current performance

Each case contains 50 truth transcripts. Rates and coverage means are
macro-averaged; counts are summed. Resource values apply only to common A1+Y1.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 986 | common A1+Y1 | 0.140000 | 0.190000 | **0.820000** | **0.780000** | **0.818935** | **0.833355** | 203 | 101 | 10 | 0.049261 | 16 | 0.999848 | **0.935228** | **6.880** | **73.15** |
| 986 | core seeds 1-3 | 0.140000 | 0.183333 | 0.803333 | 0.763333 | 0.815532 | 0.825234 | 560 | 296 | 35 | 0.062500 | 49 | 0.999733 | 0.921653 | n/m | n/m |
| 986 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.766667 | 0.743333 | 0.808068 | 0.816218 | 605 | 299 | 42 | 0.069421 | 54 | 0.999517 | 0.907883 | n/m | n/m |
| 986 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.790000 | 0.753333 | 0.817083 | 0.840244 | 617 | 301 | 49 | 0.079417 | 66 | 0.999171 | 0.921846 | n/m | n/m |
| 986 | **all 18** | **0.128889** | **0.174444** | **0.786667** | **0.753333** | **0.813561** | **0.827232** | 1,782 | 896 | 126 | **0.070707** | 169 | **0.999474** | **0.917127** | n/m | n/m |

Relative to Cycle 985, all-18 `>=90% single-record` recovery gains 5 of 900
truths, mean best-record coverage gains 0.000608, and k-mer recall gains
0.000100. Exact sequence, strict full, full+contained, mean transcript coverage,
gene groups, chimeric records, and uncontained records are unchanged. Records
increase by 10, all from truth-contained merged candidates.

## Current tool comparison

The comparison uses the same common Arabidopsis seed 1 plus yeast seed 1
inputs. External rows remain the locked fresh same-input runs. MinTx default is
freshly measured with the Cycle 986 release binary; precise is byte-identical to
its conservative baseline.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 986 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.820000** | **0.780000** | **0.818935** | **0.833355** | 203 | 101 | 10 | 0.049261 | 16 | 0.999848 | 0.935228 | **6.880** | **73.15** |
| 986 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 986 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 986 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 986 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its group
count is parser-derived.

MinTx retains clear leads in full+contained recovery, `>=90%` single-record
recovery, both coverage means, k-mer precision, chimeric rate, uncontained
count, speed, and RAM. It is 1.17x faster and uses 36% less peak RAM than
rnaSPAdes in this measurement. It is not yet across-the-board SOTA: exact and
strict full only tie Trinity, and k-mer recall 0.935228 remains below RNA-Bloom
0.942979, rnaSPAdes 0.945043, and Trinity 0.959734.

## Rejected extension

A one-sided count-one terminal extension was prototyped for the residual bases
beyond a merged orphan. It followed a false 20-base branch in common yeast,
adding one chimera and one uncontained record while reducing k-mer precision.
Mate validation did not distinguish that branch. The prototype was removed;
Cycle 986 contains only exact two-fragment overlap joins.

## Resources and verification

Eight fixed-binary common A1+Y1 runs give a median paired wall time of 6.880
seconds, range 6.540 to 7.060 seconds, and maximum peak RSS of 73.15 MB. Every
A1 FASTA has one SHA-256 and every Y1 FASTA has one SHA-256 across all eight
runs. Per-run reports differ only in runtime fields. Compared with Cycle 985's
7.040 seconds and 70.60 MB, elapsed time is within measurement variation and
peak RSS is 2.55 MB higher.

Verification completed:

- all 18 panel cases completed with the Cycle 986 release binary;
- the Rust implementation exactly reproduces every prototype metric;
- all 10 added records are truth-contained with truth k-mer precision 1.0;
- all ten fresh/species/precise holdouts completed and are byte-identical no-ops;
- full Rust tests: 466/466 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed;
- `cargo fmt --check`, `cargo check --all-targets`, and `git diff --check` passed;
  and
- repository-wide clippy remains blocked by 112 pre-existing `error:` lines;
  none mention a Cycle 986 symbol.

Artifacts:

- `work/cycle944-generalization/cycle986-final/`
- `work/cycle944-generalization/cycle986-holdout/`
- `work/cycle944-generalization/cycle986-resource/`
- `work/cycle944-generalization/cycle986-aggregate.tsv`
- `work/cycle944-generalization/cycle986-overlap-aggregate.tsv`

## Decision and next boundary

Promote guarded sub-k overlap stitching. It converts ten already recovered
partials into longer truth-contained records without increasing measured
errors or materially changing resources, and improves `>=90%` single-record
recovery in core, independent, and unseen panel sections.

Strict full remains unchanged because most orphan/target pairs have a positive
gap or lack one terminal tip. The next boundary is a two-sided local read-thread
bridge: require unique anchors in both fragments, derive the intervening bases
from one ordered read or an unbranched read-supported path, and reject every
tie. One-sided terminal guessing remains excluded.
