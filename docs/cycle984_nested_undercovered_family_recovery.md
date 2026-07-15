# Cycle 984: nested undercovered-family recovery

## Objective

Cycle 984 returns to the common-panel strict-full tie and k-mer-recall gap.
It localizes truth k-mers recovered by external assemblers but absent from the
current MinTx output, then recovers the largest safe part of the existing
candidate surface without lowering graph `min_count` or accepting an
uncorroborated bridge path.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Diagnosis

On common Arabidopsis seed 1 plus yeast seed 1, 2,702 truth-k-mer positions are
absent from MinTx, present in at least one external assembler, and have raw-read
count at least two. All observed missing runs are internal in truth-k-mer
coordinates. The existing MinTx component candidate pool already contains
1,554 positions (57.5%), so selector-local recovery remains useful even though
1,148 positions still require upstream path generation.

| Cycle | dataset | external-only read-supported positions | present in MinTx candidates | candidate fraction |
|---:|---|---:|---:|---:|
| 984 | Arabidopsis seed 1 | 1,169 | 707 | 0.604790 |
| 984 | yeast seed 1 | 1,533 | 847 | 0.552511 |
| 984 | **common aggregate** | **2,702** | **1,554** | **0.575130** |

The largest candidate-present residual is yeast `YLR466W`: 836 of 917
external-only positions are in the candidate pool. Its safe 1,756-base
candidate has raw proper-mate support 14, below Cycle 976's support threshold
of 100, but every k-mer has read count at least two and a shorter exact-nested
candidate independently corroborates the sequence.

A broad low-support relaxation was rejected. It also selected core
Arabidopsis candidates with more than 900 gene-local novel k-mers; those paths
had truth k-mer precision 1.0 but were uncontained isoform mosaics. The safe
boundary limits this rescue to 300 through 600 novel k-mers and requires exact
nested corroboration plus constrained path topology.

## Implementation

After the existing high-support undercovered-family pass, MinTx may append one
additional record per represented gene when all of these truth-free conditions
hold:

- every candidate k-mer has read count at least two;
- raw proper-mate support is at least 10 and fractional support is below
  20,000,000;
- the candidate has no foreign source and exactly one native source record;
- it contributes 300 through 600 gene-local novel canonical k-mers;
- it uses at most three bridge records and at least two read-unitig records;
- it exactly contains, in either orientation, at least one other eligible
  candidate from the same inferred gene; and
- it is the deterministic novel-k-mer leader among eligible candidates.

Genes already recovered by the high-support Cycle 976 pass are excluded. The
new gene set is merged into the existing scoped cross-group and read-overhang
post-processing, so downstream completion remains gene-local. The marker is
`component_spanning_final_nested_undercovered_gene_family_candidate=1`.
Thirteen stitch-summary fields expose every threshold plus structural,
eligible, and selected counts.

Across all 18 cases, two records are added: core yeast seed 1 and previously
unseen Arabidopsis seed 7. Both are truth-contained, have truth k-mer precision
1.0, and introduce no false novel k-mer. The other 16 FASTAs are byte-identical
to Cycle 983.

## Current performance

Each case contains 50 truth transcripts. Rates and coverage means are
macro-averaged; counts are summed. Resource values apply only to common A1+Y1.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 984 | common A1+Y1 | 0.140000 | 0.190000 | 0.790000 | 0.770000 | **0.815182** | **0.832423** | 197 | 101 | 10 | 0.050761 | 16 | 0.999848 | **0.928078** | **6.140** | **67.90** |
| 984 | core seeds 1-3 | 0.140000 | 0.183333 | 0.786667 | 0.756667 | 0.812676 | 0.824141 | 546 | 296 | 35 | 0.064103 | 49 | 0.999732 | 0.916771 | n/m | n/m |
| 984 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.756667 | 0.740000 | 0.804689 | 0.814943 | 587 | 299 | 42 | 0.071550 | 54 | 0.999514 | 0.903061 | n/m | n/m |
| 984 | unseen seeds 7-9 | 0.116667 | 0.166667 | **0.766667** | **0.746667** | **0.812715** | **0.838979** | 589 | 301 | 49 | 0.083192 | 66 | **0.999164** | **0.914096** | n/m | n/m |
| 984 | **all 18** | **0.128889** | **0.174444** | **0.770000** | **0.747778** | **0.810027** | **0.826021** | 1,722 | 896 | 126 | **0.073171** | 169 | **0.999470** | **0.911309** | n/m | n/m |

Against Cycle 983, all-18 full+contained and >=90% single-record recall each
gain one of 900 truths. Mean transcript coverage gains 0.001147, mean best
one-record coverage gains 0.001187, and k-mer recall gains 0.000847. Exact and
strict full are unchanged. Two records are added without adding a gene group,
chimera, or uncontained record; aggregate k-mer precision rises slightly.

The unseen Arabidopsis record is 3,010 bases and raises `AT4G29950.2` to
0.970110 best-record k-mer coverage, crossing the 90% class. The core yeast
record is 1,756 bases and fills an internal part of `YLR466W`, raising that
case's mean transcript coverage by 0.001239 and k-mer recall by 0.005809.

## Current tool comparison

The comparison uses the same common Arabidopsis seed 1 plus yeast seed 1
inputs. External rows remain the locked fresh same-input runs. Precise and all
external FASTAs are unchanged; MinTx default is freshly measured with the
Cycle 984 binary.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 984 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.790000** | **0.770000** | **0.815182** | **0.832423** | 197 | 101 | 10 | 0.050761 | 16 | 0.999848 | 0.928078 | **6.140** | **67.90** |
| 984 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 984 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 984 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 984 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its group
count is parser-derived.

MinTx default retains its lead on full+contained, >=90%, both coverage means,
k-mer precision, chimeric rate, uncontained count, speed, and RAM. It is 1.31x
faster and uses 41% less peak RAM than rnaSPAdes in this measurement. It is
still not across-the-board SOTA: exact and strict full only tie Trinity, and
k-mer recall 0.928078 remains below the external range 0.942979 to 0.959734.

## Holdouts, resources, and verification

All ten broader holdouts are byte-identical to Cycle 983: fresh Arabidopsis,
fresh yeast, human seeds 1-3, mouse seeds 1-3, and precise Arabidopsis/yeast.
The new pass activates zero times in every holdout.

Eight fixed-binary common A1+Y1 runs give a median paired wall time of 6.140
seconds and maximum peak RSS of 67.90 MB. Every A1 output has one SHA-256 and
every Y1 output has one SHA-256 across the eight runs.

Verification completed:

- all 18 panel cases completed with the fixed Cycle 984 release binary;
- the two changed records are truth-contained with truth k-mer precision 1.0;
- the other 16 panel FASTAs and all ten holdouts are byte-identical no-ops;
- full Rust tests: 463/463 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed; and
- repository-wide clippy remains blocked by 109 pre-existing diagnostics (112
  `error:` lines); none point to a Cycle 984 added line.

Artifacts:

- `work/cycle944-generalization/cycle984-final/`
- `work/cycle944-generalization/cycle984-holdout/`
- `work/cycle944-generalization/cycle984-resource/`

## Decision and next boundary

Promote exact-nested undercovered-family recovery. It transfers to an unseen
Arabidopsis seed, improves full+contained, >=90%, both coverage means, and
k-mer recall, and adds no measured artifact. The strict-full tie is unchanged.

The remaining common external-only surface is now split cleanly: 1,148 of
2,702 read-supported missing positions have no MinTx candidate, while many of
the candidate-present positions belong to weak or mosaic paths. The next
cycle should target upstream internal-gap materialization for the largest
candidate-absent families, using ordered mate/read-thread support across both
gap boundaries. Further global selector relaxation is unlikely to improve
strict full safely.
