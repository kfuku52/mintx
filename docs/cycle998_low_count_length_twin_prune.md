# Cycle 998: redundant low-count length-twin pruning

Cycle 998 removes a narrow, repeatable class of redundant low-support output
records. On the 18-case panel it removes 14 records; all 14 are classified as
chimeric and uncontained. Exact, full, contained, coverage, and k-mer metrics
are unchanged.

## Diagnosis

The cycle first tested three recall-oriented paths and rejected them:

- short non-longest terminal containers raised k-mer recall but replaced
  truth-contained partial records with mixed extensions; all18
  full+contained recall and mean transcript coverage fell;
- direct exact-read extension found no terminal carrier even with a one-count
  k-mer floor and no mate-marker threshold; and
- broader phased support-leader promotion still could not distinguish the
  known safe path from chimeric leaders without using truth.

A final-record audit instead found seven independent Arabidopsis cases with
the same structure. Each affected gene contained two same-length records
marked `selection_source=low_count_candidate`. The pair contributed no
canonical k-mer absent from the retained records of that gene. All 14 records
were chimeric and none was truth-supported.

## Implementation

The final stitch stage now groups low-count candidates by gene and exact
length. A cluster is considered only when it has at least two records. The
entire cluster is removed only when every canonical k-mer it carries remains
in another currently retained record of the same gene.

Coverage is updated after each accepted removal. Thus two candidate clusters
cannot use one another as circular evidence and then both disappear. Output
order and surviving IDs are preserved. The implementation first discovers
eligible clusters and returns immediately when none exist; k-mer sets are
materialized one affected gene at a time.

The stitch summary reports candidate clusters, pruned clusters, and filtered
records. A regression test covers both an externally covered removable pair
and a pair whose k-mers are covered only by the pair itself.

## Current panel result

Rates and coverage values are macro-averaged over equal 50-transcript cases;
counts are summed.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 998 | common A1 + Y1 | 0.140000 | 0.190000 | 0.830000 | 0.790000 | 0.822125 | 0.834429 | 208 | 107 | 8 | 0.038462 | 14 | 0.999850 | 0.946681 |
| 998 | core seeds 1-3 | 0.143333 | 0.190000 | 0.823333 | 0.770000 | 0.827371 | 0.832472 | 592 | 331 | 30 | 0.050676 | 45 | 0.999744 | 0.946665 |
| 998 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.803333 | 0.760000 | 0.826219 | 0.828886 | 637 | 333 | 38 | 0.059655 | 50 | 0.999540 | 0.948605 |
| 998 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.816667 | 0.756667 | 0.827455 | 0.845254 | 643 | 333 | 43 | 0.066874 | 60 | 0.999190 | 0.948620 |
| 998 | all 18 cases | 0.130000 | 0.176667 | 0.814444 | 0.762222 | 0.827015 | 0.835537 | 1,872 | 997 | 111 | 0.059295 | 155 | 0.999491 | 0.947963 |

The production implementation finds seven candidate clusters, prunes all
seven, and removes 14 records. Its 18 FASTA sequence multisets exactly match
the accepted counterfactual. Relative to the input to this final prune,
records, chimeras, and uncontained contigs each fall by 14; all recall,
coverage, and k-mer values are bit-for-bit unchanged.

## Current tool comparison

The comparison uses the same Arabidopsis seed-1 and yeast seed-1 reads.
External and precise rows are locked same-read artifacts. Cycle 998 default
was freshly rerun. Runtime is the median summed organism time; MinTx RSS is
the mean over 16 fixed-binary A/B measurements.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 998 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 208 | 107 | 8 | **0.038462** | **14** | **0.999850** | 0.946681 | **7.455** | **65.47** |
| 998 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | 0.042017 | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 998 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 998 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 998 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so this is a
file-level parser grouping rather than a biological gene-call count.

MinTx leads the external tools in full+contained recall, >=90% recall, both
coverage means, k-mer precision, speed, RAM, chimeric rate, and uncontained
count, and ties Trinity on exact and strict-full recall. It is not
across-the-board SOTA: Trinity has higher k-mer recall, and all three external
assemblers emit fewer records.

## Holdouts and resources

The species, condition, and profile holdouts all have zero eligible clusters
and are sequence-identical to their pre-prune outputs.

| Cycle | holdout set | cases | candidate clusters | changed FASTAs | metric regressions |
|---:|---|---:|---:|---:|---:|
| 998 | fresh Arabidopsis + yeast | 2 | 0 | 0 | 0 |
| 998 | human seeds 1-3 | 3 | 0 | 0 | 0 |
| 998 | mouse seeds 1-3 | 3 | 0 | 0 | 0 |
| 998 | precise Arabidopsis + yeast | 2 | 0 | 0 | 0 |
| 998 | all holdouts | 10 | 0 | 0 | 0 |

Resources use eight interleaved post-warm-up runs of fixed binaries per
organism. Organism times are summed by replicate; RSS values pool the 16
individual processes.

| Cycle | path | seconds median | seconds mean | peak RSS median MB | peak RSS mean MB |
|---:|---|---:|---:|---:|---:|
| 998 | common A1 + Y1 | 7.455 | 7.515 | 64.65 | 65.47 |
| 998 | Arabidopsis A1 | 4.100 | 4.155 | 64.03 | 65.07 |
| 998 | yeast Y1 | 3.385 | 3.360 | 66.15 | 65.86 |

The fixed-binary A/B baseline had a 7.325-second median and 7.358-second mean,
so this final output scan costs about 0.13-0.16 seconds on the two-case common
panel. RSS fell by about 1.5 MB in the same run. The speed cost is small but is
reported rather than treated as zero.

## Verification

- final optimized all18 outputs are byte-identical to the accepted Cycle 998
  counterfactual outputs;
- ten species, condition, and profile holdouts are sequence no-ops;
- full Rust tests: 479/479 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed; and
- `cargo fmt --check`, `cargo check --all-targets`, and `git diff --check`
  pass.

Artifacts:

- `work/cycle944-generalization/cycle998-redundant-record-audit.tsv`
- `work/cycle944-generalization/cycle998-low-count-twin-prune/`
- `work/cycle944-generalization/cycle998-final-v2/`
- `work/cycle944-generalization/cycle998-holdout/`
- `work/cycle944-generalization/cycle998-resource-ab/`

## Decision and next boundary

Promote the low-count length-twin prune. It is a quality Pareto improvement:
artifact and record counts fall with no measured loss of recall, coverage, or
k-mer content. The remaining excess records are not explained by this exact
zero-novel pattern. The next cycle should audit same-gene records with small,
nonzero unique k-mer sets and require independent fragment-incidence or
source-path evidence before compacting them.
