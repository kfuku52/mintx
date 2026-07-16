# Cycle 996: phased support-leader rescue

Cycle 996 targets residual component-spanning candidates that are strongly
supported by proper read pairs but are absent from the final assembly. The
promoted rule is truth-free and deliberately narrow: it recovers one near-full
partial without increasing the measured chimera or uncontained counts.

## Implementation

The new late `append_final_phased_support_leaders` stage runs only in the
default recall-first continuous-full profile. For each inferred gene it:

1. removes candidates with a foreign native source;
2. chooses the single family leader across all remaining candidates by raw
   proper-mate support, fractional support, unique support, length, and a
   deterministic sequence/index tie break;
3. only then requires raw support >=64, exactly five path records, read unitigs
   at both ends, exactly one same-gene native source, and exactly two bridges;
4. requires at least 25 canonical k-mers absent from the final output; and
5. appends the leader under the inferred gene with full provenance metadata.

Choosing the leader before applying the novelty gate is essential. Applying
novelty first promoted lower-supported one-base error variants whenever the
true family leader was already represented in the final output. The final
novelty union is stored as a sorted `Vec<u64>` rather than a second large
`HashSet`, and it is updated after each accepted record.

Two regression tests cover successful strict-path recovery and the refusal to
promote a novel runner-up behind a covered higher-support leader.

## Rejected broader rules

The initial per-gene support-leader sweep was not safe enough:

| Cycle | all18 rule | selected | new strict full | truth novel k-mers | artifact novel k-mers |
|---:|---|---:|---:|---:|---:|
| 996 | novelty before leader, raw >=64, novel >=25 | 21 | 0 | 1,274 | 150 |
| 996 | leader before novelty, raw >=64, novel >=25 | 7 | 0 | 1,001 | 0 |
| 996 | leader first plus strict phased topology | 1 | 0 | 39 | 0 |

Appending all seven artifact-free leaders improved mean coverage, but six of
the seven combined intervals from incompatible isoforms. The all18 chimeric
count rose from 125 to 131 and the rate from 0.066313 to 0.069239, so that rule
was rejected. Replacing contained incumbents retained the six chimeras and
reduced core coverage, so it was also rejected.

## Current panel result

Rates and coverage values are macro-averaged over equal 50-transcript cases;
counts are summed. Cycle 995 is the fixed pre-change binary. Common resources
use eight interleaved post-warm-up A/B replicates per organism, with organism
runtimes summed.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 996 | common A1 + Y1 | 0.140000 | 0.190000 | 0.830000 | 0.790000 | 0.822125 | 0.834429 | 210 | 107 | 10 | 0.047619 | 16 | 0.999850 | 0.946681 | 7.390 | 71.00 |
| 996 | core seeds 1-3 | 0.143333 | 0.190000 | 0.823333 | 0.770000 | 0.827371 | 0.832472 | 596 | 331 | 34 | 0.057047 | 49 | 0.999744 | 0.946665 | n/a | n/a |
| 996 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.803333 | 0.760000 | 0.826180 | 0.828846 | 641 | 333 | 42 | 0.065523 | 54 | 0.999540 | 0.948536 | n/a | n/a |
| 996 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.816667 | 0.756667 | 0.827455 | 0.845254 | 649 | 333 | 49 | 0.075501 | 66 | 0.999190 | 0.948620 | n/a | n/a |
| 996 | all 18 cases | 0.130000 | 0.176667 | 0.814444 | 0.762222 | 0.827002 | 0.835524 | 1,886 | 997 | 125 | 0.066278 | 169 | 0.999491 | 0.947940 | n/a | n/a |

Only independent Arabidopsis seed 4 changes. One 1,789-bp record contributes
39 final-novel k-mers. Relative to Cycle 995, all18 full+contained recall rises
from 0.813333 to 0.814444, >=90% single-record recall from 0.761111 to 0.762222,
mean transcript coverage from 0.826016 to 0.827002, and mean best one-record
coverage from 0.834538 to 0.835524. Chimeric and uncontained counts are
unchanged.

## Current tool comparison

The common comparison uses the same Arabidopsis seed-1 and yeast seed-1 reads.
External and precise rows are locked same-read artifacts; Cycle 996 default was
freshly rerun and measured.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 996 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 210 | 107 | **10** | **0.047619** | **16** | **0.999850** | 0.946681 | **7.390** | **71.00** |
| 996 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 996 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 996 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 996 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so this is a
file-level parser grouping rather than a biological gene-call count.

MinTx continues to lead these external tools in full+contained recall, >=90%
recall, both coverage means, k-mer precision, speed, RAM, and artifact counts,
and ties Trinity on exact and strict-full recall. It is not across-the-board
SOTA: Trinity retains higher k-mer recall, and MinTx emits substantially more
records.

## Generalization and resources

All 18 production sequence multisets exactly match the accepted counterfactual.
Fresh Arabidopsis, fresh yeast, human seeds 1-3, mouse seeds 1-3, and both
precise profiles are sequence-multiset no-ops relative to Cycle 995.

The first implementation rebuilt a large final k-mer `HashSet` and regressed
common median runtime from 7.320 to 7.590 seconds and mean peak RSS from 70.98
to 74.03 MB. That implementation was rejected. After compacting the union,
the final interleaved A/B result is:

| Cycle | common seconds (median) | common seconds (mean) | mean peak RSS MB |
|---:|---:|---:|---:|
| 995 | 7.485 | 7.505 | 70.89 |
| 996 | 7.390 | 7.357 | 71.00 |

Runtime and RAM are therefore unchanged within run-to-run noise.

## Verification

- production all18 outputs match the strict accepted counterfactual;
- ten species, condition, and profile holdouts are Cycle 995 sequence no-ops;
- full Rust tests: 477/477 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed; and
- `cargo fmt --check`, `cargo check --all-targets`, and `git diff --check` pass.

Artifacts:

- `work/cycle944-generalization/cycle996-candidate-all18/`
- `work/cycle944-generalization/cycle996-support-leader-{append,hybrid,strict}/`
- `work/cycle944-generalization/cycle996-final/`
- `work/cycle944-generalization/cycle996-holdout/`
- `work/cycle944-generalization/cycle996-resource-ab-v2/`

## Decision and next boundary

Promote the strict phased support leader. It makes a small but clean Pareto
improvement: one additional record raises full+contained and near-full recall
without changing strict-full recall, chimera count, uncontained count, runtime,
or RAM.

The rejected six leaders show the next boundary clearly. Raw/fractional mate
support can rank a whole candidate but cannot prove compatibility across
multiple native isoform branches. The next cycle should derive branch-local
pair-incidence constraints from proper-mate equivalence classes before trying
to recover those larger missing intervals.
