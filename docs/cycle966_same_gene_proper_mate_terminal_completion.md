# Cycle 966: same-gene proper-mate terminal completion

## Goal

Recover long terminal sequence beyond the 15-base transformed-record boundary
without reopening broad support-one extension. Keep strict recall, output
count, chimera, and uncontained guardrails unchanged on independent and unseen
seeds, and avoid an additional FASTQ scan.

`MinTx default` remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile, formerly called risky. It is
separate from conservative `MinTx precise` (`--component-preset
degraded-recall`). Swiss-Prot guidance remains off.

## Residual diagnosis

The Cycle 965 all-record terminal probe found five proper-mate records with a
50-base exact terminal anchor, raw support >=1, compatible support >=3, mate
support >=1, and compatible:conflicting support >=2:1. Added lengths were 59,
77, 88, 95, and 100 bases.

Four extensions remained truth-supported; the unsafe unseen Arabidopsis seed-8
extension was the only record with `proper_mate_unique_support=0`. Requiring
unique support removed that artifact. The broad unique-support gate still
changed one core yeast, one human, and one mouse record without improving a
global metric. Their source evidence separated them further:

- the three records that improve transcript coverage have a
  `proper_mate_source_path` in the same MinTx gene group;
- the no-effect core yeast and human records have no source path; and
- the no-effect mouse record has a source path from a different gene group.

The final truth-free gate therefore requires both unique proper-mate support
and a same-gene source path.

## Implementation

Proper-mate records are admitted to the existing first phased-overhang FASTQ
stream only when:

1. `component_spanning_proper_mate_selected=1`;
2. `proper_mate_unique_support >= 1`;
3. the oriented `proper_mate_source_path` parses to the record's MinTx gene;
4. a 50-base exact terminal anchor has raw support >=1, compatible nested
   support >=3, and mate-to-source k-mer support >=1;
5. compatible support is at least twice conflicting support; and
6. total added sequence is at most 100 bases.

The extension replaces the record in place only if nonredundant. It shares the
existing FASTQ scan and candidate storage, so no read cache, read index, or
additional scan is introduced. The common proposal application was factored
so transformed nested and proper-mate extensions retain separate FASTA
provenance.

Twelve new stitch-summary fields report the source-path requirement, gates,
eligible records, candidates, replacements, redundancy, and added bases. The
summary contract now has 406 header and value fields.

Across all 18 degraded cases, 340 same-gene proper-mate records are eligible.
Only three candidates pass and all three are applied:

| Cycle | case | record | side | added bases | raw | compatible | mate |
|---:|---|---|---|---:|---:|---:|---:|
| 966 | core Arabidopsis seed 1 | `MinTx_c0_g22_i4` | prefix | 100 | 1 | 5 | 1 |
| 966 | independent yeast seed 5 | `MinTx_c0_g16_i2` | prefix | 59 | 1 | 9 | 1 |
| 966 | unseen Arabidopsis seed 9 | `MinTx_c0_g23_i4` | prefix | 95 | 1 | 6 | 1 |

## Boundary-trim decision

Trimming extra flanks could theoretically convert truth-containing records to
exact sequences, but the truth-free boundary evidence is absent. The raw-read
endpoint probe covered 32 truth-record containment hits for 26 nonexact full
transcripts. Extra sequence occurred at 24 left boundaries and 23 right
boundaries. None of those true boundaries was the unique maximum read-start or
read-end pileup in its terminal window.

Boundary trimming is therefore rejected for this cycle. Selecting those cuts
from the benchmark truth would inflate exact recall without a generalizable
assembly rule.

## Current panel result

Rates and coverage values are macro-averaged over equal 50-transcript cases;
counts are summed. Common resources are means from eight interleaved post-warm-
up measurements per organism, with organism runtimes summed.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 966 | common A1 + Y1 | 0.140000 | 0.190000 | 0.750000 | 0.750000 | 0.783202 | 0.800611 | 189 | 100 | 10 | 0.052910 | 16 | 0.999835 | 0.887093 | 5.38 | 66.7 |
| 966 | core seeds 1-3 | 0.140000 | 0.170000 | 0.753333 | 0.730000 | 0.795892 | 0.798790 | 525 | 294 | 36 | 0.068571 | 47 | 0.999718 | 0.887784 | n/a | n/a |
| 966 | independent seeds 4-6 | 0.126667 | 0.150000 | 0.730000 | 0.706667 | 0.797832 | 0.799584 | 567 | 298 | 42 | 0.074074 | 49 | 0.999599 | 0.891008 | n/a | n/a |
| 966 | unseen seeds 7-9 | 0.116667 | 0.150000 | 0.740000 | 0.720000 | 0.804834 | 0.817822 | 574 | 299 | 49 | 0.085366 | 61 | 0.999159 | 0.898400 | n/a | n/a |
| 966 | all 18 cases | 0.127778 | 0.156667 | 0.741111 | 0.718889 | 0.799520 | 0.805399 | 1,666 | 891 | 127 | 0.076230 | 157 | 0.999492 | 0.892397 | n/a | n/a |

Across all 900 truths, strict recall and every listed artifact measure remain
unchanged. Mean transcript and best-one-record coverage both increase by
0.000164. K-mer recall increases by 0.0000465 and k-mer precision increases
slightly. Records and gene groups are unchanged.

## Current tool comparison

This table uses the common Arabidopsis seed-1 and yeast seed-1 reads. Cycle 966
MinTx default is a current release rerun. Precise and external rows are locked
same-read artifacts.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 966 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.750000** | **0.750000** | **0.783202** | **0.800611** | 189 | 100 | 10 | 0.052910 | 16 | 0.999835 | 0.887093 | 5.38 | 66.7 |
| 966 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 966 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 966 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 966 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so this is a
file-level parser grouping rather than a biological gene-call count.

MinTx default still ties Trinity on exact and strict-full recall and leads all
three external assemblers on full+contained recall, >=90% one-record recall,
both coverage means, k-mer precision, and every listed artifact measure. It is
1.50x faster and uses about 42% less RAM than rnaSPAdes. Broad k-mer recall
remains the main quality deficit against all three external assemblers.

## Generalization and resources

Human seeds 1-3, mouse seeds 1-3, fresh-RNA Arabidopsis and yeast, and the two
common precise runs are sequence-multiset identical to Cycle 965. The
same-gene refinement specifically removes two safe but metric-neutral human
and mouse extensions observed under the broader unique-support gate.

Controlled Cycle 965/Cycle 966 A/B used separately fixed release binaries,
eight interleaved measurements per organism, and alternating order:

| Cycle | common seconds | mean peak RSS MB |
|---:|---:|---:|
| 965 | 5.314 | 66.52 |
| 966 | 5.377 | 66.72 |

The measured change is +1.2% runtime and +0.29% RAM, smaller than replicate
variation. A1 and Y1 FASTA and summary outputs are byte-identical over one
warm-up and eight measured runs each.

## Verification

- Rust release outputs match the explicit truth-free same-gene Python
  counterfactual sequence multiset in all 18 cases;
- ten species, condition, and profile holdouts are sequence-multiset no-ops;
- the stitch summary has 406 fields in both header and data rows;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed;
- full Rust tests: 438/438 passed;
- selected evaluator, gene/isoform, profile, aggregation, leaderboard,
  rendering, failure-summary, and overhang-materializer tests: 50/50 passed;
- strict clippy reports the same 82 pre-existing production-target errors and
  no Cycle 966 implementation line.

Artifacts:

- `work/cycle944-generalization/cycle966-same-gene-counterfactual/`
- `work/cycle944-generalization/cycle966-rust-final/`
- `work/cycle944-generalization/cycle966-holdout-final/`
- `work/cycle944-generalization/cycle966-boundary-trim/`
- `work/cycle944-generalization/cycle966-resource-ab/`

## Decision and next boundary

Promote same-gene proper-mate terminal completion. It is a small Pareto
improvement: three long partial extensions generalize across core, independent,
and unseen partitions while strict recall, artifacts, output count, and all ten
broader holdouts remain fixed. The next full-recall step needs an insert-
consistent mate-landing chain or graph-consensus bridge; endpoint-only exact
trimming remains closed.
