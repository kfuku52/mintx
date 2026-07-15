# Cycle969 cross-source nested internal completion

## Objective

Convert a remaining long partial transcript to one-record full recovery without
adding another output record. The stage must use truth-free evidence, preserve
the precise profile and broader holdouts, and avoid the resource regression of
an unconditional late candidate scan.

## Residual diagnosis

The 4,734 Cycle 968 component-spanning candidates were re-annotated against
the final 18-case output. Fifteen rows, representing 13 case-by-truth targets,
still contained a truth that was not full in one final record. Their surfaces
were:

- three long same-source containers;
- one same-source path with no contained final record;
- ten foreign-source paths; and
- one path with no final incumbent.

The safest remaining case was Arabidopsis seed 3 truth `AT4G29950.3`. Candidate
106 (`MinTx_c0_g1_i107`, 3,325 bases) contained final sibling
`MinTx_c0_g1_i2` (2,640 bases). A second candidate from a different native
source, candidate 24 (`MinTx_c0_g1_i25`, 3,296 bases), was exactly nested in
the target and contained the same sibling. Both candidates had raw proper-mate
support 115 and fractional support 7,269,092. The target's maximum final-gene
25-mer Jaccard was 0.9284.

A truth-free sweep selected only this target across all 18 cases. The same
detector selected nothing on human seeds 1-3, mouse seeds 1-3, fresh
Arabidopsis and yeast, or precise Arabidopsis and yeast. Replacing the sibling
was preferable to appending the target: both choices gained the same full,
full+contained, and >=90% recovery, while replacement avoided one extra record
and uncontained contig and reduced the chimeric count by one.

## Implementation

The new final stage replaces one incumbent in place only when all of these
conditions hold:

1. the target is a four-record path with two terminal read unitigs, one native
   same-gene source, one bridge, and no foreign source;
2. the final gene has exactly two records and the target contains exactly one
   non-source sibling;
3. proper-mate raw support is at least 40;
4. the target adds 26 bases to at most five observed read lengths and has at
   least 0.900 canonical k-mer Jaccard against the final gene;
5. an independently generated same-gene candidate uses a different native
   source, contains the same sibling, and is exactly nested within 1-31 bases
   of the target; and
6. the corroborator has at least 100% of both the target's raw and fractional
   proper-mate support.

The incumbent ID, gene, isoform, record count, and output order are preserved.
The header records both candidate indices and native sources, path members,
support, added bases, and exact k-mer intersection/union. Eleven fixed-gate and
outcome columns extend the stitch summary from 421 to 432 fields.

The first implementation canonicalized every final sequence before knowing
whether a target existed and regressed common runtime/RAM. The final version
checks structure, support, and the two-record-gene bound first; common A1/Y1
return before source, sequence, or k-mer indices are allocated. Reverse
complements and k-mer sets are built lazily only for surviving targets. The
stage is enabled by the option-free recall-first default (formerly risky) and
is a no-op in the separate precise profile.

## Cycle 969 generalization panel

Each partition contains six cases and 300 truths. Resource columns are the
controlled common A1+Y1 measurement and therefore apply only to the all-18
row.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | common seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 969 | core seeds 1-3 | 0.140000 | 0.173333 | 0.756667 | 0.733333 | 0.795892 | 0.802124 | 525 | 294 | 35 | 0.066667 | 47 | 0.999718 | 0.888098 | n/m | n/m |
| 969 | independent seeds 4-6 | 0.130000 | 0.156667 | 0.730000 | 0.706667 | 0.797832 | 0.799596 | 569 | 298 | 42 | 0.073814 | 50 | 0.999599 | 0.891008 | n/m | n/m |
| 969 | unseen seeds 7-9 | 0.116667 | 0.153333 | 0.743333 | 0.723333 | 0.804834 | 0.821155 | 575 | 299 | 49 | 0.085217 | 62 | 0.999159 | 0.898400 | n/m | n/m |
| 969 | **all 18** | **0.128889** | **0.161111** | **0.743333** | **0.721111** | **0.799520** | **0.807625** | 1,669 | 891 | 126 | **0.075494** | 159 | **0.999492** | 0.892502 | **5.420** | **66.31** |

Across 900 truths, the in-place replacement gains one strict full,
full+contained, and >=90% single-record recovery. Mean best one-record coverage
increases by 0.001111. Exact recall and mean transcript coverage are unchanged;
chimeric count decreases by one; records, gene groups, and uncontained contigs
do not increase. K-mer precision and recall both increase slightly.

## Current tool comparison

This table uses the common Arabidopsis seed-1 and yeast seed-1 reads. MinTx
default is the current option-free recall-first profile, internally
`degraded-recall-full-chase-noisy` and formerly called risky. MinTx precise is
the separate conservative `--component-preset degraded-recall` profile.
Swiss-Prot guidance is off. The new stage is a sequence no-op on this common
pair; the default resource values are newly measured with the final Cycle 969
binary.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 969 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.750000** | **0.750000** | **0.783202** | **0.800611** | 189 | 100 | 10 | **0.052910** | 16 | **0.999835** | 0.887093 | **5.42** | **66.31** |
| 969 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | 0.042017 | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 969 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 969 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 969 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so this is a
file-level parser grouping rather than a biological gene-call count.

MinTx default ties Trinity on exact and strict-full recall and leads all three
external assemblers on full+contained recall, >=90% single-record recall, both
coverage means, k-mer precision, chimeric rate, and uncontained count. It is
1.49x faster and uses 42% less peak RAM than rnaSPAdes on the common pair.
Broad k-mer recall remains the main quality deficit.

## Generalization, determinism, and resources

Only core Arabidopsis seed 3 changes among the 18 cases. Independent seeds
4-6 and unseen seeds 7-9 are byte-identical to Cycle 968. The final gate also
fires zero times and leaves the FASTA byte-identical on all ten species,
condition, and profile holdouts.

The changed core-A3 FASTA and 432-field stitch summary each had one SHA-256
across nine reruns. All 18 final FASTA files and summaries are byte-identical
between the optimized and pre-optimization Cycle 969 implementations.

Controlled fixed-binary A/B used eight interleaved measurements per common
organism. Median common A1+Y1 wall time and decimal peak RSS were 5.760 seconds
and 67.47 MB for Cycle 968 versus 5.420 seconds and 66.31 MB for Cycle 969.
Every A1/Y1 FASTA was byte-identical. The direction is favorable but is treated
as measurement noise; the new late stage is classified as resource-neutral.

## Verification

- the all-18 output changes only core-A3 and matches the truth-free
  replacement counterfactual;
- all ten broader holdouts are byte-identical no-ops and report zero new-stage
  structural, corroborated, and replaced candidates;
- the final stitch summary has 432 fields in both header and data rows;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed;
- full Rust tests: 442/442 passed;
- selected evaluator, gene/isoform, profile, aggregation, leaderboard,
  rendering, failure-summary, and overhang-materializer tests: 50/50 passed;
- strict production clippy reports the same 82 pre-existing errors and no
  Cycle 969 implementation line.

Artifacts:

- `work/cycle944-generalization/cycle969-candidate-oracle.tsv`
- `work/cycle944-generalization/cycle969-corroboration-sweep.tsv`
- `work/cycle944-generalization/cycle969-final-verified/`
- `work/cycle944-generalization/cycle969-final-aggregate.tsv`
- `work/cycle944-generalization/cycle969-holdout-final-verified/`
- `work/cycle944-generalization/cycle969-determinism-final/`
- `work/cycle944-generalization/cycle969-resource-ab-final/`

## Decision and next boundary

Promote cross-source nested internal completion in the recall-first default.
It is Pareto-improving on the 18-case panel: one additional full recovery,
better single-record coverage and k-mer metrics, and one fewer chimera, with no
record, gene-group, uncontained, precise-profile, holdout, speed, or RAM
regression.

Fourteen residual new-full candidate rows remain. The next cycle should not
relax this gate or admit foreign-source paths. It should add read-pair phasing
for the remaining long same-source internal containers, then require a
cross-candidate competition margin before any further in-place replacement.
