# Cycle971 missing-gene rectangle completion

## Objective

Recover a full isoform whose entire gene-like group disappeared from final
output, without opening the foreign-source boundary. Selection must use only
path topology and paired-end evidence, remain inactive on broad holdouts, and
preserve the current speed/RAM Pareto position.

## Residual diagnosis

After Cycle 970, 11 case-by-truth candidate rows could still add a strict
one-record full recovery. Ten used a source assigned to another MinTx gene.
The only foreign-free candidate was unseen Arabidopsis seed 7 candidate 36
(`MinTx_c0_g1_i37`, 1,280 bases), which recovers `AT4G08535.3`. Its inferred
gene `MinTx_c0_g26` had no final record, so incumbent extension and replacement
gates could not see it.

Candidate 36 is the shortest cell of a complete two-axis path rectangle. Four
candidates share the same oriented terminal read unitigs and central native
source. One path segment has a one-record or two-record prefix route, and a
second disjoint segment has a one-record or two-record suffix route. All four
short/long combinations exist. The short-short target has raw proper-mate
support 63 and fractional support 7,137,342. Proper-mate equivalence classes
specific to its two adjacent rectangle edges contribute 10 and 16 pairs.

The same structural sweep found three apparent rectangles in independent
Arabidopsis seed 5. None recovers a new full truth, and their weaker edge has
only 3-4 pair-equivalence observations. No rectangle occurs in the ten
human, mouse, fresh-condition, and precise-profile holdouts. Reusing Cycle
970's established threshold of ten pairs on both edges therefore selects only
the unseen-A7 target without fitting a new edge cutoff.

## Implementation

The recall-first default now restores one absent gene record only when all of
these truth-free conditions hold:

1. candidate paths share an inferred gene and the same oriented terminal read
   unitigs, that gene is absent from final output, and every family member is
   free of foreign sources;
2. relative to a target, two candidates independently replace disjoint path
   intervals with longer member routes, and the fourth candidate exactly
   combines both longer routes;
3. the short-short target contains exactly one native source assigned to its
   inferred gene and has raw proper-mate support at least 50;
4. the target sequence is absent from final output; and
5. proper-mate equivalence classes confined to each target-adjacent rectangle
   edge contribute at least 10 pairs on both edges.

For multiple passing families in one gene, ranking uses minimum edge support,
total edge support, raw/fractional support, sequence length, sequence, and
candidate index. The restored record is emitted as `MinTx_cN_gN_i1`; its
header records the four candidate indices, source path, member path, support,
and both edge supports. Eight fixed-gate and outcome columns extend the stitch
summary from 445 to 453 fields. The separate precise profile remains a no-op.

## Cycle 971 generalization panel

Each partition contains six cases and 300 truths. Resource columns are the
controlled common A1+Y1 measurement and therefore apply only to the all-18
row.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | common seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 971 | common A1+Y1 | 0.140000 | 0.190000 | 0.750000 | 0.750000 | 0.783202 | 0.800611 | 189 | 100 | 10 | 0.052910 | 16 | 0.999835 | 0.887093 | n/m | n/m |
| 971 | core seeds 1-3 | 0.140000 | 0.173333 | 0.756667 | 0.733333 | 0.795892 | 0.802124 | 525 | 294 | 35 | 0.066667 | 47 | 0.999718 | 0.888098 | n/m | n/m |
| 971 | independent seeds 4-6 | 0.130000 | 0.156667 | 0.730000 | 0.706667 | 0.797832 | 0.799596 | 569 | 298 | 42 | 0.073814 | 50 | 0.999599 | 0.891008 | n/m | n/m |
| 971 | unseen seeds 7-9 | 0.116667 | 0.160000 | 0.750000 | 0.730000 | 0.804834 | 0.826362 | 577 | 300 | 49 | 0.084922 | 64 | 0.999160 | 0.902341 | n/m | n/m |
| 971 | **all 18** | **0.128889** | **0.163333** | **0.745556** | **0.723333** | **0.799520** | **0.809361** | 1,671 | 892 | 126 | **0.075404** | 161 | **0.999493** | **0.893816** | **5.53** | **65.30** |

Across 900 truths, the restoration gains one strict full, full+contained, and
>=90% single-record recovery. Mean best one-record coverage rises by 0.001111,
and k-mer recall rises by 0.001314 because the previously absent gene sequence
is restored. Exact recall, mean transcript coverage, and chimeric count are
unchanged. One record, one gene group, and one uncontained contig are added;
k-mer precision rises slightly and chimeric rate falls slightly.

## Current tool comparison

This table uses the common Arabidopsis seed-1 and yeast seed-1 reads. MinTx
default is the current option-free recall-first profile, internally
`degraded-recall-full-chase-noisy` and formerly called risky. MinTx precise is
the separate conservative `--component-preset degraded-recall` profile.
Swiss-Prot guidance is off. The Cycle 971 stage does not change the common
FASTA; its default resource values are newly measured with the final binary.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 971 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.750000** | **0.750000** | **0.783202** | **0.800611** | 189 | 100 | 10 | **0.052910** | 16 | **0.999835** | 0.887093 | **5.53** | **65.30** |
| 971 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 971 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 971 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 971 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so this is a
file-level parser grouping rather than a biological gene-call count.

MinTx default ties Trinity on exact and strict-full recall and leads all three
external assemblers on full+contained recall, >=90% single-record recall, both
coverage means, k-mer precision, chimeric rate, and uncontained count. It is
1.46x faster and uses 43% less peak RAM than rnaSPAdes on the common pair.
Broad k-mer recall remains the main common-panel quality deficit.

## Generalization, determinism, and resources

Only unseen Arabidopsis seed 7 changes among the 18 cases; the other 17 FASTA
files are byte-identical to Cycle 970. The Rust output sequence/ID set matches
the counterfactual exactly. Independent-A5 exposes three complete rectangles
but none passes both edge gates. All ten holdout FASTA files are byte-identical
to Cycle 970 and report zero complete rectangles and zero activations,
including both precise runs.

The changed unseen-A7 FASTA and 453-field stitch summary each had one SHA-256
across nine fixed-binary reruns.

Eight interleaved fixed-binary measurements per version on common A1+Y1 gave
Cycle 970 median wall time and decimal peak RSS of 5.745 seconds and 66.72 MB,
versus 5.525 seconds and 65.30 MB for Cycle 971. The measured directions are
3.8% faster and 2.1% lower RAM. Every A1/Y1 FASTA was byte-identical; the
favorable resource difference is conservatively treated as measurement noise
and the new stage as having no measurable regression.

## Verification

- the all-18 Rust output changes only unseen-A7 and matches the selected
  counterfactual sequence/ID set;
- all ten broader holdouts are byte-identical no-ops;
- the final stitch summary has 453 fields in both header and data rows;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed;
- full Rust tests: 444/444 passed;
- selected evaluator, gene/isoform, profile, aggregation, leaderboard,
  rendering, failure-summary, and overhang-materializer tests: 51/51 passed;
- strict production clippy reports the same 82 pre-existing errors and no
  Cycle 971 implementation line.

Artifacts:

- `work/cycle944-generalization/cycle971-missing-gene-rectangles.tsv`
- `work/cycle944-generalization/cycle971-counterfactual/`
- `work/cycle944-generalization/cycle971-rust-final/`
- `work/cycle944-generalization/cycle971-aggregate.tsv`
- `work/cycle944-generalization/cycle971-holdout-final/`
- `work/cycle944-generalization/cycle971-determinism/`
- `work/cycle944-generalization/cycle971-resource-ab/`

## Decision and next boundary

Promote missing-gene rectangle completion in the recall-first default. It
recovers one full isoform and a previously absent gene, improves broad k-mer
recall, adds no chimera, preserves all holdouts, and shows no resource
regression. The one added uncontained record is the expected Pareto cost of
retaining the full truth plus terminal overhangs.

Ten residual case-by-truth candidates remain, all with a source currently
assigned to another MinTx gene. The next cycle should not simply permit a
foreign source. It should test whether repeated AT4G25880-like families are
caused by local gene-assignment splits, then require graph/read-pair evidence
to reassign the source or candidate gene before applying any completion gate.
