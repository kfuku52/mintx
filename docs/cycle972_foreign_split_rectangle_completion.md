# Cycle 972: foreign-source split-rectangle completion

## Objective

Cycle 971 left ten case-by-truth full-recovery candidates whose five-record
paths used a source assigned to another MinTx gene-like group. Cycle 972 tests
whether these are unsafe cross-gene joins or one biological gene split by the
MinTx grouping layer, then restores only truth-free, graph-complete cases.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Residual diagnosis

The ten residual rows occur in core-A3, independent-A4/A6, and unseen-A8.
Direct source-sequence auditing showed that every nominally foreign source is
contained by an isoform of the same biological truth gene:

- the g8/g9 sources used by AT4G25880 candidates are AT4G25880 fragments;
- the g1/g2 sources used by AT4G29950 candidates are AT4G29950 fragments.

The failure is therefore a MinTx gene-group split, not evidence for a true
cross-gene fusion. No truth ID, species name, or reference sequence is used by
the production implementation.

Scanning the 18-case panel found four complete foreign-source 2x2 bridge
rectangles. The ten broader holdouts contain no complete family.

| Cycle | case | rectangle state | production decision |
|---:|---|---|---|
| 972 | core-A2 | three cells exact; missing cell contains two incumbents | reject |
| 972 | core-A3 | all four cells absent | append four |
| 972 | independent-A6 | all four cells absent | append four |
| 972 | unseen-A8 | three cells exact; one cell absent | append one |

## Truth-free gate

The new final default-only stage requires a five-record path with read-unitig
terminals, one retained foreign source, two bridge records, a complete 2x2
phase rectangle, and a nonempty target gene. The source sequence must still be
present in its own final gene group.

For an all-missing rectangle, all four candidates must be absent, the target
gene must have exactly two final records, minimum raw support is 150, minimum
raw and fractional support are respectively 90% and 85% of the family maxima,
source-to-target-final canonical 25-mer Jaccard is at most 0.05, and both
family-specific edge-pair supports of every cell are at least 4% of that
cell's raw support. The four cells are accepted atomically.

For a single-missing rectangle, the other three cells must already be exact,
the candidate must have raw and fractional support at least 90% of the family
maxima, exactly one target-gene record must be contained and at most half the
candidate length, candidate-to-target-final Jaccard must be at least 0.975,
and both edge-pair supports must be at least 10. Requiring exactly one
contained incumbent rejects the core-A2 counterexample.

Accepted records stay in the candidate target gene and receive the next
deterministic `MinTx_cN_gN_iN` isoform ID. The source gene is not merged, so
the stage does not fabricate a new gene assignment or change gene-group
count.

## Current performance

All rows below are current Cycle 972 results. The panel has 100 truth
transcripts per case. Resource values are measured only on common A1+Y1 and
therefore appear only on the all-18 row as the controlled common workload.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | common seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 972 | common A1+Y1 | 0.140000 | 0.190000 | 0.750000 | 0.750000 | 0.783202 | 0.800611 | 189 | 100 | 10 | 0.052910 | 16 | 0.999835 | 0.887093 | n/m | n/m |
| 972 | core seeds 1-3 | 0.140000 | 0.183333 | 0.770000 | 0.750000 | 0.796255 | 0.807977 | 529 | 294 | 35 | 0.066163 | 49 | 0.999718 | 0.888101 | n/m | n/m |
| 972 | independent seeds 4-6 | 0.130000 | 0.166667 | 0.736667 | 0.720000 | 0.798194 | 0.803318 | 573 | 298 | 42 | 0.073298 | 52 | 0.999599 | 0.891008 | n/m | n/m |
| 972 | unseen seeds 7-9 | 0.116667 | 0.163333 | 0.753333 | 0.733333 | 0.804834 | 0.828236 | 578 | 300 | 49 | 0.084775 | 65 | 0.999160 | 0.902341 | n/m | n/m |
| 972 | **all 18** | **0.128889** | **0.171111** | **0.753333** | **0.734444** | **0.799761** | **0.813177** | 1,680 | 892 | 126 | **0.075000** | 166 | **0.999493** | **0.893817** | **5.40** | **69.53** |

Across 900 truths, the nine added records recover seven additional strict
full and full+contained truths and ten additional >=90% single-record truths.
Mean best one-record coverage rises by 0.003816. Exact recall and chimeric
count are unchanged, while five added records are uncontained. K-mer precision
is neutral and k-mer recall rises by 0.000001. This is a recall-favorable
Pareto move with a small output and resource cost.

## Current tool comparison

This common Arabidopsis seed-1 plus yeast seed-1 table uses freshly verified
Cycle 972 MinTx default output and the established external-tool reruns on the
same reads and evaluator. The new stage is a no-op on both common cases.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 972 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.750000** | **0.750000** | **0.783202** | **0.800611** | 189 | 100 | 10 | **0.052910** | 16 | **0.999835** | 0.887093 | **5.40** | **69.53** |
| 972 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 972 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 972 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 972 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so this is a
file-level parser grouping rather than a biological gene-call count.

MinTx default ties Trinity on exact and strict-full recall and leads the three
external assemblers on full+contained recall, >=90% single-record recall, both
coverage means, k-mer precision, chimeric rate, and uncontained count. It is
1.49x faster and uses 40% less peak RAM than rnaSPAdes on the common pair.
It is not yet an across-the-board SOTA result: broad k-mer recall remains below
all three external tools, and strict full recall ties rather than exceeds
Trinity.

## Generalization, determinism, and resources

The Rust all-18 output changes only core-A3, independent-A6, and unseen-A8.
Their sequence/ID sets match the nine-record counterfactual exactly; the other
15 FASTA files are byte-identical to Cycle 971. All ten holdout FASTA files are
byte-identical to Cycle 971 and report zero complete rectangles and zero added
records.

The changed core-A3 FASTA and 471-field stitch summary each had one SHA-256
across nine fixed-binary reruns.

Eight interleaved fixed-binary measurements per version on common A1+Y1 gave
Cycle 971 median combined wall time and binary peak RSS of 5.310 seconds and
67.10 MB, versus 5.400 seconds and 69.53 MB for Cycle 972. The cost is 1.7%
wall time and 2.43 MB peak RSS in this run. Every measured FASTA was identical
within its case and version. MinTx remains faster and lower-RAM than rnaSPAdes.

## Verification

- all-18 production output matches the selected counterfactual sequence/ID
  sets and changes only the three intended cases;
- all ten broader holdouts are byte-identical no-ops;
- the false core-A2 single-missing family is rejected;
- the final stitch summary has 471 fields in both header and data rows;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed;
- full Rust tests: 446/446 passed;
- selected evaluator, gene/isoform, profile, aggregation, leaderboard,
  rendering, failure-summary, and overhang-materializer tests: 51/51 passed;
- strict production clippy reports the same 82 pre-existing errors and no
  Cycle 972 implementation line.

Artifacts:

- `work/cycle944-generalization/cycle972-candidate-oracle.tsv`
- `work/cycle944-generalization/cycle972-foreign-split-selections.tsv`
- `work/cycle944-generalization/cycle972-counterfactual/`
- `work/cycle944-generalization/cycle972-rust-final/`
- `work/cycle944-generalization/cycle972-aggregate.tsv`
- `work/cycle944-generalization/cycle972-holdout-final/`
- `work/cycle944-generalization/cycle972-determinism/`
- `work/cycle944-generalization/cycle972-resource-ab/`

## Decision and next boundary

Promote foreign-source split-rectangle completion in the recall-first default.
It closes nine graph-complete paths, recovers seven full truths, adds no
chimera, and remains a no-op on all ten holdouts. The small runtime, RSS,
record-count, and uncontained increases are justified by the recall gain.

Three residual case-by-truth failures remain: independent-A4 AT4G29950.3,
independent-A6 AT4G29950.3, and unseen-A8 AT4G29950.3. They share a biological
gene but do not form the complete 2x2 geometry required here. The next cycle
should characterize their cross-group non-rectangle path geometry and seek a
read-pair-supported local gene-split repair without weakening the rectangle
gate.
