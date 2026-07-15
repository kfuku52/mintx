# Cycle 973: foreign-family Pareto leader completion

## Objective

Cycle 972 left three strict-full candidates for AT4G29950.3 in independent-A4,
independent-A6, and unseen-A8. Their paths cross a MinTx gene-like-group
boundary but do not share the complete 2x2 rectangle required by Cycle 972.
Cycle 973 seeks a truth-free generalization that recovers these paths without
opening a broad foreign-source rescue.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Family analysis

The three residual candidates have different path shapes: zero, one, and two
bridge records. They nevertheless share the following evidence:

- exactly one foreign source record from exactly one foreign MinTx gene;
- that source sequence is still present exactly in its own final gene group;
- exactly one short target-gene final record is contained by the candidate;
- the candidate is not itself contained by an existing target-gene record;
- raw proper-mate support is 125-127;
- the candidate adds 2,492-3,058 bases over the contained target record;
- within the same target-gene/foreign-gene family, it uniquely maximizes raw
  support, fractional support, and sequence length simultaneously.

The 18-panel plus 10-holdout sweep first produced six panel leaders and one
mouse holdout leader. Three panel leaders were already contained by final full
records, while the mouse candidate used five bridge records. Rejecting covered
candidates and paths with more than two bridges leaves exactly the three
residual candidates and zero holdouts.

The absolute gates retain substantial margin: raw support at least 100,
additional sequence at least 1,000 bases, and contained incumbent at most 50%
of candidate length. The relative three-axis family maximum does the fine
selection. A tied maximum rejects the whole family instead of applying an
arbitrary tie-break.

## Implementation

The new default-only final stage runs after foreign split-rectangle completion.
It groups absent candidates by target gene and foreign source gene, finds a
unique simultaneous maximum in sequence length, raw proper-mate support, and
fractional support, then applies the containment, bridge-count, support, and
exact retained-source gates. Accepted sequences stay in the target gene and
receive the next deterministic `MinTx_cN_gN_iN` identifier. Gene-group count
does not change.

The full candidate is retained rather than truth-trimmed. The three truth
transcripts sit inside candidates with 3-57 bases on the left and 200-201 bases
on the right. Most extra k-mers are supported by other isoforms of the same
gene. No truth-free boundary distinguishes the exact isoform ends safely, so
forced trimming would risk losing the strict-full recovery.

## Current performance

All rows below are current Cycle 973 results. The panel has 100 truth
transcripts per case. Resource values are measured only on common A1+Y1 and
therefore appear only on the all-18 row as the controlled common workload.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | common seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 973 | common A1+Y1 | 0.140000 | 0.190000 | 0.750000 | 0.750000 | 0.783202 | 0.800611 | 189 | 100 | 10 | 0.052910 | 16 | 0.999835 | 0.887093 | n/m | n/m |
| 973 | core seeds 1-3 | 0.140000 | 0.183333 | 0.770000 | 0.750000 | 0.796255 | 0.807977 | 529 | 294 | 35 | 0.066163 | 49 | 0.999718 | 0.888101 | n/m | n/m |
| 973 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.743333 | 0.726667 | 0.798194 | 0.808528 | 575 | 298 | 42 | 0.073043 | 54 | 0.999510 | 0.891061 | n/m | n/m |
| 973 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.756667 | 0.736667 | 0.804834 | 0.831334 | 579 | 300 | 49 | 0.084629 | 66 | 0.999160 | 0.902586 | n/m | n/m |
| 973 | **all 18** | **0.128889** | **0.174444** | **0.756667** | **0.737778** | **0.799761** | **0.815946** | 1,683 | 892 | 126 | **0.074866** | 169 | **0.999463** | **0.893916** | **5.45** | **67.74** |

Across 900 truths, the three added records recover three strict full,
full+contained, and >=90% single-record truths. Mean best one-record coverage
rises by 0.002769. Exact recall, mean transcript coverage, gene groups, and
chimeric count are unchanged. Three records and three uncontained contigs are
added. K-mer recall rises by 0.000099 while k-mer precision falls by 0.000030.
This is a recall-favorable Pareto move with a small precision/output cost.

## Current tool comparison

This common Arabidopsis seed-1 plus yeast seed-1 table uses the verified Cycle
973 MinTx output and the established external-tool reruns on the same reads and
evaluator. The new stage is a no-op on both common cases.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 973 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.750000** | **0.750000** | **0.783202** | **0.800611** | 189 | 100 | 10 | **0.052910** | 16 | **0.999835** | 0.887093 | **5.45** | **67.74** |
| 973 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 973 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 973 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 973 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so this is a
file-level parser grouping rather than a biological gene-call count.

MinTx default ties Trinity on exact and strict-full recall and leads the three
external assemblers on full+contained recall, >=90% single-record recall, both
coverage means, k-mer precision, chimeric rate, and uncontained count. It is
1.48x faster and uses 41% less peak RAM than rnaSPAdes on the common pair.
It is not yet an across-the-board SOTA result: broad k-mer recall remains below
all three external tools, and strict full recall ties rather than exceeds
Trinity.

## Generalization, determinism, and resources

The Rust all-18 output changes only independent-A4, independent-A6, and
unseen-A8. Their sequence/ID sets match the three-record counterfactual
exactly; the other 15 FASTA files are byte-identical to Cycle 972. All ten
holdout FASTA files, including human, mouse, fresh seeds, and precise profiles,
are byte-identical to Cycle 972 and report zero added records.

The changed independent-A4 FASTA and 482-field stitch summary each had one
SHA-256 across nine fixed-binary reruns.

Eight interleaved fixed-binary measurements per version on common A1+Y1 gave
Cycle 972 median combined wall time and binary peak RSS of 5.350 seconds and
68.63 MB, versus 5.450 seconds and 67.74 MB for Cycle 973. The measured cost is
1.9% wall time with 0.89 MB lower maximum RSS. Every measured FASTA was
byte-identical within and across versions. MinTx remains faster and lower-RAM
than rnaSPAdes.

## Verification

- all-18 production output matches the selected counterfactual sequence/ID
  sets and changes only the three intended cases;
- all ten broader holdouts are byte-identical no-ops;
- the dominated independent-A4 candidate, covered panel candidates, tied
  synthetic family, and five-bridge mouse family are rejected;
- all 28 final stitch summaries have 482 fields in header and data rows;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed;
- full Rust tests: 448/448 passed;
- selected evaluator, gene/isoform, profile, aggregation, leaderboard,
  rendering, failure-summary, and overhang-materializer tests: 51/51 passed;
- strict production clippy reports the same 82 pre-existing errors and no
  Cycle 973 implementation symbol.

Artifacts:

- `work/cycle944-generalization/cycle973-foreign-family-leaders.tsv`
- `work/cycle944-generalization/cycle973-selections.tsv`
- `work/cycle944-generalization/cycle973-counterfactual/`
- `work/cycle944-generalization/cycle973-rust-final/`
- `work/cycle944-generalization/cycle973-aggregate.tsv`
- `work/cycle944-generalization/cycle973-holdout-final/`
- `work/cycle944-generalization/cycle973-determinism/`
- `work/cycle944-generalization/cycle973-resource-ab/`
- `work/cycle944-generalization/cycle973-candidate-oracle.tsv`

## Decision and next boundary

Promote unique foreign-family Pareto leader completion in the recall-first
default. It recovers the last three currently generated strict-full candidates,
adds no chimera, and remains a no-op on all ten holdouts. The small k-mer
precision, output-count, and wall-time costs are justified by the strict-full
and k-mer-recall gains.

Re-evaluating every retained component-spanning candidate against the Cycle
973 final output finds zero remaining candidates that would add a new strict
full truth. The post-selection frontier is therefore exhausted for this panel.
The next cycle must improve candidate generation: identify Trinity-only or
near-full common-panel truths, trace the missing terminal/internal graph path,
and generate a read-pair-supported candidate before applying the existing
conservative final selectors. This is also the most plausible route to improve
the remaining broad k-mer-recall deficit while moving strict full above the
current Trinity tie.
