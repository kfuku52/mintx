# Cycle967 same-provenance near-containment terminal union

## Objective

Convert a residual multi-record full recovery into one exact full record without
opening a broad overlap or mate-chain gate. Candidate generation remains
truth-free. Truth is used only to measure the counterfactual and final output.

## Residual diagnosis

An overlapping-pair probe first merged `R1` with oriented `R2` when the pair had
an exact overlap of at least 20 bases. Across the 18-case panel, 11.2-12.0% of
pairs merged. Only 21 same-gene cross-record bridge sequences were found. Adding
all of them produced no exact or full conversion, increased mean k-mer recall by
only 0.000535, and increased chimeric and uncontained records by 14 each. The
only two-pair-supported bridge was itself chimeric and uncontained. This route
was rejected.

A separate existing-record oracle then asked whether records from one output
gene could cover an entire truth by exact suffix-prefix overlaps of at least 25
bases. Among 900 truths, there was exactly one new conversion beyond existing
single-record full recoveries:

- case: `ind-Y6`;
- truth: `YGL087C_mRNA`, 414 bases;
- records: oriented `MinTx_c0_g39_i3` and `MinTx_c0_g39_i1`;
- exact overlap: 412 bases; and
- contribution: one complementary terminal base from each record.

Both records resolve to the same oriented native source path. This gives a
truth-free discriminator that is substantially stronger than same-gene overlap
alone.

## Implementation

Cycle 967 adds a final-output completion stage after phased terminal overhangs.
It appends a union only when all of these conditions hold:

1. both records have the same MinTx gene;
2. their oriented `proper_mate_source_path` values are identical;
3. their exact suffix-prefix overlap is at least 100 bases and at least 98% of
   both records;
4. each record contributes 1-4 bases beyond the overlap; and
5. the canonical union sequence is not already present.

An unannotated incumbent uses its own oriented record ID as its source path.
Thus two unrelated incumbents cannot pass the source-path gate. Existing
records are preserved, so terminal isoforms are not destructively collapsed.
The accepted sequence is emitted as `MinTx_c0_g39_i4` with explicit provenance
and overlap metadata.

The overlap search is gene-local. Because each side may add at most four bases,
the implementation tests at most four possible overlap lengths instead of
scanning every length down to 100 bases. It performs no read rescan and builds
no new global index.

Six new stitch-summary fields report the fixed gates, candidate records, added
records, and novel terminal bases. The wide summary now has 412 fields in both
rows.

## Cycle 967 generalization panel

Each partition contains six cases and 300 truths. Resource columns are the
controlled common A1+Y1 measurement and therefore apply only to the all-18 row.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | common seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 967 | core seeds 1-3 | 0.140000 | 0.170000 | 0.753333 | 0.730000 | 0.795892 | 0.798790 | 525 | 294 | 36 | 0.068571 | 47 | 0.999718 | 0.887784 | n/m | n/m |
| 967 | independent seeds 4-6 | 0.130000 | 0.153333 | 0.730000 | 0.706667 | 0.797832 | 0.799592 | 568 | 298 | 42 | 0.073944 | 49 | 0.999599 | 0.891008 | n/m | n/m |
| 967 | unseen seeds 7-9 | 0.116667 | 0.150000 | 0.740000 | 0.720000 | 0.804834 | 0.817822 | 574 | 299 | 49 | 0.085366 | 61 | 0.999159 | 0.898400 | n/m | n/m |
| 967 | **all 18** | **0.128889** | **0.157778** | **0.741111** | **0.718889** | **0.799520** | **0.805402** | 1,667 | 891 | 127 | **0.076185** | 157 | **0.999492** | 0.892397 | **5.769** | **66.42** |

The accepted union increases exact and full 1-record recovery by one truth
across the 900-truth panel. Mean best 1-record coverage also increases slightly.
Full+contained, >=90% recall, mean transcript coverage, chimeric count,
uncontained count, and both global k-mer metrics are unchanged. One valid record
is added, so the chimeric rate decreases from the larger denominator.

## Current tool comparison

This table uses the common Arabidopsis seed-1 and yeast seed-1 reads. Cycle 967
MinTx default is the current option-free, recall-first profile, formerly called
risky. MinTx precise is the separate conservative
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.
Precise and external rows are locked same-read rerun artifacts.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 967 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.750000** | **0.750000** | **0.783202** | **0.800611** | 189 | 100 | 10 | **0.052910** | 16 | **0.999835** | 0.887093 | **5.77** | **66.4** |
| 967 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | 0.042017 | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 967 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 967 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 967 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so this is a
file-level parser grouping rather than a biological gene-call count.

On the common pair, MinTx default still ties Trinity on exact and strict-full
recall. It leads all three external assemblers on full+contained recall, >=90%
one-record recall, both coverage means, k-mer precision, chimeric rate, and
uncontained count. It is 1.40x faster and uses 42% less peak RAM than rnaSPAdes.
Broad k-mer recall remains the main quality deficit.

## Generalization and resources

The new gate fires once in the 18-case panel and nowhere else. Human seeds 1-3,
mouse seeds 1-3, fresh-RNA Arabidopsis and yeast, and common precise
Arabidopsis/yeast are all byte-identical to Cycle 966. This includes both
species and profile holdouts.

The changed `ind-Y6` FASTA and 412-column stitch summary each had one unique
SHA-256 across one warm-up and eight measured reruns.

Controlled fixed-binary A/B used eight interleaved measurements per common
organism. Cycle 967 measured 5.769 seconds and 66.42 MB peak RSS; the colocated
Cycle 966 control measured 5.950 seconds and 66.30 MB. The runtime difference
changes sign across repeated benchmark batches, while the final RAM difference
is 0.2%, so the bounded implementation is treated as resource-neutral.

## Verification

- final bounded Cycle 967 FASTA files are byte-identical to the accepted
  pre-optimization Rust output in all 18 cases;
- all ten species, condition, and profile holdouts are byte-identical no-ops;
- the one Rust candidate and its canonical sequence match the strict truth-free
  counterfactual;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed;
- full Rust tests: 439/439 passed;
- selected evaluator, gene/isoform, profile, aggregation, leaderboard,
  rendering, failure-summary, and overhang-materializer tests: 51/51 passed;
- the stitch summary has 412 fields in both header and data rows; and
- strict clippy reports the same 82 pre-existing production-target errors and
  no Cycle 967 implementation line.

Artifacts:

- `work/cycle944-generalization/cycle967-merged-pair-support1/`
- `work/cycle944-generalization/cycle967-stitch-oracle/`
- `work/cycle944-generalization/cycle967-near-union-strict/`
- `work/cycle944-generalization/cycle967-rust-final/`
- `work/cycle944-generalization/cycle967-holdout-final/`
- `work/cycle944-generalization/cycle967-determinism/`
- `work/cycle944-generalization/cycle967-resource-ab-bounded/`

## Decision and next boundary

Promote the same-provenance near-containment union. It is a narrow Pareto
improvement: one exact/full conversion, no quality regression, no holdout
activation, and resource-neutral execution.

The oracle found no other current truth that can become exact full through a
same-gene exact-overlap chain of existing records. The next partial-to-full step
must therefore reconstruct missing internal sequence rather than widen this
terminal union. Overlapping paired fragments are useful only when integrated
into a read-supported graph path; appending their raw cross-record unions is
not safe. The highest-value remaining quality target is a bounded internal path
completion that also recovers the k-mers behind MinTx's recall deficit.
