# Cycle 975: missing-gene family recovery

## Objective

Cycle 975 targets read-supported transcript sequence that MinTx already
materializes but loses during final continuous-full selection. The change must
be truth-free, preserve the default recall-first profile, and improve k-mer and
transcript recovery without adding chimeric or uncontained records.

MinTx default remains the option-free
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Diagnosis

Common-panel external-only truth k-mers localize strongly to one entirely
missing Arabidopsis multi-isoform gene. MinTx already creates candidate paths
for this family with truth k-mer coverage up to 0.998291 and candidate k-mer
precision 1.0, but the final output contains no record from the gene.

The strict continuous-full selector requires every candidate k-mer to have
read count at least five. The missing family candidates have minimum count two,
no k-mer below two, strong proper-mate support, and 70 to 93 positions below
five. Consequently, every candidate and every incumbent is rejected. This is
a selector-local loss, not a reason to lower graph `min_count`: the Cycle 974
global count experiment showed that lowering it to three or two severely
damages continuity and specificity.

The same geometry appears in four Arabidopsis panel cases and no yeast case.
Choosing the raw-support leader alone is unsafe because one seed's leader is an
uncontained isoform mosaic. A family-central candidate is safe in all four
cases, while the raw leader is preferable when its proper-mate support is
decisively stronger.

## Implementation

The selector now admits one fallback representative only when the strict
selector otherwise emits no record for that gene. The fallback requires:

- at least four eligible candidates in the missing gene family;
- every candidate k-mer to have read count at least two;
- raw proper-mate support of at least 100;
- fractional support below the existing additive threshold of 20,000,000;
- zero foreign source records and at least one native source path.

The representative maximizes average family k-mer frequency, then proper-mate
support, length, and deterministic input order. The raw-support leader replaces
that central representative only when its raw support is at least 110% of the
central candidate's support. The selector emits one record, so this recovery
cannot expand a missing family into a large set of speculative isoforms.

The stitch summary records all thresholds, activation counts, and whether the
central or raw leader was selected. Unit tests cover central selection, the
110% raw-leader override, and exact rejection at the additive-stage boundary.

## Current performance

All rows below are current Cycle 975 results. Each case contains 100 truth
transcripts. Resource values use the controlled common A1+Y1 workload and are
shown on the aggregate row.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | common seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 975 | common A1+Y1 | 0.140000 | 0.190000 | 0.770000 | 0.760000 | 0.794519 | 0.812187 | 190 | 101 | 10 | 0.052632 | 16 | 0.999845 | 0.917462 | n/m | n/m |
| 975 | core seeds 1-3 | 0.140000 | 0.183333 | 0.776667 | 0.753333 | 0.803315 | 0.815119 | 531 | 296 | 35 | 0.065913 | 49 | 0.999727 | 0.906455 | n/m | n/m |
| 975 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.746667 | 0.730000 | 0.802721 | 0.812922 | 575 | 299 | 42 | 0.073043 | 54 | 0.999511 | 0.897479 | n/m | n/m |
| 975 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.756667 | 0.736667 | 0.808524 | 0.834955 | 580 | 301 | 49 | 0.084483 | 66 | 0.999163 | 0.911612 | n/m | n/m |
| 975 | **all 18** | **0.128889** | **0.174444** | **0.760000** | **0.740000** | **0.804853** | **0.820998** | 1,686 | 896 | 126 | **0.074733** | 169 | **0.999467** | **0.905182** | **5.565** | **68.95** |

Across 900 truths, exact and strict full are unchanged. Full+contained and
single-record 90% recall each gain two truths. Mean transcript coverage and
mean best one-record coverage each gain 0.003893, while k-mer recall gains
0.009907. Four records and four gene groups are added. Chimeric and uncontained
counts are unchanged, chimeric rate falls slightly, and k-mer precision rises
by 0.0000034. No case-level metric regresses.

The four added records are all truth-contained, have truth k-mer precision
1.0, and introduce zero non-truth k-mers. Two additions improve both
full+contained and single-record 90% recall. The other two improve continuous
coverage without crossing a recall threshold.

## Current tool comparison

This common Arabidopsis seed-1 plus yeast seed-1 table combines the freshly
measured Cycle 975 MinTx default result with the established same-input precise
and external-tool outputs.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 975 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.770000** | **0.760000** | **0.794519** | **0.812187** | 190 | 101 | 10 | 0.052632 | 16 | 0.999845 | 0.917462 | 5.565 | 68.95 |
| 975 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 975 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 975 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 975 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its gene
group count is a file-level parser grouping rather than a biological gene-call
count.

MinTx default ties Trinity on exact and strict-full recall. It leads all three
external assemblers on full+contained recall, single-record 90% recall, both
coverage means, k-mer precision, chimeric rate, uncontained count, speed, and
RAM. It is 1.45x faster and uses 40% less peak RAM than rnaSPAdes. This is not
yet across-the-board SOTA: strict full is still a tie, and k-mer recall 0.917462
still trails the external range 0.942979 to 0.959734.

## Generalization, determinism, and resources

All ten broader holdouts are byte-identical to Cycle 974: fresh Arabidopsis,
fresh yeast, human seeds 1 to 3, mouse seeds 1 to 3, and precise Arabidopsis and
yeast. The missing-family gate activates zero times on every holdout.

Eight interleaved fixed-binary measurements per version give Cycle 975 a
median common A1+Y1 wall time of 5.565 seconds and maximum peak RSS of 68.95 MB.
The simultaneously measured Cycle 974 binary has median wall time 5.685 seconds
and maximum peak RSS 66.98 MB. The new selector is 2.1% faster in this sample,
within normal run variation, and costs 1.97 MB at the observed maximum. It
remains well inside MinTx's speed and RAM Pareto lead over rnaSPAdes.

The eight resource reruns plus the full-panel run produce one core Arabidopsis
FASTA SHA-256, one summary SHA-256, and one candidate FASTA SHA-256 across nine
runs.

## Verification

- all 18 panel cases completed with the fixed Cycle 975 release binary;
- 14 panel FASTA files are byte-identical no-ops and four contain exactly one
  new truth-contained record;
- all ten holdout FASTA files are byte-identical no-ops;
- no panel or holdout quality regression was observed;
- full Rust tests: 452/452 passed;
- the benchmark command builder accepts omitted optional probe fields;
- `cargo fmt --check`, `cargo check --all-targets`, the discovered Python
  benchmark suite, and `git diff --check` passed.

Artifacts:

- `work/cycle944-generalization/cycle975-rust-focused/`
- `work/cycle944-generalization/cycle975-all18/`
- `work/cycle944-generalization/cycle975-aggregate.tsv`
- `work/cycle944-generalization/cycle975-holdout/`
- `work/cycle944-generalization/cycle975-resource-ab/`

## Decision and next boundary

Promote the missing-gene family fallback. It restores four high-confidence
records that the graph already generated, adds no chimera or uncontained
record, has no holdout effect, and recovers nearly one percentage point of
all-panel truth k-mers at negligible resource cost.

The common added record is only a few terminal bases short of exact full. The
next cycle should trace terminal read and mate evidence specifically around
newly retained family representatives, then apply a bounded post-selection
terminal completion only when nested overhang support preserves candidate
k-mer precision. This is the shortest current route from broad recovery to a
strict-full lead over Trinity without reopening global low-count graph paths.
