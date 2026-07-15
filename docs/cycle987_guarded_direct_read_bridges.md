# Cycle 987: guarded direct-read orphan bridges

## Objective

Cycle 987 joins a Cycle 985 mate-linked orphan fragment to a retained record
when one physical read contains exact terminal anchors from both fragments in
the correct order. This targets positive gaps that Cycle 986's exact sub-k
overlap cannot cross, while excluding one-sided terminal guessing.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Calibration

A 16-base anchor and a maximum 100-base connector were audited across the
18-case panel. Direct read support alone was unsafe: several highly supported
candidates extended an already mosaic target. Target records therefore pass
one of two truth-free structural guards:

- the family contains only that target plus the orphan; or
- at least two other non-orphan family records independently cover 95% of the
  target's canonical k-mers.

The bridge then requires at least two distinct read pairs to produce the same
canonical merged sequence and requires a unique best sequence by support.
Existing containment and 6 through `k-1` exact-overlap pairs are excluded;
Cycle 986 already handles those surfaces.

Allowing one supporting read produced five panel candidates. Four were
truth-contained, while one contained a read-derived erroneous junction and was
not truth-contained. No general truth-free junction statistic separated all
five, so one-read recovery was rejected rather than promoted.

## Implementation

After Cycle 986 sub-k stitching, MinTx now:

1. identifies original mate-linked orphan records and same-family targets;
2. filters targets by containment, sub-k overlap, and independent k-mer
   corroboration;
3. indexes oriented 16-base target/orphan terminal anchors;
4. scans paired FASTQ records with rolling exact anchor codes;
5. materializes the intervening read bases only when both anchors occur in one
   read in order and within 100 bases; and
6. appends one support-unique merged isoform per orphan at support two or more.

Both source orders and orientations are indexed, so each raw read is scanned
once without constructing its reverse complement. Candidate hits are deduplicated
per physical pair. Invalid terminal bases skip an anchor rather than failing the
assembly.

The output marker is
`component_spanning_final_mate_linked_orphan_direct_read_bridge=1`. Fourteen
summary fields expose five thresholds plus orphan, target, observed, supported,
unique-best, record, sequence-base, and connector-base counts.

Across all 18 cases, 50 orphans yield 79 structurally compatible target pairs,
27 corroborated target pairs, 15 observed merged sequences, two support-two
sequences, and two unique-best additions. The additions contain 2,750 sequence
bases and 19 read-derived connector bases. Both are truth-contained with truth
k-mer precision 1.0; chimeric and uncontained counts do not increase.

## Current performance

Each case contains 50 truth transcripts. Rates and coverage means are
macro-averaged; counts are summed. Resource values apply only to common A1+Y1.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 987 | common A1+Y1 | 0.140000 | 0.190000 | **0.820000** | **0.790000** | **0.818968** | **0.834429** | 204 | 101 | 10 | 0.049020 | 16 | 0.999848 | **0.935504** | **7.185** | **72.48** |
| 987 | core seeds 1-3 | 0.140000 | 0.183333 | 0.803333 | 0.766667 | 0.815542 | 0.825593 | 561 | 296 | 35 | 0.062389 | 49 | 0.999733 | 0.921745 | n/m | n/m |
| 987 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.766667 | 0.743333 | 0.808100 | 0.816479 | 606 | 299 | 42 | 0.069307 | 54 | 0.999517 | 0.907883 | n/m | n/m |
| 987 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.790000 | 0.753333 | 0.817083 | 0.840244 | 617 | 301 | 49 | 0.079417 | 66 | 0.999171 | 0.921846 | n/m | n/m |
| 987 | **all 18** | **0.128889** | **0.174444** | **0.786667** | **0.754444** | **0.813575** | **0.827439** | 1,784 | 896 | 126 | **0.070628** | 169 | **0.999474** | **0.917158** | n/m | n/m |

Relative to Cycle 986, all-18 `>=90% single-record` recovery gains one of 900
truths, mean transcript coverage gains 0.000014, mean best-record coverage gains
0.000207, and k-mer recall gains 0.000031. Exact sequence, strict full,
full+contained, gene groups, chimeric records, uncontained records, and k-mer
precision are unchanged. Records increase by two.

The two additions are a 1,490-base YKL103C record with five connector bases and
support two, and a 1,260-base AT1G30814.4 record with 14 connector bases and
support three. They reach approximately 96.4% and 85.5% best-record coverage,
respectively. Neither reaches strict full, so this cycle improves physical
continuity without yet moving the primary strict-full boundary.

## Current tool comparison

The comparison uses the same common Arabidopsis seed 1 plus yeast seed 1
inputs. External rows remain the locked fresh same-input runs. MinTx default is
freshly measured with the final Cycle 987 release binary; precise remains
byte-identical to its conservative baseline.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 987 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.820000** | **0.790000** | **0.818968** | **0.834429** | 204 | 101 | 10 | 0.049020 | 16 | 0.999848 | 0.935504 | **7.185** | **72.48** |
| 987 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 987 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 987 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 987 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its group
count is parser-derived.

MinTx retains clear leads in full+contained recovery, `>=90%` single-record
recovery, both coverage means, k-mer precision, chimeric rate, uncontained
count, speed, and RAM. It is 1.12x faster and uses 37% less peak RAM than
rnaSPAdes in this measurement. It is not yet across-the-board SOTA: exact and
strict full only tie Trinity, and k-mer recall 0.935504 remains below RNA-Bloom
0.942979, rnaSPAdes 0.945043, and Trinity 0.959734.

## Holdouts, resources, and verification

Fresh Arabidopsis, fresh yeast, human seeds 1-3, mouse seeds 1-3, and both
precise cases are byte-identical no-ops relative to Cycle 986 in FASTA, metrics,
per-record, and per-transcript outputs. Human/mouse cases expose structural and
corroborated target pairs but no same-read bridge sequence, giving negative
safety evidence but no positive holdout recovery evidence.

Eight fixed-binary common A1+Y1 runs give a median paired wall time of 7.185
seconds, range 6.880 to 7.430 seconds, and maximum peak RSS of 72.48 MB. Every
A1 FASTA has one SHA-256 and every Y1 FASTA has one SHA-256 across all eight
runs. Final optimized FASTAs are byte-identical to the evaluated Cycle 987
outputs. Relative to Cycle 986's 6.880 seconds and 73.15 MB, the added indexed
scan costs 0.305 seconds at the median; the RSS difference is measurement
variation in the favorable direction.

Verification completed:

- all 18 panel cases and all ten holdouts completed with Cycle 987 code;
- the Rust implementation exactly reproduces every guarded prototype metric;
- both added records are truth-contained with truth k-mer precision 1.0;
- full Rust tests: 468/468 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed; and
- repository-wide clippy remains blocked by 112 pre-existing `error:` lines;
  none mention a Cycle 987 symbol.

Artifacts:

- `work/cycle944-generalization/cycle987-final/`
- `work/cycle944-generalization/cycle987-holdout/`
- `work/cycle944-generalization/cycle987-resource/`
- `work/cycle944-generalization/cycle987-aggregate.tsv`
- `work/cycle944-generalization/cycle987-probe-aggregate.tsv`

## Decision and next boundary

Promote guarded direct-read bridging. It extends two partials across positive
gaps with no measured error increase, costs about 0.3 common-panel seconds, and
keeps MinTx ahead of rnaSPAdes on both speed and RAM.

Strict full remains unchanged because the two merged records still lack one
terminal tip. The next boundary is post-bridge terminal completion using only
two-sided or independently corroborated evidence. In particular, a newly
bridged record can be compared with same-family longer corroborators for a
consistent exact terminal union; one-sided count-one read extension remains
excluded.
