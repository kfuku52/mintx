# Cycle 976: undercovered represented-family completion

## Objective

Cycle 976 targets gene families that MinTx already emits but represents only
with short partial records, even though the component candidate surface contains
substantially more read-supported sequence. The change must preserve the
option-free recall-first default, avoid truth-dependent decisions, generalize
outside the development case, and retain MinTx's speed/RAM Pareto position.

MinTx default remains `degraded-recall-full-chase-noisy`. MinTx precise remains
the separate `--component-preset degraded-recall` profile. Swiss-Prot guidance
is off.

## Diagnosis

The largest remaining common-panel external-agreement gap localized to the
three-isoform Arabidopsis gene `AT5G62260`. MinTx's selected records covered
only 0.580 to 0.625 of these transcripts by k-mer, while its component candidate
surface already contained truth-contained paths approaching full length. A
global selector relaxation was unsafe: allowing these candidates to compete
with incumbents changed the three-record selection in unrelated families and
regressed four independent/unseen cases.

The safe boundary was additive and topological. The useful common candidate
has one native source record, one bridge member, two read-unitig members,
proper-mate raw support 103, and 662 same-gene k-mers not represented by the
current output. Unsafe counterexamples either had multiple native source
records or depended on several bridge members. A second independently selected
unseen Arabidopsis case had 1,592 missing same-gene k-mers and transferred
positively under the frozen gate.

## Implementation

After all existing final-selection and compaction stages, MinTx now appends at
most one novel leader for an already represented gene family when:

- at least four candidate paths corroborate the family;
- every candidate k-mer has read count at least two;
- family candidates have proper-mate raw support at least 90, and the selected
  leader has support at least 100;
- fractional support is below 20,000,000;
- candidates have no foreign source record, and the leader has exactly one
  native source record;
- the leader contributes at least 500 previously unrepresented same-gene
  k-mers; and
- a leader below 1,000 novel k-mers has at most one bridge member and at least
  two read-unitig members.

The new record is additive, so it cannot displace a previously selected
isoform. When it is emitted, the existing conservative cross-group rescue is
run once more only for the newly recovered gene family, because the newly
represented sequence can safely explain a longer continuous path. This scope
guard prevents one family activation from adding unrelated cross-group
rescues. Exact/reverse-complement duplicate guards remain in force. All
thresholds and activation counts are written to the stitch summary.

Unit tests lock the moderate-novelty topology boundary and verify that bridge
and read-unitig virtual members are not counted as native source records.

## Current performance

All rows below are current Cycle 976 results. Each case contains 50 truth
transcripts. Rates and coverage means are macro-averaged, counts are summed,
and resource values use the controlled common A1+Y1 workload.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | common seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 976 | common A1+Y1 | 0.140000 | 0.190000 | **0.790000** | **0.770000** | **0.811708** | **0.828740** | 192 | 101 | 10 | 0.052083 | 16 | **0.999847** | **0.923695** | n/m | n/m |
| 976 | core seeds 1-3 | 0.140000 | 0.183333 | 0.783333 | 0.756667 | 0.809045 | 0.820636 | 533 | 296 | 35 | 0.065666 | 49 | 0.999728 | 0.908533 | n/m | n/m |
| 976 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.746667 | 0.730000 | 0.802721 | 0.812922 | 575 | 299 | 42 | 0.073043 | 54 | 0.999511 | 0.897479 | n/m | n/m |
| 976 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.760000 | 0.740000 | 0.808884 | 0.835290 | 581 | 301 | 49 | 0.084337 | 66 | 0.999163 | 0.911612 | n/m | n/m |
| 976 | **all 18** | **0.128889** | **0.174444** | **0.763333** | **0.742222** | **0.806883** | **0.822949** | 1,689 | 896 | 126 | **0.074600** | 169 | **0.999467** | **0.905875** | **5.650** | **77.03** |

Only core Arabidopsis seed 1 and unseen Arabidopsis seed 9 activate. Three
records are added without creating a new gene group. All three are
truth-contained, have truth k-mer precision 1.0, and add no chimeric or
uncontained record. Across 900 truths, full+contained gains three truths,
single-record 90% recall gains two, and both coverage means improve. Exact and
strict full remain unchanged.

## Current tool comparison

This same-input common Arabidopsis seed-1 plus yeast seed-1 table combines the
fixed Cycle 976 MinTx default and precise outputs with the established current
external-tool runs.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 976 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.790000** | **0.770000** | **0.811708** | **0.828740** | 192 | 101 | 10 | 0.052083 | 16 | 0.999847 | 0.923695 | **5.650** | **77.03** |
| 976 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 976 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 976 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 976 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its gene
group count is parser-derived rather than a biological gene-call count.

MinTx default leads all three external assemblers on full+contained recall,
single-record 90% recall, both coverage means, k-mer precision, chimeric rate,
uncontained count, speed, and RAM. It is 1.43x faster and uses 33% less peak
RAM than rnaSPAdes in this measurement. This is still not across-the-board
SOTA: exact and strict-full recall tie Trinity, while MinTx k-mer recall
0.923695 remains below the external range 0.942979 to 0.959734.

## Generalization, determinism, and resources

The final gate was run across all 18 Arabidopsis/yeast cases. Sixteen FASTA
files are byte-identical no-ops. The two activating cases are from different
seed partitions, and no yeast case activates.

All ten broader holdouts are byte-identical to Cycle 975: fresh Arabidopsis,
fresh yeast, human seeds 1 to 3, mouse seeds 1 to 3, and precise Arabidopsis
and yeast. The new gate activates zero times in every holdout.

Eight interleaved fixed-binary measurements per version give Cycle 976 a
median common A1+Y1 wall time of 5.650 seconds and maximum peak RSS of 77.03
MB. The simultaneously measured Cycle 975 binary has 5.710 seconds and 72.02
MB. The change is 1.1% faster in this sample and costs 5.01 MB at the observed
maximum, while remaining comfortably ahead of rnaSPAdes. All eight Cycle 976 A1 FASTAs, stitch
summaries, and candidate FASTAs have one SHA-256 each; the Y1 FASTAs also have
one SHA-256.

## Verification

- all 18 panel cases completed with the fixed Cycle 976 release behavior;
- two panel cases activate and the other 16 FASTA files are byte-identical;
- all three added records are truth-contained and add no chimera or uncontained
  record;
- all ten broader holdouts are byte-identical no-ops;
- full Rust tests: 454/454 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed.

Artifacts:

- `work/cycle944-generalization/cycle976-scoped-final/`
- `work/cycle944-generalization/cycle976-aggregate.tsv`
- `work/cycle944-generalization/cycle976-holdout/`
- `work/cycle944-generalization/cycle976-resource-ab/`

## Decision and next boundary

Promote the undercovered represented-family completion. It converts component
sequence already supported by read topology into three safe records, transfers
to an unseen seed, and improves the main partial-to-near-full metrics while
preserving artifact counts and the resource Pareto lead.

The remaining strict-full deficit is now more sharply localized. The next
cycle should use the newly retained family leaders as anchors for bounded
terminal completion, but only where direct read-overhang or mate-phased graph
evidence supplies the missing ends. The current evidence does not justify
guessing the final unsupported bases, so exact/full recall should not be
claimed from this cycle.
