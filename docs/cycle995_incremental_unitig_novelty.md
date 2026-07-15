# Cycle 995: incremental assigned-unitig novelty

## Goal

Test whether residual full-recall failures can be recovered from exact partial
overlaps or singleton read k-mers without admitting the global low-count graph,
then harden the safe output path exposed by those probes.

`MinTx default` remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile, formerly called risky. MinTx precise
remains the separate conservative `--component-preset degraded-recall` profile.
Swiss-Prot guidance remains off.

## Residual probes

An exact-overlap oracle mapped every Cycle 994 record that is an exact substring
of each truth transcript. Across 900 truths, no previously non-full transcript
could be reconstructed end to end from two or more records, even with a minimum
overlap of only 16 bases. Multiple internal partials are common, but their union
does not reach both transcript boundaries. Clean record-to-record stitching is
therefore not the remaining strict-full mechanism.

A true global `component-spanning-min-count=1` A1 run retained all 228,001 read
k-mers and generated 32,114 candidate paths. It took 74.77 seconds and 803 MB
maximum RSS, compared with the normal single-digit-second and sub-100-MB range.
It produced no new exact/full truth in the candidate pool, reduced strict/full
quality, and raised chimeric and uncontained output. This operating point is
rejected.

A bounded follow-up kept the normal min-count=2 candidate graph and exposed
only min-count=1 unitigs whose longest singleton-k-mer run was at most `k`.
The initial all-18 counterfactual added 14 truth-supported records and no
chimeras, raising mean k-mer recall from 0.947899 to 0.948085. That gain depended
on evaluating the sparse unitigs against the k-mer union from before normal
unitigs were appended. Re-evaluating them after normal unitigs made the sparse
layer a complete 18-case no-op. The sparse layer is therefore rejected rather
than promoted for a small redundant-output gain.

## Implementation

`append_final_unselected_assigned_read_unitigs` now updates its covered-k-mer
set immediately after accepting each unitig. Every later unitig in the same
batch must contribute at least 50 k-mers not covered by the incumbent records
or by an earlier accepted unitig. Previously, every unitig was compared with a
stale pre-batch union.

This is a correctness hardening rather than a current-panel quality change.
No current normal unitig crosses the 50-k-mer threshold because of the stale
union. Six all-18 headers report one fewer incremental novel k-mer, matching
the actual append order, while all output sequence multisets and evaluated
metrics remain unchanged. A regression test covers two nonidentical unitigs
that each pass against the initial records but whose second member falls below
the threshold after the first is accepted.

## Current panel result

Rates and coverage values are macro-averaged over equal 50-transcript cases;
counts are summed. Common resources use eight interleaved post-warm-up A/B
replicates per organism, with the two organism runtimes summed and RSS averaged.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 995 | common A1 + Y1 | 0.140000 | 0.190000 | 0.830000 | 0.790000 | 0.822125 | 0.834429 | 210 | 107 | 10 | 0.047619 | 16 | 0.999850 | 0.946681 | 7.390 | 68.07 |
| 995 | core seeds 1-3 | 0.143333 | 0.190000 | 0.823333 | 0.770000 | 0.827371 | 0.832472 | 596 | 331 | 34 | 0.057047 | 49 | 0.999744 | 0.946665 | n/a | n/a |
| 995 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.800000 | 0.756667 | 0.823220 | 0.825887 | 640 | 333 | 42 | 0.065625 | 54 | 0.999539 | 0.948413 | n/a | n/a |
| 995 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.816667 | 0.756667 | 0.827455 | 0.845254 | 649 | 333 | 49 | 0.075501 | 66 | 0.999190 | 0.948620 | n/a | n/a |
| 995 | all 18 cases | 0.130000 | 0.176667 | 0.813333 | 0.761111 | 0.826016 | 0.834538 | 1,885 | 997 | 125 | 0.066313 | 169 | 0.999491 | 0.947899 | n/a | n/a |

## Current tool comparison

The common comparison uses the same Arabidopsis seed-1 and yeast seed-1 reads.
External and precise rows are locked same-read artifacts; Cycle 995 default was
freshly rerun and measured.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 995 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 210 | 107 | **10** | **0.047619** | **16** | **0.999850** | 0.946681 | **7.390** | **68.07** |
| 995 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 995 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 995 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 995 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so this is a
file-level parser grouping rather than a biological gene-call count.

MinTx still leads the external tools in full+contained recall, >=90% recall,
both coverage means, k-mer precision, speed, RAM, and artifact counts. It ties
Trinity on exact and strict full recall. This is not across-the-board SOTA:
Trinity retains higher k-mer recall and MinTx emits more records.

## Generalization and resources

All 18 default sequence multisets and evaluator outputs are unchanged from
Cycle 994. Fresh Arabidopsis, fresh yeast, human seeds 1-3, mouse seeds 1-3,
and the two common precise profiles are also sequence-multiset identical.

Fixed Cycle 994 and Cycle 995 binaries were measured with eight alternating
replicates after one warm-up per organism:

| Cycle | common seconds (median) | common seconds (mean) | mean peak RSS MB |
|---:|---:|---:|---:|
| 994 | 7.560 | 7.575 | 69.47 |
| 995 | 7.390 | 7.555 | 68.07 |

The mean runtime is effectively unchanged. The additional incremental HashSet
updates introduce no measured speed or RAM regression.

## Verification

- all 18 default sequence multisets and metrics match Cycle 994;
- all ten species, condition, and profile holdouts are sequence-multiset no-ops;
- the global singleton graph, exact-overlap oracle, and bounded sparse rescue
  were evaluated and rejected before promotion;
- the targeted incremental-novelty regression test passes;
- full Rust tests: 475/475 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed; and
- `cargo fmt --check`, `cargo check --all-targets`, and `git diff --check` pass.

Artifacts:

- `work/cycle944-generalization/cycle995-exact-overlap-oracle/`
- `work/cycle944-generalization/cycle995-global-min1/`
- `work/cycle944-generalization/cycle995-sparse-singleton/`
- `work/cycle944-generalization/cycle995-sparse-singleton-v2/`
- `work/cycle944-generalization/cycle995-dynamic-unitig-novelty/`
- `work/cycle944-generalization/cycle995-holdout/`
- `work/cycle944-generalization/cycle995-resource-ab/`

## Decision and next boundary

Promote incremental assigned-unitig novelty accounting. It fixes a latent
batch-order bug with no current quality or resource regression and prevents a
future low-count rescue from manufacturing redundant records.

The remaining strict-full gap is upstream of clean overlap stitching and is not
fixed by globally admitting singleton read k-mers. The next quality cycle should
target insert-consistent phasing among existing solid candidates, while treating
record-count reduction and Trinity's 0.0129 k-mer-recall lead as explicit Pareto
constraints.
