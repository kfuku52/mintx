# Cycle 979: bridge-free partial terminal completion

## Objective

Cycle 979 targets the partial-to-full boundary exposed by Cycle 978. The new
pure read-unitig isoforms are already high-precision partial transcripts, but
they are appended after the existing terminal-extension passes. This cycle
tests whether exact same-gene candidate unions and direct read overhangs can
close their terminals without accepting bridge-derived sequence or increasing
the record, chimeric, or uncontained counts.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Diagnosis

The Cycle 978 records had never been terminal-extended. Exact-overlap analysis
across the 18-case panel and ten holdouts found two useful evidence classes:

- a bridge-free component candidate from the same assigned gene, made either
  entirely from read unitigs or from same-gene native records with no foreign
  source; and
- direct reads that exactly anchor a terminal and add observed sequence beyond
  the recovered record.

The candidate-union gate requires raw mate support of at least 16, an overlap
of at least four observed read lengths, overlap covering at least 50% of the
target, and no more than four read lengths of added sequence. Direct-read
extension is restricted to the newly recovered record name, requires candidate
fractional support of at least 1,000,000 and a post-union length of at least
eight observed read lengths, and retains the existing 300-base per-side cap.

The support gate was required by the holdout audit. Without it, mouse seed 1
accepted a weak 17-base extension with fractional support 227,976 and reduced
full+contained recall from 0.08 to 0.04. With the gate, mouse seed 1 is
byte-identical to Cycle 978. The length gate also avoids rescanning short
recoveries that produced no panel gain while preserving the successful long
targets.

## Implementation

Immediately after Cycle 978 unitig-only isoform recovery, MinTx now:

1. replaces an eligible recovered record with the longest deterministic exact
   terminal union from a bridge-free, same-gene corroborator;
2. retains only sufficiently supported, sufficiently long recovered record
   names as direct-read extension targets; and
3. runs up to 16 name-scoped exact read-overhang iterations on those targets.

The existing incumbent and undercovered-family read extension behavior is
preserved through an explicit extension-scope enum. New FASTA markers identify
terminal-union and read-overhang completion, and 13 stitch-summary fields expose
candidate eligibility, donor class, replaced/extended records, scan passes,
and added terminal bases.

Two focused tests lock name scoping, bridge rejection, same-gene source
requirements, exact prefix/suffix completion, donor classes, support gating,
markers, and counters.

## Current performance

All rows below are current Cycle 979 results. Each case contains 50 truth
transcripts. Rates and coverage means are macro-averaged, counts are summed,
and resources are reported only for the controlled common A1+Y1 workload.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 979 | common A1+Y1 | 0.140000 | 0.190000 | **0.790000** | **0.770000** | **0.812330** | **0.829463** | 193 | 101 | 10 | 0.051813 | 16 | **0.999848** | **0.924699** | **5.930** | **72.11** |
| 979 | core seeds 1-3 | 0.140000 | 0.183333 | 0.786667 | 0.756667 | 0.811655 | 0.823154 | 539 | 296 | 35 | 0.064935 | 49 | 0.999732 | 0.915508 | n/m | n/m |
| 979 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.750000 | 0.733333 | 0.803867 | 0.814229 | 580 | 299 | 42 | 0.072414 | 54 | 0.999514 | 0.901370 | n/m | n/m |
| 979 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.760000 | 0.740000 | 0.808901 | 0.835290 | 582 | 301 | 49 | 0.084192 | 66 | 0.999163 | 0.911638 | n/m | n/m |
| 979 | **all 18** | **0.128889** | **0.174444** | **0.765556** | **0.743333** | **0.808141** | **0.824225** | 1,701 | 896 | 126 | **0.074074** | 169 | **0.999470** | **0.909506** | n/m | n/m |

Five panel records change: three by terminal union and two by direct-read
extension. All five remain contained in a truth transcript and add no false
novel k-mers. Records, gene groups, chimeric records, and uncontained records
are unchanged. One of 900 truth transcripts newly crosses the 90% single-record
threshold: yeast YBR225W moves from 0.81872 to 0.91900 best-record coverage.

Across all 18 cases, mean best-record coverage rises from 0.823745 to 0.824225,
mean transcript coverage from 0.808138 to 0.808141, and k-mer recall from
0.909493 to 0.909506. Exact, strict full, and full+contained recall are
unchanged. The cycle is therefore a small precision-preserving partial-to-near-
full gain, not yet a strict-full gain.

## Current tool comparison

This same-input common Arabidopsis seed-1 plus yeast seed-1 table combines the
current Cycle 979 MinTx runs with the established external-tool runs.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 979 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.790000** | **0.770000** | **0.812330** | **0.829463** | 193 | 101 | 10 | 0.051813 | 16 | 0.999848 | 0.924699 | **5.93** | **72.11** |
| 979 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.68** | **58.49** |
| 979 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 979 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 979 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its gene
group count is parser-derived rather than a biological gene-call count.

MinTx default leads the external assemblers on full+contained recall, 90%
single-record recall, both coverage means, k-mer precision, chimeric rate,
uncontained count, speed, and RAM. It is 1.36x faster and uses 37% less peak
RAM than rnaSPAdes in these measurements. MinTx is still not across-the-board
SOTA: exact and strict-full recall only tie Trinity, and k-mer recall remains
below all three external tools.

## Holdouts and resources

Nine of ten broader holdouts are byte-identical to Cycle 978: fresh
Arabidopsis and yeast, human seeds 1-3, mouse seeds 1-2, and precise
Arabidopsis/yeast. Mouse seed 3 changes one truth-contained record by a
166-base terminal union plus a 35-base direct-read prefix. Its mean transcript
coverage rises from 0.192822 to 0.195386, mean best-record coverage from
0.174775 to 0.177339, and k-mer recall from 0.755711 to 0.756848. Counts and
error metrics are unchanged.

Eight controlled common-panel replicates give a median paired wall time of
5.930 seconds and maximum peak RSS of 72.11 MB. MinTx default is byte-identical
to Cycle 978 on the timed common panel. Precise gives a median paired wall time
of 2.680 seconds and maximum peak RSS of 58.49 MB. Every repeated FASTA has one
SHA-256 per case.

## Verification

- all five changed panel records and the changed mouse holdout record are
  truth-contained and introduce zero false novel k-mers;
- the truth-free Rust result matches the selected counterfactual behavior;
- common default, all unaffected holdouts, and precise A1/Y1 outputs have the
  expected byte-identical SHA-256 values;
- full Rust tests: 458/458 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed;
- repository-wide `cargo clippy --all-targets -- -D warnings` remains blocked
  by 109 pre-existing warnings; none point to a Cycle 979 added line.

Artifacts:

- `work/cycle944-generalization/cycle979-rust-final-v4/`
- `work/cycle944-generalization/cycle979-final-v4-aggregate.tsv`
- `work/cycle944-generalization/cycle979-holdout/`
- `work/cycle944-generalization/cycle978-holdout/`
- `work/cycle944-generalization/cycle979-resource/`
- `work/cycle944-generalization/cycle979-precise-resource/`

## Decision and next boundary

Promote the bridge-free terminal completion pass. It improves a transcript
from partial to the >=90% class, raises coverage and k-mer recall on independent
seeds and a mouse holdout, and leaves every measured artifact count unchanged.
The common-panel speed remains faster than rnaSPAdes with substantially less
RAM.

Strict-full recall did not move. The next cycle should build a one-pass indexed
terminal carrier search for deterministic multi-hop completion of these same
high-confidence records, then require gains on independent or unseen seeds
without increasing chimeric/uncontained counts. Relaxing bridge acceptance is
not justified by this cycle.
