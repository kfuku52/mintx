# Cycle 978: unitig-only isoform recovery

## Objective

Cycle 978 investigates the remaining k-mer-recall gap without relaxing bridge
selection or inventing transcript-terminal sequence. It asks whether complete
paths made only from read-derived graph unitigs are being discarded after the
main selector, and whether a very small additive surface can recover their
novel sequence without increasing chimeric or uncontained records.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Diagnosis

Adding all retained component-spanning candidates is not viable. On common
Arabidopsis seed 1 it raises k-mer recall from 0.925923 to 0.940648, but also
raises records from 94 to 373, chimeric records from 10 to 129, and uncontained
records from 16 to 135.

Candidate-level marginal analysis exposed a high-purity subset. A candidate is
eligible when:

- it has a gene assignment already represented in the final output;
- every path member is a `read_unitig`;
- it uses no bridge or native source record;
- it contributes at least one canonical k-mer absent from the current final
  output; and
- it is the largest novel-k-mer contributor for its gene, with unique mate
  support, raw mate support, length, and candidate index as deterministic
  tie-breakers.

Across the 18-case panel this truth-free rule selects 12 records. All 12 are
exactly contained in a truth transcript and contribute zero false novel
k-mers. The selected records occur in all three seed partitions: six core,
five independent, and one unseen. A separate ten-case holdout selects two
mouse records; both are truth-contained and contribute zero false novel
k-mers. This is therefore not an Arabidopsis seed-1 exception.

No currently retained candidate contains a globally missing strict-full truth
transcript. Cycle 978 consequently improves observed sequence recovery but
does not claim a strict-full gain.

## Implementation

Immediately before writing the final FASTA, MinTx now scans the existing
component-spanning candidates for pure read-unitig paths. It computes candidate
novelty against the canonical k-mer union of the final output and appends at
most one deterministic leader per represented gene. Reverse-complement exact
duplicates are rejected.

Added records retain the gene's normal `MinTx_cN_gN_iN` identifier and carry
the marker `component_spanning_final_unitig_only_isoform_recovery=1`. Six new
stitch-summary fields report structural and eligible candidates, eligible
genes, added records, added bases, and added novel k-mers. A unit test locks the
pure-unitig gate, represented-gene requirement, bridge rejection, per-gene
novelty ranking, identifier, marker, and counters.

The pass is independent of the main component selector. This matters for
short-read holdouts where component selection is intentionally disabled but
the read-unitig paths and gene assignments are still available.

## Current performance

All rows below are current Cycle 978 results. Each case contains 50 truth
transcripts. Rates and coverage means are macro-averaged, counts are summed,
and resources are reported only for the controlled common A1+Y1 workload.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 978 | common A1+Y1 | 0.140000 | 0.190000 | **0.790000** | **0.770000** | **0.812330** | **0.829463** | 193 | 101 | 10 | 0.051813 | 16 | **0.999848** | **0.924699** | **5.975** | **69.61** |
| 978 | core seeds 1-3 | 0.140000 | 0.183333 | 0.786667 | 0.756667 | 0.811647 | 0.822524 | 539 | 296 | 35 | 0.064935 | 49 | 0.999732 | 0.915483 | n/m | n/m |
| 978 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.750000 | 0.730000 | 0.803864 | 0.813421 | 580 | 299 | 42 | 0.072414 | 54 | 0.999514 | 0.901358 | n/m | n/m |
| 978 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.760000 | 0.740000 | 0.808901 | 0.835290 | 582 | 301 | 49 | 0.084192 | 66 | 0.999163 | 0.911638 | n/m | n/m |
| 978 | **all 18** | **0.128889** | **0.174444** | **0.765556** | **0.742222** | **0.808138** | **0.823745** | 1,701 | 896 | 126 | **0.074074** | 169 | **0.999470** | **0.909493** | n/m | n/m |

The pass adds 12 records over all 18 cases while adding no gene group,
chimeric record, or uncontained record. Full+contained recall gains two of 900
truth transcripts. Mean transcript coverage, mean best-record coverage, k-mer
precision, and k-mer recall all improve. Exact, strict-full, and 90%
single-record recall are unchanged.

## Current tool comparison

This same-input common Arabidopsis seed-1 plus yeast seed-1 table combines the
fixed Cycle 978 MinTx default output with the verified byte-identical current
precise output and established external-tool runs.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 978 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.790000** | **0.770000** | **0.812330** | **0.829463** | 193 | 101 | 10 | 0.051813 | 16 | 0.999848 | 0.924699 | **5.975** | **69.61** |
| 978 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 978 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 978 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 978 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its gene
group count is parser-derived rather than a biological gene-call count.

MinTx default leads the external assemblers on full+contained recall, 90%
single-record recall, both coverage means, k-mer precision, chimeric rate,
uncontained count, speed, and RAM. It is 1.35x faster and uses 40% less peak
RAM than rnaSPAdes in these measurements. This is still not across-the-board
SOTA: exact and strict-full recall tie Trinity, and MinTx k-mer recall remains
below all three external tools.

## Holdouts and resources

Eight of ten broader holdouts are byte-identical no-ops: human seeds 1-3,
mouse seed 2, fresh Arabidopsis, fresh yeast, and precise Arabidopsis/yeast.
Mouse seeds 1 and 3 each add one truth-contained record with no new chimeric,
uncontained, or false novel k-mer record.

On mouse seed 1, full+contained recall improves from 0.04 to 0.08, mean
transcript coverage from 0.220234 to 0.241005, mean best-record coverage from
0.202243 to 0.215477, and k-mer recall from 0.737849 to 0.745258. On mouse seed
3, both coverage means and k-mer recall improve, with k-mer recall moving from
0.751929 to 0.755711. K-mer precision improves slightly in both cases.

Eight controlled common-panel replicates give a median paired wall time of
5.975 seconds and maximum peak RSS of 69.61 MB. All eight A1 FASTAs have one
SHA-256 and all eight Y1 FASTAs have one SHA-256.

## Verification

- the Rust implementation matches the truth-free Python counterfactual by
  sequence multiset in all 18 panel cases and both changed mouse holdouts;
- all 14 selected records across panel and holdouts are truth-contained and
  introduce zero false novel k-mers;
- current precise A1 and Y1 outputs are SHA-256 identical to their verified
  predecessors;
- full Rust tests: 456/456 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed.

Artifacts:

- `work/cycle944-generalization/cycle978-final/`
- `work/cycle944-generalization/cycle978-aggregate.tsv`
- `work/cycle944-generalization/cycle978-holdout/`
- `work/cycle944-generalization/cycle978-holdout-eval/`
- `work/cycle944-generalization/cycle978-resource/`

## Decision and next boundary

Promote the pure read-unitig isoform recovery pass. It is a strict Pareto
improvement on the tested panel and holdouts: the only cost is one output
record per activated gene, while every quality metric is non-decreasing and
artifact counts are unchanged.

The strict-full boundary remains: the candidate surface contains no globally
missing full truth sequence. The next cycle should treat the newly recovered
unitig-only records as late extension targets and test whether direct reads,
mate-phased carriers, or exact same-gene overlaps can safely close their
remaining terminal gaps. It should not relax bridge acceptance merely to move
strict-full recall.
