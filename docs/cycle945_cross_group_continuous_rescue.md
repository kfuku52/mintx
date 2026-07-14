# Cycle945: cross-group continuous rescue

## Objective

Cycle945 targets the current product-default `continuous-full` output rather
than the older, explicit unitig-plus-high-recall-stitch diagnostic. The
remaining failure mode is common: MinTx has two or more useful final fragments,
and candidate generation already contains their continuous reconstruction, but
the normal selector rejects every k-mer whose minimum read count is below five.

Simply lowering that threshold is not a suitable default. On Arabidopsis seed1,
a minimum of three raised `>=90% single-record` recall from `0.24` to `0.38`,
but raised the chimeric count from `9` to `16`. On yeast seed1 it did not improve
full or `>=90%` recall and raised the chimeric count from `2` to `6`.

## Implementation

The new final-stage rescue is enabled in `continuous-full` by default. For each
component-spanning candidate it:

1. finds final records that the candidate contains exactly in either
   orientation using an indexed first-k-mer anchor;
2. requires records from at least two MinTx gene-like groups;
3. requires those records to explain at least 90% of the candidate;
4. rejects any missing/count-one k-mer and permits at most 25 count-two k-mers;
5. requires the candidate and at least one contained record to be at least four
   observed read lengths; and
6. emits at most one candidate for an overlapping set of contained records.

The original fragments remain in the output. This is intentional: replacing
them improved one isoform but removed interval coverage from sibling isoforms
on the Arabidopsis prototype. The rescue therefore adds a continuous isoform
candidate without discarding the evidence-preserving fragments.

Use `mintx assemble --no-continuous-full-cross-group-rescue` or `mintx stitch
--no-component-spanning-cross-group-rescue` for the Cycle944 behavior. The
stitch summary reports the thresholds, accepted candidates, explained final
records, and candidate bases not explained by those records.

## Generalization panel

The formal panel has 50 transcripts per case, Arabidopsis and yeast, seeds
1-3. Seed1 drove the diagnosis; seeds2-3 are holdouts. Every row below is from
the final Cycle945 release binary. `full+contained` is
`full_interval_or_truth_contained_recall`, not `full_transcript_recall`.
Records, gene groups, chimeric records, and uncontained records are sums;
seconds are summed and RSS is the maximum case. Other quality metrics are case
means.

| Cycle | scope/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 945 | all 6, rescue OFF | 0.103333 | 0.103333 | 0.533333 | 0.463333 | 0.745297 | 0.718456 | 339 | 291 | 31 | 0.091445 | 31 | 0.999899 | 0.834113 | 8.410 | 50.7 |
| 945 | all 6, **rescue ON** | 0.103333 | 0.103333 | **0.536667** | **0.500000** | **0.745834** | **0.726484** | 362 | 291 | 33 | **0.091160** | 33 | 0.999899 | **0.836357** | 8.540 | 54.7 |
| 945 | holdout 4, rescue OFF | 0.105000 | 0.105000 | 0.560000 | 0.470000 | 0.755351 | 0.725044 | 222 | 192 | 20 | **0.090090** | 20 | 0.999849 | 0.832097 | 5.770 | 50.7 |
| 945 | holdout 4, **rescue ON** | 0.105000 | 0.105000 | 0.560000 | **0.505000** | **0.755651** | **0.732467** | 235 | 192 | 22 | 0.093617 | 22 | 0.999849 | **0.833548** | **5.730** | 54.7 |

The fixed rule improves `>=90%` recall in all six individual cases. Across all
six it adds 23 records, improves mean best one-record coverage by `0.008028`,
and keeps k-mer precision unchanged. Two Arabidopsis seed3 candidates are
same-truth-gene but not truth-contained, accounting for the two extra holdout
chimeric/uncontained records. This is an explicit recall/record-count tradeoff
for the default recall-oriented profile; the weighted six-case chimeric rate
does not increase.

## Tool comparison

This comparison uses fresh current-binary MinTx runs and the existing fresh
Cycle944 external-tool assemblies on Arabidopsis seed1 plus yeast seed1. MinTx
uses the low-RAM bucket counter and the simulated-input `--revcomp-right`
orientation. `MinTx precise` changes the component preset to
`degraded-recall`; it still receives the conservative continuous rescue.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 945 | **MinTx default** | 0.100000 | 0.100000 | 0.490000 | 0.490000 | 0.726201 | 0.714518 | 127 | 99 | 11 | 0.086614 | 11 | **1.000000** | 0.841974 | 2.810 | 50.7 |
| 945 | **MinTx precise** | 0.090000 | 0.090000 | 0.490000 | 0.480000 | **0.734839** | **0.719820** | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | 2.760 | 54.5 |
| 945 | MinTx no-rescue ablation | 0.100000 | 0.100000 | 0.480000 | 0.450000 | 0.725190 | 0.705279 | 117 | 99 | 11 | 0.094017 | 11 | **1.000000** | 0.838144 | **2.640** | **49.3** |
| 945 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.060 | 115.1 |
| 945 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | **0.600000** | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.470 | 659.3 |
| 945 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | **0.610000** | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.460 | 1391.6 |

`*` RNA-Bloom's five parsed groups remain an output-ID parser limitation.

Cycle945 moves the product default along the Pareto front: versus the ablation,
`>=90%` recall rises by `0.04`, full+contained by `0.01`, and mean best coverage
by `0.009239`, while the chimeric count is unchanged. MinTx remains the leader
for mean coverage, mean best one-record coverage, nucleotide precision,
chimeric rate, speed, and RAM on this comparison. It has not reached SOTA for
exact/full/full+contained recall; candidate generation still lacks continuous
paths for most of that remaining gap.

## Artifacts

- final six-case OFF/ON assemblies, evaluator sidecars, reports, stitch
  summaries, and `/usr/bin/time` output:
  `work/cycle944-generalization/cycle945-final/`;
- seed1 raw product-default candidate pools:
  `work/cycle944-generalization/cycle945-product-candidates/`;
- minimum-count 3/4 rejection probes:
  `work/cycle944-generalization/cycle945-threshold3/` and
  `work/cycle944-generalization/cycle945-threshold4/`; and
- proper-mate diagnostic:
  `work/cycle944-generalization/cycle945-proper-diagnostic/`.

## Verification

- all six OFF/ON assemblies were regenerated with the final release binary;
- seed1 rescue-OFF FASTA SHA-256 values exactly match the Cycle944 product
  default for both organisms;
- all 12 assemblies were evaluated with transcript- and record-level output;
- the seed1 Rust output exactly reproduced the accepted Python prototype
  metrics before the final guard was added;
- the short-fragment family guard removes the yeast seed3 false candidate
  without changing its `>=90%`, mean coverage, or mean best improvements; and
- `cargo test --release` covers the new selector and the existing Rust suite.
