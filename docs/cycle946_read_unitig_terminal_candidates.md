# Cycle946: read-unitig terminal candidates

## Objective

Cycle946 targets the candidate-generation ceiling left by Cycle945. The
continuous-full selector can preserve and combine many useful partial records,
but it cannot recover a transcript when no raw candidate reaches both
terminals. The standalone component-spanning diagnostic already had two
relevant generators: oriented read unitigs and a topology-bounded walk from a
singleton terminal. They were not available to the integrated product output.

The promotion criterion is Pareto improvement across the fixed six-case panel,
with Arabidopsis and yeast seeds 2-3 treated as holdouts. A small k-mer recall
loss is acceptable only if continuous recovery improves and artifact rates
fall. The conservative precise profile must remain unchanged.

## Implementation

The product-default `continuous-full` run now enables both generators when the
resolved component preset is `degraded-recall-full-chase-noisy`:

1. paired reads are collected as directional k-mers, left forward and right
   reverse, and assembled into read-unitig candidates of at least 80 bases;
2. singleton terminals can walk at most 80 graph edges or 1,600 added bases;
3. the existing component-spanning candidate selector applies its read-count,
   topology, redundancy, and final evidence-budget checks; and
4. the Cycle945 cross-group rescue remains downstream and can retain a
   continuous candidate that explains multiple final gene-like groups.

The new `--no-continuous-full-read-unitig-terminals` option restores the
Cycle945 product-default behavior. The feature is not auto-enabled for
`--component-preset degraded-recall`, so `MinTx precise` stays conservative.
Standalone `mintx stitch` continues to expose the underlying
`--component-spanning-read-unitigs` and
`--component-spanning-singleton-terminal-walk` controls.

The initial integrated version counted canonical read k-mers and directional
read-unitig k-mers in two scans. The final implementation counts only the
directional map when read unitigs are requested, then collapses it into the
canonical map once before selection. All six optimized FASTA files are
byte-identical to the pre-optimization candidate outputs.

## Generalization panel

The fixed panel has 50 truth transcripts and 10,000 degraded 150 bp paired-end
fragments per case, Arabidopsis and yeast, seeds 1-3. Seed1 was used for the
initial diagnosis; seeds 2-3 are holdouts. `full+contained` is
`full_interval_or_truth_contained_recall`, not `full_transcript_recall`.
Records, gene groups, chimeric records, and uncontained records are sums.
Other quality metrics are case means. Chimeric rate is total chimeric records
divided by total records.

| Cycle | scope/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 946 | all 6, terminal candidates OFF | 0.103333 | 0.103333 | 0.536667 | 0.500000 | 0.745834 | 0.726484 | 362 | 291 | 33 | 0.091160 | 33 | 0.999899 | **0.836357** | 9.770 | **54.3** |
| 946 | all 6, **terminal candidates ON** | 0.103333 | **0.106667** | **0.543333** | **0.506667** | **0.751256** | **0.729919** | **361** | 293 | **27** | **0.074792** | **28** | **0.999899** | 0.834717 | **9.370** | 66.5 |
| 946 | holdout 4, terminal candidates OFF | 0.105000 | 0.105000 | 0.560000 | 0.505000 | **0.755651** | **0.732467** | **235** | **192** | 22 | 0.093617 | 22 | 0.999849 | **0.833548** | n/a | n/a |
| 946 | holdout 4, **terminal candidates ON** | 0.105000 | **0.110000** | **0.565000** | **0.510000** | 0.754280 | 0.730660 | 236 | 193 | **19** | **0.080508** | **20** | **0.999849** | 0.831214 | n/a | n/a |

The one-shot all-six timing happened to favor the candidate run. Repeated
seed1 measurements show that this is run noise rather than a speedup:

| Cycle | seed1 profile | paired-run seconds, r1/r2/r3 | median seconds | max-RSS MB, r1/r2/r3 | median max RSS MB |
| ---: | --- | --- | ---: | --- | ---: |
| 946 | terminal candidates OFF | 2.71 / 2.80 / 2.80 | **2.80** | 51.9 / 50.3 / 51.7 | **51.7** |
| 946 | **terminal candidates ON** | 3.14 / 3.22 / 3.15 | 3.15 | 61.2 / 65.6 / 63.0 | 63.0 |

The accepted default therefore costs about 12.5% wall time and 21.8% peak RSS
on this small panel. It remains 2.56x faster than the seed1 rnaSPAdes run and
uses about 45% less peak RAM. The quality trade is favorable: across all six
cases it gains one strict-full transcript equivalent, two full+contained and
two >=90% transcript equivalents, while removing six chimeric and five
uncontained records. The mean k-mer recall cost is 0.001640. On holdouts alone,
strict full, full+contained, and >=90% all improve while chimeric rate falls.

## Current tool comparison

This table aggregates Arabidopsis seed1 and yeast seed1. `MinTx default
(noisy/full-chase)` is the current option-default product profile. `MinTx
precise` explicitly uses `component_preset=degraded-recall`. The ablation is
the current default with `--no-continuous-full-read-unitig-terminals`.
External-tool assemblies are the fresh fixed-panel runs retained from
Cycle944/Cycle945. MinTx uses `--counter bucket` and the simulated-input
`--revcomp-right` orientation.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 946 | **MinTx default (noisy/full-chase)** | 0.100000 | 0.100000 | 0.500000 | 0.500000 | **0.745209** | **0.728437** | 125 | 100 | **8** | **0.064000** | **8** | **1.000000** | 0.841724 | **3.150** | **63.0** |
| 946 | **MinTx precise** | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.850** | **52.6** |
| 946 | MinTx terminal-candidate ablation | 0.100000 | 0.100000 | 0.490000 | 0.490000 | 0.726201 | 0.714518 | 127 | 99 | 11 | 0.086614 | 11 | **1.000000** | 0.841974 | **2.800** | **51.7** |
| 946 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.060 | 115.1 |
| 946 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | **0.600000** | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.470 | 659.3 |
| 946 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | **0.610000** | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.460 | 1391.6 |

`*` RNA-Bloom's five parsed groups remain an output-ID parser limitation.
The current default resource row is the three-run median; precise is a fresh
Cycle946 run with a FASTA identical to Cycle945; external rows are the fixed
single-run measurements.

Cycle946 advances the MinTx default along the Pareto front. It keeps the best
mean coverage, mean best single-record coverage, nucleotide precision,
artifact rate, speed, and RAM in this comparison. It still does not reach SOTA
for exact sequence, strict full, full+contained, >=90%, or k-mer recall. The
remaining full-recovery gap is larger than this cycle's gain, so candidate
generation remains the next boundary.

## Reproducibility and validation

Artifacts:

- final six-case OFF/ON assemblies and evaluator sidecars:
  `work/cycle944-generalization/cycle946-final/`;
- optimized ON assemblies and reports:
  `work/cycle944-generalization/cycle946-final-optimized/`;
- three-run seed1 resource measurements:
  `work/cycle944-generalization/cycle946-perf/`;
- final gated default and precise seed1 reruns:
  `work/cycle944-generalization/cycle946-gated-final/`; and
- prototype and holdout diagnostics:
  `work/cycle944-generalization/cycle946-singleton-prototype/` and
  `work/cycle944-generalization/cycle946-singleton-holdout/`.

Validation completed:

- all 410 Rust release tests pass;
- all 33 selected Python benchmark/evaluator tests pass;
- `cargo fmt --check` and `git diff --check` pass;
- the optimized outputs match the pre-optimization candidate FASTA hashes in
  all six cases;
- final Arabidopsis and yeast default reruns match the optimized seed1 hashes;
  and
- final Arabidopsis and yeast precise reruns match the Cycle945 precise hashes,
  proving that the profile gate preserves precise output.
