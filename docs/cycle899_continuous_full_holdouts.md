# Cycle899: continuous-full holdout audit

Cycle898 matched Trinity on the two-seed development panel. Cycle899 freezes
that implementation and tests whether the result generalizes across new
simulation seeds, sequencing error, coverage, read length, expression skew,
RNA degradation, and real transcript sequences from four species.

## Evaluation implementation

`bench/evaluate_continuous_full_panel.py` evaluates an assembly manifest with
one metric contract and produces per-dataset and tool-level TSVs. It reports:

- exact full sequence contained in one record
- at least 90% of a truth transcript in one record
- mean best one-record coverage
- record-weighted chimeric rate and uncontained count
- record inflation and k-mer precision/recall

Aggregation uses truth transcript counts for recall/coverage, assembly records
for chimeric rate, and the corresponding k-mer set sizes for k-mer metrics. A
unit test locks these denominators.

## Matched synthetic comparison

Three unseen seed1901 conditions were rerun with Trinity. The standard row uses
the same model as development but a new transcript/read seed.

| Cycle | condition | tool | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 899 | standard 0.3% error | MinTx default | 24 | 0.750 | 1.000 | 1.000 | 0.000 |
| 899 | standard 0.3% error | Trinity | 24 | 0.750 | 1.000 | 1.000 | 0.000 |
| 899 | 1% error | MinTx default | 24 | 0.292 | 0.625 | 0.650 | 0.250 |
| 899 | 1% error | Trinity | 23 | 0.875 | 0.958 | 0.958 | 0.000 |
| 899 | 150 bp reads | MinTx default | 29 | 0.625 | 0.750 | 0.765 | 0.138 |
| 899 | 150 bp reads | Trinity | 22 | 0.667 | 0.917 | 0.916 | 0.000 |

The matched three-condition aggregate is:

| Cycle | tool | truth | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 899 | Trinity | 72 | 69 | 0.764 | 0.958 | 0.958 | 0.000 |
| 899 | MinTx default | 72 | 77 | 0.556 | 0.792 | 0.805 | 0.130 |

Thus Cycle898 is genuinely Trinity-level under ordinary 0.3% error, but it is
not robust enough for high error or longer reads.

## Synthetic MinTx matrix

All rows use unseen seed1901 and the ordinary MinTx default unless noted.

| Cycle | condition | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric |
| ---: | --- | ---: | ---: | ---: | ---: |
| 899 | error-free | 1.000 | 1.000 | 1.000 | 0.000 |
| 899 | standard 0.3% error | 0.750 | 1.000 | 1.000 | 0.000 |
| 899 | 1% error | 0.292 | 0.625 | 0.650 | 0.250 |
| 899 | 75 bp reads | 0.500 | 1.000 | 0.999 | 0.000 |
| 899 | 150 bp reads | 0.625 | 0.750 | 0.765 | 0.138 |
| 899 | 1,500 fragments | 0.000 | 0.875 | 0.918 | 0.000 |
| 899 | 12,000 fragments | 0.750 | 0.875 | 0.927 | 0.042 |
| 899 | uniform expression | 0.750 | 1.000 | 0.999 | 0.000 |
| 899 | 64x expression range | 0.625 | 0.958 | 0.956 | 0.000 |
| 899 | exponential 3-prime degradation | 0.000 | 0.958 | 0.945 | 0.042 |

The standard, short-read, low-coverage, expression, and degradation cases are
strong at the 90% threshold. Error and long-read robustness are the main
synthetic failures.

## Species comparison

The locked public panel uses 50 real transcript sequences per species, 10,000
fragments, 0.3% error, and strong exponential 3-prime degradation. Existing
seed1 tool outputs were reevaluated with the new metric contract.

| Cycle | tool | truth | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 899 | Trinity | 100 | 111 | 0.040 | 0.570 | 0.656 | 0.306 |
| 899 | RNA-Bloom | 100 | 97 | 0.030 | 0.510 | 0.662 | 0.196 |
| 899 | rnaSPAdes | 100 | 93 | 0.020 | 0.530 | 0.579 | 0.312 |
| 899 | MinTx default | 100 | 194 | 0.000 | 0.270 | 0.639 | 0.088 |

MinTx has the lowest chimeric rate and mean coverage close to Trinity, but only
half Trinity's 90% recall and 1.94x record inflation. Independent seeds 2 and 3
show the same pattern: mean 90% recall is 0.29 for yeast, 0.17 for Arabidopsis,
and 0.05 for human and mouse. The result is not species-specific success.

## Ablation findings

At 1% error, increasing solid `min_count` gives:

| Cycle | min count | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 899 | 4 | 0.292 | 0.625 | 0.650 | 0.250 |
| 899 | 5 | 0.417 | 0.917 | 0.916 | 0.083 |
| 899 | 6 | 0.458 | 0.958 | 0.957 | 0.042 |
| 899 | 8 | 0.500 | 1.000 | 0.998 | 0.000 |

The distinct/solid k-mer ratio is 21.0 at 1% error, versus 8.5 at standard
error and 1.0 error-free. This supports an error-adaptive solid threshold.
Changing terminal support from one to two does not improve 90% recall or
chimeric rate, so support-one terminal completion is not the main failure.

For 150 bp reads, increasing the endpoint anchor from 25 to 50 raises mean best
coverage from 0.765 to 0.820 and halves chimeric rate from 0.138 to 0.069, but
90% recall remains 0.750. Anchor adaptation improves safety but cannot bridge
the remaining long gaps.

## Improvement plan

1. **Cycle900, error-adaptive solids.** Preserve a compact k-mer count spectrum
   during counting and choose among thresholds 4/5/6/8 before graph build. The
   first gate is ratio above 18 selecting count eight. Rerun every Cycle899 row;
   no standard/species regression is allowed.
2. **Cycle901, read-length-aware threading.** Scale endpoint anchors toward one
   third of read length, track endpoint fanout, and require reciprocal pair-span
   dominance for ambiguous read-thread edges. Target the 150 bp chimeric rate
   without reducing development or short-read recall.
3. **Cycle902+, component-spanning DBG paths.** Map partial endpoints back to
   compacted de Bruijn graph nodes and run a bounded beam over multi-hop graph
   paths. Score states with ordered read threads, mate spans, coverage
   continuity, and branch dominance. This is the missing Trinity-like path
   reconstruction step for species data.
4. **Global residual selection and polishing.** Select isoforms across the full
   graph component rather than the current ID group, suppress unsupported
   orphan fragments, then polish selected paths by read pileup before exact
   scoring.

Promotion gates are: retain `1.000/1.000/1.000` and zero chimeric rate on the
development panel; reach Trinity's `0.875/0.958/0.958` and zero chimeric rate at
1% error; reach `0.667/0.917/0.916` and zero chimeric rate at 150 bp; and reach
at least Trinity's 0.570 species 90% recall without losing MinTx's current
chimeric advantage.

## Decision

The development result is real but condition-limited. MinTx has not yet reached
generalized Trinity-level continuous recovery. Cycle900 should begin with the
error-adaptive solid threshold because the ablation already demonstrates a
large, monotonic, safety-positive gain; long-read and species recovery require
the deeper graph-path work after that.
