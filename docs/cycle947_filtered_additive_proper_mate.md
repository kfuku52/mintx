# Cycle 947: filtered additive proper-mate rescue

## Decision

Cycle 947 enables a filtered additive proper-mate rescue in the current MinTx
paired-end product default. The product default is the moderately aggressive
`degraded-recall-full-chase-noisy` profile. It is distinct from `MinTx precise`,
which uses `degraded-recall` and remains unchanged.

The accepted mode preserves every record that survives the existing final
compaction, reranks component-spanning candidates with ordered proper-mate
evidence, and appends only novel candidates that meet both fixed gates:

- fractional proper-mate support is at least `20,000,000`; the score scale is
  `1,000,000`, so this is 20 pair-equivalents;
- the candidate's native source path contains at most one source record.

This differs from the rejected replacement prototype. Replacing the compacted
baseline raised recall but lowered mean transcript coverage and more than
doubled the seed1 chimeric rate. Additive output retains the already useful
partial records and limits the new full-path hypotheses.

The feature is enabled only when paired reads and the Cycle 946 read-unitig
terminal candidates are both available. It is disabled for single-end input,
for `MinTx precise`, and by either
`--no-continuous-full-proper-mate-additive` or
`--no-continuous-full-read-unitig-terminals`.

## Aggregate quality

The fixed six-case panel is Arabidopsis and yeast, simulation seeds 1-3. Seeds
2-3 were held out while the two fixed gates were selected on seed1. Metrics are
macro-averaged across truth transcripts except count/rate columns, which are
summed or record-weighted as appropriate.

| Cycle | scope/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 946 | all 6, additive OFF | 0.103333 | 0.106667 | 0.543333 | 0.506667 | 0.751256 | 0.729919 | 361 | 293 | 27 | 0.074792 | 28 | 0.999899 | 0.834717 | 9.37 | 66.5 |
| 947 | all 6, **default additive ON** | **0.116667** | **0.136667** | **0.633333** | **0.603333** | **0.778215** | **0.770442** | 485 | 294 | 35 | **0.072165** | 43 | 0.999740 | **0.857267** | 16.59 | 70.2 |
| 946 | holdout 4, additive OFF | 0.105000 | 0.110000 | 0.565000 | 0.510000 | 0.754280 | 0.730660 | 236 | 193 | 19 | 0.080508 | 20 | 0.999849 | 0.831214 | n/a | n/a |
| 947 | holdout 4, **default additive ON** | **0.120000** | **0.140000** | **0.635000** | **0.590000** | **0.783873** | **0.774672** | 316 | 194 | 25 | **0.079114** | 30 | 0.999695 | **0.856169** | 10.63 | 69.4 |

Across all six cases, exact recall rises by `0.013334`, full one-record recall
by `0.030000`, full+contained by `0.090000`, and >=90% single-record recall by
`0.096666`. Mean transcript and best-one-record coverage both rise. The output
adds 124 records but only one gene-like group; chimeric count increases by
eight while the record-weighted chimeric rate falls slightly because the
denominator grows. Uncontained records rise by 15 and k-mer precision falls by
`0.000159`, so this is a high-recall Pareto point rather than a precision-only
improvement.

On the four untouched seed2-3 cases, every headline recovery mean improves and
the weighted chimeric rate falls from `0.080508` to `0.079114`. No individual
case loses exact, full, full+contained, >=90%, mean transcript coverage, mean
best-one-record coverage, or k-mer recall. The fixed-gate holdout result is the
main evidence against seed1-only overfitting.

## Current tool comparison

This comparison uses the common Arabidopsis seed1 plus yeast seed1 panel. All
quality rows use the same evaluator and truth set. Resource figures are
aggregate elapsed time and maximum RSS; the MinTx default is the median of
three fresh repeated paired runs. The RNA-Bloom gene-group count is not
comparable because its headers do not expose Trinity-style gene groups.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 947 | **MinTx default** | 0.110000 | 0.130000 | **0.630000** | **0.630000** | **0.766899** | **0.761980** | 169 | 100 | **10** | **0.059172** | **13** | **0.999829** | 0.859463 | **4.87** | **65.4** |
| 947 | MinTx precise | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | 5 | 0.042017 | 5 | 1.000000 | 0.820913 | 2.85 | 52.6 |
| 947 | MinTx default, additive OFF | 0.100000 | 0.100000 | 0.500000 | 0.500000 | 0.745209 | 0.728437 | 125 | 100 | 8 | 0.064000 | 8 | 1.000000 | 0.841724 | 3.15 | 63.0 |
| 947 | rnaSPAdes | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | 85 | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 947 | Trinity | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 947 | RNA-Bloom | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1391.6 |

Cycle 947 MinTx default is best on full+contained, >=90% single-record, both
mean coverage metrics, artifact counts/rates, speed, and RAM on this panel. It
does not yet reach the best exact-sequence recall, strict full-one-record
recall, or k-mer recall. Those remaining gaps are why this cycle is not a claim
of overall SOTA.

## Resource tradeoff

| Cycle | paired seed1 MinTx profile | repeated runs | median seconds | median max RSS MB | speed vs rnaSPAdes | RAM vs rnaSPAdes |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 946 | default, additive OFF | 3 | 3.15 | 63.0 | 2.56x faster | 45% lower |
| 947 | **default, additive ON** | 3 | 4.87 | 65.4 | 1.65x faster | 43% lower |

The new proper-mate pass costs about 55% elapsed time over Cycle 946 on this
small panel, but only about 3.8% peak RAM. It remains faster and lower-RAM than
rnaSPAdes, Trinity, and RNA-Bloom in the same comparison.

## Verification

- `cargo fmt --check`
- `git diff --check`
- `cargo test --release`: 412 passed
- selected Python regression suites: 33 passed
- `cargo build --release`
- three fresh paired seed1 resource repeats produced identical FASTA hashes
- release final-check Arabidopsis and yeast hashes match the evaluated outputs
- `MinTx precise` Arabidopsis and yeast hashes match Cycle 945/946
- explicit additive opt-out hashes match Cycle 946
- single-end smoke reports read-unitig terminals enabled and both proper-mate
  selection and additive rescue disabled

## Artifacts

- integrated six-case outputs: `work/cycle944-generalization/cycle947-integrated/`
- fixed-gate holdout: `work/cycle944-generalization/cycle947-filtered-holdout/`
- repeated resource runs: `work/cycle944-generalization/cycle947-perf/`
- precise and opt-out checks: `work/cycle944-generalization/cycle947-profile-check/`
- release paired/single-end smoke: `work/cycle944-generalization/cycle947-final-check/`
- exploratory runs: `work/cycle944-generalization/cycle947-proper-prototype/`,
  `work/cycle944-generalization/cycle947-proper-holdout/`,
  `work/cycle944-generalization/cycle947-additive-prototype/`, and
  `work/cycle944-generalization/cycle947-filtered-prototype/`
