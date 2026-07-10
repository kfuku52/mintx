# Cycle900: error-adaptive solid threshold

Cycle899 identified a high-error failure: at 1% substitution error, MinTx
recovered only 62.5% of transcripts at 90% in one record and emitted 25%
chimeric records. A monotonic ablation showed that raising solid `min_count`
from four to eight recovered 100% at 90% and removed all chimeric records.

## Implementation

Continuous-full assembly now measures the ratio of all distinct k-mers to
solid k-mers retained at the requested/default threshold. When all of the
following hold, it raises the graph threshold from four to eight before unitig
construction:

- primary output mode is `continuous-full`
- requested `min_count` is four
- distinct/solid k-mer ratio is at least 18
- adaptive selection has not been disabled

The filter reuses counts already stored in the sorted solid-kmer array. It does
not recount reads, allocate a second graph, or add an external dependency.
Memory and bucket counters apply the same post-count filter.

`--no-continuous-full-adaptive-solid` keeps the requested threshold fixed. A
non-default explicit threshold such as `-m 6` is also preserved. Reports record
the requested and selected thresholds, ratio, and one of
`high_distinct_solid_ratio`, `standard_distinct_solid_ratio`,
`explicit_min_count`, or `adaptive_disabled`.

## High-error result

The seed1901 1% error condition is compared with the locked Cycle899 Trinity
rerun.

| Cycle | tool/mode | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | seconds | peak RSS bytes |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 900 | MinTx adaptive m8 | 24 | 0.500 | 1.000 | 0.998 | 0.000 | 0.330 | 18,325,504 |
| 899 | MinTx fixed m4 | 24 | 0.292 | 0.625 | 0.650 | 0.250 | - | - |
| 899 | Trinity | 23 | 0.875 | 0.958 | 0.958 | 0.000 | 73.849 | 659,214,336 |

Cycle900 exceeds Trinity on 90% recall and mean best coverage, ties its zero
chimeric rate, and remains below Trinity on exact full recovery. It is `223.8x`
faster and uses `36.0x` less peak RAM in this condition.

K-mer precision rises from `0.962` to `1.000`; k-mer recall rises from `0.928`
to `0.998`. The exact gap is therefore a small consensus/polishing problem,
not a remaining large coverage gap.

## Multi-seed validation

Three additional unseen 1% error seeds were paired with fixed-m4 controls.

| Cycle | seed | mode | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 900 | 1902 | adaptive m8 | 0.500 | 0.917 | 0.914 | 0.042 |
| 900 | 1902 | fixed m4 | 0.500 | 0.625 | 0.690 | 0.208 |
| 900 | 1903 | adaptive m8 | 0.500 | 1.000 | 0.999 | 0.000 |
| 900 | 1903 | fixed m4 | 0.250 | 0.625 | 0.687 | 0.208 |
| 900 | 1904 | adaptive m8 | 0.375 | 1.000 | 0.995 | 0.000 |
| 900 | 1904 | fixed m4 | 0.375 | 0.708 | 0.769 | 0.125 |

Standard-error ratios are `8.06-8.42`; 1% error ratios are `19.62-19.99`.
All high-error seeds select eight, while all standard-error seeds retain four.
The gain is consistent but seed1902 still has one chimeric record, so this is
not the final high-error safety solution.

## No-regression matrix

Only the 1% error row crosses the ratio threshold. The other nine Cycle899
synthetic conditions retain count four and have identical exact, 90%, mean,
chimeric, precision, and recall values. These include error-free, standard
error, 75/150 bp reads, low/high coverage, uniform/64x expression, and strong
3-prime degradation.

The two development FASTAs are byte-identical to Cycle898 and retain
`1.000/1.000/1.000` with zero chimeric records. All eight Arabidopsis, yeast,
human, and mouse holdouts retain count four; their ratios are `2.90-5.65` and
their FASTAs are byte-identical to Cycle899.

The bucket backend selects the same threshold and emits a byte-identical
high-error FASTA as the memory backend. `--no-continuous-full-adaptive-solid`
and explicit `-m 6` each reproduce their fixed-threshold FASTAs exactly.

## Decision

Cycle900 fixes the large high-error 90%/chimeric regression without changing
the established panels. Exact high-error recovery still trails Trinity and
will need read-pileup polishing. Cycle901 should now address the independent
150 bp read failure with read-length-aware anchors and ambiguity scoring;
Cycle902 remains the component-spanning graph-path work needed for species
full-length recall.
