# Cycle901: read-length-adaptive thread anchors

Cycle899 showed an independent 150 bp read failure after the high-error issue
was separated out: MinTx recovered 75% of transcripts at 90% in one record and
emitted 13.8% chimeric records, versus Trinity's 91.7% and zero chimeric.

## Implementation

The continuous-full preset now samples the first left read before building its
endpoint index. It selects:

- a 25-base endpoint anchor for reads shorter than 140 bases
- a 50-base endpoint anchor for reads of at least 140 bases

This is deliberately piecewise rather than continuously scaled. It changes the
validated 150 bp condition while leaving the 75 and 100 bp panels byte-stable.
Manual `mintx stitch` settings remain manual.

`mintx stitch --no-read-length-adaptive-anchor` and
`mintx assemble --no-continuous-full-adaptive-read-anchor` retain the 25-base
anchor. Stitch summaries record observed read length, effective anchor length,
and whether adaptation occurred.

## Long-read comparison

The seed1901 150 bp condition is compared with the Cycle899 Trinity rerun.

| Cycle | tool/mode | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | k-mer precision | seconds | peak RSS bytes |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 901 | MinTx adaptive anchor50 | 29 | 0.625 | 0.750 | 0.820 | 0.069 | 0.995 | 0.430 | 13,381,632 |
| 900 | MinTx fixed anchor25 | 29 | 0.625 | 0.750 | 0.765 | 0.138 | 0.968 | - | - |
| 899 | Trinity | 22 | 0.667 | 0.917 | 0.916 | 0.000 | 1.000 | 48.689 | 659,214,336 |

The longer anchor halves chimeric records from four to two, raises mean best
coverage by 5.5 percentage points, and improves k-mer precision by 2.7 points.
It does not increase the number of transcripts crossing 90%, so MinTx remains
below Trinity on all three requested continuous-full metrics in this holdout.

Cycle901 remains `113.2x` faster than Trinity and uses `49.3x` less peak RAM in
the 150 bp condition.

## Regression checks

The two 100 bp development FASTAs are byte-identical to Cycle900 and retain
`1.000/1.000/1.000` with zero chimeric records. The unseen standard-error,
Cycle900 high-error, and 75 bp FASTAs are also byte-identical to Cycle900. All
species holdouts use 100 bp reads and therefore retain the existing 25-base
path and results.

Disabling adaptive anchors on the 150 bp input emits a byte-identical FASTA to
Cycle900. The adaptive summary reports read length 150, anchor 50, and true;
the disabled summary reports read length 150, anchor 25, and false.

## Diagnosis

At anchor 50, the source still contains 49 fragments in 13 ID groups. Only 24
materialized paths are selected; five orphan source records survive in groups
where no complete path can be materialized. Longer anchors remove ambiguous
local connectors but cannot connect partials separated by multiple reads or
split into different gene-like groups.

This confirms that further endpoint-threshold tuning is not the main route to
Trinity-level recall. The missing operation is a component-spanning, multi-hop
path search through the compacted de Bruijn graph, followed by global residual
isoform selection.

## Decision

Cycle901 is promoted as a safety/coverage improvement for long reads because it
is narrowly activated and regression-free. Cycle902 should not continue anchor
sweeps. It should map fragment endpoints back to graph nodes, traverse bounded
multi-read paths with ordered read and mate-span evidence, and select residual
paths across the complete graph component. Promotion gates remain Trinity's
`0.667/0.917/0.916` with zero chimeric records for this 150 bp holdout, while
preserving all development and high-error gains.
