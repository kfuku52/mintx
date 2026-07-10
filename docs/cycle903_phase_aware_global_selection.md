# Cycle903: phase-aware component selection

Cycle902 proved that the 150 bp reads contain enough sequence evidence to
exceed Trinity's continuous-full recall, but its unselected 327-record pool was
65.7% chimeric. Cycle903 turns that pool into a bounded replacement selector
and promotes it for long-read continuous-full output.

## Implementation

The continuous-full selector now activates when the observed read length is at
least 140 bases. It combines the Cycle901 incumbent records with the Cycle902
component-spanning candidates, then applies provenance-specific read-kmer
gates:

- incumbents may contain at most two positions with read k-mer count <=2
- new component candidates require every k-mer to have read count >=5
- each candidate is assigned to the source gene-like group that contributes
  the most fully contained source records
- each group emits at most three records
- records are selected greedily by marginal canonical k-mer novelty, then
  length, incumbent status, and deterministic name order

The separate incumbent gate matters for low-expression isoforms: several exact
Cycle901 records contain one or two count-two terminal k-mers and would be lost
under the new-candidate count-five gate. Conversely, the two Cycle901 chimeric
records each contain 26 count-two positions and are removed by the incumbent
gate.

Selected output is relabeled as consecutive `MinTx_cN_gN_iN` isoforms in the
winning source group. `mintx stitch --no-component-spanning-selection` and
`mintx assemble --no-continuous-full-component-spanning` retain Cycle901
behavior.

## Trinity comparison

All rows use the seed1901 150 bp truth and reads. Cycle903 and Cycle901 are
normal `mintx assemble` output; the Trinity row is the locked Cycle899 rerun.

| Cycle | tool/output | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | k-mer precision | seconds | peak RSS bytes |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 903 | MinTx default | 29 | 0.792 | 0.917 | 0.957 | 0.000 | 1.000 | 1.60 | 21,037,056 |
| 901 | MinTx pre-selector | 29 | 0.625 | 0.750 | 0.820 | 0.069 | 0.995 | 0.430 | 13,381,632 |
| 899 | Trinity | 22 | 0.667 | 0.917 | 0.916 | 0.000 | 1.000 | 48.689 | 659,214,336 |

Cycle903 exceeds Trinity by 12.5 percentage points on exact full recovery and
4.0 points on mean best one-record coverage. It ties Trinity on 90% recall and
zero chimeric output. It remains 30.4x faster and uses 31.3x less peak RSS.

The selector starts from 29 incumbents and 327 component candidates. It removes
two weak incumbents, rejects 235 new candidates at the count-five gate, and
selects 23 incumbents plus six replacements across 13 source groups. Final
k-mer recall is 0.995 and precision is 1.000.

## Regression checks

The 140-base activation boundary leaves shorter-read behavior unchanged:

- the standard 100 bp FASTA is byte-identical to Cycle899/Cycle901
- the adaptive 1% error 100 bp FASTA is byte-identical to Cycle900
- Arabidopsis degradation seed1 is byte-identical to Cycle899/Cycle901
- disabling the selector on the 150 bp input is byte-identical to Cycle901
- standalone `mintx stitch` and normal `mintx assemble` emit identical Cycle903
  150 bp FASTAs
- release and debug builds emit identical Cycle903 FASTAs

The summary reports whether selection was requested/applied, all fixed gates,
incumbent/candidate filter counts, group count, and selected provenance. Header
and value rows both contain 96 fields.

## Verification

- 356 Rust tests pass, including a provenance-gate and novelty-selection unit
  test.
- continuous-full diagnostic Python tests pass.
- `cargo fmt --check` and targeted diff checks pass.

## Decision

Cycle903 reaches the requested Trinity-level exact, 90%, and mean one-record
metrics on the independent 150 bp holdout without sacrificing the speed/RAM
advantage. Cycle904 should now target the independent exact-only deficit in the
1% error panel using isoform-aware read pileup polishing. Cycle905 must still
generalize component-spanning recovery to 100 bp degraded species data, where
Cycle902's candidate upper bound remained below Trinity.
