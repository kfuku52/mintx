# Cycle892 continuous-full oracle diagnosis

Cycle891 established that MinTx recovers the union of transcript intervals but
does not emit a continuous full isoform record. Cycle892 adds an offline oracle
diagnostic that separates missing sequence evidence from record ordering,
overlap, phasing, and local connector failures.

Truth is used only by this benchmark. It is never passed to assembly or
candidate generation.

## Implementation

Added `bench/diagnose_continuous_full_oracle.py`. For each truth isoform it
reports:

- exact containment in one assembly record;
- best one-record exact coverage and the 90% full threshold;
- exact source-record interval union and overlap-chain coverage;
- uncovered internal and terminal gaps;
- longest consecutive truth path represented by assembly k-mers;
- longest consecutive truth path represented by read k-mers;
- read recovery of k-mers absent from the assembly;
- same-gene isoform-unique k-mers and their read support;
- a mutually exclusive bottleneck diagnosis.

An overlap chain requires at least `k-1` exact shared bases between consecutive
source intervals. A read DBG path is reported from consecutive truth k-mers
observed at least twice in the input reads. This is an oracle upper-bound test:
it proves that a sequence path exists in the evidence, not that an unguided
assembler can choose its phase unambiguously.

Added `bench/run_continuous_full_oracle_panel.py` to run the diagnostic from a
manifest and aggregate datasets by tool. The two tests cover overlap-only full
recovery, read-graph-only recovery, isoform-unique read evidence, and weighted
multi-dataset aggregation.

## Verification

```bash
python3 -m py_compile \
  bench/diagnose_continuous_full_oracle.py \
  bench/run_continuous_full_oracle_panel.py \
  bench/test_diagnose_continuous_full_oracle.py \
  bench/test_run_continuous_full_oracle_panel.py
python3 -m unittest \
  bench.test_diagnose_continuous_full_oracle \
  bench.test_run_continuous_full_oracle_panel
```

Both tests pass.

## Cycle892 panel

```bash
python3 bench/run_continuous_full_oracle_panel.py \
  --manifest work/cycle892_continuous_full_oracle/manifest.tsv \
  --outdir work/cycle892_continuous_full_oracle/run \
  --cycle Cycle892 \
  -k 25 \
  --min-read-kmer-count 2 \
  --full-threshold 0.9
```

The panel has two independent simulation seeds and 48 truth isoforms. MinTx is
the Cycle891 Rust-stitched output; the other tools use the same external runs
as the current shared-isoform comparison.

| Cycle | tool | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | union full | overlap-chain full | assembly DBG >=90% path | read DBG >=90% path |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 892 | Trinity | 48 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 892 | TransLiG | 44 | 0.896 | 0.896 | 0.896 | 0.896 | 0.896 | 0.896 | 1.000 |
| 892 | rnaSPAdes | 27 | 0.458 | 0.542 | 0.541 | 0.542 | 0.542 | 0.562 | 1.000 |
| 892 | RNA-Bloom | 47 | 0.396 | 0.875 | 0.920 | 0.875 | 0.875 | 0.979 | 1.000 |
| 892 | MinTx | 125 | 0.000 | 0.000 | 0.461 | 1.000 | 0.229 | 0.711 | 1.000 |

The mean MinTx read-DBG longest-path coverage is `0.9990`. Exact read-DBG path
recall is `0.500` at minimum k-mer count two because a small number of terminal
k-mers are absent, but every isoform has a consecutive read path covering at
least 90%.

## MinTx bottleneck classification

| Cycle | seed | truth isoforms | overlap chain already >=90% | local connector needed | read evidence missing |
| ---: | --- | ---: | ---: | ---: | ---: |
| 892 | 773 | 24 | 6 | 18 | 0 |
| 892 | 7 | 24 | 5 | 19 | 0 |
| 892 | combined | 48 | 11 | 37 | 0 |

The exact source-record union has no internal uncovered gaps on either seed.
Its remaining terminal omissions are at most four bases. The 37 local-connector
cases therefore mostly fail because adjacent exact fragments do not share the
`k-1` bases required for direct de Bruijn/overlap compaction, not because large
transcript regions are absent.

Same-gene isoform-unique k-mers are sparse (`0.0403` of truth k-mers on
average), but all of them are observed in the reads. Phase-discriminating
evidence is therefore present, although it must be carried through shared-exon
branches rather than recovered from each unitig independently.

## Decision

Cycle893 should implement two non-oracle paths in this order:

1. materialize the 11 already connected cases as oriented, exact-overlap,
   N-free paths;
2. expose the 37 short boundary breaks to a read-supported local connector,
   while preserving isoform phase across shared nodes.

The evidence does not support prioritizing broad read recruitment or a larger
global graph. The missing operation is continuous path construction from
evidence MinTx already retains.
