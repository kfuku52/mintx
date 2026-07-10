# Cycle902: component-spanning low-count candidates

Cycle901 improved the 150 bp holdout's mean best one-record coverage but did
not raise its 90% single-record recall. The offline oracle showed continuous
read k-mer support for all 24 truth transcripts, while the selected source
records recovered only 18. Cycle902 turns that missing read-graph evidence into
a truth-free candidate FASTA before changing final output selection.

## Implementation

`mintx stitch --component-spanning-candidates-out FILE` now builds a diagnostic
candidate pool in Rust. During the existing read scan it counts canonical read
k-mers, retains count-two k-mers, and runs a bounded beam from each oriented
source suffix k-mer to compatible source prefix k-mers in the same MinTx graph
component. Defaults are:

- minimum read k-mer count: 2
- maximum bridge walk: 360 edges
- beam width: 128
- bridge alternatives per endpoint pair: 4
- completed component path cap: 250,000

Each recovered bridge is materialized as a virtual record. A position-aware
overlap index then finds exact suffix-prefix chains among source and bridge
records across gene-like groups in the same component. This second layer is
required for alternative-exon crossovers; treating a bridge only as a direct
source-state edge does not recover the missing isoforms.

The candidate option is explicit in Cycle902. Without it, no low-count k-mer
map is allocated and the default FASTA remains byte-identical to Cycle901.
Summary TSVs report the read-kmer, endpoint-pair, bridge, completed-path, and
unique-candidate counts.

## Long-read candidate upper bound

The seed1901 150 bp condition uses the same source, reads, truth, and locked
Trinity output as Cycles899-901.

| Cycle | tool/output | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | k-mer precision | seconds | peak RSS bytes |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 902 | MinTx component candidate pool | 327 | 0.250 | 1.000 | 0.998 | 0.657 | 0.890 | 1.49 | 15,110,144 |
| 902 | MinTx default | 29 | 0.625 | 0.750 | 0.820 | 0.069 | 0.995 | 0.34 | 7,524,352 |
| 899 | Trinity | 22 | 0.667 | 0.917 | 0.916 | 0.000 | 1.000 | 48.689 | 659,214,336 |

The candidate pool crosses the Trinity gate for 90% recall and mean coverage:
all 24 truth transcripts have a >=90% candidate. It is deliberately not a
valid final assembly: 215 of 327 records are uncontained and 65.7% are
chimeric. Cycle903 must select and replace partials rather than append this
pool.

The Rust run counted 99,249 distinct read k-mers, retained 18,702 at count two,
found 130 endpoint pairs and 133 unique bridge records, inspected 4,488
completed overlap paths, and emitted 327 unique candidates. Its principal
metrics exactly reproduce the independent Python probe.

## Species boundary

The Arabidopsis seed1 degradation holdout was also run to test generality and
scaling. The explicit candidate run used 59,789,312 bytes peak RSS and 1.73
seconds. It hit the 250,000 completed-path cap and emitted 224 unique
candidates.

| Cycle | Arabidopsis output | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 902 | component candidate pool | 224 | 0.000 | 0.280 | 0.663 | 0.406 |
| 901 | MinTx default | 87 | 0.000 | 0.180 | 0.537 | 0.149 |
| 899 | Trinity | 52 | 0.060 | 0.460 | 0.546 | 0.346 |

The mean coverage and 90% upper bound improve, but the candidate pool does not
yet reach Trinity's species 90% recall. Species recovery therefore remains a
separate local-graph/component-partition problem rather than evidence that the
long-read selector alone will generalize.

## Verification

- 355 Rust tests pass, including canonical count, component parsing, and
  long-prefix overlap-index tests.
- continuous-full diagnostic Python tests pass.
- summary headers and rows both contain 84 fields.
- Cycle902 default 150 bp FASTA is byte-identical to Cycle901.
- repository-wide `cargo clippy -- -D warnings` remains blocked by 62 existing
  warnings in older assembler and Swiss-Prot code; no clippy cleanup is mixed
  into this cycle.

## Decision

Cycle902 establishes a sufficient candidate upper bound for the 150 bp target
without changing default output. Cycle903 should attach read-pair, coverage,
branch, and isoform-specific k-mer likelihoods to these candidates, then run a
component-level residual selector with a strict record budget. Promotion
requires the final, not candidate, output to reach Trinity's
`0.667/0.917/0.916` with zero chimeric records.
