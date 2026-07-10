# Cycle908: generalized singleton terminal completion

Cycle907 recovered Trinity-level continuous full records on one degraded
Arabidopsis seed by walking at most four singleton read-graph edges. Cycle908
tests whether a longer topology-bounded walk generalizes across species and
random seeds before making it the explicit feature's default.

## Implementation

`--component-spanning-singleton-terminal-max-edges` now defaults to 80 instead
of 4. The change applies only when
`--component-spanning-singleton-terminal-walk` is enabled. Normal assembly and
stitch output remain unchanged because the walk itself is still opt-in.

The larger edge cap does not make the walk unrestricted. Each extension must
still:

- follow a unique solid predecessor or successor;
- cross a unique singleton path with no branch, ambiguity, or cycle;
- reach a solid node or graph dead end; and
- add no more than 400 bases per side.

The edge cap therefore stops truncating long unambiguous low-count transcript
terminals while the base cap and graph-topology guards retain the Cycle907
safety boundary.

## Six-dataset generalization

The panel contains 50 truth transcripts and 10,000 degraded paired-end read
pairs for each of Arabidopsis and yeast seeds 1, 2, and 3. All MinTx rows use
the ordinary m4 source plus read unitigs, singleton terminal completion, and
proper-mate selection. Trinity 2.15.2 was rerun for seeds 2 and 3 under the
same truth and reads; the locked seed1 runs were retained.

The historical `exact full 1-record` label means that one output record
contains the complete truth transcript as an exact substring. Terminal
overhangs in the output record are allowed. `>=90% single-record full` and
`mean best 1-record coverage` use the best one-record truth interval coverage.

| Cycle | species | seed | tool | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | k-mer precision |
| ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 908 | Arabidopsis | 1 | MinTx Cycle908 | 314 | 0.080 | 0.600 | 0.799616 | 0.156 | 1.000000 |
| 908 | Arabidopsis | 1 | Trinity | 52 | 0.060 | 0.460 | 0.546373 | 0.346 | 0.997440 |
| 908 | Arabidopsis | 2 | MinTx Cycle908 | 322 | 0.000 | 0.520 | 0.768236 | 0.158 | 0.999753 |
| 908 | Arabidopsis | 2 | Trinity | 55 | 0.060 | 0.500 | 0.556468 | 0.436 | 0.995863 |
| 908 | Arabidopsis | 3 | MinTx Cycle908 | 333 | 0.040 | 0.460 | 0.750309 | 0.159 | 0.999071 |
| 908 | Arabidopsis | 3 | Trinity | 51 | 0.080 | 0.500 | 0.550947 | 0.392 | 0.996205 |
| 908 | yeast | 1 | MinTx Cycle908 | 337 | 0.020 | 0.600 | 0.837879 | 0.074 | 0.999451 |
| 908 | yeast | 1 | Trinity | 59 | 0.020 | 0.680 | 0.765116 | 0.271 | 0.997412 |
| 908 | yeast | 2 | MinTx Cycle908 | 364 | 0.000 | 0.520 | 0.823835 | 0.102 | 0.997295 |
| 908 | yeast | 2 | Trinity | 52 | 0.000 | 0.560 | 0.634012 | 0.327 | 0.993817 |
| 908 | yeast | 3 | MinTx Cycle908 | 351 | 0.000 | 0.500 | 0.824031 | 0.077 | 0.999978 |
| 908 | yeast | 3 | Trinity | 51 | 0.000 | 0.660 | 0.693639 | 0.294 | 0.994480 |

Cycle908 has higher mean best one-record coverage, lower chimeric rate, and
higher k-mer precision than Trinity on every panel member. It equals or
exceeds Trinity exact full recovery on four of six members, but only exceeds
Trinity 90% recovery on the first two Arabidopsis seeds. The remaining
shortfall is concentrated in Arabidopsis seed3 and all three yeast seeds.

## Aggregate comparison

| Cycle | tool | datasets | truth | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 908 | Trinity | 6 | 300 | 320 | 0.036667 | 0.560000 | 0.624426 | 0.343750 | 0.995871 | 0.924182 |
| 908 | MinTx Cycle908 | 6 | 300 | 2,021 | 0.023333 | 0.533333 | 0.800651 | 0.119743 | 0.999259 | 0.855933 |
| 907 | MinTx Cycle907 | 6 | 300 | 1,991 | 0.016667 | 0.483333 | 0.783142 | 0.115520 | 0.999793 | 0.838300 |

The longer bounded walk adds 30 records across the panel and improves exact
full recovery from 5 to 7 transcripts, 90% recovery from 145 to 160
transcripts, and mean best coverage from 0.783142 to 0.800651. Chimeric rate
rises by 0.0042 and k-mer precision falls by 0.00053, but both remain much
safer than Trinity. Cycle908 closes most of the 90% gap but does not yet reach
Trinity's 11 exact full and 168 90%-covered transcripts.

## Edge-cap sweep

The cap was selected on yeast seed1, where Cycle907 was below Trinity at 90%
recovery. All rows keep the 400-base per-side cap and topology guards.

| Cycle | max singleton edges | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | k-mer precision |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 908 | 4 | 321 | 0.020 | 0.500 | 0.813393 | 0.0748 | 0.999430 |
| 908 | 8 | 331 | 0.020 | 0.500 | 0.816820 | 0.0816 | 0.999279 |
| 908 | 12 | 331 | 0.020 | 0.540 | 0.825830 | 0.0755 | 0.999442 |
| 908 | 20 | 335 | 0.020 | 0.560 | 0.831234 | 0.0746 | 0.999447 |
| 908 | 40 | 337 | 0.020 | 0.580 | 0.834151 | 0.0742 | 0.999449 |
| 908 | 80 | 337 | 0.020 | 0.600 | 0.837879 | 0.0742 | 0.999451 |
| 908 | 160 | 337 | 0.020 | 0.600 | 0.837879 | 0.0742 | 0.999451 |

The output plateaus at 80 edges, so 160 provides no additional recovery or
records. The 80-edge candidate also improves or preserves all three headline
metrics on every member of the six-dataset MinTx panel relative to four
edges.

## Rejected alternatives

- Reducing the read-unitig minimum length from 80 to 60 does not improve
  yeast seed1 90% recovery.
- Reducing it to 40 also fails to improve 90% recovery and degrades k-mer
  precision and chimeric safety.
- Increasing singleton walking from 80 to 160 edges emits byte-identical
  output, confirming that the 400-base and topology boundaries already define
  the reachable candidate set.

## Verification

- All 359 Rust tests pass.
- Five simulator evaluator tests and three continuous-full evaluator tests
  pass.
- The release binary with no explicit singleton-edge override emits the same
  SHA-256 FASTA as the earlier explicit 80-edge run:
  `df306465426394654f2890d01da3bbd79dd4a1ad24f226667f93b022c51ee58e`.
- Three release runs emit byte-identical FASTAs.
- The three-run median on degraded Arabidopsis seed1 is 4.03 seconds and
  73,322,496 bytes peak RSS.
- Summary header and value rows both contain 117 fields.
- `cargo fmt --check` and `git diff --check` pass.

## Decision

Cycle908 promotes 80 edges as the opt-in singleton terminal walk default. It
is a generalized recall improvement, but it is not the end-state requested by
the Trinity-parity goal. Cycle909 should inspect the 140 sub-90% MinTx truth
transcripts, especially those where the candidate upper bound also misses
90%, and separate terminal generation failures from proper-mate selector
losses. The next implementation should target missing branch phase or
multi-segment terminal paths without globally admitting count-one graph
branches.
