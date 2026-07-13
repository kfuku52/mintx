# Cycle942: all-candidate final utility pool

Cycle941 capped final output at 117% of MinTx gene groups, but its utility
fill could only reconsider units that had already passed the Cycle940 global
proper-pair support threshold. Cycle942 lets every pre-budget unit compete for
the same fixed record slots after one primary per gene and the existing recall
guards have been fixed in place.

The change does not increase the six-panel output. It replaces seven
support-selected Arabidopsis records with seven below-threshold records having
higher gene-local novel-k-mer utility. At the same 293 records, mean best
one-record coverage, absolute chimeric/uncontained counts, k-mer precision, and
k-mer recall all improve; exact and >=90% recovery remain unchanged.

## Fresh failure diagnosis

The Cycle941 fresh all-tool comparison identified transcripts for which at
least one external assembler reached >=90% single-record coverage while MinTx
did not.

| Cycle | dataset | external >=90%, MinTx <90% | MinTx missing | MinTx partial | main partial classes |
| ---: | --- | ---: | ---: | ---: | --- |
| 942 | Arabidopsis seed1 | 13 | 8 | 5 | 3 left-terminal, 2 right-terminal |
| 942 | yeast seed1 | 23 | 10 | 13 | 6 high/mid partial, 7 low partial |
| 942 | **aggregate** | **36** | **18** | **18** | terminal loss dominates observed partials |

Stage replay showed two separate causes. Most external-only full transcripts
had no full provider in the ordinary MinTx m4 unitig output and therefore need
better graph materialization. A smaller set had useful Cycle939 records that
Cycle940's support budget removed. On fresh Arabidopsis seed1, Cycle939 had 17
>=90% recoveries and mean coverage 0.543454; Cycle941 retained 16 and 0.438800.
This selector regression is the part Cycle942 can address without changing the
upstream graph.

## Implementation

The 117%-of-gene record target and all Cycle941 fixed units are unchanged.
When the cap is active, the priority queue now contains all atomic pre-budget
units, not only the Cycle940 support-selected subset. Utility remains:

```text
(new canonical k-mers within the MinTx gene + raw proper-pair support)
---------------------------------------------------------------------
                         atomic record cost
```

Selecting a unit changes only its own gene's covered k-mers. Generation-stamped
heap entries therefore continue to limit recomputation to that gene. Proper
records sharing one `original_candidate` remain atomic.

Two new summary fields make the relaxed pool auditable:

- `component_spanning_final_evidence_budget_utility_pool_units`;
- `component_spanning_final_evidence_budget_utility_below_support_retained_units`.

The three Arabidopsis runs inspect 106, 107, and 78 units and retain one, three,
and three below-support units respectively. The cap does not activate for any
of the three already compact yeast runs. The existing fewer-than-30-gene and
more-than-four-records-per-gene no-op guards are unchanged.

## Six-dataset result

All rows use the regenerated Cycle941 Ensembl Arabidopsis/yeast panel: 50 truth
transcripts and 10,000 degraded 150 bp paired-end fragments per run.

| Cycle | selector | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 942 | **all-candidate utility pool** | **293** | **271** | **0.023333** | **0.433333** | **0.581184** | **47** | **0.160410** | **51** | **0.997942** | **0.844902** |
| 941 | support-selected utility pool | 293 | 271 | 0.023333 | 0.433333 | 0.576305 | 51 | 0.174061 | 55 | 0.997833 | 0.838511 |
| 940 | fresh Cycle941-panel baseline | 309 | 271 | 0.023333 | 0.433333 | 0.579772 | 61 | 0.197411 | 65 | 0.997459 | 0.838713 |

Against Cycle941, mean coverage improves by 0.004879 and k-mer recall by
0.006391. Four chimeric and four uncontained records are removed in absolute
terms. Precision improves by 0.000109. This is a strict aggregate Pareto
improvement across all reported quality/count metrics, with exact and >=90%
unchanged.

| Cycle | dataset | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 942 | Arabidopsis seed1 | 47 | 40 | 0.020000 | 0.320000 | 0.438800 | 15 | 0.319149 | 16 | 0.995216 | 0.842111 |
| 942 | Arabidopsis seed2 | 53 | 45 | 0.020000 | 0.280000 | 0.517015 | 9 | 0.169811 | 9 | 0.998817 | 0.795036 |
| 942 | Arabidopsis seed3 | 46 | 39 | 0.060000 | 0.360000 | 0.521571 | 9 | 0.195652 | 12 | 0.997788 | 0.900164 |
| 942 | yeast seed1 | 49 | 49 | 0.040000 | 0.500000 | 0.619693 | 6 | 0.122449 | 6 | 0.997189 | 0.830953 |
| 942 | yeast seed2 | 48 | 48 | 0.000000 | 0.600000 | 0.724799 | 4 | 0.083333 | 4 | 0.998890 | 0.856816 |
| 942 | yeast seed3 | 50 | 50 | 0.000000 | 0.540000 | 0.665228 | 4 | 0.080000 | 4 | 0.999820 | 0.844304 |
| 942 | **aggregate** | **293** | **271** | **0.023333** | **0.433333** | **0.581184** | **47** | **0.160410** | **51** | **0.997942** | **0.844902** |

Arabidopsis seed1 trades 0.000526 precision for 0.005366 k-mer recall with all
other reported metrics unchanged. Seeds2 and3 improve coverage, chimeric,
uncontained, precision, and recall. All three yeast FASTAs are byte-identical
to Cycle941. The rule was diagnosed on seed1 but improves both unobserved
Arabidopsis seeds, reducing the overfit concern.

## Fresh all-tool comparison

The comparison uses the same regenerated Arabidopsis seed1 plus yeast seed1
truth and reads. External FASTAs are the fresh Cycle941 runs of Trinity 2.15.2,
rnaSPAdes/SPAdes 4.3.0, and RNA-Bloom 2.0.1; their inputs are unchanged.

| Cycle | tool | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 942 | Trinity 2.15.2 | 110 | 83 | 0.190000 | 0.610000 | 0.625243 | 45 | 0.409091 | 50 | 0.994312 | 0.959939 |
| 942 | RNA-Bloom 2.0.1 | 99 | 5* | 0.150000 | 0.600000 | 0.659229 | 25 | 0.252525 | 27 | 0.995234 | 0.943217 |
| 942 | rnaSPAdes 4.3.0 | 85 | 85 | 0.110000 | 0.560000 | 0.588635 | 22 | 0.258824 | 24 | 0.995224 | 0.945026 |
| 942 | **MinTx default** | **96** | **89** | **0.030000** | **0.410000** | **0.529246** | **21** | **0.218750** | **22** | **0.996189** | **0.836564** |

`*` RNA-Bloom's five parsed groups are an output-ID parser limitation.

MinTx retains fewer records than Trinity and RNA-Bloom, the lowest chimeric
rate, the fewest absolute chimeric records, and the highest precision. Cycle942
raises direct k-mer recall from 0.833865 to 0.836564 at the same 96 records.
The external tools still lead exact, >=90%, mean coverage, and k-mer recall;
the main SOTA gap is upstream full-path materialization, not final over-split.

## Resources and verification

Ten Arabidopsis seed1 release runs use the same source and reads. Timing/RSS
differences this small are measurement noise.

| Cycle | mode | records | median seconds | median peak RSS bytes | deterministic SHA-256 |
| ---: | --- | ---: | ---: | ---: | --- |
| 941 | support-selected utility pool | 47 | 9.715 | 79,181,824 | `f4957043fdab3d5f7421b90ed402f559e8ac95380333eb974e344cadef9a92fe` |
| 942 | **all-candidate utility pool** | **47** | **9.325** | **80,578,560** | `5a38807500ac2b2e15e12465fb395270fd775e6483e7145b948c8c0048c42201` |

Verification completed:

- all 407 Rust tests pass; the utility test now requires a 129-support unit
  below the 130 threshold to displace a higher-support, lower-novelty unit;
- all 13 simulator and gene/isoform evaluator tests pass;
- all six final release FASTAs match the truth-free probe byte-for-byte;
- all six summary rows contain 229 fields and report the relaxed-pool audit;
- fresh seed2 and seed3 both generalize the selected rule;
- ten final release runs produce one deterministic FASTA hash; and
- release build, `cargo fmt --check`, and `git diff --check` pass.

## Decision and next boundary

Promote the all-candidate utility pool as the Cycle942 default. It pushes the
Pareto front without adding records or weakening exact/>=90% recovery.

Further global final-budget tightening remains low leverage. Of the 36 fresh
external-only >=90% transcripts, most do not have a full MinTx provider before
the budget. The next cycle should compare external full providers against
MinTx unitig intervals and classify the missing path as terminal extension,
internal graph gap, wrong branch, or component split. Priority should go to
terminally incomplete high partials and cases where two MinTx partials have an
ordered proper-pair/read-thread chain that can replace both with one continuous
record.
