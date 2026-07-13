# Cycle928: final fragment-pattern selection

Cycle927 reduced the six-panel output to 719 records, but 504 of them still
came from proper-mate path selection. Cycle928 rescans those final paths with
the original paired reads and retains representatives of distinct fragment
incidence and terminal-length patterns within each called gene.

## Diagnosis

The Cycle927 records break down as follows:

| source | records |
| --- | ---: |
| original/source | 76 |
| exact component-spanning | 66 |
| read-thread selected | 73 |
| proper-mate selected | 504 |

The 504 proper-mate records contain 12 very-low-, 153 low-, and 339
high-confidence candidates. The 153 low-confidence candidates are concentrated
in only 27 genes. Exact duplicate support signatures account for 48 removable
units, so duplicate-key deletion alone cannot close the remaining gap.

A truth-free canonical-k-mer set-cover experiment exposed the missing signal:
keeping one, two, or three longest roots per gene reduced the panel to 474,
588, or 630 records, but exact full recall fell from 11 to 6, 9, or 10 and
>=90% recall fell from 167 to 144, 150, or 156. Sequence-content coverage alone
therefore cannot safely distinguish the useful alternatives; ordered fragment
and terminal evidence must participate in representative selection.

## Implementation

Cycle928 adds a final fragment-pattern pass after path-k-mer compaction and
before cross-gene singleton compaction. It:

1. remaps paired reads exactly to the surviving final records with the existing
   proper-mate scorer;
2. treats all variants of one `original_candidate` as an atomic path unit;
3. protects up to six long units per gene, choosing the strongest rescored
   unique, fractional, and raw pair support within 35 bases of each length;
4. protects a representative when an adjacent path-length gap of at least 75
   bases starts another terminal-length cluster;
5. greedily retains additional units that explain an unrepresented fragment
   equivalence class or recover a canonical k-mer absent from the retained
   gene-level union.

The pass guarantees that the original gene-level canonical-k-mer union is
preserved. It is disabled with:

```text
--component-spanning-final-fragment-pattern-min-residual-pair-support 0
```

Single-end input and outputs without proper-mate markers return before building
the candidate index, so ordinary marker-free stitching does not pay the rescan
cost.

## Pareto sweep

All rows preserve exact full and >=90% recall. The 75-base length-cluster point
is selected because it retains the higher panel mean coverage of the 50-base
point while removing two more records and one more chimeric record. At 100
bases mean coverage drops with little additional compaction.

| Cycle | protected length-cluster gap | panel records | exact full | >=90% full | mean best coverage | chimeric | uncontained | holdout records | holdout mean coverage |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 927 | disabled | 719 | 11 | 167 | 0.784286 | 148 | 158 | 179 | 0.235163 |
| 928 | 50 | 709 | 11 | 167 | 0.784164 | 144 | 154 | 173 | 0.235163 |
| 928 | **75** | **707** | **11** | **167** | **0.784164** | **143** | **153** | **171** | **0.235163** |
| 928 | 100 | 703 | 11 | 167 | 0.781305 | 142 | 152 | 169 | 0.235163 |
| 928 | 150 | 701 | 11 | 167 | 0.781305 | 142 | 152 | 166 | 0.234761 |
| 928 | 200 | 699 | 11 | 167 | 0.781305 | 142 | 152 | 164 | 0.231587 |

Using the final paired-read scores rather than the support copied into output
headers matters even at the same 699-record budget: rescoring recovers 167
>=90% transcripts and 0.781305 mean coverage, versus 166 and 0.777975 with the
stored support. The evidence improves representative identity, but it does not
justify a dramatically smaller number of representatives.

## Tool and cycle comparison

The six-panel set contains 300 truth transcripts. `exact full 1-record` counts
a truth transcript when it is an exact substring of one output record; output
overhang is allowed.

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 928 | MinTx fragment-pattern default | 707 | 274 | 2.58 | 0.036667 | 0.556667 | 0.784164 | 143 | 0.202263 | 153 | 0.999314 | 0.859680 |
| 927 | MinTx terminal-cluster default | 719 | 274 | 2.62 | 0.036667 | 0.556667 | 0.784286 | 148 | 0.205841 | 158 | 0.999314 | 0.859680 |
| 926 | MinTx cross-gene singleton default | 829 | 274 | 3.03 | 0.036667 | 0.560000 | 0.790247 | 162 | 0.195416 | 172 | 0.999314 | 0.859680 |
| 925 | MinTx tiered family default | 864 | 309 | 2.80 | 0.036667 | 0.560000 | 0.790462 | 163 | 0.188657 | 173 | 0.999314 | 0.859680 |
| 924 | MinTx three-coverer default | 1,228 | 309 | 3.97 | 0.036667 | 0.556667 | 0.805498 | 154 | 0.125407 | 164 | 0.999314 | 0.859680 |
| 923 | MinTx compaction disabled | 1,615 | 309 | 5.23 | 0.036667 | 0.560000 | 0.818279 | 188 | 0.116409 | 198 | 0.999314 | 0.859680 |
| 923 | Trinity reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

From Cycle923 to Cycle928, MinTx removes 908 records (56.2%), preserves exact
full recall, loses one >=90% transcript, and loses 4.17% relative mean
best-record coverage. Cycle928 itself removes 12 records and five absolute
chimeric/uncontained records; its mean-coverage loss is 0.000122 absolute, or
0.016% relative.

MinTx still emits 2.21 times as many records as Trinity. Gene groups are only
1.09 times higher, leaving approximately 387 excess records inside retained
genes. This is now primarily an isoform/path-selection problem, not a gene
grouping problem.

## Gene and isoform calls

The selected pass changes representative count without changing truth-assisted
gene or transcript calls on either scope.

| scope | Cycle | output groups | truth gene recall | truth transcript recall | group purity | truth-gene split rate | transcript overcall rate | multi-isoform complete recall |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| six-panel | 927 | 274 | 1.000000 | 0.953333 | 1.000000 | 0.116667 | 0.755245 | 0.444444 |
| six-panel | 928 | 274 | 1.000000 | 0.953333 | 1.000000 | 0.116667 | 0.744755 | 0.444444 |
| human/mouse holdout | 927 | 43 | 0.850000 | 0.260000 | 0.976744 | 0.650000 | 0.634615 | 0.000000 |
| human/mouse holdout | 928 | 43 | 0.850000 | 0.260000 | 0.976744 | 0.650000 | 0.634615 | 0.000000 |

## Per-dataset results

| Cycle | dataset | records | gene groups | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 928 | Arabidopsis seed1 | 122 | 36 | 6 | 30 | 0.796574 | 32 | 37 |
| 928 | Arabidopsis seed2 | 117 | 41 | 1 | 27 | 0.738277 | 34 | 35 |
| 928 | Arabidopsis seed3 | 120 | 37 | 3 | 26 | 0.734301 | 32 | 36 |
| 928 | yeast seed1 | 106 | 51 | 1 | 30 | 0.836241 | 11 | 11 |
| 928 | yeast seed2 | 115 | 55 | 0 | 26 | 0.770475 | 20 | 20 |
| 928 | yeast seed3 | 127 | 54 | 0 | 28 | 0.829115 | 14 | 14 |

The independent GENCODE human/mouse holdout totals 171 records, 43 gene groups,
11 exact full transcripts, 22 >=90% transcripts, 0.235163 mean coverage, 75
chimeric records, and 96 uncontained records. Its k-mer precision and recall
remain 0.998485 and 0.808622. The chimeric rate rises from 0.424581 to 0.438596
because the denominator falls faster than the absolute chimeric count.

## Resources and verification

Ten interleaved Arabidopsis seed1 release runs isolate the fragment-pattern
pass. The selected default emits 122 records in median 0.800 seconds at
27,529,216 bytes peak RSS. Disabling only this pass emits 128 records in 0.295
seconds at 24,403,968 bytes. Exact final-read rescoring therefore costs about
0.505 seconds and 3.13 MB on this small paired dataset.

On marker-free ordinary continuous-full input, enabled and disabled modes emit
the same 49-record SHA-256-stable output. Median runtime is 0.370 versus 0.375
seconds and peak RSS differs by 0.10 MB, confirming that the early guard avoids
the rescan cost.

- all six panel and four holdout default outputs match the explicit selected
  configuration in record order, headers, and sequences;
- the selected Arabidopsis seed1 output is stable across ten runs with SHA-256
  `9205c5e5aab80644c9f5eae9a30821283aa7cb8c14007bd5effcd193e3432025`;
- the final Rust test suite, formatting, and diff checks pass.

## Assessment and next step

Cycle928 confirms diminishing returns for post-output containment and
representative pruning. The lossless evidence-pattern space removes only 12
more panel records. Tightening the same rule to 200 bases removes only eight
additional records while degrading panel and holdout coverage. Reaching
Trinity's 320 records by further threshold tightening would therefore require
discarding alternatives that current sequence and paired-read evidence cannot
reliably distinguish.

This does not mean further substantial reduction is impossible. It means the
next useful cycle must change the model boundary. The highest-value candidates
are to construct transcript paths from explicit ordered junction/terminal
signatures before variant expansion, or to estimate an evidence-supported
isoform count per gene and solve a joint path-selection problem. Another round
of local substring, k-mer, or length pruning is unlikely to produce a dramatic
Pareto improvement.
