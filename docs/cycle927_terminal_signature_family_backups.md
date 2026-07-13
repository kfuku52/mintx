# Cycle927: terminal-signature family backups

Cycle926 left 749 records in 194 multi-record output genes. The remaining
record inflation was therefore mostly inside retained gene groups rather than
in cross-gene singleton splits. Cycle927 clusters already-admitted containment
family backups by their root-relative terminal coordinates.

## Diagnosis

The Cycle926 six-panel output retained 411 backup units in 198 path-kmer
containment families. Only 24 backups supplied the best exact interval for any
truth transcript. Those providers were not simply the longest backups: their
median root-length difference was 172 bases, versus 37 bases for the other
backups, and useful providers occurred as late as family rank 5. Lowering the
fixed family caps therefore loses recall before it removes most redundant
near-terminal variants.

For an exact-substring backup, Cycle927 records each atomic record's prefix and
suffix trim relative to the family root. It preserves:

1. the root and the first backup allowed by the Cycle925 evidence budget;
2. every backup that is not an exact forward/reverse substring of the root;
3. later exact-substring backups only when either terminal differs from every
   retained exact backup by at least the configured number of bases.

The pass does not reconsider a backup removed by the Cycle925 confidence
budget. The default is:

```text
--component-spanning-final-path-kmer-containment-backup-terminal-min-separation-bases 35
```

Zero disables terminal clustering. The summary reports both the configured
separation and the number of records filtered specifically by this rule.

## Pareto sweep

The six-panel set contains 300 truth transcripts. All rows retain the same
assembly k-mer set: aggregate k-mer precision is 0.999314 and recall is
0.859680.

| Cycle | terminal separation | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | uncontained |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 926 | disabled | 829 | 11 | 168 | 0.790247 | 162 | 172 |
| 927 | 2 | 816 | 11 | 168 | 0.790247 | 160 | 170 |
| 927 | 4 | 798 | 11 | 168 | 0.790247 | 159 | 169 |
| 927 | 35 | 719 | 11 | 167 | 0.784286 | 148 | 158 |
| 927 | 50 | 709 | 11 | 166 | 0.780974 | 147 | 157 |
| 927 | 100 | 687 | 11 | 165 | 0.777785 | 146 | 156 |
| 927 | 200 | 659 | 11 | 165 | 0.775116 | 141 | 151 |

Four bases is the lossless point. Thirty-five bases is selected as the
goal-permitted Pareto point: it removes 110 records (13.3%) and 14 absolute
chimeric/uncontained records from Cycle926, while losing one >=90% transcript
and 0.75% relative mean best-record coverage. At 50 bases another >=90%
transcript is lost for only ten additional records, so the sweep has already
passed its useful knee.

## Tool and cycle comparison

The historical `exact full 1-record` metric counts a truth transcript when it
is an exact substring of one output record; output overhangs are allowed.

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 927 | MinTx terminal-cluster default | 719 | 274 | 2.62 | 0.036667 | 0.556667 | 0.784286 | 148 | 0.205841 | 158 | 0.999314 | 0.859680 |
| 926 | MinTx cross-gene singleton default | 829 | 274 | 3.03 | 0.036667 | 0.560000 | 0.790247 | 162 | 0.195416 | 172 | 0.999314 | 0.859680 |
| 925 | MinTx tiered family default | 864 | 309 | 2.80 | 0.036667 | 0.560000 | 0.790462 | 163 | 0.188657 | 173 | 0.999314 | 0.859680 |
| 924 | MinTx three-coverer default | 1,228 | 309 | 3.97 | 0.036667 | 0.556667 | 0.805498 | 154 | 0.125407 | 164 | 0.999314 | 0.859680 |
| 923 | MinTx compaction disabled | 1,615 | 309 | 5.23 | 0.036667 | 0.560000 | 0.818279 | 188 | 0.116409 | 198 | 0.999314 | 0.859680 |
| 923 | Trinity reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

From Cycle923 to Cycle927, MinTx removes 896 records (55.5%) while preserving
exact full recall and losing one >=90% transcript. This is a substantial
reduction, but it is not Trinity parity: Cycle927 still emits 2.25 times as
many records. Gene groups are already close (274 versus 251), so the remaining
gap is approximately 445 excess records inside retained genes.

Absolute chimeric records decrease from 188 to 148 over those cycles, but the
chimeric rate rises because the denominator shrinks faster. Record compaction
must therefore be judged with both absolute count and rate.

## Gene and isoform calls

Truth-assisted calling exposes the selected point's isoform cost.

| scope | Cycle | output groups | truth gene recall | truth transcript recall | group purity | truth-gene split rate | transcript overcall rate | multi-isoform complete recall |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| six-panel | 926 | 274 | 1.000000 | 0.956667 | 1.000000 | 0.116667 | 0.759582 | 0.481481 |
| six-panel | 927 | 274 | 1.000000 | 0.953333 | 1.000000 | 0.116667 | 0.755245 | 0.444444 |
| human/mouse holdout | 926 | 43 | 0.850000 | 0.260000 | 0.976744 | 0.650000 | 0.634615 | 0.000000 |
| human/mouse holdout | 927 | 43 | 0.850000 | 0.260000 | 0.976744 | 0.650000 | 0.634615 | 0.000000 |

Cycle927 removes one called panel transcript and changes complete multi-isoform
genes from 13/27 to 12/27. The holdout call metrics are unchanged. The selected
default is consequently a deliberate small-recall-loss Pareto point, not a
lossless quality improvement.

## Per-dataset results

| Cycle | dataset | records | gene groups | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 927 | Arabidopsis seed1 | 128 | 36 | 6 | 30 | 0.796574 | 35 | 40 |
| 927 | Arabidopsis seed2 | 121 | 41 | 1 | 27 | 0.739009 | 35 | 36 |
| 927 | Arabidopsis seed3 | 122 | 37 | 3 | 26 | 0.734301 | 33 | 37 |
| 927 | yeast seed1 | 106 | 51 | 1 | 30 | 0.836241 | 11 | 11 |
| 927 | yeast seed2 | 115 | 55 | 0 | 26 | 0.770475 | 20 | 20 |
| 927 | yeast seed3 | 127 | 54 | 0 | 28 | 0.829115 | 14 | 14 |

## Holdout and resources

The independent GENCODE human/mouse seeds 2 and 3 contain 200 truth
transcripts in total.

| Cycle | variant | records | gene groups | exact full | >=90% full | mean coverage | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 926 | clustering disabled | 184 | 43 | 11 | 22 | 0.235163 | 76 | 0.413043 | 101 | 0.998485 | 0.808622 |
| 927 | 35-base clustering | 179 | 43 | 11 | 22 | 0.235163 | 76 | 0.424581 | 101 | 0.998485 | 0.808622 |

The holdout removes five records without changing full, coverage, gene, or
isoform metrics. Its chimeric count is unchanged and its rate rises with the
smaller denominator.

Ten interleaved Arabidopsis seed1 release runs isolate terminal clustering in
the same Cycle927 binary. Both modes include the Cycle925 family budgets and
Cycle926 cross-gene singleton pass.

| Cycle | terminal clustering | records | median seconds | median peak RSS bytes | output SHA-256 |
| ---: | --- | ---: | ---: | ---: | --- |
| 927 | 35 bases | 128 | 0.300 | 24,920,064 | `06fc7151655787db55aa5dfdc139f0e4de5e33c28dcb3e9bca7add296918b9b3` |
| 927 | disabled | 142 | 0.310 | 24,801,280 | `01e3abc0e8d2072f727f07cc063854280c7b8da322b6a8019f4b24598c9cc73e` |

Runtime is unchanged within timer resolution and RSS differs by only 0.12 MB.
Each mode produced one stable hash across all ten runs.

## Verification and next step

- all 377 Rust tests pass;
- release output matches the independent prototype in record order, headers,
  and sequences on all six panel datasets and all four holdouts;
- the rebuilt release binary reproduces the measured Arabidopsis seed1 hash;
- `cargo fmt --check` and `git diff --check` pass.

Promote 35-base terminal clustering as the Cycle927 default under the active
Pareto goal. Further tightening this rule is unlikely to reach Trinity without
material isoform loss: the sweep loses additional >=90% transcripts at 50 and
100 bases while removing relatively few more records. The next cycle should
estimate supported isoform count per gene from ordered junction, terminal,
proper-mate, and abundance evidence, then retain one representative per
supported evidence pattern. That changes the problem from progressively more
aggressive substring deletion to explicit isoform model selection.
