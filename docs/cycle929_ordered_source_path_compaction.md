# Cycle929: ordered source-path compaction

Cycle928 emitted 707 records from 274 gene-like groups. The gene count was
already close to Trinity's 251, so Cycle929 targets redundant final candidates
inside a gene without rerunning gene grouping or discarding distinct ordered
native paths.

## Diagnosis

Many surviving proper-mate candidates traverse the same ordered native source
records but differ in virtual bridge or read-unitig details. Collapsing every
such family to one candidate is unsafe: the representative that works on the
Arabidopsis panel is not always the representative that works on the human and
mouse holdout.

- A global shortest representative preserves all panel full metrics at 686
  records, but reduces holdout exact full from 11 to 9 and >=90% full from 22
  to 20.
- An evidence-first representative preserves the holdout at 161 records, but
  reduces panel >=90% full from 167 to 165 at 666 records.
- The failures are complementary. In Arabidopsis, a slightly better-supported
  long candidate can contain a shorter clean full provider. In human seed3,
  the globally shortest candidate has the same k-mer content but the wrong
  continuous order, while the evidence-selected candidate is full.

The successful truth-free distinction is terminal length. Candidates within a
small length band are interchangeable terminal variants, while an adjacent
gap of at least 75 bases identifies another terminal-length class that must
retain its own representative.

## Implementation

Cycle929 adds `proper_mate_source_path` metadata and a final ordered-source-path
pass. It:

1. records the ordered, oriented native source members of every proper-mate
   candidate while ignoring virtual bridge and read-unitig members;
2. runs after Cycle928 fragment-pattern selection and cross-gene singleton
   compaction, preventing a removed path from triggering another gene deletion;
3. treats every variant of one `original_candidate` as an atomic unit;
4. groups units only when both called gene and ordered native source path match;
5. splits each group at adjacent maximum-length gaps of at least 75 bases and
   keeps the shortest evidence-tiebroken unit in every length cluster; and
6. greedily retains another unit when it contributes at least 10 canonical
   25-mers absent from the retained units.

The defaults are:

```text
--component-spanning-final-source-path-representative-mode shortest-clusters
--component-spanning-final-source-path-min-novel-kmers 10
--component-spanning-final-source-path-length-cluster-separation-bases 75
```

Setting the novel-k-mer threshold to zero disables the pass. Marker-free output
returns before grouping. `evidence` and global `shortest` remain available for
Pareto experiments.

## Pareto sweep

The six-panel scope contains 300 Arabidopsis and yeast truth transcripts. The
holdout contains 200 GENCODE human and mouse transcripts.

| Cycle | variant | panel records | exact full | >=90% full | mean coverage | chimeric | uncontained | k-mer precision | k-mer recall | holdout records | holdout exact | holdout >=90% | holdout mean |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 928 | disabled baseline | 707 | 11 | 167 | 0.784164 | 143 | 153 | 0.999314 | 0.859680 | 171 | 11 | 22 | 0.235163 |
| 929 | shortest, novel 10, rejected | 686 | 11 | 167 | 0.784052 | 135 | 144 | 0.999314 | 0.859582 | 163 | 9 | 20 | 0.225163 |
| 929 | evidence, novel 1, aggressive | 666 | 11 | 165 | 0.780422 | 131 | 141 | 0.999314 | 0.859680 | 161 | 11 | 22 | 0.235163 |
| 929 | shortest clusters, novel 1 | 701 | 11 | 167 | 0.784164 | 139 | 149 | 0.999314 | 0.859680 | 167 | 11 | 22 | 0.235163 |
| 929 | **shortest clusters, novel 10, default** | **691** | **11** | **167** | **0.784052** | **138** | **148** | **0.999314** | **0.859582** | **165** | **11** | **22** | **0.235163** |

The novel-10 cluster point removes 16 panel and six holdout records without
losing an exact or >=90% full transcript. Panel mean coverage decreases by
0.000112 absolute, and k-mer recall decreases by 0.000098 on panel and 0.000086
on holdout. The novel-1 point preserves both metrics exactly but removes only
six panel and four holdout records. The selected point is the better small-loss
Pareto tradeoff.

The evidence/novel-1 point is a valid more aggressive opt-in: it removes 41
panel and ten holdout records and preserves exact full, but loses two of 300
panel transcripts at >=90% and 0.48% relative mean coverage. It is not promoted
because the loss is concentrated in Arabidopsis seed2.

## Tool and cycle comparison

`exact full 1-record` counts a truth transcript that is an exact substring of
one output record; output overhang is allowed.

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 929 | MinTx ordered source-path default | 691 | 274 | 2.52 | 0.036667 | 0.556667 | 0.784052 | 138 | 0.199711 | 148 | 0.999314 | 0.859582 |
| 929 | MinTx evidence/novel-1 aggressive | 666 | 274 | 2.43 | 0.036667 | 0.550000 | 0.780422 | 131 | 0.196697 | 141 | 0.999314 | 0.859680 |
| 928 | MinTx fragment-pattern default | 707 | 274 | 2.58 | 0.036667 | 0.556667 | 0.784164 | 143 | 0.202263 | 153 | 0.999314 | 0.859680 |
| 923 | MinTx compaction disabled | 1,615 | 309 | 5.23 | 0.036667 | 0.560000 | 0.818279 | 188 | 0.116409 | 198 | 0.999314 | 0.859680 |
| 924 | MinTx one-coverer aggressive | 453 | 309 | 1.47 | 0.036667 | 0.510000 | 0.731314 | 77 | 0.169978 | 86 | 0.999314 | 0.859680 |
| 923 | Trinity 2.15.2 reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

Cycle929 is 2.16 times Trinity's record count. From Cycle923 to Cycle929,
default compaction removes 924 records, or 57.2%, while preserving exact full
and losing one of 168 >=90% transcripts. The remaining gap is approximately
371 records inside retained genes, so Trinity parity remains incomplete.

## Per-dataset results

| Cycle | dataset | records | gene groups | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 929 | Arabidopsis seed1 | 119 | 36 | 6 | 30 | 0.796512 | 32 | 37 |
| 929 | Arabidopsis seed2 | 115 | 41 | 1 | 27 | 0.738277 | 32 | 33 |
| 929 | Arabidopsis seed3 | 118 | 37 | 3 | 26 | 0.734198 | 32 | 36 |
| 929 | yeast seed1 | 106 | 51 | 1 | 30 | 0.836241 | 11 | 11 |
| 929 | yeast seed2 | 111 | 55 | 0 | 26 | 0.770251 | 18 | 18 |
| 929 | yeast seed3 | 122 | 54 | 0 | 28 | 0.828831 | 13 | 13 |

The default pass processes 58 duplicate source-path groups on panel, retains
112 units, and filters 16 records. On holdout it processes 17 groups, retains
39 units, and filters six records.

## Holdout and gene/isoform calls

| Cycle | scope / variant | records | groups | exact full | >=90% full | mean coverage | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 928 | human/mouse baseline | 171 | 43 | 11 | 22 | 0.235163 | 75 | 0.438596 | 96 | 0.998485 | 0.808622 |
| 929 | human/mouse default | 165 | 43 | 11 | 22 | 0.235163 | 74 | 0.448485 | 90 | 0.998485 | 0.808536 |

Truth-assisted gene/isoform calls are preserved; only redundant transcript
overcall improves.

| scope | Cycle | output groups | truth gene recall | truth transcript recall | group purity | truth-gene split rate | transcript overcall rate | multi-isoform complete recall |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| six-panel | 928 | 274 | 1.000000 | 0.953333 | 1.000000 | 0.116667 | 0.744755 | 0.444444 |
| six-panel | 929 | 274 | 1.000000 | 0.953333 | 1.000000 | 0.116667 | 0.723776 | 0.444444 |
| human/mouse holdout | 928 | 43 | 0.850000 | 0.260000 | 0.976744 | 0.650000 | 0.634615 | 0.000000 |
| human/mouse holdout | 929 | 43 | 0.850000 | 0.260000 | 0.976744 | 0.650000 | 0.615385 | 0.000000 |

## Resources and verification

Ten interleaved fresh Arabidopsis seed1 runs compare the Cycle929 default with
the source-path pass disabled in the same release binary.

| Cycle | mode | records | median seconds | median peak RSS bytes | output SHA-256 |
| ---: | --- | ---: | ---: | ---: | --- |
| 929 | ordered source-path default | 119 | 4.660 | 76,113,920 | `8f4d8469e21556a0f374725d87462bf27f7e08211ae7fc94373dd9cf949c8e04` |
| 929 | same binary, pass disabled | 122 | 4.650 | 75,905,024 | `51f3d9346d2000ef134c28ef54c5b5b0e15243f1e5d63d35f074f42dd98f441c` |

The 0.010-second and 0.21 MB differences are negligible. All ten outputs in
each mode are deterministic. Additional verification:

- all 387 Rust tests pass, including ordered orientation, atomic candidate
  variants, length clusters, novel-k-mer rescue, marker-free no-op, and
  explicit disablement;
- all six panel and four holdout default FASTAs match the explicit selected
  configuration byte-for-byte;
- the final release CLI reports `shortest-clusters`, 10, and 75 as defaults;
- `cargo fmt --check`, `git diff --check`, fresh panel/holdout evaluation, and
  truth-assisted gene/isoform evaluation pass.

## Assessment and next step

Cycle929 is a safe but modest default improvement. It confirms that ordered
source identity plus terminal-length classes can remove additional overcalls,
but same-source-path variants account for only 22 records across all ten
validation datasets. Further local compaction cannot close the 371-record
panel gap to Trinity without a much larger recall tradeoff.

The next cycle should move before final variant expansion: estimate an
evidence-supported isoform count per gene and solve a joint ordered
junction/terminal path selection problem. The Cycle929 evidence/novel-1 mode is
also retained as an aggressive Pareto point for broader validation, but should
not replace the default without recovering the two Arabidopsis >=90% providers.
