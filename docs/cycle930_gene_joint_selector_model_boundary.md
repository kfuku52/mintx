# Cycle930: gene-level joint selector model boundary

Cycle929 reduced the six-panel output to 691 records without changing exact or
>=90% single-record recovery. Cycle930 asks whether a truth-free, gene-level
minimum-cover selector can close the remaining 371-record gap to Trinity.

The short answer is no for set-cover style selection. It can reach Trinity's
record count and improve artifact counts, but it removes continuous isoforms
even when it preserves every canonical k-mer currently emitted by MinTx. The
Cycle929 production default is therefore unchanged.

## Diagnosis

Cycle929's 691 panel records contain 476 proper-mate variants, 73 source/unitig
records, 73 read-thread records, 66 exact-overlap records, and three other
records. Treating variants of one `original_candidate` atomically leaves 687
units, including 472 proper-mate units, across 274 called genes.

The number of proper-mate units per gene is:

| Cycle | proper units per gene | called genes |
| ---: | ---: | ---: |
| 930 | 0 | 46 |
| 930 | 1 | 110 |
| 930 | 2 | 70 |
| 930 | 3 | 17 |
| 930 | 4 | 6 |
| 930 | 5 | 10 |
| 930 | 6 | 10 |
| 930 | 7 | 3 |
| 930 | 8 | 2 |

Cycle928 protects up to six proper-mate units per gene. It consequently makes
no joint choice in most genes. Historical rank caps confirm the tradeoff:
three units give 631 records but lose nine >=90% transcripts; six units give
699 records and recover the current 167 >=90% transcripts. Simple dynamic
rules based on proper/non-proper counts do not improve this frontier.

Scalar support is also insufficient. Of the 71 records that are the sole
provider of a >=90% truth transcript, 63 are proper-mate records. Their unique,
fractional, and raw support distributions overlap the removable proper-mate
records, so another header-level threshold cannot distinguish them safely.

## Prototype implementation

`bench/proto_gene_joint_selector.py` implements a truth-free research probe:

1. parse final `MinTx_cN_gN_iN` records into called genes;
2. keep variants of one proper-mate `original_candidate` atomic;
3. enumerate the exact minimum-record subset inside each gene;
4. cover a configurable fraction of canonical k-mers, terminal source
   endpoints, or both; and
5. break equal-size ties with proper-mate unique, fractional, and raw support,
   then sequence length.

Terminal source paths use `proper_mate_source_path` when available and otherwise
fall back to `path_records` plus `path_orientations`. Paths are canonicalized
with their reverse complement. The endpoint feature is independent of terminal
side and orientation, making this probe an edge-cover approximation rather
than a Cartesian path enumerator.

This is deliberately a benchmark prototype, not a new production default.

## Panel Pareto comparison

The panel contains 300 Arabidopsis and yeast truth transcripts over six seeds.
`exact full 1-record` counts a transcript that is an exact substring of one
record; output overhang is allowed.

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 930 | k-mer cover 75% | 308 | 274 | 1.12 | 0.016667 | 0.430000 | 0.644621 | 27 | 0.087662 | 30 | 0.999492 | 0.850931 |
| 930 | k-mer cover 100% | 369 | 274 | 1.35 | 0.033333 | 0.476667 | 0.701255 | 48 | 0.130081 | 56 | 0.999314 | 0.859582 |
| 930 | source endpoints 100% | 368 | 274 | 1.34 | 0.020000 | 0.443333 | 0.675378 | 54 | 0.146739 | 58 | 0.999299 | 0.841121 |
| 930 | k-mers + endpoints 100% | 443 | 274 | 1.62 | 0.023333 | 0.473333 | 0.705504 | 65 | 0.146727 | 70 | 0.999314 | 0.859582 |
| 929 | **MinTx production default** | **691** | **274** | **2.52** | **0.036667** | **0.556667** | **0.784052** | **138** | **0.199711** | **148** | **0.999314** | **0.859582** |
| 928 | MinTx fragment-pattern default | 707 | 274 | 2.58 | 0.036667 | 0.556667 | 0.784164 | 143 | 0.202263 | 153 | 0.999314 | 0.859680 |
| 927 | MinTx terminal-cluster default | 719 | 274 | 2.62 | 0.036667 | 0.556667 | 0.784286 | 148 | 0.205841 | 158 | 0.999314 | 0.859680 |
| 926 | MinTx cross-gene singleton default | 829 | 274 | 3.03 | 0.036667 | 0.560000 | 0.790247 | 162 | 0.195416 | 172 | 0.999314 | 0.859680 |
| 925 | MinTx tiered-family default | 864 | 309 | 2.80 | 0.036667 | 0.560000 | 0.790462 | 163 | 0.188657 | 173 | 0.999314 | 0.859680 |
| 924 | MinTx three-coverer default | 1,228 | 309 | 3.97 | 0.036667 | 0.556667 | 0.805498 | 154 | 0.125407 | 164 | 0.999314 | 0.859680 |
| 923 | MinTx compaction disabled | 1,615 | 309 | 5.23 | 0.036667 | 0.560000 | 0.818279 | 188 | 0.116409 | 198 | 0.999314 | 0.859680 |
| 923 | Trinity 2.15.2 reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

Cycle930's 75% point emits fewer records than Trinity and has higher mean
best-record coverage plus far fewer chimeric records. It is not competitive:
exact recovery falls from 11 to 5 transcripts and >=90% recovery falls from
167 to 129.

More importantly, the 100% k-mer point preserves the complete assembly k-mer
union yet loses one exact transcript and 24 >=90% transcripts. The combined
endpoint feature also fails to recover them. Set content and terminal identity
therefore do not encode the ordered, phased path needed for continuous
single-record recovery.

## Independent holdout

The holdout contains 200 GENCODE human and mouse truth transcripts over four
seeds.

| Cycle | variant | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 929 | **MinTx production default** | **165** | **43** | **0.055000** | **0.110000** | **0.235163** | **74** | **0.448485** | **90** | **0.998485** | **0.808536** |
| 930 | k-mer cover 75% | 52 | 43 | 0.045000 | 0.055000 | 0.099313 | 17 | 0.326923 | 21 | 0.999224 | 0.762585 |
| 930 | k-mer cover 100% | 95 | 43 | 0.035000 | 0.085000 | 0.137422 | 44 | 0.463158 | 49 | 0.998485 | 0.808536 |
| 930 | source endpoints 100% | 80 | 43 | 0.055000 | 0.080000 | 0.195437 | 23 | 0.287500 | 34 | 0.999811 | 0.796225 |
| 930 | k-mers + endpoints 100% | 109 | 43 | 0.035000 | 0.085000 | 0.199745 | 44 | 0.403670 | 51 | 0.998485 | 0.808536 |

Endpoint cover happens to preserve all 11 holdout exact transcripts, but it
loses six of 22 >=90% transcripts and five panel exact transcripts. This
panel/holdout reversal is exactly the kind of representative overfitting that
prevents promotion.

## Gene and isoform calls

The selector always retains at least one record per current MinTx gene, so the
group count and truth gene recall are fixed. Transcript-level calls reveal the
cost hidden by that stable gene count.

| Cycle | scope / variant | output groups | truth gene recall | truth transcript recall | group purity | truth-gene split rate | transcript overcall rate | multi-isoform complete recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 929 | panel production default | 274 | 1.000000 | 0.953333 | 1.000000 | 0.116667 | 0.723776 | 0.444444 |
| 930 | panel k-mer 75% | 274 | 1.000000 | 0.816667 | 1.000000 | 0.116667 | 0.191837 | 0.000000 |
| 930 | panel k-mer 100% | 274 | 1.000000 | 0.880000 | 1.000000 | 0.116667 | 0.310606 | 0.111111 |
| 930 | panel endpoints 100% | 274 | 1.000000 | 0.876667 | 1.000000 | 0.116667 | 0.277567 | 0.037037 |
| 930 | panel combined 100% | 274 | 1.000000 | 0.900000 | 1.000000 | 0.116667 | 0.455556 | 0.111111 |
| 929 | holdout production default | 43 | 0.850000 | 0.260000 | 0.976744 | 0.650000 | 0.615385 | 0.000000 |
| 930 | holdout k-mer 75% | 43 | 0.850000 | 0.185000 | 0.976744 | 0.650000 | 0.243243 | 0.000000 |
| 930 | holdout k-mer 100% | 43 | 0.850000 | 0.245000 | 0.976744 | 0.650000 | 0.408163 | 0.000000 |
| 930 | holdout endpoints 100% | 43 | 0.850000 | 0.220000 | 1.000000 | 0.650000 | 0.454545 | 0.000000 |
| 930 | holdout combined 100% | 43 | 0.850000 | 0.250000 | 0.976744 | 0.650000 | 0.500000 | 0.000000 |

The lower overcall rates are not standalone improvements: panel transcript
recall falls by 5.3 to 13.7 percentage points and complete multi-isoform recall
falls from 0.444 to at most 0.111.

## Resources and verification

The selector was measured as a standalone sequential stage on Cycle929
Arabidopsis seed1 output. Ten interleaved runs were used for each setting.

| Cycle | prototype mode | output records | median seconds | median peak RSS bytes | deterministic SHA-256 |
| ---: | --- | ---: | ---: | ---: | --- |
| 930 | k-mer cover 75% | 40 | 0.245 | 24,520,704 | `78e583bb71686f4e12f86f933e07f2fcca6ac1031320c25272959cbf898b6448` |
| 930 | k-mer cover 100% | 58 | 0.295 | 26,554,368 | `859361f573a61e0027b3e83c9218e0a6207b8a8fec6542d6b4a9de6f8bbb35dc` |

All ten FASTAs per mode are byte-identical. The prototype adds little time or
peak memory relative to Cycle929's 4.660-second, 76,113,920-byte assembly, so
resource cost is not the blocker.

Verification completed:

- all six selector unit tests pass, including atomic proper-mate variants,
  fractional targets, evidence tie-breaking, endpoint edge cover, and source
  path orientation canonicalization;
- `py_compile` passes for the implementation and tests;
- all six panel and four holdout FASTAs were freshly evaluated for continuous
  recovery, record artifacts, k-mers, and gene/isoform calls; and
- each Cycle930 candidate was evaluated without truth features in selection.

No Rust production code changed in Cycle930, so the Rust suite was not rerun.

## Decision and next model

The recent plateau is real for local compaction. Cycle923 through Cycle927
removed 896 records; Cycles928 and 929 removed only another 28 while preserving
the selected recall point. Cycle930 shows that another 322 to 383 records can
be removed computationally, but not with acceptable continuous-isoform recall.

This does not establish that Trinity-level output size is impossible. It
establishes a narrower boundary: scalar caps, k-mer set cover, terminal
endpoint cover, and their combination lack ordered read-pair phasing. Cycle931
should move selection before final expansion and score whole candidate sets
with paired-read equivalence classes:

1. construct a candidate-by-equivalence-class incidence matrix per called gene;
2. estimate candidate abundance with an effective-length-corrected EM model;
3. remove a candidate only when leave-one-out class likelihood loss remains
   below a sparsity penalty such as BIC/MDL;
4. retain low-abundance candidates when they uniquely explain a paired class
   or an ordered junction;
5. penalize non-uniform internal support and unsupported cross-component
   transitions as anti-chimera terms; and
6. select the penalty on the six-panel frontier, then require the same direction
   on the four-species holdout before promotion.

That is a larger model change than the last few compaction cycles, but it is
the remaining route with a plausible chance of another substantial reduction
without deleting full isoforms.
