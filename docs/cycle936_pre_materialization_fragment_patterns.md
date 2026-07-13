# Cycle936: pre-materialization fragment-pattern compaction

Cycle935 reduced generated exact-overlap and read-thread paths after final
rescoring, but 424 of 616 panel records were still proper-mate paths. Cycle936
moves an exact redundancy test before those candidates become output records
or terminal variants. It removes 10 more panel records and three human/mouse
records without a per-transcript coverage loss and is the new default.

## Diagnosis

The Cycle935 panel contained 424 proper-mate, 116 generated overlap/read-thread,
75 native, and one pack record. The remaining Trinity gap was therefore no
longer concentrated in the generated paths addressed by Cycle935.

Proper-mate selection first ranks up to ten candidates per called gene. Many
of those candidates receive exactly the same set of paired-fragment
equivalence classes, so the reads cannot distinguish their fragment support.
The paths may still encode different sequence, however, and treating fragment
equivalence alone as isoform equivalence is unsafe.

Two initial candidates demonstrated that boundary on Arabidopsis seed1:

| Cycle | A1 candidate | records | exact full | >=90% full | mean best 1-record coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 936 | compact before top-10, one representative | 108 | 6 | 29 | 0.795951 | 28 | 33 |
| 936 | compact within top-10, no sequence rescue | 101 | 6 | 29 | 0.778094 | 27 | 32 |
| 935 | previous default | 104 | 6 | 30 | 0.796224 | 29 | 34 |

The first candidate changed which paths entered the top ten. The second kept
the ranking fixed but deleted sequence-distinct candidates that happened to
share fragment incidence. Both lost one >=90% provider and were rejected.

## Selected implementation

For each gene, Cycle936 now:

1. applies the existing support ranking and top-10 limit unchanged;
2. represents each candidate's exact paired-fragment class incidence as a
   collision-free bitset;
3. groups only candidates with identical bitsets;
4. keeps the highest-ranked representative in each group; and
5. rescues every remaining candidate unless one retained candidate contains
   its entire sequence continuously in either orientation.

Candidates without a fragment class receive unique identities and cannot be
merged. Continuous full-sequence containment is deliberately stronger than
k-mer-union coverage: every base and ordering represented by a removed partial
is present in one retained path. The bitsets are built only for candidates that
already passed the top-10 limit, avoiding all-candidate memory growth.

The new default is:

```text
--component-spanning-proper-mate-max-paths-per-fragment-pattern 1
```

Setting it to `0` reproduces Cycle935. Summary output records the configured
limit and pre-materialization filtered count, growing from 196 to 198
rectangular columns.

## Six-panel comparison

The panel contains 300 Arabidopsis and yeast truth transcripts over six seeds.
`exact full 1-record` permits output overhang but requires one continuous
record to contain the complete truth transcript.

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 936 | **MinTx fragment-pattern default** | **606** | **273** | **2.22** | **0.036667** | **0.556667** | **0.784127** | **108** | **0.178218** | **118** | **0.999314** | **0.859604** |
| 935 | MinTx generated-path default | 616 | 274 | 2.25 | 0.036667 | 0.556667 | 0.783998 | 108 | 0.175325 | 118 | 0.999314 | 0.859563 |
| 933 | MinTx aggressive protected-1 candidate | 576 | 273 | 2.11 | 0.036667 | 0.546667 | 0.774058 | 112 | 0.194444 | 122 | 0.999314 | 0.859455 |
| 923 | Trinity 2.15.2 reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

Cycle936 removes 10 records while preserving exact, >=90%, chimeric, and
uncontained counts. Mean best-record coverage and k-mer recall improve. Across
all 300 transcripts, six single-record coverages and two k-mer coverages
increase; none decrease. The higher chimeric rate is denominator-only because
the absolute chimeric count remains 108.

The gap to Trinity is now 286 records, while the gene-group gap is 22. Most of
the remaining difference is still multiple paths within retained genes.

## Per-dataset panel

| Cycle | dataset | records | gene groups | exact full | >=90% full | mean coverage | chimeric | uncontained | candidates filtered before materialization |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 936 | Arabidopsis seed1 | 104 | 36 | 6 | 30 | 0.796342 | 29 | 34 | 20 |
| 936 | Arabidopsis seed2 | 100 | 41 | 1 | 27 | 0.738672 | 26 | 27 | 16 |
| 936 | Arabidopsis seed3 | 98 | 37 | 3 | 26 | 0.734198 | 25 | 29 | 22 |
| 936 | yeast seed1 | 93 | 50 | 1 | 30 | 0.836241 | 6 | 6 | 18 |
| 936 | yeast seed2 | 102 | 55 | 0 | 26 | 0.770475 | 13 | 13 | 16 |
| 936 | yeast seed3 | 109 | 54 | 0 | 28 | 0.828831 | 9 | 9 | 21 |

The pre-materialization pass removes 113 top-10 candidates. Downstream
selection refills some genes with better noncontained paths, so the final net
reduction is 10 records rather than 113. This refill explains both the small
coverage gains and the one-record increases on Arabidopsis seed2 and yeast
seed2.

## Human and mouse validation

The diagnostic validation set contains 200 GENCODE human and mouse transcripts
over four seeds. The selected panel setting was applied without adjustment.

| Cycle | variant | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 936 | **fragment-pattern default** | **147** | **43** | **0.055000** | **0.110000** | **0.235163** | **59** | **0.401361** | **74** | **0.998481** | **0.806610** |
| 935 | generated-path default | 150 | 43 | 0.055000 | 0.110000 | 0.235155 | 59 | 0.393333 | 76 | 0.998481 | 0.806610 |

Human seed2 loses one record and one uncontained artifact; human seed3 loses
two records and one uncontained artifact. Both mouse record sets retain their
counts. All 200 transcript k-mer coverages are unchanged. One mouse seed3
single-record coverage improves from 0.713622 to 0.715170 and no transcript
coverage decreases. The higher chimeric rate again comes only from the smaller
denominator.

## Gene and isoform calls

| Cycle | scope | output groups | truth gene recall | truth transcript recall | group purity | truth-gene split rate | transcript overcall rate | multi-isoform complete recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 936 | six-panel default | 273 | 1.000000 | 0.953333 | 1.000000 | 0.112500 | 0.674825 | 0.444444 |
| 935 | six-panel default | 274 | 1.000000 | 0.953333 | 1.000000 | 0.116667 | 0.688811 | 0.444444 |
| 936 | human/mouse default | 43 | 0.850000 | 0.255000 | 0.976744 | 0.650000 | 0.588235 | 0.000000 |
| 935 | human/mouse default | 43 | 0.850000 | 0.255000 | 0.976744 | 0.650000 | 0.607843 | 0.000000 |

Panel truth-gene splitting and transcript overcall both improve. Human/mouse
grouping metrics remain fixed while transcript overcall improves.

## Direct all-tool context

Arabidopsis seed1 and yeast seed1 use the same truth and read sequences as the
locked Cycle768 comparison. Cycle936 MinTx was freshly evaluated; the external
assemblies are the sequence-verified locked runs.

| Cycle | tool | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 936 | **MinTx fragment-pattern default** | **197** | **86** | **2.29** | **0.070000** | **0.600000** | **0.816292** | **35** | **0.177665** | **40** | **0.999693** | **0.864488** |
| 768 | Trinity 2.15.2 | 111 | 88 | 1.26 | 0.040000 | 0.570000 | 0.655744 | 34 | 0.306306 | 37 | 0.997426 | 0.917397 |
| 768 | rnaSPAdes | 93 | 93 | 1.00 | 0.020000 | 0.530000 | 0.579178 | 29 | 0.311828 | 30 | 0.995749 | 0.933730 |
| 768 | RNA-Bloom | 97 | 6 | 16.17 | 0.030000 | 0.510000 | 0.662064 | 19 | 0.195876 | 21 | 0.997853 | 0.857934 |

MinTx leads this scope in exact, >=90%, mean coverage, chimeric rate, and k-mer
precision. It still emits 1.77 times Trinity's records. RNA-Bloom's six parser
groups are a naming-parser limitation rather than six biological gene calls.

## Resources and verification

Ten interleaved Arabidopsis seed1 runs compare Cycle935 behavior and the new
default in the same release binary.

| Cycle | mode | records | median seconds | median peak RSS bytes | deterministic SHA-256 |
| ---: | --- | ---: | ---: | ---: | --- |
| 936 | Cycle935 selection | 104 | 4.890 | 75,124,736 | `42c578d3c03c1e7240a6e7d34fdc4166b650eccf0156d002340387819550e80d` |
| 936 | **new fragment-pattern default** | **104** | **4.920** | **73,041,920** | `325b1a163ecf6386f4dbff163b47f6262c00fbedad03a9fc33e5b35f1cf8de6a` |

The selected pass costs 0.6% wall time and uses 2.8% less peak RSS on this
input. All ten outputs in each mode are byte-identical. An option-free default
run matches the selected candidate; setting the new option to zero matches
Cycle935 byte-for-byte.

Verification completed:

- all 400 Rust tests pass, including exact-pattern grouping, contained removal,
  and divergent-sequence rescue;
- all six gene-joint-selector Python tests pass;
- release Thin-LTO build succeeds;
- all ten panel/validation summaries have 198 rectangular columns;
- six panel and four human/mouse continuous, artifact, k-mer, and gene/isoform
  evaluations were freshly run;
- direct two-dataset MinTx all-tool metrics were freshly aggregated;
- ten interleaved resource runs per mode are deterministic; and
- `cargo fmt --check` and `git diff --check` pass.

## Remaining boundary

Cycle936 proves that exact paired-fragment equivalence plus continuous sequence
containment generalizes, but exact equivalence yields only a 10-record panel
reduction. It cannot close the remaining 286-record gap to Trinity by itself.

The next step should replace exact whole-path incidence with junction-aware
near-equivalence. Candidates that differ only by unsupported terminal
truncation can share one phased core while candidates with distinct supported
splice transitions remain separate. A sparse gene-local basis over ordered
source transitions, paired-fragment classes, and terminal evidence is the next
plausible route to a substantially larger reduction without repeating the
failed fragment-only collapse.
