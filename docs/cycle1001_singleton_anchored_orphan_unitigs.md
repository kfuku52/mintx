# Cycle 1001: singleton-anchored orphan-unitig recovery

Cycle 1001 adds a bounded min-count-one read-unitig layer to recover sequence
that the normal min-count-two graph cannot generate. The accepted rule improves
full+contained and k-mer recall while preserving every Cycle 1000 output record.
It is a recall-first Pareto point, not an across-the-board SOTA result.

## Recall-layer diagnosis

Cycle 1000 showed that most of the remaining Trinity k-mer-recall advantage is
outside MinTx's existing candidate surface. Directly admitting singleton reads
was too noisy, so this cycle tested whether singleton sequence can first be
collapsed into anchored read unitigs.

Several broader variants were rejected. Globally lowering graph minimum count
to one reached 0.957859 common-panel k-mer recall but required 74.77 seconds and
803 MB and degraded assembly quality. Mixing sparse unitigs into normal path
generation also introduced artifacts and displaced existing records. Appending
component-assigned sparse candidates remained ambiguous because the component
vote did not prove a valid transcript path.

## Implemented rule

The normal min-count-two bridge and path graph is unchanged. An additional
read-unitig layer may contribute a final orphan only when:

1. the unitig contains at least one singleton assembly k-mer;
2. it also contains a contiguous solid anchor of at least
   `max(2 * k, min_unitig_len - k + 1)` k-mers;
3. it has no vote to an existing component;
4. it survives the existing final candidate checks; and
5. it has no strong ambiguous mate link to more than one final gene.

The default anchor threshold is 56 solid k-mers. Sparse orphans are stored
separately and appended after all existing pruning stages, so they cannot
replace or remove a previously selected record. Candidates voting to an
existing component are counted and rejected rather than interpreted as a safe
extension. Weak or absent mate evidence leaves an orphan unassigned; only a
strong ambiguous pair vote filters it.

New stitch statistics expose singleton-anchored orphan candidates,
component-assigned candidates rejected before output, and late ambiguous-pair
filters. Across all 18 panel cases, 121 singleton-anchored orphans survive the
graph gates, 192 component-assigned candidates are rejected, three candidates
are rejected by ambiguous strong pair evidence, and 24 records reach final
output.

## Current panel result

Rates and coverage values are macro-averaged over equal 50-transcript cases;
counts are summed. Chimeric rate is summed chimeric records divided by summed
records. Every Cycle 1001 sequence multiset is a strict superset of or equal to
its Cycle 1000 counterpart.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1001 | common A1 + Y1 | 0.140000 | 0.190000 | 0.840000 | 0.790000 | 0.823243 | 0.834429 | 210 | 109 | 7 | 0.033333 | 13 | 0.999852 | 0.950475 |
| 1001 | core seeds 1-3 | 0.143333 | 0.190000 | 0.826667 | 0.770000 | 0.828015 | 0.832472 | 596 | 334 | 28 | 0.046980 | 43 | 0.999744 | 0.948484 |
| 1001 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.806667 | 0.760000 | 0.826726 | 0.828886 | 642 | 336 | 39 | 0.060748 | 51 | 0.999293 | 0.950495 |
| 1001 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.820000 | 0.756667 | 0.828496 | 0.845254 | 653 | 337 | 43 | 0.065850 | 60 | 0.999109 | 0.951808 |
| 1001 | all 18 cases | 0.130000 | 0.176667 | 0.817778 | 0.762222 | 0.827746 | 0.835537 | 1,891 | 1,007 | 110 | 0.058170 | 154 | 0.999382 | 0.950262 |

Exact, strict-full, >=90%, and mean-best coverage are unchanged. Across all 18
cases, full+contained rises by 0.003334, mean transcript coverage by 0.000731,
and k-mer recall by 0.002299. The tradeoff is 24 additional records, including
four chimeric and four uncontained records, and a 0.000109 k-mer-precision loss.

## Current tool comparison

The comparison uses the same Arabidopsis seed-1 and yeast seed-1 reads.
Cycle 1001 MinTx default was freshly assembled and evaluated. External and
precise rows are locked same-read artifacts. MinTx default resources use eight
post-warm-up fixed-binary replicates.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1001 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.840000** | **0.790000** | **0.823243** | **0.834429** | 210 | 109 | **7** | **0.033333** | **13** | **0.999852** | 0.950475 | **7.840** | **75.43** |
| 1001 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | 0.042017 | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 1001 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 1001 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 1001 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so this is a
file-level parser grouping rather than a biological gene-call count.

MinTx now exceeds rnaSPAdes and RNA-Bloom in common-panel k-mer recall while
retaining the strongest full+contained, >=90%, coverage, precision, chimeric,
speed, and RAM results. It ties Trinity on exact and strict-full recall. It is
still not across-the-board SOTA: Trinity has higher k-mer recall, and every
external assembler emits fewer records.

## Holdouts and resources

The fresh Arabidopsis, fresh yeast, and both precise holdouts are
sequence-identical to their established baselines. Six records are added over
the six human and mouse holdouts; two are chimeric and uncontained. The
eight-case default holdout macro keeps exact, strict-full, full+contained,
>=90%, and mean-best coverage unchanged. Mean transcript coverage rises by
0.000155 and k-mer recall by 0.001754, while k-mer precision falls by 0.000147.

| Cycle | holdout set | cases | records | added records | added chimeric | added uncontained | k-mer precision | k-mer recall |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 1001 | fresh Arabidopsis + yeast | 2 | 245 | 0 | 0 | 0 | unchanged | unchanged |
| 1001 | human seeds 1-3 | 3 | 82 | 1 | 1 | 1 | bounded loss | improved |
| 1001 | mouse seeds 1-3 | 3 | 194 | 5 | 1 | 1 | bounded loss | improved |
| 1001 | precise Arabidopsis + yeast | 2 | 119 | 0 | 0 | 0 | unchanged | unchanged |
| 1001 | default human + mouse aggregate | 6 | 521 | 6 | 2 | 2 | 0.999337 | 0.913820 |

| Cycle | path | replicates | seconds median | seconds mean | peak RSS median MB | peak RSS mean MB |
|---:|---|---:|---:|---:|---:|---:|
| 1001 | common A1 + Y1 | 8 | 7.840 | 7.756 | 74.80 | 75.43 |

The directly interleaved fixed Cycle 1000 binary measured 7.25 seconds median
and 67.34 MB median RSS. The new sparse layer therefore has a real cost, but
Cycle 1001 remains slightly faster than rnaSPAdes and uses substantially less
memory.

## Verification

- all 18 final output multisets preserve every Cycle 1000 record;
- all 16 measured common outputs match the accepted production FASTAs;
- all ten holdout outputs are supersets of or equal to their baselines;
- full Rust tests: 483/483 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed; and
- `cargo fmt --check`, `cargo check --all-targets`, and `git diff --check`
  pass.

Artifacts:

- `work/cycle944-generalization/cycle1001-final-v4/`
- `work/cycle944-generalization/cycle1001-holdout-v1/`
- `work/cycle944-generalization/cycle1001-holdout-eval/`
- `work/cycle944-generalization/cycle1001-resource-ab-v1/`
- `work/cycle944-generalization/cycle1001-all18-added-audit.tsv`

## Decision and next boundary

Promote the bounded singleton-anchored orphan layer. It recovers sequence that
was absent from the prior candidate surface, generalizes to unseen and species
holdouts, and preserves MinTx's speed/RAM advantage over rnaSPAdes. The small
artifact and resource costs make it a recall-first Pareto choice rather than a
free improvement.

The next cycle should target the remaining assigned singleton candidates
without admitting them as standalone records. A safe route requires local
graph consensus between two unique solid anchors, read-pair consistency across
the proposed join, and replacement only when the stitched path subsumes an
existing partial. That is the most direct remaining route to Trinity k-mer
recall without further record inflation.
