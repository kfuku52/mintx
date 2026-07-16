# Cycle 1002: clipped singleton-assigned terminal unions

Cycle 1002 converts a conservative subset of the singleton-anchored unitigs
introduced in Cycle 1001 into in-place terminal extensions of existing partial
records. An eight-base unsupported-tip clip removes the observed sequencing
error footprint. The accepted implementation improves coverage and k-mer
recall without changing record, gene-group, chimera, or uncontained counts on
the 18-case panel.

## Candidate diagnosis

Cycle 1001 rejected 192 singleton-anchored unitigs after they voted to an
existing component. Directly adding every uniquely terminal-overlapping
candidate recovered sequence, but it was inefficient: 49 records were added
across the 18 cases for a 0.000596 mean k-mer-recall gain. Forty-seven additions
were truth-contained, while two carried an eight-k-mer terminal error footprint
and became chimeric and uncontained.

Replacing the source partial with every untrimmed union preserved k-mer recall
but regressed unseen full+contained and >=90% recall because an erroneous union
can make a previously valid partial unusable to interval evaluation. Raw-read
support did not separate the candidates: all 49 had one exact extension read,
no competing extension, and simulated Q40 bases.

Clipping eight bases from the unsupported unitig tip removed both artifacts.
Candidates with eight or fewer added bases disappear, and the remaining 29
clipped unions are all truth-contained on the 18-case panel. Replacing their
source partials then preserves every count and recall guard while retaining the
incremental sequence.

## Implemented rule

The min-count-two graph and the Cycle 1001 orphan-unitig path are unchanged.
Singleton-anchored unitigs that vote to a component are retained in a separate
candidate collection and never enter normal virtual-path generation. A final
record is replaced only when:

1. the candidate and target have the same assembly component;
2. an exact terminal overlap spans the complete solid anchor, at least 80 bases
   with default settings;
3. the overlap covers at least 80% of the singleton unitig;
4. the raw extension is no longer than one observed read;
5. more than eight extension bases remain after clipping the free unitig tip;
6. all proposals for the target collapse to one canonical extended sequence;
7. the clipped extension adds at least one globally novel assembly k-mer; and
8. the resulting sequence is not already emitted.

Replacement preserves the original `MinTx_c*_g*_i*` identifier, gene,
component, and isoform number. Provenance records the candidate, side, overlap,
tip clip, effective added bases, and novel k-mers. Summary fields distinguish
structural proposals, tip-clipped candidates, ambiguous targets, eligible
targets, replacements, added bases, and added k-mers.

Across all 18 cases, 100 oriented structural proposals are observed, 36 are
removed by the tip clip, and 29 targets are replaced. The replacements add 281
bases and 276 assembly k-mers without increasing output size.

## Current panel result

Rates and coverage values are macro-averaged over equal 50-transcript cases;
counts are summed. Chimeric rate is summed chimeric records divided by summed
records.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1002 | common A1 + Y1 | 0.140000 | 0.190000 | 0.840000 | 0.790000 | 0.823273 | 0.834460 | 210 | 109 | 7 | 0.033333 | 13 | 0.999852 | 0.950522 |
| 1002 | core seeds 1-3 | 0.143333 | 0.190000 | 0.826667 | 0.770000 | 0.828335 | 0.832735 | 596 | 334 | 28 | 0.046980 | 43 | 0.999744 | 0.948904 |
| 1002 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.806667 | 0.760000 | 0.826776 | 0.828936 | 642 | 336 | 39 | 0.060748 | 51 | 0.999293 | 0.950590 |
| 1002 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.820000 | 0.756667 | 0.828770 | 0.845498 | 653 | 337 | 43 | 0.065850 | 60 | 0.999109 | 0.952166 |
| 1002 | all 18 cases | 0.130000 | 0.176667 | 0.817778 | 0.762222 | 0.827960 | 0.835723 | 1,891 | 1,007 | 110 | 0.058170 | 154 | 0.999382 | 0.950553 |

The final implementation is an exact count-preserving Pareto improvement over
its input assembly on this panel: exact, strict-full, full+contained, >=90%,
records, groups, chimeric records, and uncontained records are unchanged, while
both coverage means, k-mer precision, and k-mer recall improve.

## Current tool comparison

The comparison uses the same common Arabidopsis seed-1 and yeast seed-1 reads.
Cycle 1002 MinTx default is freshly assembled and evaluated. Precise and
external rows are locked same-read artifacts. MinTx resources use eight
post-warm-up fixed-binary replicates.

| Cycle | tool/profile | exact | full 1-record | full+contained | >=90% | mean coverage | mean best | records | groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1002 | **MinTx default** | **0.140000** | **0.190000** | **0.840000** | **0.790000** | **0.823273** | **0.834460** | 210 | 109 | **7** | **0.033333** | **13** | **0.999852** | 0.950522 | 8.200 | **75.63** |
| 1002 | MinTx precise | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | 0.042017 | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 1002 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 1002 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 1002 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 6* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

MinTx leads full+contained, >=90%, both coverage means, precision, chimeric
rate, uncontained count, and RAM, and ties Trinity on exact and strict-full
recall. It remains short of across-the-board SOTA because Trinity has higher
k-mer recall and external tools emit fewer records. In this resource round,
MinTx default is also 0.14 seconds behind the locked rnaSPAdes result. The
directly interleaved Cycle 1001 binary measured 8.19 seconds median, so the
Cycle 1002 path itself adds no material runtime.

## Longest representative per gene

Each tool was re-evaluated after retaining the longest sequence from every
native output gene group. MinTx uses `MinTx_c*_g*`, Trinity uses
`TRINITY_DN*_c*_g*`, and rnaSPAdes uses its `_g*` identifier. Ties are resolved
by record ID. RNA-Bloom does not expose biological gene IDs; its `rb_E*`
file-level parser groups are shown for completeness but are not comparable gene
calls.

| Cycle | tool/profile | native groups / retained records | exact | full 1-record | full+contained | >=90% | mean coverage | mean best | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1002 | **MinTx default, longest/gene** | 109 | **0.140000** | **0.170000** | **0.740000** | **0.720000** | **0.732543** | **0.748086** | **3** | **0.027523** | **6** | 0.999849 | 0.935759 |
| 1002 | MinTx precise, longest/gene | 96 | 0.090000 | 0.090000 | 0.470000 | 0.460000 | 0.709536 | 0.701612 | **1** | **0.010417** | **1** | **1.000000** | 0.806206 |
| 1002 | rnaSPAdes, longest/gene | 85 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 |
| 1002 | Trinity, longest/gene | 83 | **0.140000** | 0.160000 | 0.520000 | 0.520000 | 0.516432 | 0.535776 | 27 | 0.325301 | 29 | 0.994052 | **0.956891** |
| 1002 | RNA-Bloom parser groups* | 6 | 0.000000 | 0.000000 | 0.020000 | 0.020000 | 0.023142 | 0.023142 | 2 | 0.333333 | 2 | 0.996122 | 0.089500 |

rnaSPAdes emits one record per native `_g*` group here, so filtering does not
change its output. Trinity falls from 110 to 83 records. MinTx falls from 210
to 109 and still leads the comparable tools in strict-full, full+contained,
>=90%, coverage, and artifact metrics, while Trinity retains the k-mer-recall
lead. This shows that MinTx's recall advantage is not only a consequence of its
larger unfiltered record count, but gene-representative selection still loses
substantial MinTx isoform recall.

`*` RNA-Bloom's six `rb_E*` parser groups combine unrelated transcripts and
must not be interpreted as six reconstructed genes.

## Holdouts and resources

Only human seed 2 changes among ten holdouts: one record is extended in place,
k-mer recall rises by 0.000502, and k-mer precision rises slightly. Fresh
Arabidopsis, fresh yeast, the other five human/mouse seeds, and both precise
cases are sequence-identical no-ops.

| Cycle | profile | cases | replacements | exact | full 1-record | full+contained | >=90% | mean coverage | mean best | records | chimeric | uncontained | k-mer precision | k-mer recall |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1002 | default holdouts | 8 | 1 | 0.017500 | 0.035000 | 0.277500 | 0.222500 | 0.363733 | 0.341793 | 521 | 80 | 88 | 0.999337 | 0.913883 |
| 1002 | precise holdouts | 2 | 0 | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 5 | 5 | 1.000000 | 0.820913 |

| Cycle | path | replicates | seconds median | seconds mean | peak RSS median MB | peak RSS mean MB |
|---:|---|---:|---:|---:|---:|---:|
| 1002 | common A1 + Y1 | 8 | 8.200 | 8.317 | 75.95 | 75.63 |

All 16 measured Cycle 1002 outputs match the production sequence multisets.
The interleaved Cycle 1001 baseline measured 8.19 seconds median and 77.47 MB
mean RSS; the timing difference is noise-sized, while mean RSS is 1.83 MB
lower in this run.

## Verification

- final production sequences match the accepted clipped-replacement
  counterfactual in all 18 cases;
- all 29 panel replacements are truth-contained after clipping;
- all ten holdouts completed, with one clean replacement and nine no-ops;
- complete and longest-per-native-gene outputs were re-evaluated for all five
  tool profiles on common A1 + Y1;
- full Rust tests: 483/483 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed; and
- `cargo fmt --check`, `cargo check --all-targets`, and `git diff --check`
  pass.

Artifacts:

- `work/cycle944-generalization/cycle1002-final-v1/`
- `work/cycle944-generalization/cycle1002-holdout-v1/`
- `work/cycle944-generalization/cycle1002-resource-ab-v1/`
- `work/cycle944-generalization/cycle1002-longest-per-gene/`
- `work/cycle944-generalization/cycle1002-union-audit.tsv`
- `work/cycle944-generalization/cycle1002-read-consensus-audit.tsv`

## Decision and next boundary

Promote clipped singleton-assigned terminal-union replacement. It is a strict
count-preserving Pareto improvement on the 18-case panel and generalizes to a
human holdout without a measured regression. The untrimmed additive and direct
replacement variants are rejected.

The remaining candidate boundary is internal two-anchor singleton bridging,
not another terminal-tip relaxation. It should require two unique solid
anchors, read-pair-consistent order, local consensus, and in-place replacement.
Work stops after Cycle 1002 as requested.
