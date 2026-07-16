# Cycle 1000: redundant low-count family-mosaic pruning

Cycle 1000 removes three low-count records whose local sequence is completely
represented by other members of the same multi-record gene family. All three
records are chimeric and uncontained. Exact, full, partial, coverage, and k-mer
metrics remain unchanged on all 18 panel cases.

## Recall-surface diagnosis

The residual common-panel k-mer gap is primarily a generation problem, not a
final selector problem. MinTx misses 5,633 truth 25-mers across Arabidopsis
seed 1 and yeast seed 1. The union of every current diagnostic candidate
contains only 376 of them, while Trinity contains 1,764 truth 25-mers absent
from MinTx. Of those Trinity gains, 1,269 occur in exactly one input read.

The gains are not confined to transcript tips: 964 are at least 100 k-mer
positions from a truth boundary, while 800 lie within 100 positions of a
boundary. This rules out another selector-only or terminal-only expansion as a
route to Trinity k-mer-recall parity.

A truth-free singleton-read rescue was also rejected. Requiring a read to have
at least ten exact 51-mer assignments to one output gene, one continuous novel
run longer than a single-error 25-mer footprint, and at least 25 incremental
k-mers still added 56 common records carrying 945 truth k-mers and 2,263
artifact k-mers. Mean k-mer precision fell below 0.98 and mean recall reached
only 0.955618, still below Trinity. Raw read fragments are therefore not a
viable shortcut to the missing singleton layer.

## Implemented rule

The final stitch stage now considers only genes containing a low-count
candidate and applies these gates:

1. the gene has at least four final records;
2. the candidate has `selection_source=low_count_candidate` provenance;
3. another same-gene record does not contain the candidate in either
   orientation;
4. every canonical assembly-k k-mer occurs in another same-gene record;
5. every canonical 51-mer occurs in another same-gene record; and
6. the gene has exactly one candidate passing all preceding gates.

The 25-mer and 51-mer requirements distinguish a locally redundant mosaic
from a path with a novel junction. Reverse containment is protected because a
short real isoform can be represented by a longer record in the opposite
orientation. The single-candidate gate prevents two mosaics from using each
other as circular deletion evidence.

The implementation builds maps only for low-count-bearing families. Summary
fields expose the family-size and long-marker thresholds, eligible records,
multi-candidate protected genes, and filtered records. Two regression tests
cover a removable mosaic, reverse-containment protection, and multi-candidate
protection.

## Current panel result

Rates and coverage values are macro-averaged over equal 50-transcript cases;
counts are summed. Chimeric rate is summed chimeric records divided by summed
records.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1000 | common A1 + Y1 | 0.140000 | 0.190000 | 0.830000 | 0.790000 | 0.822125 | 0.834429 | 207 | 107 | 7 | 0.033816 | 13 | 0.999850 | 0.946681 |
| 1000 | core seeds 1-3 | 0.143333 | 0.190000 | 0.823333 | 0.770000 | 0.827371 | 0.832472 | 590 | 331 | 28 | 0.047458 | 43 | 0.999744 | 0.946665 |
| 1000 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.803333 | 0.760000 | 0.826219 | 0.828886 | 635 | 333 | 36 | 0.056693 | 48 | 0.999540 | 0.948605 |
| 1000 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.816667 | 0.756667 | 0.827455 | 0.845254 | 642 | 333 | 42 | 0.065421 | 59 | 0.999190 | 0.948620 |
| 1000 | all 18 cases | 0.130000 | 0.176667 | 0.814444 | 0.762222 | 0.827015 | 0.835537 | 1,867 | 997 | 106 | 0.056776 | 150 | 0.999491 | 0.947963 |

The rule fires once in core Arabidopsis seed 1, core Arabidopsis seed 3, and
unseen Arabidopsis seed 9. The three production removals exactly match the
truth-free counterfactual. Every removed record is chimeric and uncontained;
all measured sequence-quality values are bit-for-bit unchanged.

## Current tool comparison

The comparison uses the same Arabidopsis seed-1 and yeast seed-1 reads.
External and precise rows are locked same-read artifacts. Cycle 1000 default
was freshly assembled and evaluated. MinTx resources use eight interleaved
post-warm-up fixed-binary replicates.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1000 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 207 | 107 | **7** | **0.033816** | **13** | **0.999850** | 0.946681 | **7.630** | **68.47** |
| 1000 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | 0.042017 | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 1000 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 1000 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 1000 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so this is a
file-level parser grouping rather than a biological gene-call count.

MinTx leads the external tools in full+contained recall, >=90% recall, both
coverage means, k-mer precision, speed, RAM, chimeric rate, and uncontained
count, and ties Trinity on exact and strict-full recall. It is not yet
across-the-board SOTA: Trinity retains higher k-mer recall, and all external
assemblers emit fewer records.

## Holdouts and resources

The final optimized binary is sequence-identical to Cycle 999 on every
holdout. No holdout reaches the new candidate gate.

| Cycle | holdout set | cases | candidates | filtered | changed FASTAs | metric regressions |
|---:|---|---:|---:|---:|---:|---:|
| 1000 | fresh Arabidopsis + yeast | 2 | 0 | 0 | 0 | 0 |
| 1000 | human seeds 1-3 | 3 | 0 | 0 | 0 | 0 |
| 1000 | mouse seeds 1-3 | 3 | 0 | 0 | 0 | 0 |
| 1000 | precise Arabidopsis + yeast | 2 | 0 | 0 | 0 | 0 |
| 1000 | all holdouts | 10 | 0 | 0 | 0 | 0 |

| Cycle | path | seconds median | seconds mean | peak RSS median MB | peak RSS mean MB |
|---:|---|---:|---:|---:|---:|
| 1000 | common A1 + Y1 | 7.630 | 7.660 | 68.79 | 68.47 |

The fixed Cycle 999 binary measured 7.500 seconds median, 7.459 seconds mean,
and 69.15 MB mean RSS in the same interleaved run. Runtime noise exceeds the
small difference; Cycle 1000 remains faster than rnaSPAdes and uses about 40%
less peak RAM.

## Verification

- final production sequence multisets match the accepted counterfactual in
  all 18 cases;
- the final fixed binary matches Cycle 999 on all ten holdouts;
- all 16 measured common outputs match production;
- full Rust tests: 482/482 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed; and
- `cargo fmt --check`, `cargo check --all-targets`, and `git diff --check`
  pass.

Artifacts:

- `work/cycle944-generalization/cycle1000-missing-kmer-surface.tsv`
- `work/cycle944-generalization/cycle1000-trinity-gain-geometry.tsv`
- `work/cycle944-generalization/cycle1000-gene-anchored-read-rescue.tsv`
- `work/cycle944-generalization/cycle1000-redundant-family-mosaic.tsv`
- `work/cycle944-generalization/cycle1000-redundant-family-mosaic-prune/`
- `work/cycle944-generalization/cycle1000-final-v2/`
- `work/cycle944-generalization/cycle1000-holdout-v2/`
- `work/cycle944-generalization/cycle1000-resource-ab-v3/`

## Decision and next boundary

Promote redundant low-count family-mosaic pruning. It is an exact Pareto
improvement on the measured panel: three fewer records, chimeras, and
uncontained outputs with no quality loss and no holdout change.

The remaining Trinity k-mer-recall gap requires a bounded singleton-aware path
generator with graph-based error correction. Direct singleton reads are far
too noisy, and existing candidates recover only a small fraction of the gap.
The next cycle should construct local min-count-one branches only between
unique solid anchors, collapse read-consistent overlaps into a consensus, and
reject short error-tip branches before those paths enter the normal proper-mate
selector.
