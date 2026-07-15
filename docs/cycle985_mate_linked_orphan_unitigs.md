# Cycle 985: mate-linked orphan read-unitig recovery

## Objective

Cycle 985 targets truth k-mers that are supported by reads but absent from both
the current MinTx output and its component-spanning candidate pool. The main
failure mode is a low-count read unitig with no k-mer shared with the
`min_count=4` source graph. Lowering the global graph threshold was previously
rejected because it expands branches and artifacts across the whole assembly.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Diagnosis

The component-spanning read graph already uses count-two k-mers, but
`component_read_unitigs` previously discarded every unitig that had no source
component vote. On common Arabidopsis seed 1 and yeast seed 1, 13 such orphan
unitigs exist. Five have at least 50 k-mers absent from the final assembly and
can be assigned to one existing gene family by unambiguous paired-end links.

| Cycle | dataset | orphan read unitigs | structural candidates | linked candidates | selected records | selected novel k-mers |
|---:|---|---:|---:|---:|---:|---:|
| 985 | Arabidopsis seed 1 | 6 | 3 | 1 | 1 | 194 |
| 985 | yeast seed 1 | 7 | 5 | 4 | 4 | 541 |
| 985 | **common aggregate** | **13** | **8** | **5** | **5** | **735** |

The five common additions are short internal transcript fragments. They do not
overlap the retained high-count path, so emitting them as family isoforms can
improve union-based full+contained recovery but cannot yet improve strict
single-record full recovery. This distinction is retained in every table.

## Implementation

MinTx now preserves low-count component read unitigs that receive no source
component vote and considers them after the existing final path passes. An
orphan is emitted under an existing gene family only when all of these
truth-free conditions hold:

- it contributes at least 50 canonical k-mers absent from the final records;
- marker k-mers are unique to one orphan candidate and one final gene family;
- each supporting read contains at least eight markers owned by that target;
- at least two read pairs link the orphan and gene on opposite mates;
- best-gene support exceeds second-best support by at least two pairs; and
- only the deterministic novelty, support, length, and index leader is kept per
  gene.

The output marker is
`component_spanning_final_mate_linked_orphan_unitig=1`. Ten new stitch-summary
fields expose the four thresholds and structural, linked, gene, record, base,
and novel-k-mer counts. `component_spanning_orphan_read_unitigs` reports the
upstream orphan surface.

The added read pass is streaming and does not retain reads. Its canonical
k-mer lookup uses simultaneous rolling forward and reverse codes, reducing the
marker scan from `O(reads * windows * k)` to `O(reads * windows)`. A direct
window-equivalence test covers lowercase, `U`, and invalid-base resets.

Across all 18 cases, 117 orphan unitigs yield 87 structural candidates, 51
linked candidates, 50 eligible genes, and 50 emitted records. All 50 additions
are truth-contained. All 5,439 added novel k-mers are truth-derived, giving
truth k-mer precision 1.0 for every added record. The additions span 6,815
bases and activate in all 18 cases.

## Current performance

Each case contains 50 truth transcripts. Rates and coverage means are
macro-averaged; counts are summed. Resource values apply only to common A1+Y1.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 985 | common A1+Y1 | 0.140000 | 0.190000 | **0.820000** | **0.770000** | **0.818935** | **0.832423** | 202 | 101 | 10 | 0.049505 | 16 | 0.999848 | **0.935057** | **7.040** | **70.60** |
| 985 | core seeds 1-3 | 0.140000 | 0.183333 | 0.803333 | 0.756667 | 0.815532 | 0.824667 | 558 | 296 | 35 | 0.062724 | 49 | 0.999733 | 0.921577 | n/m | n/m |
| 985 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.766667 | 0.740000 | 0.808068 | 0.815785 | 601 | 299 | 42 | 0.069884 | 54 | 0.999517 | 0.907763 | n/m | n/m |
| 985 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.790000 | 0.746667 | 0.817083 | 0.839422 | 613 | 301 | 49 | 0.079935 | 66 | 0.999170 | 0.921742 | n/m | n/m |
| 985 | **all 18** | **0.128889** | **0.174444** | **0.786667** | **0.747778** | **0.813561** | **0.826625** | 1,772 | 896 | 126 | **0.071106** | 169 | **0.999474** | **0.917027** | n/m | n/m |

Relative to the pre-cycle baseline, all-18 full+contained recovery gains 15 of
900 truths, mean transcript coverage gains 0.003534, mean best-record coverage
gains 0.000604, and k-mer recall gains 0.005718. Exact, strict full, and >=90%
single-record recovery are unchanged. Records increase by 50 while gene groups,
chimeric records, and uncontained records remain unchanged.

## Current tool comparison

The comparison uses the same common Arabidopsis seed 1 plus yeast seed 1
inputs. External rows remain the locked fresh same-input runs. MinTx default is
freshly measured with the optimized Cycle 985 binary; precise is byte-identical
to its conservative baseline.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 985 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.820000** | **0.770000** | **0.818935** | **0.832423** | 202 | 101 | 10 | 0.049505 | 16 | 0.999848 | 0.935057 | **7.040** | **70.60** |
| 985 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 985 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 985 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 985 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its group
count is parser-derived.

MinTx default extends its lead on full+contained recovery and retains the lead
on >=90% recovery, both coverage means, k-mer precision, chimeric rate,
uncontained count, speed, and RAM. It is 1.14x faster and uses 39% less peak RAM
than rnaSPAdes in this measurement. It is still not across-the-board SOTA:
exact and strict full only tie Trinity, and k-mer recall 0.935057 remains below
the external range 0.942979 through 0.959734.

## Holdouts, resources, and verification

Fresh Arabidopsis, fresh yeast, and both precise cases are byte-identical
no-ops. Human and mouse seeds 1-3 add 11 records; all 11 are truth-contained
with truth k-mer precision 1.0. Across those six holdouts, k-mer recall rises
from 0.799992 to 0.807189 and mean transcript coverage rises from 0.178444 to
0.180499. Exact, strict full, full+contained, >=90%, chimeric count, and
uncontained count are unchanged.

Eight fixed-binary common A1+Y1 runs give a median paired wall time of 7.040
seconds and maximum peak RSS of 70.60 MB. Every A1 output has one SHA-256 and
every Y1 output has one SHA-256 across the eight runs. The rolling optimization
is byte-identical to the initially evaluated Cycle 985 implementation in all
18 panel cases.

Verification completed:

- all 18 panel cases and all ten holdouts completed with the Cycle 985 code;
- all 61 added panel and human/mouse holdout records are truth-contained with
  truth k-mer precision 1.0;
- optimized release outputs are byte-identical to evaluated outputs in 18/18
  panel cases;
- full Rust tests: 465/465 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed; and
- repository-wide clippy remains blocked by 112 pre-existing `error:` lines;
  none mention a Cycle 985 symbol.

Artifacts:

- `work/cycle944-generalization/cycle985-final/`
- `work/cycle944-generalization/cycle985-holdout/`
- `work/cycle944-generalization/cycle985-resource-rolling/`
- `work/cycle944-generalization/cycle985-rolling-check/`

## Decision and next boundary

Promote mate-linked orphan read-unitig recovery. It generalizes across all 18
panel cases plus six human/mouse holdouts, materially improves union recall and
k-mer recall, and adds no measured chimera, uncontained record, false novel
k-mer, or gene group. The 14.7% common runtime and 4.0% peak-RSS increases over
the prior cycle are accepted because MinTx remains faster and lower-RAM than
rnaSPAdes while gaining 0.03 common full+contained recall.

Strict single-record full remains unchanged. The next boundary is to connect a
mate-linked orphan fragment physically to its retained gene path. That requires
a local count-one bridge search constrained by unique anchors on both sides,
ordered read or mate support, and a no-branch/tie guard; global graph-threshold
relaxation remains out of scope.
