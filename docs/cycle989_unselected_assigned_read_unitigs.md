# Cycle 989: independent recovery of unselected assigned read unitigs

## Objective

Cycle 989 recovers count-two read unitigs that overlap a source component but
were not represented by any selected final path. The sequence evidence is
stronger than for Cycle 988 orphan unitigs because these unitigs share k-mers
with the `min_count=4` source graph. The uncertainty is their final gene label,
so they are emitted as independent components.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Calibration

The component-spanning stage already builds a count-two read graph and assigns
each unitig with a source-graph overlap to a provisional component. Those
unitigs are used as virtual path nodes, but a unitig can still disappear when
none of its paths survives later selection and compaction.

Against the final Cycle 988 output, the 18-case panel contains 64 such unitigs
with at least 50 unrepresented canonical k-mers. The fresh, human, and mouse
holdouts contain another 56. All 120 sequences are truth-contained, and all
38,545 candidate-novel k-mers are truth k-mers.

A lower threshold for completely orphaned unitigs was also audited. Only three
additional candidates remained below 50 novel k-mers, none in the common
comparison cases. That small panel-only surface was rejected instead of using
it to tune a new threshold.

Gene assignment was audited separately. A unique current-gene k-mer owner was
available for 53 candidates, but two human holdout candidates belonged to a
different truth gene. Both were long terminal-shared unitigs. Sequence recovery
is therefore decoupled from gene assignment rather than relying on a rule that
fails outside Arabidopsis and yeast.

## Implementation

MinTx now retains the already constructed assigned read unitigs after virtual
path generation. After all existing final recovery, orphan, sub-k overlap, and
direct-read bridge stages, it:

1. builds the canonical k-mer union of the final records;
2. measures each retained assigned unitig against that fixed union;
3. requires at least 50 final-output-novel k-mers;
4. canonical-deduplicates eligible sequences;
5. allocates the next unused numeric `MinTx_cN` component; and
6. appends the unitig as `MinTx_cN_g1_i1`.

The output marker is
`component_spanning_final_unselected_assigned_read_unitig=1`. The header keeps
the provisional source record, source component, and final novel-k-mer count
for diagnostics. Six summary fields expose the threshold plus structural,
eligible, record, base, and novel-k-mer counts.

The append pass runs after every joining stage. Recovered unitigs cannot become
inputs to sub-k stitching or direct-read bridging in the same assembly, so this
cycle creates no new junction. On the common panel, 3 of 311 retained assigned
unitigs pass the final novelty gate. Across all 18 cases, 64 of 2,646 pass,
adding 37,444 bases and 24,006 per-candidate novel k-mers.

## Current performance

Each case contains 50 truth transcripts. Rates and coverage means are
macro-averaged; counts are summed. Resource values apply only to common A1+Y1.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 989 | common A1+Y1 | 0.140000 | 0.190000 | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 210 | 107 | 10 | 0.047619 | 16 | **0.999850** | **0.946662** | **7.265** | **74.72** |
| 989 | core seeds 1-3 | 0.140000 | 0.183333 | 0.820000 | 0.766667 | 0.828777 | 0.828571 | 596 | 331 | 35 | 0.058725 | 49 | 0.999743 | 0.946360 | n/m | n/m |
| 989 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.796667 | 0.743333 | 0.822519 | 0.823698 | 640 | 333 | 42 | 0.065625 | 54 | 0.999539 | 0.947295 | n/m | n/m |
| 989 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.813333 | 0.753333 | 0.827082 | 0.843901 | 649 | 333 | 49 | 0.075501 | 66 | 0.999189 | 0.948208 | n/m | n/m |
| 989 | **all 18** | **0.128889** | **0.174444** | **0.810000** | **0.754444** | **0.826126** | **0.832057** | 1,885 | 997 | 126 | **0.066844** | 169 | **0.999491** | **0.947288** | n/m | n/m |

All 64 panel additions are truth-contained. Chimeric and uncontained counts do
not change, and k-mer precision improves slightly. The added fragments raise
coverage and union-based full+contained recovery, but they do not yet increase
exact sequence, strict one-record full, or 90%-single-record recall. Records and
gene groups both increase by 64 because uncertain gene assignments are exposed
as independent components.

## Current tool comparison

The comparison uses the same common Arabidopsis seed 1 plus yeast seed 1
inputs. External rows remain the locked fresh same-input runs. MinTx default is
freshly measured with the final Cycle 989 release binary; precise is
byte-identical to its conservative baseline.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 989 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 210 | 107 | 10 | 0.047619 | 16 | **0.999850** | 0.946662 | **7.265** | **74.72** |
| 989 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 989 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 989 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 989 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its group
count is parser-derived.

MinTx now exceeds RNA-Bloom and rnaSPAdes in k-mer recall while preserving its
full+contained, 90%-single-record, coverage, precision, chimeric-rate,
uncontained, speed, and RAM leads. It remains 1.11x faster and uses 35% less
peak RAM than rnaSPAdes. It is still not across-the-board SOTA: Trinity retains
the top k-mer recall, exact and strict-full only tie Trinity, and MinTx emits
more records than every external tool.

## Holdouts, resources, and verification

Across fresh Arabidopsis/yeast and human/mouse seeds 1-3, Cycle 989 adds 56
records. Every addition is truth-contained. Chimeric and uncontained counts do
not increase in any holdout; k-mer precision is unchanged or improves. K-mer
recall gains range from 0.017867 to 0.111231. Full+contained gains 0.02 on fresh
Arabidopsis and 0.04, 0.10, and 0.06 on mouse seeds 1-3. Precise Arabidopsis and
yeast are byte-identical no-ops.

Eight fixed-binary common A1+Y1 runs give a median paired wall time of 7.265
seconds, range 6.730 to 7.830 seconds, and maximum peak RSS of 74.72 MB. Every
A1 FASTA has one SHA-256 and every Y1 FASTA has one SHA-256 across all eight
runs. Resource FASTAs are byte-identical to the evaluated Cycle 989 outputs.

Verification completed:

- all 18 panel cases and all ten holdouts completed with Cycle 989 code;
- Rust outputs reproduce every prototype metric in all 18 cases;
- all 120 panel and holdout additions are truth-contained;
- full Rust tests: 469/469 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed; and
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed.

Repository-wide clippy remains blocked by 109 pre-existing `error:` lines
under `-D warnings`; none point to a Cycle 989 line or symbol.

Artifacts:

- `work/cycle944-generalization/cycle989-final/`
- `work/cycle944-generalization/cycle989-holdout/`
- `work/cycle944-generalization/cycle989-resource/`
- `work/cycle944-generalization/cycle989-aggregate.tsv`
- `work/cycle944-generalization/cycle989-assigned-aggregate.tsv`

## Decision and next boundary

Promote final recovery of unselected assigned read unitigs. It removes the
k-mer recall deficit to RNA-Bloom and rnaSPAdes with no measured sequence-error
increase across four species, fresh/degraded conditions, and nine
Arabidopsis/yeast seeds.

The next boundary is no longer fragment discovery. It is safe placement and
continuity: use the newly retained independent fragments as corroborating
evidence for an existing partial family without assigning them from shared
k-mers alone. Strict-full improvement requires a physical overlap, read-spanning
connector, or independently phased terminal path; unsupported tip completion
remains rejected.
