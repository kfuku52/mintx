# Cycle 988: independent recovery of unassigned orphan unitigs

## Objective

Cycle 988 recovers read-unitig sequence that passed the existing conservative
orphan construction gates but was discarded only because mate evidence could
not assign it to an existing gene. Ambiguous assignment is avoided: an
unassigned sequence becomes a new `MinTx_cN_g1_i1` component instead of being
forced into a possibly incorrect gene family.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Calibration

The candidates already satisfy the Cycle 985 structural gates: they are
orphan read unitigs with at least 50 canonical k-mers not represented by the
current output. Across the 18-case Arabidopsis/yeast calibration panel, all 87
structural candidates are truth-contained and all 10,174 candidate-novel
truth k-mers are valid. This includes candidates that had no usable mate link,
an ambiguous link, or lost the one-leader-per-gene competition.

The candidate sequence itself does not depend on the truth audit. It is built
from count-two-or-higher read k-mers by the existing assembler path. Truth is
used only to decide whether the truth-free structural class is safe enough to
promote.

Unsupported terminal completion was also tested and rejected in this cycle.
Count-two terminal graphs could not extend the new Cycle 987 direct bridges.
A generic terminal-union sweep produced 314 candidates with 23 false joins;
even three independent corroborators left two false joins and recovered no new
strict-full transcript.

## Implementation

After existing mate-to-gene scoring, MinTx now:

1. appends the strongest support-two, margin-two orphan per assigned gene as
   before;
2. canonicalizes all already emitted sequences;
3. retains each remaining structurally eligible orphan exactly once;
4. allocates the next unused numeric `MinTx_cN` component; and
5. writes the orphan as `MinTx_cN_g1_i1` with an explicit unassigned marker.

The output marker is
`component_spanning_final_unassigned_orphan_unitig=1`. The header also records
the original orphan index and novel-k-mer count. Three summary fields report
added records, bases, and novel k-mers separately from mate-assigned orphans.

Independent components are intentionally excluded from the Cycle 986 sub-k
stitch and Cycle 987 direct-read bridge stages. Those stages require a
mate-assigned gene family, so Cycle 988 cannot turn an uncertain gene label
into an uncertain junction.

## Current performance

Each case contains 50 truth transcripts. Rates and coverage means are
macro-averaged; counts are summed. Resource values apply only to common A1+Y1.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 988 | common A1+Y1 | 0.140000 | 0.190000 | **0.820000** | **0.790000** | **0.820724** | **0.834429** | 207 | 104 | 10 | 0.048309 | 16 | **0.999849** | **0.941813** | **6.700** | **73.37** |
| 988 | core seeds 1-3 | 0.140000 | 0.183333 | 0.806667 | 0.766667 | 0.818027 | 0.825593 | 579 | 314 | 35 | 0.060449 | 49 | 0.999735 | 0.930099 | n/m | n/m |
| 988 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.773333 | 0.743333 | 0.809226 | 0.816586 | 615 | 308 | 42 | 0.068293 | 54 | 0.999518 | 0.910806 | n/m | n/m |
| 988 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.803333 | 0.753333 | 0.818603 | 0.840244 | 627 | 311 | 49 | 0.078150 | 66 | 0.999174 | 0.925526 | n/m | n/m |
| 988 | **all 18** | **0.128889** | **0.174444** | **0.794444** | **0.754444** | **0.815286** | **0.827474** | 1,821 | 933 | 126 | **0.069193** | 169 | **0.999476** | **0.922144** | n/m | n/m |

Cycle 988 adds 37 records across all 18 cases. All 37 are truth-contained;
chimeric and uncontained counts remain exactly unchanged. All-18 k-mer recall
increases by 0.004986, mean transcript coverage by 0.001710, and
full+contained recall by 0.007778. Exact, strict-full, and 90%-single-record
recall do not change. Records and gene groups both increase by 37 because each
uncertain assignment is represented honestly as an independent component.

## Current tool comparison

The comparison uses the same common Arabidopsis seed 1 plus yeast seed 1
inputs. External rows remain the locked fresh same-input runs. MinTx default is
freshly measured with the final Cycle 988 release binary; precise is
byte-identical to its conservative baseline.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 988 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.820000** | **0.790000** | **0.820724** | **0.834429** | 207 | 104 | 10 | 0.048309 | 16 | **0.999849** | 0.941813 | **6.700** | **73.37** |
| 988 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 988 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 988 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 988 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its group
count is parser-derived.

MinTx now trails RNA-Bloom k-mer recall by only 0.001166 and rnaSPAdes by
0.003230, while retaining its full+contained, 90%-single-record, coverage,
precision, chimeric-rate, uncontained, speed, and RAM leads. It is 1.20x faster
and uses 36% less peak RAM than rnaSPAdes in this measurement. It is still not
across-the-board SOTA: exact and strict full tie Trinity, while k-mer recall
remains below three external tools.

## Holdouts, resources, and verification

Across fresh Arabidopsis/yeast and human/mouse seeds 1-3, Cycle 988 adds 30
records. Every addition is truth-contained. Chimeric and uncontained counts do
not increase in any holdout; k-mer precision is unchanged or improves. K-mer
recall gains range from zero to 0.029422. Precise Arabidopsis and yeast remain
byte-identical no-ops.

Eight fixed-binary common A1+Y1 runs give a median paired wall time of 6.700
seconds, range 6.240 to 7.200 seconds, and maximum peak RSS of 73.37 MB. Every
A1 FASTA has one SHA-256 and every Y1 FASTA has one SHA-256 across all eight
runs. Resource FASTAs are byte-identical to the evaluated Cycle 988 outputs.

Verification completed:

- all 18 panel cases and all ten holdouts completed with Cycle 988 code;
- Rust outputs reproduce every prototype metric in all 18 cases;
- all 67 panel and holdout additions are truth-contained;
- full Rust tests: 468/468 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed; and
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed.

Repository-wide clippy remains blocked by 109 pre-existing `error:` lines
under `-D warnings`; none point to a Cycle 988 line or symbol.

Artifacts:

- `work/cycle944-generalization/cycle988-final/`
- `work/cycle944-generalization/cycle988-holdout/`
- `work/cycle944-generalization/cycle988-resource/`
- `work/cycle944-generalization/cycle988-aggregate.tsv`

## Decision and next boundary

Promote independent orphan-unitig recovery. It closes most of MinTx's k-mer
recall gap to RNA-Bloom without adding a measured chimera or uncontained
record, and it preserves the speed/RAM lead over rnaSPAdes.

The remaining strict-full deficit is not caused by these discarded fragments.
MinTx and Trinity already recover the same 19 strict-full transcripts on the
common panel, and several missing exact tips have zero read support. The next
productive boundary is to assign independent orphan components only when
later evidence is decisive, or to use them as nonjoining corroborators for
partial-family completion. Reference-free unsupported terminal guessing
remains rejected.
