# Cycle 961: fragment-phased overhangs after long prefix completion

## Goal

Convert more of the partial sequence recovered by Cycle 960 into near-full
single records without increasing records, chimeric calls, or uncontained
contigs. `MinTx default` is the option-free recall-first
`degraded-recall-full-chase-noisy` product profile, formerly called risky. It
is separate from conservative `MinTx precise` (`degraded-recall`). Swiss-Prot
guidance remains off.

## Diagnosis

Cycle 960's long 5-prime graph completion reaches a count >=2 dead end. A
second graph walk therefore cannot recover the residual terminal bases. The
eight core records still lacked 6 through 24 suffix bases and 31 through 820
prefix bases relative to their best truth. Independent Arabidopsis seeds 4
through 6 supplied three more targets.

A fixed 50-base terminal-anchor probe searched the original paired reads for
overhangs after the Cycle 960 replacement. It also required the mate to share
a source-record k-mer. The first broad probe showed:

- all six accepted 5-prime candidates were truth-contained;
- all four 3-prime candidates with support >=2 were truth-contained;
- one arbitrary support-1 3-prime choice was not truth-contained; and
- four low-margin 3-prime targets formed exact nested overhang families and
  were truth-contained.

The unsafe suffix had two incompatible support-1 choices. The safe low-margin
suffixes had shorter reads that were exact prefixes of the longest suffix.
This gives a truth-free boundary: a suffix needs two compatible reads, while a
prefix can use one mate-phased read. A second probe after materializing the
accepted overhangs found no further candidate passing the same gate, so the
production pass scans reads once.

## Promoted gate

The final gate is deliberately attached to the Cycle 960 mechanism:

- only records marked
  `component_spanning_final_incumbent_long_prefix_replacement=1` are eligible;
- paired-end input and an exact 50-base terminal anchor are required;
- at most 100 bases may be added on either side;
- the representative is ranked by its own read support, then length, mate
  support, and sequence;
- compatible nested overhangs contribute to the acceptance support;
- prefix support must be at least 1 and suffix support at least 2;
- the selected representative must have at least one mate sharing a source
  k-mer;
- compatible support must be at least twice incompatible support when a
  conflict exists; and
- replacement is in place and is rejected if another output already contains
  the completed sequence or its reverse complement.

Ranking the representative by raw support is important. In one core target,
`ATT` had two reads while nested `ATTT` had one. Ranking by family support and
then length selected the extra base; ranking by the representative's own
support correctly retains `ATT`.

## Implementation

The new post-long-prefix pass indexes the first and last 50 bases of eligible
records as packed `u128` keys. Each oriented read is scanned with a rolling
2-bit 50-mer. Prefix matching keeps the first anchor occurrence and suffix
matching keeps the last, reproducing the fixed-anchor probe while avoiding a
records-by-reads search. Prefix and suffix targets share one lookup map, and
the collector allocates match vectors only when a terminal anchor is seen.

The pass reuses the existing compatible-overhang evidence representation and
mate source-k-mer check. It appends phase and added-base metadata to the
existing record header and reports anchor, gate, eligible, candidate,
replacement, redundancy, and added-base counters in the stitch summary. It is
reached through the existing dominant-terminal flag, so `MinTx precise` does
not run it.

## Fixed-panel result

Rates and coverage values are macro-averaged over equally sized 50-transcript
cases. Counts are summed. The six-core runtime is the sum of six serial release
runs and RAM is the largest peak RSS. Independent/all-panel resource values
are not separately measured.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 960 | core seeds 1-3 | 0.140000 | 0.170000 | 0.750000 | 0.726667 | 0.795167 | 0.798045 | 525 | 294 | 36 | 0.068571 | 47 | 0.999718 | 0.886850 | 14.81 | 72.5 |
| 961 | **core seeds 1-3** | 0.140000 | 0.170000 | **0.753333** | **0.730000** | **0.795478** | **0.798381** | 525 | 294 | 36 | 0.068571 | 47 | **0.999718** | **0.887632** | **14.69** | **72.3** |
| 960 | independent seeds 4-6 | 0.123333 | 0.146667 | 0.730000 | 0.706667 | 0.797531 | 0.799262 | 567 | 298 | 42 | 0.074074 | 49 | 0.999599 | 0.890688 | n/a | n/a |
| 961 | **independent seeds 4-6** | 0.123333 | 0.146667 | 0.730000 | 0.706667 | **0.797536** | **0.799299** | 567 | 298 | 42 | 0.074074 | 49 | **0.999599** | **0.890704** | n/a | n/a |
| 960 | all seeds 1-6 | 0.131667 | 0.158333 | 0.740000 | 0.716667 | 0.796349 | 0.798653 | 1,092 | 592 | 78 | 0.071429 | 96 | 0.999658 | 0.888769 | n/a | n/a |
| 961 | **all seeds 1-6** | 0.131667 | 0.158333 | **0.741667** | **0.718333** | **0.796507** | **0.798840** | 1,092 | 592 | 78 | 0.071429 | 96 | **0.999659** | **0.889168** | n/a | n/a |

The core pass sees eight eligible records, accepts 11 sides on seven records,
and adds 236 prefix plus 31 suffix bases. Independent seeds accept three
suffixes on three records and add 30 bases. Across all 12 cases, 14 sides on
10 records are accepted. Every replacement remains truth-contained. Records,
gene groups, chimeric count/rate, and uncontained count are unchanged.

The all-seed transfer is small but positive: full+contained and >=90% recall
rise by 0.001667, mean transcript coverage by 0.000158, mean best one-record
coverage by 0.000187, and k-mer recall by 0.000399. Exact and strict full
recall do not move. This is a partial-to-near-full improvement, not yet a
strict-full conversion.

## Current tool comparison

This table combines common Arabidopsis seed 1 and yeast seed 1. Cycle 961
default quality is the current release output. Precise is sequence-identical
to its Cycle 960 fixed output. External quality and resource rows retain the
fixed same-read artifacts used by the current comparison. Default resources
are new three-run means per dataset: seconds are summed and the larger dataset
mean RSS is reported. RNA-Bloom gene groups remain parser-derived.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 961 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.750000** | **0.750000** | **0.782285** | **0.799709** | 189 | 100 | 10 | 0.052910 | 16 | 0.999835 | 0.886855 | **4.93** | 66.2 |
| 961 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | 2.85 | **52.6** |
| 961 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 961 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 961 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

MinTx default ties Trinity on exact and strict-full recall and leads the
external tools on full+contained recall, >=90% one-record recall, both coverage
means, and k-mer precision. It is 1.64x faster and 1.74x lower-RAM than
rnaSPAdes on the common resource panel, with 10 rather than 22-46 chimeric
records among the external comparisons. The unresolved axis remains broad
sequence recovery: default k-mer recall is 0.886855 versus 0.942979-0.959734
for the external assemblers.

## Generalization and verification

The release sequence multiset matches the accepted Python counterfactual in
all 12 degraded cases. The allocation-optimized collector is byte-identical to
the evaluated release output in all 12 cases.

Human seeds 1-3, mouse seeds 1-3, fresh-RNA Arabidopsis, fresh-RNA yeast, and
the common Arabidopsis/yeast precise runs each make zero replacement and are
sequence-multiset identical to Cycle 960. This gives six mammalian seed
holdouts, two condition holdouts, and two profile-isolation checks in addition
to positive transfer on independent Arabidopsis seeds 4-6.

- `cargo fmt --check`
- `cargo check --all-targets`
- full Rust tests: 429/429 passed
- selected evaluator, gene/isoform, profile, aggregation, leaderboard,
  rendering, failure-summary, and overhang-materializer Python tests: 50/50
  passed
- release build succeeded
- six serial core runs: 14.69 seconds, 72.29 MB maximum RSS
- three common-panel runs per dataset have one deterministic FASTA SHA-256
- `git diff --check`

Artifacts:

- `work/cycle944-generalization/cycle961-fragment-phased-overhang/`
- `work/cycle944-generalization/cycle961-phased-overhang-counterfactual/`
- `work/cycle944-generalization/cycle961-final-v2/`
- `work/cycle944-generalization/cycle961-final-opt/`
- `work/cycle944-generalization/cycle961-holdout/`
- `work/cycle944-generalization/cycle961-resource-opt/`
- `work/cycle944-generalization/cycle961-six-resource-opt/`

## Decision and next boundary

Promote the fragment-phased post-long-prefix pass. It is a positive-transfer
Pareto improvement: near-full recall and recovered sequence improve, records
and artifact counts stay fixed, precise and ten broader holdouts are isolated,
and final measured time/RAM do not regress.

Strict full recall is still unchanged. The next cycle should target the
remaining end offsets with fragment-linked multi-read chains or an insert-size
aware terminal model. It should not relax the rejected arbitrary support-1
suffix boundary: that failure already produced a non-truth-contained
extension.
