# Cycle 958: unphased long-terminal family representatives

## Goal

Recover terminal sequence beyond the existing 128-base dominant graph-walk
limit without multiplying unphased isoform combinations. `MinTx default` is
the recall-first `degraded-recall-full-chase-noisy` product profile. It is
separate from conservative `MinTx precise` (`degraded-recall`). Swiss-Prot
guidance is off throughout.

## Diagnosis

Cycle 957 left 20 near-full terminal misses across the six core cases. A
dominant solid-k-mer walk up to 300 bases found four additional records in
Arabidopsis seeds 2 and 3. Promoting all four raised full+contained recall by
0.003333 and >=90% single-record recall by 0.010000, but also added one
chimeric and one uncontained record in seed 3. That operating point was
rejected.

The useful and harmful candidates had indistinguishable local evidence. Every
extension k-mer had read count at least two, median extension support was
8--9, and each terminal had 14 coarse source-to-extension read-pair links.
The two source isoforms in each case differ by an internal 83-base segment.
Their isoform-specific segment is farther from the completed terminal than one
fragment, so direct isoform-specific-to-extension paired support was zero in
both the positive and negative cases. Requiring that evidence would therefore
remove the real gains as well as the artifact.

The safe counterfactual treats a long tail as unphased. For candidates with
129--300 added bases, it requires at least two final native incumbents from the
same MinTx gene, on the same side, with exactly the same added sequence. It
then extends only the shortest incumbent, which minimizes unsupported sequence
commitment. Existing 32--128-base completion is unchanged.

## Implementation

The final-incumbent dominant-terminal stage now:

- walks the existing count >=2 graph with the unchanged 4:1 branch margin;
- keeps the established 32--128-base behavior;
- groups 129--300-base candidates by gene, side, and exact extension sequence;
- rejects singleton long candidates;
- emits one deterministic shortest-source representative per long family; and
- marks it with `dominant_terminal_unphased_family_representative=1` and the
  family size in the FASTA header.

The stitch summary reports long candidates, eligible family groups, filtered
long candidates, and emitted long-family records. A focused Rust test covers
both singleton rejection and deterministic shortest-representative selection.

## Core result

The six-case Arabidopsis/yeast, three-seed aggregate is below. Rates and means
are macro-averaged across six equal 50-transcript truth sets; counts are
summed. Chimeric rate is the aggregate count divided by aggregate records.

| Cycle | profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 958 | **MinTx default (recall-first; formerly risky)** | 0.140000 | 0.170000 | **0.736667** | **0.710000** | **0.792491** | **0.793117** | 525 | 294 | 36 | 0.068571 | 47 | 0.999714 | **0.879942** |

Relative to Cycle 957, full+contained rises by 0.003333, >=90% single-record
recall by 0.006667, mean transcript coverage by 0.000448, mean best
single-record coverage by 0.000834, and k-mer recall by 0.000019. Exact and
strict-full recall are unchanged. Records rise by two, while gene groups,
chimeric count, and uncontained count are unchanged; aggregate chimeric rate
falls from 0.068834 to 0.068571.

Arabidopsis seed 2 gains one >=90% transcript. Seed 3 gains one
full+contained and one >=90% transcript. Each receives one truth-contained
long-family record. The unsafe second seed-3 isoform is not emitted. The other
four core cases have no sequence change.

## Generalization checks

Human seed 1, mouse seed 1, independent fresh-RNA Arabidopsis, and independent
fresh-RNA yeast are sequence-multiset identical to Cycle 957 and emit no long
family record. Additional human and mouse seeds 2--3 each have zero long
candidate, providing four further no-op checks outside the calibration species
and seeds. Common-panel Arabidopsis and yeast `MinTx precise` reruns are also
sequence-multiset identical because the dominant-terminal stage remains off in
that profile.

The release Rust output sequence multiset exactly matches the accepted Python
counterfactual in all six core cases.

## Current tool comparison

This is the fixed common Arabidopsis seed 1 plus yeast seed 1 panel. Cycle 958
MinTx default is a fresh release-binary rerun. External-tool results and the
precise profile are retained from their unchanged fixed artifacts. Resource
values are the sum of three-run mean times and the larger three-run mean peak
RSS. RNA-Bloom gene groups are parser-derived and are not directly comparable
with native gene IDs.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 958 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.730000** | **0.730000** | **0.778211** | **0.793551** | 189 | 100 | 10 | 0.052910 | 16 | 0.999833 | 0.878977 | **4.93** | **68.4** |
| 958 | MinTx precise | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 958 | rnaSPAdes | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 958 | Trinity | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 958 | RNA-Bloom | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1391.6 |

The common seed-1 panel is unchanged because its one long family completion is
already represented by an existing record. MinTx default still ties Trinity
for exact and strict-full recall and leads in full+contained, >=90% recall,
both coverage means, artifact rate, speed, and RAM among the recall-oriented
rows. Broad sequence recovery remains the main deficit: k-mer recall is
0.878977 versus 0.942979--0.959734 for the external assemblers.

The three fresh default runs per common dataset are deterministic. Mean times
are 2.64 seconds for Arabidopsis and 2.29 seconds for yeast; their sum is 4.93
seconds. The larger mean peak RSS is 68.4 MB. The small RSS increase from the
Cycle 957 measurement is retained rather than hidden, although the candidate
family itself contains at most two records in these cases.

## Verification

- `cargo fmt --check`
- `cargo check --all-targets`
- full Rust tests: 423/423 passed
- selected evaluator/profile/aggregation/leaderboard/failure-summary Python
  tests: 32/32 passed
- `git diff --check`
- release Rust sequence multiset matches the accepted counterfactual in all
  six core cases
- human seed 1, mouse seed 1, fresh Arabidopsis, fresh yeast, and both precise
  reruns are sequence-multiset identical to Cycle 957
- human/mouse seeds 2--3 have zero long candidate
- three resource runs per common dataset have one deterministic FASTA hash

Artifacts:

- `work/cycle944-generalization/cycle958-failure-surface/`
- `work/cycle944-generalization/cycle958-dominant300-probe/`
- `work/cycle944-generalization/cycle958-shortest-unphased-terminal-probe/`
- `work/cycle944-generalization/cycle958-final-native/`
- `work/cycle944-generalization/cycle958-native-holdout/`
- `work/cycle944-generalization/cycle958-expanded-holdout/`
- `work/cycle944-generalization/cycle958-default-perf/`

## Decision and next boundary

Promote the long unphased-family representative. It preserves one of the two
seed-2 >=90% gains and the seed-3 full+contained gain from the unsafe 300-base
probe while removing that probe's extra chimeric and uncontained record.

Long-range isoform-to-terminal phase cannot be inferred from the current
fragment span in these cases. The next useful boundary is therefore not a
looser graph walk. It is recovery of terminal sequence that is either directly
fragment-phased to a source-specific marker or can replace, rather than append
to, an already explained partial without increasing the unphased combination
count.
