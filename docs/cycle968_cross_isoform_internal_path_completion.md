# Cycle968 cross-isoform internal path completion

## Objective

Recover full transcripts already present in the component-spanning graph but
rejected by the final selector. The implementation must remain truth-free,
reuse existing candidates, preserve the conservative profile, and avoid a new
read scan or graph search.

## Residual diagnosis

Cycle 967 exhausted exact-overlap unions among final records. Cycle 968 instead
retained every generated component-spanning path from the 18-case panel and
compared it with the final output. The graph generated 4,734 candidates. Of
these, 79 contained a complete truth and 19 contained a truth not already full
in one final record. The remaining bottleneck was therefore final selection,
not graph reachability.

The safest repeated conversion had this truth-free shape:

1. a four-record path containing two terminal read unitigs, one native source,
   and one bridge;
2. the source belongs to the candidate gene and no foreign source is present;
3. the path contains exactly one final record from a different isoform of the
   same two-record gene family;
4. it adds 1-25 bases beyond that sibling and has at least 0.985 canonical
   25-mer Jaccard similarity;
5. raw proper-mate support is at least 40; and
6. raw and fractional support are both maximal among paths with the same
   source and terminal-unitig frame.

The frame-dominance gate rejects an Arabidopsis bridge alternative with nearly
identical surface features but weaker support than another bridge in the same
frame. A first implementation without the two-record-family bound also fired
twice on fresh Arabidopsis. Both records were non-chimeric, but neither added a
new recovery and one was uncontained. Restricting the rescue to a source plus
one sibling removed both holdout activations while retaining the two genuine
conversions.

## Implementation

The new final stage runs after phased terminal completion and the Cycle 967
same-provenance union. It builds a small support maximum per existing path
frame, checks only structurally eligible candidates, and appends at most one
completion per gene. Existing isoforms are preserved.

The output header records the candidate index, incumbent sibling, oriented
native source, path members, proper-mate support, added bases, and exact k-mer
intersection/union. Nine fixed-gate and outcome columns extend the stitch
summary from 412 to 421 fields. No user-facing option is added: the stage is
part of the option-free recall-first profile and remains outside the separate
precise profile.

## Cycle 968 generalization panel

Each partition contains six cases and 300 truths. Resource columns are the
controlled common A1+Y1 measurement and therefore apply only to the all-18
row.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | common seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 968 | core seeds 1-3 | 0.140000 | 0.170000 | 0.753333 | 0.730000 | 0.795892 | 0.798790 | 525 | 294 | 36 | 0.068571 | 47 | 0.999718 | 0.887784 | n/m | n/m |
| 968 | independent seeds 4-6 | 0.130000 | 0.156667 | 0.730000 | 0.706667 | 0.797832 | 0.799596 | 569 | 298 | 42 | 0.073814 | 50 | 0.999599 | 0.891008 | n/m | n/m |
| 968 | unseen seeds 7-9 | 0.116667 | 0.153333 | 0.743333 | 0.723333 | 0.804834 | 0.821155 | 575 | 299 | 49 | 0.085217 | 62 | 0.999159 | 0.898400 | n/m | n/m |
| 968 | **all 18** | **0.128889** | **0.160000** | **0.742222** | **0.720000** | **0.799520** | **0.806514** | 1,669 | 891 | 127 | **0.076093** | 159 | **0.999492** | 0.892397 | **5.350** | **67.20** |

The two accepted records convert `AT4G03450.2` to one-record full recovery in
independent Arabidopsis seed 6 and unseen Arabidopsis seed 9. Across 900
truths, full one-record recall gains two, full+contained and >=90% recall each
gain one, and mean best one-record coverage increases by 0.001112. Exact
recall, mean transcript coverage, chimeric count, and both global k-mer metrics
are unchanged. Records and uncontained contigs each increase by two because
the completed paths retain small isoform-supported terminal overhangs.

## Current tool comparison

This table uses the common Arabidopsis seed-1 and yeast seed-1 reads. Cycle 968
MinTx default is the current option-free, recall-first profile, formerly called
risky. MinTx precise is the separate conservative
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off. The
new gate does not fire on the common pair, so sequence metrics are unchanged;
Cycle 968 speed and RAM are newly measured with the final binary.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 968 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.750000** | **0.750000** | **0.783202** | **0.800611** | 189 | 100 | 10 | **0.052910** | 16 | **0.999835** | 0.887093 | **5.35** | **67.2** |
| 968 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | 0.042017 | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 968 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 968 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 968 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so this is a
file-level parser grouping rather than a biological gene-call count.

MinTx default still ties Trinity on exact and strict-full recall on the common
pair. It leads all three external assemblers on full+contained recall, >=90%
one-record recall, both coverage means, k-mer precision, chimeric rate, and
uncontained count. It is 1.51x faster and uses 42% less peak RAM than
rnaSPAdes. Broad k-mer recall remains the main quality deficit.

## Generalization, determinism, and resources

The final gate is a byte-identical no-op on human seeds 1-3, mouse seeds 1-3,
fresh Arabidopsis and yeast, and common precise Arabidopsis and yeast. This
includes different species, a fresh simulation condition, and the separate
conservative profile.

The changed `ind-A6` and `unseen-A9` FASTA and 421-column stitch summaries each
had one unique SHA-256 across one warm-up and eight measured reruns.

Controlled fixed-binary A/B used eight interleaved measurements per common
organism. Median common A1+Y1 wall time and peak RSS were 5.630 seconds and
68.28 MB for Cycle 967 versus 5.350 seconds and 67.20 MB for Cycle 968. The
difference is improvement-directed but treated as measurement noise; the
bounded stage is therefore classified as resource-neutral. Every A1/Y1 FASTA
was byte-identical across both binaries and all repetitions.

## Verification

- all 18 final FASTA files match the strict truth-free counterfactual sequence
  sets, with changes only in `ind-A6` and `unseen-A9`;
- the ten species, condition, and profile holdouts are byte-identical no-ops;
- the final stitch summary has 421 fields in both header and data rows;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed;
- full Rust tests: 441/441 passed;
- selected evaluator, gene/isoform, profile, aggregation, leaderboard,
  rendering, failure-summary, and overhang-materializer tests: 50/50 passed;
- strict production clippy reports the same 82 pre-existing errors and no
  Cycle 968 implementation line.

Artifacts:

- `work/cycle944-generalization/cycle968-candidates/`
- `work/cycle944-generalization/cycle968-gate-sweep.tsv`
- `work/cycle944-generalization/cycle968-rust-final-tight/`
- `work/cycle944-generalization/cycle968-holdout-final/`
- `work/cycle944-generalization/cycle968-determinism/`
- `work/cycle944-generalization/cycle968-resource-ab/`

## Decision and next boundary

Promote the cross-isoform internal path completion in the recall-first default.
It is a bounded Pareto tradeoff: two new strict-full recoveries and better
single-record coverage for two extra records and two evaluator-uncontained
outputs, with no chimeric, k-mer, mean-transcript-coverage, speed, RAM, precise,
or broader-holdout regression.

The current candidate graph still contains 17 other new-full oracle paths, but
they require much wider extensions, foreign-source paths, or multi-isoform
families. The next cycle should not relax this gate. It should instead improve
read-supported internal path discrimination for those wider candidates, with
explicit competition and chimera controls.
