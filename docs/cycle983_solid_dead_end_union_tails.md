# Cycle 983: solid dead-end union tails

## Objective

Cycle 983 continues terminal completion of the high-confidence assigned-unitig
unions introduced in Cycle 981 and extended from exact raw reads in Cycle 982.
It asks whether the remaining short tail can be recovered from the existing
solid read-k-mer graph without another FASTQ scan or a broad support-1 rule.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Diagnosis and rejected boundary

An exact internal 50-base terminal-anchor probe found suffix proposals for all
four Cycle 981 unions. Each proposing read had a mate sharing a record k-mer.
Two proposals, independent Y4 (+2 bases) and independent Y6 (+3 bases), had
only one observation and introduced only singleton junction k-mers. They were
not promoted. Earlier terminal experiments already showed that a support-1
suffix can be wrong, so the narrow union scope alone is not enough evidence.

The same probe also found a 49-base approximate prefix for independent Y4. It
was not truth-contained and its mate did not support the record. This negative
control confirms that mate phase separates one real unsafe proposal, but it
does not justify accepting singleton extension sequence.

The other two suffixes have an independent graph-consensus boundary. Unseen Y7
has a seven-base tail and unseen Y8 has a one-base tail whose every introduced
canonical k-mer has raw-read count at least two. In both cases the existing
four-to-one dominant path reaches a dead end with no opposite-side path.

## Implementation

After exact read-overhang completion, only records named by the current
assigned-unitig terminal-union pass are considered. The new pass reuses the
existing canonical dominant-terminal walker and requires:

- the assigned-unitig terminal-union name and marker;
- a one-sided path of 1 through `k-1` added bases;
- canonical read-k-mer count at least two at every step;
- four-to-one branch dominance whenever another solid neighbor exists;
- a dead end on both graph walks and an empty opposite-side path; and
- a nonredundant completed sequence in either orientation.

The record is replaced in place and keeps its `MinTx_cN_gN_iN` identifier. The
FASTA marker is
`component_spanning_final_assigned_unitig_terminal_union_solid_tail=1`.
Eight summary fields report the count and length bounds, eligible/candidate/
extended/redundant records, and prefix/suffix bases. The pass adds no read
index and performs at most `k-1` graph steps for each eligible union.

Across all 18 cases, four records are eligible, two become candidates, and two
are extended by eight total suffix bases. Both changed records remain
truth-contained with truth k-mer precision 1.0. No prefix is added.

## Current performance

All rows below are current Cycle 983 results. Each case contains 50 truth
transcripts. Rates and coverage means are macro-averaged, counts are summed,
and resources are reported only for the controlled common A1+Y1 workload.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 983 | common A1+Y1 | 0.140000 | 0.190000 | **0.790000** | **0.770000** | **0.814562** | **0.831442** | 196 | 101 | 10 | 0.051020 | 16 | **0.999848** | 0.925174 | **6.125** | **70.38** |
| 983 | core seeds 1-3 | 0.140000 | 0.183333 | 0.786667 | 0.756667 | 0.812470 | 0.823814 | 545 | 296 | 35 | 0.064220 | 49 | 0.999732 | 0.915803 | n/m | n/m |
| 983 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.756667 | 0.740000 | 0.804689 | 0.814943 | 587 | 299 | 42 | 0.071550 | 54 | 0.999514 | 0.903061 | n/m | n/m |
| 983 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.763333 | 0.743333 | 0.809481 | 0.835744 | 588 | 301 | 49 | 0.083333 | 66 | 0.999164 | 0.912523 | n/m | n/m |
| 983 | **all 18** | **0.128889** | **0.174444** | **0.768889** | **0.746667** | **0.808880** | **0.824834** | 1,720 | 896 | 126 | **0.073256** | 169 | **0.999470** | **0.910462** | n/m | n/m |

Unseen YLL032C rises from 0.82809 to 0.83091 single-record coverage and its
right terminal gap falls from nine to two bases. Unseen YOL072W rises from
0.95614 to 0.95687 and its right gap falls from six to five bases. Exact,
strict full, full+contained, and 90% recall are unchanged. Records, gene groups,
chimeric records/rate, and uncontained records are also unchanged.

## Current tool comparison

This same-input common Arabidopsis seed-1 plus yeast seed-1 table combines the
current Cycle 983 MinTx runs with the established external-tool runs.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 983 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.790000** | **0.770000** | **0.814562** | **0.831442** | 196 | 101 | 10 | 0.051020 | 16 | 0.999848 | 0.925174 | **6.125** | **70.38** |
| 983 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 983 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 983 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 983 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its gene
group count is parser-derived rather than a biological gene-call count.

MinTx default leads the external assemblers on full+contained recall, 90%
single-record recall, both coverage means, k-mer precision, chimeric rate,
uncontained count, speed, and RAM. It is 1.32x faster and uses about 39% less
peak RAM than rnaSPAdes in this measurement. MinTx is still not
across-the-board SOTA: exact and strict-full recall only tie Trinity, and k-mer
recall remains below all three external tools.

## Holdouts and resources

All ten broader holdouts are byte-identical to Cycle 982: fresh Arabidopsis,
fresh yeast, human seeds 1-3, mouse seeds 1-3, and both common precise runs.
Common, core, and independent are also byte-identical, so the positive change
is restricted to two previously unseen yeast cases.

Eight controlled common-panel replicates give a median paired wall time of
6.125 seconds and maximum peak RSS of 70.38 MB. Precise gives 2.605 seconds and
58.09 MB. Every repeated FASTA has one SHA-256 per case and matches the
corresponding current panel output.

## Verification

- all 18 panel cases completed with the final release binary;
- both changed records are truth-contained and have truth k-mer precision 1.0;
- all ten holdouts are byte-identical to Cycle 982;
- full Rust tests: 462/462 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed;
- repository-wide `cargo clippy --all-targets -- -D warnings` remains blocked
  by pre-existing warnings; none point to a Cycle 983 added line.

Artifacts:

- `work/cycle944-generalization/cycle983-final/`
- `work/cycle944-generalization/cycle983-holdout/`
- `work/cycle944-generalization/cycle983-default-resource/`
- `work/cycle944-generalization/cycle983-precise-resource/`

## Decision and next boundary

Promote the solid dead-end tail pass. It is a small positive-transfer Pareto
improvement on previously unseen seeds, changes no artifact count, is a no-op
on all ten holdouts, and adds no FASTQ pass. The two singleton-only proposals
remain rejected.

Strict-full recall still does not move, and this union family is now exhausted
under solid graph evidence. The next cycle should return to the common-panel
strict-full tie and k-mer-recall gap: localize external-only read-supported
k-mers to terminal versus branching failures, then target the largest
truth-free class rather than further relaxing these four unions.
