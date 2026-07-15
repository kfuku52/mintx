# Cycle 981: high-novel assigned-unitig unions

## Objective

Cycle 981 asks whether the interval-recall gain from Cycle 980 can be converted
into single-record recovery. The newly gene-assigned unitig records usually
overlap an existing record over most of their length while carrying a novel
terminal segment. This cycle tests exact same-gene terminal unions without
relaxing bridge or approximate-overlap acceptance.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Replacement counterfactual

All 15 Cycle 980 records have an exact terminal-union proposal. Fourteen
families have a natural truth-contained union, but one Arabidopsis family has
several donors tied at a 1,061-base overlap and some tied unions are wrong.
Requiring a unique sequence at the maximum exact overlap safely retains 12
unions.

Replacing the short Cycle 980 record with those unions is not safe for isoform
coverage. It improves 90% single-record recall on independent and unseen seeds,
but reduces all-18 mean transcript coverage from 0.808803 to 0.808583 and
reduces common-panel mean best-record coverage. The long union can correspond
to one valid isoform while the short unitig still supplies an isoform-specific
alignment for another. Replacement was rejected.

## Selected gate

The additive gate retains the original record and appends only unions whose
Cycle 980 target contributes at least 50 novel canonical k-mers. It also
requires:

- the same uniquely inferred gene as the Cycle 980 target;
- an exact terminal overlap of at least three observed read lengths;
- overlap covering at least 80% of the target; and
- exactly one canonical union sequence among proposals tied for maximum
  overlap.

This truth-free rule selects four records: two independent yeast and two unseen
yeast cases. All four unions are truth-contained. It is a complete no-op on
the common and core panels and on all ten holdouts.

## Implementation

During final unassigned-unitig recovery, a high-novel gene leader now probes
existing records in its inferred gene in both orientations. Exact prefix and
suffix unions are ranked by overlap, canonical duplicates are collapsed, and
ambiguous maximum-overlap sequence families are rejected.

The original assigned-unitig record is retained. An eligible union receives
the next `MinTx_cN_gN_iN` identifier and marker
`component_spanning_final_assigned_unitig_terminal_union=1`. Seven summary
fields report structural, eligible, ambiguous, added-record, output-base, and
prefix/suffix extension counts. A focused test locks the exact overlap,
high-novel gate, additive identifier, sequence, marker, and counters.

Across all 18 cases, four structural candidates are all eligible and add four
records containing 7,364 output bases and 1,618 terminal extension bases.

## Current performance

All rows below are current Cycle 981 results. Each case contains 50 truth
transcripts. Rates and coverage means are macro-averaged, counts are summed,
and resources are reported only for the controlled common A1+Y1 workload.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 981 | common A1+Y1 | 0.140000 | 0.190000 | **0.790000** | **0.770000** | **0.814562** | **0.831442** | 196 | 101 | 10 | 0.051020 | 16 | **0.999848** | **0.925174** | **6.09** | **69.59** |
| 981 | core seeds 1-3 | 0.140000 | 0.183333 | 0.786667 | 0.756667 | 0.812470 | 0.823814 | 545 | 296 | 35 | 0.064220 | 49 | 0.999732 | 0.915803 | n/m | n/m |
| 981 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.753333 | 0.736667 | 0.804596 | 0.814851 | 587 | 299 | 42 | 0.071550 | 54 | 0.999514 | 0.902858 | n/m | n/m |
| 981 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.763333 | 0.743333 | 0.809342 | 0.835606 | 588 | 301 | 49 | 0.083333 | 66 | 0.999164 | 0.912333 | n/m | n/m |
| 981 | **all 18** | **0.128889** | **0.174444** | **0.767778** | **0.745556** | **0.808803** | **0.824757** | 1,720 | 896 | 126 | **0.073256** | 169 | **0.999470** | **0.910331** | n/m | n/m |

Relative to Cycle 980, two of 900 truth transcripts newly cross the 90%
single-record threshold. Independent YDR387C rises from 0.88369 to 0.97542
best-record coverage, and unseen YOL072W rises from 0.85453 to 0.91813. All-18
mean best-record coverage rises from 0.824444 to 0.824757. Exact, strict full,
full+contained, mean transcript coverage, and both k-mer metrics are unchanged.
Records rise by four; gene groups, chimeric records, and uncontained records
are unchanged.

## Current tool comparison

This same-input common Arabidopsis seed-1 plus yeast seed-1 table combines the
current Cycle 981 MinTx runs with the established external-tool runs.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 981 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.790000** | **0.770000** | **0.814562** | **0.831442** | 196 | 101 | 10 | 0.051020 | 16 | 0.999848 | 0.925174 | **6.09** | **69.59** |
| 981 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.55** | **57.41** |
| 981 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 981 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 981 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its gene
group count is parser-derived rather than a biological gene-call count.

MinTx default leads the external assemblers on full+contained recall, 90%
single-record recall, both coverage means, k-mer precision, chimeric rate,
uncontained count, speed, and RAM. It is 1.32x faster and uses about 40% less
peak RAM than rnaSPAdes. MinTx is still not across-the-board SOTA: exact and
strict-full recall only tie Trinity, and k-mer recall remains below all three
external tools.

## Holdouts and resources

All ten broader holdouts are byte-identical to Cycle 980. The mouse seed-2
unitig recovery introduced in Cycle 980 remains present, but it has no eligible
exact terminal union. Precise A1/Y1 are also byte-identical.

Eight controlled common-panel replicates give a median paired wall time of
6.090 seconds and maximum peak RSS of 69.59 MB. Precise gives 2.550 seconds and
57.41 MB. Every repeated FASTA has one SHA-256 per case and matches the
corresponding panel output.

## Verification

- the truth-free Rust output matches the selected Python counterfactual by
  sequence multiset in all 18 panel cases;
- all four added unions are truth-contained and introduce no novel k-mers
  beyond the already accepted Cycle 980 target sequence;
- all ten holdouts are byte-identical to Cycle 980;
- full Rust tests: 460/460 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed;
- repository-wide `cargo clippy --all-targets -- -D warnings` remains blocked
  by the same 109 pre-existing warnings; none point to a Cycle 981 added line.

Artifacts:

- `work/cycle944-generalization/cycle981-rust/`
- `work/cycle944-generalization/cycle981-rust-aggregate.tsv`
- `work/cycle944-generalization/cycle981-holdout/`
- `work/cycle944-generalization/cycle981-default-resource/`
- `work/cycle944-generalization/cycle981-precise-resource/`
- `work/cycle944-generalization/cycle981-assigned-unitig-union-counterfactual/`
- `work/cycle944-generalization/cycle981-high-novel-union-counterfactual/`

## Decision and next boundary

Promote the high-novel additive terminal-union pass. It converts two partial
recoveries into the 90% single-record class on independent and unseen seeds,
with no quality regression on core, common, or holdout panels and no increase
in measured artifact counts.

Strict-full recall still does not move. The two improved records end 35 and 106
bases from their truth boundaries. The next cycle should target only these
high-confidence union records with distal read-overhang or mate-phased terminal
completion, preserving the original records and requiring a strict-full gain
on independent or unseen data before promotion.
