# Cycle 982: exact singleton terminal carriers

## Objective

Cycle 982 asks whether the high-confidence terminal unions added in Cycle 981
can be extended farther toward transcript boundaries using their exact raw-read
carriers. The pass is deliberately limited to newly added assigned-unitig
terminal unions; ordinary output records and all other recovery families keep
their existing read-overhang validation.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Diagnosis

The normal final read-overhang gate requires every introduced junction k-mer
to have count at least two in the solid read-k-mer table. No Cycle 981 union
could pass it. Reducing the threshold to one was also a no-op because the table
itself retains only solid k-mers.

Direct exact-carrier probing found distal prefix sequence for three of the four
Cycle 981 unions: 46 bases in independent Y4, 18 bases in independent Y6, and
52 bases in unseen Y8. These are not approximate graph walks. Each extension
comes from a raw read that exactly overlaps the existing union, while the union
scope, overlap uniqueness, and 300-base cumulative extension cap remain in
force.

## Implementation

The assigned-unitig terminal-union pass now returns the names of records it
adds. Only those names are passed to the existing exact final read-overhang
engine. In this narrow scope, introduced k-mers do not need a second lookup in
the solid-k-mer table (`read_overhang_min_kmer_count=0`), because the exact raw
read is the primary sequence witness. All other scopes keep the count-two
gate.

The pass is iterative, name-scoped, and marker-scoped. Extended records receive
`component_spanning_final_assigned_unitig_terminal_union_read_overhang=1`.
Six summary fields report eligible records, the effective k-mer threshold,
extended records, scan passes, and prefix/suffix bases. A focused Rust test
locks acceptance of an exact singleton carrier and verifies that unrelated
records cannot enter this scope.

Across all 18 cases, four records are eligible, three extend over seven total
scan passes, and 116 prefix bases are added. No suffix extension is selected.
All three changed records remain truth-contained with truth k-mer precision
1.0 and zero uncontained truth-supported sequence.

## Current performance

All rows below are current Cycle 982 results. Each case contains 50 truth
transcripts. Rates and coverage means are macro-averaged, counts are summed,
and resources are reported only for the controlled common A1+Y1 workload.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 982 | common A1+Y1 | 0.140000 | 0.190000 | **0.790000** | **0.770000** | **0.814562** | **0.831442** | 196 | 101 | 10 | 0.051020 | 16 | **0.999848** | 0.925174 | **6.23** | **75.18** |
| 982 | core seeds 1-3 | 0.140000 | 0.183333 | 0.786667 | 0.756667 | 0.812470 | 0.823814 | 545 | 296 | 35 | 0.064220 | 49 | 0.999732 | 0.915803 | n/m | n/m |
| 982 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.756667 | 0.740000 | 0.804689 | 0.814943 | 587 | 299 | 42 | 0.071550 | 54 | 0.999514 | 0.903061 | n/m | n/m |
| 982 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.763333 | 0.743333 | 0.809469 | 0.835732 | 588 | 301 | 49 | 0.083333 | 66 | 0.999164 | 0.912498 | n/m | n/m |
| 982 | **all 18** | **0.128889** | **0.174444** | **0.768889** | **0.746667** | **0.808876** | **0.824830** | 1,720 | 896 | 126 | **0.073256** | 169 | **0.999470** | **0.910454** | n/m | n/m |

Independent YBR225W moves from 0.89863 to 0.91565 single-record coverage and
becomes the one new full+contained and 90%-covered transcript. Independent
YDR387C moves from 0.97542 to 0.98621, and unseen YOL072W moves from 0.91813 to
0.95614. Exact and strict full 1-record recall remain unchanged. Records, gene
groups, chimeric records, chimeric rate, and uncontained records are unchanged.

## Current tool comparison

This same-input common Arabidopsis seed-1 plus yeast seed-1 table combines the
current Cycle 982 MinTx runs with the established external-tool runs.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 982 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.790000** | **0.770000** | **0.814562** | **0.831442** | 196 | 101 | 10 | 0.051020 | 16 | 0.999848 | 0.925174 | **6.23** | **75.18** |
| 982 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.56** | **56.60** |
| 982 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 982 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 982 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its gene
group count is parser-derived rather than a biological gene-call count.

MinTx default leads the external assemblers on full+contained recall, 90%
single-record recall, both coverage means, k-mer precision, chimeric rate,
uncontained count, speed, and RAM. It remains 1.29x faster and uses about 35%
less peak RAM than rnaSPAdes in this measurement. MinTx is still not
across-the-board SOTA: exact and strict-full recall only tie Trinity, and k-mer
recall remains below all three external tools.

## Holdouts and resources

All ten broader holdouts are byte-identical to Cycle 981. Common and core are
also unchanged, so the gain is restricted to independent and unseen yeast
cases. Precise A1/Y1 are byte-identical to Cycle 981.

Eight controlled common-panel replicates give a median paired wall time of
6.230 seconds and maximum peak RSS of 75.18 MB. Precise gives 2.555 seconds and
56.60 MB. Every repeated FASTA has one SHA-256 per case and matches the
corresponding current panel output. Since the new pass has no eligible common
record, the modest resource movement from the previous run is treated as
measurement variation rather than an algorithmic speed or RAM claim.

## Verification

- the final release output matches the evaluated Cycle 982 output by ordered
  sequence list in all 18 panel cases;
- all three changed records are truth-contained, have truth k-mer precision
  1.0, and add no uncontained truth-supported sequence;
- all ten holdouts are byte-identical to Cycle 981;
- full Rust tests: 461/461 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed;
- repository-wide `cargo clippy --all-targets -- -D warnings` remains blocked
  by pre-existing warnings; none point to a Cycle 982 added line.

Artifacts:

- `work/cycle944-generalization/cycle982-final/`
- `work/cycle944-generalization/cycle982-unvalidated-rust/`
- `work/cycle944-generalization/cycle982-rust-aggregate.tsv`
- `work/cycle944-generalization/cycle982-holdout/`
- `work/cycle944-generalization/cycle982-default-resource/`
- `work/cycle944-generalization/cycle982-precise-resource/`

## Decision and next boundary

Promote the exact singleton-carrier pass. It converts one independent partial
transcript into the full+contained and 90% classes, improves two additional
independent/unseen terminals, and leaves every measured artifact count and all
ten holdouts unchanged.

Strict-full recall still does not move. The best improved record remains 17
bases from its truth boundary, and a second exact-carrier scan finds no further
extension. The next cycle should test mate-phased distal carriers only for
these exhausted, truth-free high-confidence unions, with promotion requiring a
strict-full gain and no chimeric, uncontained, or k-mer-precision regression on
independent, unseen, and holdout panels.
