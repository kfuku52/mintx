# Cycle931: paired-class likelihood selection

## Objective and conclusion

Cycle930 showed that sequence-set and endpoint cover can reduce the six-panel
output below Trinity's record count, but only by losing many continuous
transcript providers. Cycle931 tests whether a gene-local abundance model over
paired-read equivalence classes can identify redundant final paths more safely.

The Rust implementation is retained as an opt-in `likelihood` selector. The
production default remains `greedy`: all six panel and four independent
holdout default FASTAs are byte-identical to Cycle929. The selected likelihood
point removes 31 of 691 panel records and ten chimeric records, but loses two
of 167 transcripts at >=90% single-record coverage. That is useful as an
aggressive Pareto point, but not enough to justify a default recall regression.

## Implementation

The final fragment-pattern selector now supports:

```text
--component-spanning-final-fragment-pattern-selection-mode likelihood
--component-spanning-final-fragment-pattern-likelihood-penalty-milli 200
```

The selector:

1. treats all variants from one `original_candidate` as an atomic unit;
2. builds candidate incidence over observed proper-mate equivalence classes;
3. estimates unit abundance by effective-length-corrected EM;
4. enumerates candidate subsets exactly for genes with at most 16 proper units;
5. requires every observed equivalence class to remain explained;
6. scores subsets with multinomial log likelihood and a BIC-style per-unit
   penalty; and
7. honors the existing longest-unit and terminal-length-cluster protections.

Genes above the exact-enumeration limit, genes without usable paired classes,
and non-proper output units keep the conservative existing behavior. The
default selection mode is explicitly `greedy`.

Four focused Rust tests cover ambiguous-unit pruning, uniquely explaining
low-count classes, atomic variants, and forced-unit protection.

## Six-panel Pareto comparison

The panel contains 300 Arabidopsis and yeast truth transcripts over six seeds.
`exact full 1-record` counts a truth transcript contained in one record;
output overhang is allowed.

| Cycle | tool / variant | records | gene groups | records/group | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 931 | likelihood, penalty 200, protected 3, gap 50 | 660 | 274 | 2.41 | 0.036667 | 0.550000 | 0.780099 | 128 | 0.193939 | 138 | 0.999314 | 0.859582 |
| 931 | **production default (`greedy`)** | **691** | **274** | **2.52** | **0.036667** | **0.556667** | **0.784052** | **138** | **0.199711** | **148** | **0.999314** | **0.859582** |
| 930 | k-mer cover 100% prototype | 369 | 274 | 1.35 | 0.033333 | 0.476667 | 0.701255 | 48 | 0.130081 | 56 | 0.999314 | 0.859582 |
| 929 | ordered source-path default | 691 | 274 | 2.52 | 0.036667 | 0.556667 | 0.784052 | 138 | 0.199711 | 148 | 0.999314 | 0.859582 |
| 928 | fragment-pattern default | 707 | 274 | 2.58 | 0.036667 | 0.556667 | 0.784164 | 143 | 0.202263 | 153 | 0.999314 | 0.859680 |
| 927 | terminal-cluster default | 719 | 274 | 2.62 | 0.036667 | 0.556667 | 0.784286 | 148 | 0.205841 | 158 | 0.999314 | 0.859680 |
| 926 | cross-gene singleton default | 829 | 274 | 3.03 | 0.036667 | 0.560000 | 0.790247 | 162 | 0.195416 | 172 | 0.999314 | 0.859680 |
| 925 | tiered-family default | 864 | 309 | 2.80 | 0.036667 | 0.560000 | 0.790462 | 163 | 0.188657 | 173 | 0.999314 | 0.859680 |
| 924 | three-coverer default | 1,228 | 309 | 3.97 | 0.036667 | 0.556667 | 0.805498 | 154 | 0.125407 | 164 | 0.999314 | 0.859680 |
| 923 | compaction disabled | 1,615 | 309 | 5.23 | 0.036667 | 0.560000 | 0.818279 | 188 | 0.116409 | 198 | 0.999314 | 0.859680 |
| 923 | Trinity 2.15.2 reference | 320 | 251 | 1.27 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

Cycle923 through Cycle929 removed 924 records, or 57.2%, while preserving all
11 exact providers and losing one of 168 >=90% providers. Returns then
diminished: Cycle927 through Cycle929 removed only 28 more records at the
selected recall point. Cycle931 likelihood removes another 31, but crosses
the next recall boundary.

The likelihood point has better absolute and relative chimeric counts than the
default. Its k-mer union is unchanged, showing that the two lost continuous
providers encode order or representative identity rather than novel sequence
content.

## Independent holdout

The holdout contains 200 GENCODE human and mouse truth transcripts over four
seeds.

| Cycle | variant | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 931 | production default | 165 | 43 | 0.055000 | 0.110000 | 0.235163 | 74 | 0.448485 | 90 | 0.998485 | 0.808536 |
| 931 | likelihood, penalty 200, protected 3, gap 50 | 160 | 43 | 0.055000 | 0.110000 | 0.235163 | 68 | 0.425000 | 83 | 0.998485 | 0.808374 |
| 931 | likelihood, penalty 100, protected 3, no gap | 150 | 43 | 0.055000 | 0.110000 | 0.235155 | 63 | 0.420000 | 75 | 0.998484 | 0.808159 |

The selected likelihood point preserves exact, >=90%, and mean coverage on
holdout while removing five records, six chimeric records, and seven
uncontained records. The more aggressive no-gap point gives a larger reduction
but has a small continuous-coverage and k-mer-recall loss.

## Gene and isoform calls

| Cycle | scope / variant | output groups | truth gene recall | truth transcript recall | group purity | truth-gene split rate | transcript overcall rate | multi-isoform complete recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 931 | panel production default | 274 | 1.000000 | 0.953333 | 1.000000 | 0.116667 | 0.723776 | 0.444444 |
| 931 | panel likelihood selected | 274 | 1.000000 | 0.950000 | 1.000000 | 0.116667 | 0.698246 | 0.407407 |
| 931 | holdout production default | 43 | 0.850000 | 0.260000 | 0.976744 | 0.650000 | 0.615385 | 0.000000 |
| 931 | holdout likelihood selected | 43 | 0.850000 | 0.260000 | 0.976744 | 0.650000 | 0.615385 | 0.000000 |

The panel likelihood point loses one called transcript, `AT5G62260.3`, and one
complete multi-isoform gene. The holdout gene/isoform calls are unchanged.

## External-tool context

The six-panel locked external reference currently contains Trinity only.
rnaSPAdes and RNA-Bloom have an older two-dataset Cycle768 rerun on a different
truth definition, so those values are shown as historical context and are not
mixed into the Cycle931 Pareto decision.

| Cycle | tool | datasets | mean records | full/contained recall | partial/full recall | mean transcript coverage | chimeric rate | mean uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 768 | MinTx noisy default | 2 | 79.5 | 0.560 | 0.820 | 0.674973 | 0.102730 | 8.0 | 0.998109 | 0.650 |
| 768 | Trinity 2.15.2 | 2 | 55.5 | 0.590 | 0.680 | 0.632374 | 0.308670 | 18.5 | 0.997426 | 0.840 |
| 768 | rnaSPAdes | 2 | 46.5 | 0.530 | 0.620 | 0.569883 | 0.314815 | 15.0 | 0.995745 | 0.870 |
| 768 | RNA-Bloom | 2 | 48.5 | 0.530 | 0.720 | 0.648219 | 0.197997 | 10.5 | 0.997843 | 0.740 |

This table is useful only for tool-scale context. A fresh all-tool run on the
locked six-seed panel is required for a current direct comparison.

## Resources and verification

Ten interleaved Arabidopsis seed1 release runs compare Cycle931 default and the
selected likelihood point end to end.

| Cycle | mode | records | median seconds | median peak RSS bytes | output SHA-256 |
| ---: | --- | ---: | ---: | ---: | --- |
| 931 | production default | 119 | 4.735 | 74,706,944 | `8f4d8469e21556a0f374725d87462bf27f7e08211ae7fc94373dd9cf949c8e04` |
| 931 | likelihood selected | 114 | 4.660 | 72,589,312 | `95610085ee752eccbf805c1a9371a482a354f33d89589cac0cdf1baeabeda23f` |

All ten outputs in each mode are byte-identical. The small runtime and RSS
differences are within run-to-run noise; Cycle931 establishes no resource
regression, not a speedup claim.

Verification completed:

- all 391 Rust tests pass;
- release Thin-LTO build succeeds;
- all six panel and four holdout default outputs match Cycle929 byte-for-byte;
- all panel, holdout, artifact, k-mer, and gene/isoform evaluations were rerun;
- the summary schema remains rectangular at 184 columns and records the new
  mode and penalty; and
- `cargo fmt --check` and `git diff --check` pass.

## Diagnosis and next step

The two panel >=90% losses, `AT5G62260.1` and `AT5G62260.3`, have no unique
proper-mate class and no novel canonical 25-mer relative to retained records in
their called gene. K-mer rescue, terminal clustering, and source-path backup
sweeps cannot identify them reliably. The current class incidence matrix has
discarded the positional and ordered information that distinguishes these
providers.

The plateau is therefore real for the current evidence representation, not a
proof that Trinity-level record count is impossible. Cycle932 should add
candidate-specific read-pair start bins, insert-span consistency, ordered
junction incidence, and terminal reach before final expansion. A leave-one-out
likelihood test over those richer observations can then ask whether a candidate
is redundant without treating a low-abundance but structurally distinct
isoform as interchangeable. Further threshold tightening over the present
class incidence is unlikely to produce a dramatic Pareto improvement.
