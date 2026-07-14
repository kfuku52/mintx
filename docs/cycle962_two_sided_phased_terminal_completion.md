# Cycle 962: two-sided fragment-phased terminal completion

## Goal

Convert an already near-full selected record into one exact/full record without
adding output records or relaxing the artifact boundary. `MinTx default` is
the option-free recall-first `degraded-recall-full-chase-noisy` profile,
formerly called risky. It remains separate from conservative `MinTx precise`
(`--component-preset degraded-recall`). Swiss-Prot guidance remains off.

## Residual diagnosis

After Cycle 961, the six core cases had 168 transcripts with at least 90%
single-record coverage but no truth-containing record. Of these, 132 missed
both ends, 33 only the left end, and three only the right end. The six
independent seed 4-6 cases had the same total: 126 both-ended, 39 left-only,
and three right-only. Most two-ended gaps were short enough for one raw read
on each terminal side, but broad support-1 extension was unsafe.

An all-record fixed 50-base terminal probe exposed the boundary:

- applying every selected-record support-1 overhang raised chimeric records
  from 36 to 48 in core and from 42 to 51 in independent seeds;
- requiring raw support >=2 was artifact-neutral and improved coverage, but
  did not convert a strict-full truth;
- a strict-full conversion in independent Arabidopsis seed 4 needed a
  support-1 14-base prefix and a support-2 one-base suffix; and
- the prefix belonged to a three-read exact nested family, while both sides
  had a mate sharing a source-record k-mer.

The truth-free gate promoted from that diagnosis requires:

- an untransformed `component_spanning_selected=1` record;
- exact 50-base anchors on both terminal sides;
- three compatible nested prefix reads;
- two compatible suffix reads, including raw support >=2 for the selected
  suffix;
- selected representative mate-to-source k-mer support on both sides;
- compatible support at least twice incompatible support when conflicts
  exist; and
- at most 15 added bases across both sides.

Both sides are required. The 15-base point is the smallest tested cap that
captures the strict-full conversion. Caps of 20 and 25 bases added a little
coverage but no further exact or strict-full truth, so they were not promoted.

## Implementation

The Cycle 961 rolling packed-`u128` 50-mer scan now indexes the union of its
long-prefix targets and the new selected-record targets. The FASTQ files are
still scanned once. Existing long-prefix records retain their original
one-sided gate; only untransformed selected records use the new two-sided
gate.

Source-record canonical k-mer sets are initialized lazily on the first
terminal-anchor hit with `OnceCell`. Their final capacity is reserved before
insertion. This avoids constructing one hash set for every selected output
while retaining exact mate support. Applied records are replaced in place and
carry raw, compatible, and mate support for each side in the FASTA header.
Twelve dedicated stitch-summary fields report the gate constants and its
eligible, candidate, replacement, redundancy, and added-base counts.

Across the 12 seed 1-6 cases, 598 records were eligible, 14 passed the
two-sided gate, seven were applied, and seven were redundant with another
output. Applied records gained 44 prefix and seven suffix bases. Record count
does not change.

## Fixed-panel result

Rates and coverage values are macro-averaged over equal 50-transcript cases.
Counts are summed. Core runtime is six serial release runs; RAM is the largest
peak RSS.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 961 | core seeds 1-3 | 0.140000 | 0.170000 | 0.753333 | 0.730000 | 0.795478 | 0.798381 | 525 | 294 | 36 | 0.068571 | 47 | 0.999718 | 0.887632 | 14.69 | 72.29 |
| 962 | **core seeds 1-3** | 0.140000 | 0.170000 | 0.753333 | 0.730000 | **0.795521** | **0.798418** | 525 | 294 | 36 | 0.068571 | 47 | **0.999718** | **0.887651** | 15.46 | **71.45** |
| 961 | independent seeds 4-6 | 0.123333 | 0.146667 | 0.730000 | 0.706667 | 0.797536 | 0.799299 | 567 | 298 | 42 | 0.074074 | 49 | 0.999599 | 0.890704 | n/a | n/a |
| 962 | **independent seeds 4-6** | **0.126667** | **0.150000** | 0.730000 | 0.706667 | **0.797622** | **0.799376** | 567 | 298 | 42 | 0.074074 | 49 | **0.999599** | **0.890742** | n/a | n/a |
| 961 | all seeds 1-6 | 0.131667 | 0.158333 | 0.741667 | 0.718333 | 0.796507 | 0.798840 | 1,092 | 592 | 78 | 0.071429 | 96 | 0.999659 | 0.889168 | n/a | n/a |
| 962 | **all seeds 1-6** | **0.133333** | **0.160000** | 0.741667 | 0.718333 | **0.796572** | **0.798897** | 1,092 | 592 | 78 | 0.071429 | 96 | **0.999659** | **0.889197** | n/a | n/a |

The strict result is one `AT3G25717.1` conversion in independent
Arabidopsis seed 4. `MinTx_c0_g27_i1` changes from a 555-base partial to the
exact 570-base truth. Exact and full 1-record recall each gain one of 600
truths across all seeds. Full+contained, >=90% recall, records, gene groups,
chimeric count/rate, and uncontained count are unchanged.

## Unseen-seed audit

The gate and all thresholds were frozen before generating degraded seeds 7-9.
The simulator command was first checked by reproducing seed 1 byte-for-byte:
truth, left reads, and right reads had the same SHA-256 as the locked panel.
Cycle 961 commit `1f7dd37b` and Cycle 962 were then run on the same six newly
generated cases.

| Cycle | unseen panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 961 | Arabidopsis + yeast seeds 7-9 | 0.113333 | 0.143333 | 0.736667 | 0.716667 | 0.804405 | 0.814417 | 574 | 299 | 50 | 0.087108 | 61 | 0.999159 | 0.898163 | n/a | n/a |
| 962 | **Arabidopsis + yeast seeds 7-9** | 0.113333 | 0.143333 | 0.736667 | 0.716667 | **0.804428** | **0.814440** | 574 | 299 | 50 | 0.087108 | 61 | **0.999159** | **0.898172** | n/a | n/a |

Three of 305 eligible unseen records passed, two were applied, and one was
redundant. One Arabidopsis and one yeast truth gained single-record coverage.
No unseen exact/full conversion occurred. Therefore the strict-full gain is
not yet demonstrated as a broadly recurring effect. The stronger result is
the absence of negative transfer: all artifact/count metrics are unchanged
and every aggregate sequence-coverage metric moves slightly upward.

Human seeds 1-3, mouse seeds 1-3, fresh-RNA Arabidopsis and yeast, and the
common Arabidopsis/yeast precise runs are sequence-multiset identical to
Cycle 961. The new gate reports zero eligible/candidate/replacement records in
all ten cases.

## Current tool comparison

This table combines the common Arabidopsis seed 1 and yeast seed 1 reads.
Cycle 962 default quality and resources are new. Resources are warm-up then
three measured runs per dataset: seconds are the two dataset means summed and
RAM is the larger dataset mean. Precise and external outputs are unchanged
locked same-read artifacts because Cycle 962 is isolated from those profiles
and tools.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | max RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 962 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.750000** | **0.750000** | **0.782302** | **0.799727** | 189 | 100 | 10 | 0.052910 | 16 | **0.999835** | 0.886865 | **5.03** | 64.0 |
| 962 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | 2.85 | **52.6** |
| 962 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 962 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 962 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

MinTx default still ties Trinity on exact and strict-full recall and leads the
external tools on full+contained recall, >=90% one-record recall, both
coverage means, k-mer precision, and artifact counts/rates. It is 1.60x
faster and 44% lower-RAM than rnaSPAdes on the common resource panel. Its
remaining large deficit is broad k-mer recall, 0.886865 versus
0.942979-0.959734 externally.

## Verification

- release output is sequence-multiset identical to the accepted Python
  counterfactual in all 12 seed 1-6 cases;
- the allocation-optimized release output is deterministic across three A1
  and three Y1 runs;
- ten species/condition/profile holdouts are exact no-ops;
- six unseen seed 7-9 cases were compared directly against the Cycle 961
  binary;
- `cargo fmt --check` and `cargo check --all-targets` passed;
- full Rust tests: 431/431 passed;
- selected evaluator, gene/isoform, profile, aggregation, leaderboard,
  rendering, failure-summary, and materializer Python tests: 50/50 passed;
- release build passed; and
- strict clippy remains blocked by pre-existing repository-wide warnings; no
  Cycle 962 warning was identified.

Artifacts:

- `work/cycle944-generalization/cycle962-near-full/`
- `work/cycle944-generalization/cycle962-all-record-overhang/`
- `work/cycle944-generalization/cycle962-two-sided-cap15/`
- `work/cycle944-generalization/cycle962-final-v2/`
- `work/cycle944-generalization/cycle962-holdout/`
- `work/cycle944-generalization/cycle962-unseen/`
- `work/cycle944-generalization/cycle962-common-resource/`
- `work/cycle944-generalization/cycle962-six-resource-final/`

## Decision and next boundary

Promote the two-sided fragment-phased completion. It is a bounded Pareto
improvement: one independent strict-full conversion, small positive coverage
transfer on unseen seeds, lower measured RAM, and no artifact/count loss. The
cost is a 2% common-panel and 5% six-core runtime increase, while remaining
well ahead of rnaSPAdes.

The next cycle should not further tune the 15-base gate around
`AT3G25717.1`. Strict-full transfer did not repeat in unseen seeds. The next
boundary is the remaining both-ended near-full set whose terminal gaps exceed
one read overhang or include an internal mismatch: use insert-aware
multi-fragment chains or graph/read consensus that can bridge beyond the
current exact 50-base anchor while preserving the same artifact audit.
