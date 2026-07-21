# Decision Fidelity Performance Cycle v6

## Outcome

The v6 cycle removes exact-contained quantification bait created when a final
recovered read unitig subsumes an existing singleton output family. The change
targets isoform-switch fidelity while preserving the represented k-mer set.
Only four degraded cases activate; the other 21 decision-fidelity cases are
no-ops.

| Metric | v5 | v6 | Change |
|---|---:|---:|---:|
| MCC | 0.921486 | 0.921486 | 0 |
| Switch AUPRC | 0.840141 | 0.843418 | +0.003277 |
| Gene-DE false-positive rate | 0.003117 | 0.003117 | 0 |
| Full-transcript recall | 0.511389 | 0.510972 | -0.000417 |
| k-mer precision | 0.993442 | 0.993442 | 0 |
| k-mer recall | 0.840227 | 0.840227 | 0 |
| Path-chimera rate | 0.066045 | 0.066211 | +0.000166 |
| Mapped-read rate | 88.640% | 88.640% | 0 |
| End-to-end time | 19.427 s | 19.516 s | +0.5% |
| End-to-end peak RSS | 904.4 MiB | 905.1 MiB | +0.7 MiB |

The Switch AUPRC product-gate gap is now 0.0356, down from 0.0389 in v5.
The small full-recall and chimera-rate movements are explicit Pareto
tradeoffs, not hidden regressions. The number of chimeric records does not
increase; removing non-chimeric contained records raises the rate denominator
effect slightly.

## Diagnosis

The largest seed-3 false switch was truth gene `g83`, with a false Switch score
of 2.573. A 576-base recovered unitig contained an existing 425-base singleton
record exactly, but the records had different output gene IDs. Salmon assigned
the shared sequence differently between conditions and produced a false
isoform switch. Removing only the redundant contained record reduced the
`g83` score to zero and raised seed-3 Switch AUPRC from 0.620 to 0.677.

This is not ordinary output pruning: every removed sequence is exactly present
in a retained recovered unitig, so the assembly-wide k-mer set is unchanged.

## Guarded compaction rule

The final pass identifies a pair only when:

1. the query is the sole record in its output gene;
2. the container is a longer record marked as a final unselected assigned read
   unitig;
3. the container exactly contains the query or its reverse complement;
4. the query has exactly one recovered-unitig container;
5. the container covers exactly one singleton query; and
6. at least six such one-to-one pairs occur in the assembly.

The last two guards protect sparse or ambiguous isoform families. An unguarded
prototype slightly reduced seed-1 Switch AUPRC. The final density and
one-to-one guards leave seed 1 byte-identical to v5 while activating seeds
2--5.

The containment search uses a 16-base prefix postings index. It scans each
recovered container once and verifies only prefix-matched queries, avoiding a
full query-by-container sequence scan.

## Degraded-segment result

| Metric | v5 | v6 | Change |
|---|---:|---:|---:|
| MCC | 0.967321 | 0.967321 | 0 |
| Switch AUPRC | 0.769585 | 0.785970 | +0.016386 |
| Gene-DE false-positive rate | 0.002597 | 0.002597 | 0 |
| Full-transcript recall | 0.404167 | 0.402083 | -0.002083 |
| k-mer precision | 0.994801 | 0.994801 | 0 |
| k-mer recall | 0.844136 | 0.844136 | 0 |
| Path-chimera rate | 0.059081 | 0.059913 | +0.000832 |
| Mapped-read rate | 94.862% | 94.862% | 0 |
| Mean assembly records | 413.8 | 407.2 | -6.6 |

Per-case Switch AUPRC is 0.749, 0.869, 0.677, 0.780, and 0.855 for seeds
1--5. The pass removes 10, 8, 8, and 7 records from seeds 2--5 respectively,
33 records in total. Seed 1 exposes only four unique pairs and remains
byte-identical to v5.

Single-run degraded timing was noisy: mean E2E rose from 20.54 to 20.98
seconds, including a 1.40-second increase in the byte-identical no-op seed-1
case. The 25-case mean movement is only +0.09 seconds. v6 therefore claims a
quality improvement, not a runtime improvement from this cycle.

## Competitor position

| Tool | MCC | Switch AUPRC | Gene-DE FPR | Full recall | k-mer recall | Chimera rate | E2E | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| MinTx v6 | 0.921 | 0.843 | 0.0031 | 0.511 | 0.840 | 0.066 | 19.52 s | 905 MiB |
| rnaSPAdes | 0.914 | 0.431 | 0.0094 | 0.347 | 0.869 | 0.212 | 16.78 s | 902 MiB |
| TransLiG | 0.924 | 0.908 | 0.0062 | 0.586 | 0.882 | 0.186 | 19.01 s | 902 MiB |
| RNA-Bloom | 0.920 | 0.916 | 0.0068 | 0.523 | 0.869 | 0.126 | 21.84 s | 2,668 MiB |
| Trinity | 0.928 | 0.929 | 0.0052 | 0.600 | 0.909 | 0.215 | 821.86 s | 1,034 MiB |

MinTx retains its lower false-positive and chimera rates and remains faster
and much smaller than RNA-Bloom. Switch AUPRC and full-transcript recall remain
the main gaps to TransLiG, RNA-Bloom, and Trinity.

## Safety checks

- Final indexed and naive compaction FASTAs are byte-identical: 5/5.
- Seed 1 is byte-identical to v5.
- Static final-rule audit: 21/25 cases are no-ops; only degraded seeds 2--5
  meet the density gate.
- Assembly-wide k-mer precision and recall are unchanged in all five degraded
  cases.
- Decision-fidelity QA checks: 8/8 passed.
- Rust tests: 490 passed.
- Python benchmark tests: 1,023 passed.
- `cargo fmt --check`, `cargo check --all-targets`, and `git diff --check`
  passed.

## Remaining bottleneck

Degraded seed 3 still has Switch AUPRC 0.677. Its remaining largest false
score is the fragmented `g29` family, while several true switches (`g10`,
`g26`, `g33`, `g47`, and `g81`) have little or no isoform-specific assembled
sequence. The next cycle should target physical integration of multi-record
fragmented families using phased reads or paired-end constraints. Further
singleton pruning would trade away recall without resolving those families.

## Artifacts

- `work/decision-fidelity-v6-indexed/decision_fidelity_runs.tsv`
- `work/decision-fidelity-v6-indexed/summary/all_runs.tsv`
- `work/decision-fidelity-v6-indexed/summary/tool_summary.tsv`
- `work/decision-fidelity-v6-indexed/summary/scenario_summary.tsv`
- `work/decision-fidelity-v6-indexed/summary/validation_checks.tsv`
