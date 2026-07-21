# Decision Fidelity Performance Cycle v4

## Outcome

The v4 cycle improved MinTx's scientific fidelity and runtime together on the
25-case decision-fidelity panel. The comparison replaces only the MinTx rows;
all competitor rows and evaluation settings are unchanged from v3.

| Metric | v3 | v4 | Change |
|---|---:|---:|---:|
| MCC | 0.886873 | 0.917824 | +0.030951 |
| Switch AUPRC | 0.772597 | 0.824670 | +0.052073 |
| Gene-DE false-positive rate | 0.005195 | 0.004675 | -0.000520 |
| Full-transcript recall | 0.458056 | 0.495694 | +0.037638 |
| k-mer recall | 0.793667 | 0.834017 | +0.040350 |
| Path-chimera rate | 0.071464 | 0.070662 | -0.000802 |
| Mapped-read rate | 74.359% | 84.938% | +10.579 points |
| Assembly time | 15.099 s | 13.369 s | -11.5% |
| End-to-end time | 21.430 s | 19.521 s | -8.9% |
| End-to-end peak RSS | 908.0 MiB | 903.2 MiB | -4.8 MiB |

MCC now clears the 0.908 product gate. Switch AUPRC improved materially but
remains below its 0.879 gate.

## Changes

### High-error spectrum adaptation

Continuous full-assembly mode now raises the effective solid k-mer count from
4 to 8 when the distinct-to-solid k-mer ratio is at least 10.0. The decision
panel has a clean boundary at this threshold:

- lowest high-error ratio: 10.2123
- highest non-high-error ratio: 9.5641
- selected high-error cases: 5/5
- selected non-high-error cases: 0/20

The higher threshold is responsible for the scientific-fidelity gains. Across
the five high-error cases, mean MCC rose from 0.773 to 0.928, Switch AUPRC from
0.575 to 0.835, full-transcript recall from 0.216 to 0.404, and mapped-read rate
from 24.1% to 77.0%.

### Indexed source-gene lookup

Candidate-to-source containment lookup in stitching now uses a reusable
16-base-prefix postings index instead of scanning every source sequence for
every candidate. The component-spanning selector also reuses the already
computed source-gene assignments. On the representative clean case this cut
assembly time from 17.993 s to 16.934 s with byte-identical FASTA and stitch
summary outputs.

## Safety checks

- All 20 standard-mode cases are byte-identical to their v3 outputs.
- All five adaptive high-error outputs are byte-identical to explicit
  `--min-count 8` reference runs.
- Trigger mismatches: 0/25.
- Decision-fidelity QA checks: 8/8 passed.
- Rust tests: 484 passed.
- Python benchmark tests: 1,017 passed.

Strict `cargo clippy -- -D warnings` is not yet a clean repository-wide gate:
it reports 86 pre-existing warnings, including argument-count and style lints
in unrelated code. No new warning points at the indexed lookup implementation.

## Remaining bottleneck

Switch AUPRC is the remaining product-gate gap: 0.824670 versus 0.879. The
degraded scenario is the weakest segment at 0.692, so the next cycle should
trace switch errors by candidate family in degraded cases before changing any
global threshold. Runtime work should preserve the v4 scientific metrics and
focus next on candidate enumeration and alignment rather than the now-indexed
source-gene lookup.

## Artifacts

- `work/decision-fidelity-v4/summary/all_runs.tsv`
- `work/decision-fidelity-v4/summary/tool_summary.tsv`
- `work/decision-fidelity-v4/summary/scenario_summary.tsv`
- `work/decision-fidelity-v4/summary/qa_checks.tsv`
