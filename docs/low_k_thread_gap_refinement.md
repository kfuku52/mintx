# Experimental low-k read-gap refinement

Evidence under `work/` or machine-absolute paths is stored locally/on QNAP and is excluded from Git. Original receipts are not bundled on GitHub; see [evidence locations and current status](sota_publication_status_2026-10-04.md).

`--v2-resolve-low-k-thread-gaps` enables exact internal gap resolution for
short-read evidence in the accumulated low-k rescue graph. The balanced
profile uses k23. It is independent of primary gap resolution and primary
evidence correction, and defaults to off.

```sh
mintx assemble --engine v2 --v2-balanced \
  --left reads_1.fq.gz --right reads_2.fq.gz --revcomp-right \
  --v2-resolve-low-k-thread-gaps \
  --output assembly.fa --report report.tsv
```

The standalone CLI uses `--resolve-low-k-thread-gaps`. An optional positive
`--v2-low-k-thread-gap-max-states` (standalone:
`--low-k-thread-gap-max-states`) sets the shared per-read work budget. A
budget supplied without enabling refinement, or refinement without an
accumulated multi-k rescue graph, is rejected before input I/O.

Low-k evidence still reads the raw input view. This option adds no low-k
correction overlay. Mate 2 is threaded in its raw orientation, then reversed
once by the existing FR evidence normalization. Long-read and adaptive
high-k evidence keep legacy threading. Raw read stores and fragment audits
are unchanged.

The existing solver proves exact graph spelling and read/graph coordinates
between unique anchors. Genuine path competition, nonunique zero-advance
storage routes, missing connections, and exhausted budgets do not gain join
votes. Refinement remains anchored partial evidence, rather than a full-read
or independent-fragment certificate. Support and quality thresholds are
unchanged.

When enabled, the report adds a separate `low_k_thread_gap_*` block with the
raw input/view, scope, k, all bounds, read-span increases/decreases, and every
solver counter. No new report keys are emitted while disabled.

Library callers can use `LowKThreadGapConfig { resolve, max_walk_states }`
with the additive six-argument `run_with_low_k_threading_refinements`.
Existing `Config`, `RunStats`, `ThreadGapConfig`, and the five-argument
`run_with_primary_evidence_refinements` retain their public shapes and
signatures; older entrypoints use disabled low-k refinement.

The implementation's targeted checks cover k23 shared boundaries and FR
orientation, serial/parallel batch tails, raw mismatch, missing components,
budget refusal, competing FR bridges, long-read exclusion, and separate
primary-corrected/low-k-raw report scope. A smoke fixture compares all eight
outputs across the old API and the new disabled API. Source snapshots,
patch, and check logs are in
[the integration evidence](../work/sota-20261002/low-k-thread-gap-v9/summary.json).
The motivating diagnosis is
[residual thread-gap evidence](sota_residual_thread_gap_diagnosis_2026-10-02.md).
The integrated v9 build passed 694 workspace tests, formatting and release
build with unchanged source hashes. On the 1M input, low-k refinement disabled
preserved all eight outputs and every non-time report field for both primary
default and corrected-primary-gap settings.

The full native evaluation on DRR016127 seed20260720, 1M paired reads, did
not meet the development adoption gate. Counts below use TPM>=1, single
alignment identity>=0.95, and both query and reference coverage>=0.90.

| Primary evidence | Low-k gap | Expressed recovered | New / lost versus default | Chimera screen candidates |
| --- | --- | ---: | ---: | ---: |
| Raw legacy | Off | 462 | 0 / 0 | 77 |
| Raw legacy | On | 466 | 5 / 1 | 82 |
| Corrected primary gaps | Off | 467 | 7 / 2 | 60 |
| Corrected primary gaps | On | 467 | 9 / 4 | 63 |

Adding low-k gaps to corrected primary gaps recovers AT2G34420.1 and
ATCG00470.1, but loses AT2G21330.3 and AT4G01310.1. The total is unchanged
and chimera screen candidates increase from 60 to 63. These labels are
evaluation outcomes, never candidate-generation inputs. The option remains
disabled by default. Full metrics, set differences, frozen controls, and
input/assembly/alignment checksums are in
[the quality comparison](../work/sota-20261002/low-k-gaps-v9-linux-quality/comparison.json).
No SOTA or resource improvement is established by these mechanism runs.
The separate terminal-selection optimization has its own equivalent-output
repeated A/B evaluation.
