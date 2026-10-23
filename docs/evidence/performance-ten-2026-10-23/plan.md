# Performance cycle 2026-10-23

Baseline: beee8d9. Existing unrelated untracked files are preserved. Each numbered proposal is assigned to a separate subagent and tested on an isolated baseline copy. The parent integrates only independently verified candidates and reruns the repository delivery entrypoint and combined comparisons.

1. Transpose substitution scoring loops to share window decoding and masks.
2. Replace visited HashSet with existing path membership for bounded short bridge searches.
3. Remove transient String allocations for Reader sequence and quality lines.
4. Reuse the preceding k-mer lookup during observed-edge ingestion.
5. Canonicalize evidence paths in place without a reverse Vec.
6. Match reverse-oriented paths without a temporary reverse Vec.
7. Narrow terminal index keys when k fits u64.
8. Track the longest compatible placement segment while threading, reducing intermediate storage.
9. Use an unused key sentinel for bounded narrow exact-set keys, retaining a general representation.
10. Remove heap work storage from bounded quality-window minima.

Own builds and timing runs serialize on /tmp/mintx-perf-20261023/benchmark.lock. Unrelated host work remains active. Each promising proposal needs a repeated local probe, correctness comparisons, affected tests and a three-pair 100k A/B panel. The selected integrated candidate additionally needs 1M comparisons, CLI edge cases, output/report equivalence and final source review. Local commits only, no push or version bump requested.

## Final method decisions

The initial plan proposed a standalone E2E panel for each promising candidate. After narrowing candidates with repeated local CPU/allocation probes and frozen-output comparisons, the parent ran standalone E2E for 02/03, wide-k07 and rejected08, plus integrated standard100k/1M and optional observed100k panels covering all eight adopted changes. No standalone E2E result is claimed for 01/04/05/06/10. Integrated source tests and CLI boundaries cover all adopted changes. This keeps the method aligned with the actually completed evidence rather than treating the original plan as a result.

03 and 04 initial standalone-micro dependency mismatches were archived as screens, then repeated with root-lock versions. 07 matched wrapper inlining before final micro timing. 08 test-registration omission was corrected before its final correctness review and rejection. 02 transient child command sessions did not transfer and were rerun by the parent.
