# Parent integration decision and review closure

Validated source commit: `54003519628378a2a629f367e2c3776fd7d355b5`. Baseline: `beee8d98e0fc83807243b20e7345155dbfc2ebc1`.

Adopt 01, 02, 03, 04, 05, singleton-only 06, 07 and minimum-window-only 10 for their demonstrated local CPU/allocation or index-capacity improvements. Reject 08 after real 100k regression, and 09 after lookup/build regression. The shared-ingest ring and general reverse-containment variants are not included. Source remains exactly the measured 38-file manifest; no source changed after testing.

All final pipeline panels are complete and audited in final-qa.json: 56 runs, 392 emitted files, 177 non-timing report fields per run. Rehashed CLI output files: 240; rehashed spill files: 512. The normal frontend also matches. Rust 818, affected-release 285+7, Python 1191 (no skip), formatting and release builds passed. These are actual completed checks, not the initial plan.

The combined changes reduce CPU work on the measured pipeline conditions. Physical peak RSS increases in standard100k and may vary by condition; its cause is not established by the source audit. Allocation-request reductions and narrower retained keys do not prove total-RSS improvement. Adoption accepts the recorded RAM tradeoff for the measured CPU gains, without claiming global RAM or wall-time guarantees. See the final report's medians and individual pairs; no timing/memory result is discarded as noise merely because it is unfavorable.

Review closure:

- 02 parent reran the untransferred child sessions; permanent max_hops32/33 and zero-base-budget behavior executed in full tests.
- 03 and 04 standalone micro screens were superseded by root-lock comparisons. 04 source/patch/production binary hashes did not change during its repeat.
- 07 matched wrapper inlining before final lookup results and passed wide-k63 real-input equivalence. Counting-allocator construction timing remains qualified.
- 08 corrected test module registration and passed its new tests before rejection. No rejected 08 source is in the measured integration.
- Report reviewer independently confirmed completed counts and arithmetic. Its two wording requests are applied: 01 improvements limited to k21/31/33, k63 unchanged; 10 stack frame explicitly arm64 micro.
- Correctness, methods and RAM reviewers' historical reports remain intact. Their pending-at-review issues are closed by the final parent artifacts above, not by silently rewriting earlier evidence.

No remote push, dependency/version change, or unrelated source edit forms part of these local commits.
