# Primary read evidence refinements

Evidence under `work/` or machine-absolute paths is stored locally/on QNAP and is excluded from Git. Original receipts are not bundled on GitHub; see [evidence locations and current status](sota_publication_status_2026-10-04.md).

Two optional v2 refinements address evidence lost when raw reads are threaded
against the corrected graph. They preserve the default assembler and existing
`Config`, `RunStats`, run APIs and read-store format. Development quality remains
below the adoption gate; see the [measured progress](sota_progress_2026-10-02.md).

```sh
mintx assemble --engine v2 --v2-balanced \
  --left reads_1.fq.gz --right reads_2.fq.gz --revcomp-right \
  --v2-correct-primary-evidence --v2-resolve-thread-gaps \
  --output assembly.fa --report report.tsv
```

The standalone `mintx-v2` executable uses `--correct-primary-evidence` and
`--resolve-thread-gaps`. Set `--v2-thread-gap-max-states` (standalone:
`--thread-gap-max-states`) to bound each read's traversal; it requires gap
resolution to be enabled. Neither option supplies references to the assembler.

## Corrected evidence replay

`--v2-correct-primary-evidence` requires graph-count spectral correction. The
assembler retains the exact last correction-pass solid model, including an
adaptive-solid retry when one is triggered. The primary short-read replay uses
the same isolated substitution rule, minimum gain and minimum solid windows.
The graph-count algorithm itself is unchanged.

Left reads use the usual input normalization. Right reads are temporarily put
into the graph-count direction for correction, restored to their input view,
and passed to the existing paired-threading orientation handling. Substitutions
preserve read length. Original read IDs and quality bytes remain unchanged.
The read store receives raw records before this overlay. Low-k rescue receives
no primary correction overlay, and long reads use their existing evidence path.
The separate [low-k gap option](low_k_thread_gap_refinement.md) can refine raw
low-k short-read anchors independently.

The additive Rust entry point is `run_with_primary_evidence_refinements`, with
`PrimaryEvidenceCorrectionConfig { apply: true }` as its fifth argument. Older
entry points delegate with the new option disabled. `primary_evidence_correction_*`
report fields appear only when enabled and state the replay's input, model,
scope, processed/corrected counts and that it is not a raw fragment certificate.
The additive six-argument `run_with_low_k_threading_refinements` also accepts
`LowKThreadGapConfig`; the five-argument entry point keeps low-k refinement off.

## Exact internal gaps

`--v2-resolve-thread-gaps` connects existing unique primary read hits only when
the intervening read sequence and graph distance match an existing path.
It does not extend unanchored read ends. Its default bounds are 20,000 walk
states per read, 1,024 gap bases and 4,096 path unitigs. Missing paths, competing
positive paths, unresolved zero-progress aliases and exhausted budgets remain
unresolved. The traversal accounts for inspected edges within the shared read
budget. Partial anchoring does not certify a whole read, physical fragment or
isoform.

When both refinements are enabled, `thread_gap_*` span and gap statistics describe
the corrected read view. Counts from raw and corrected views have different
anchors and cannot be subtracted as a count of identical gaps recovered.
`primary_evidence_correction_thread_gap_input` makes this scope explicit.

## Fixed development evidence

The frozen v8-r2 build passed 674 workspace tests, formatting and release build,
with unchanged source hashes before and after validation. The 1M-pair disabled
run preserved all eight outputs and every non-time report field. Both corrected
arms retained the exact graph and reproduced its correction-pass counts:
158,171 corrected reads and 190,570 changed bases out of 2M reads.

The fixed native Linux quality evaluation measured expressed bi90 as 462 for
the control, 466 with raw gap resolution, 459 with correction alone and 467
with both options. The combined arm gained seven expressed transcripts and
lost two; chimera candidates fell from 77 to 60. This fails the development
gate of at least ten new recoveries, retention of all 462 controls, and no
increase in chimera count. It does not establish SOTA, independent-sample
quality or a speed/RSS improvement.

Mechanism and quality records, frozen sources and binary hashes are under
`work/sota-20261002/primary-correction-*-v8-r2/`,
`primary-correction-v8-r2-linux-quality/` and
`refinements-v8-r2-provenance.json`. The
[support-pair diagnosis](sota_v6_support_pair_diagnosis_2026-10-02.md) and
[input-surface diagnosis](sota_primary_read_surface_diagnosis_2026-10-02.md)
explain the motivating defects and their limits.
