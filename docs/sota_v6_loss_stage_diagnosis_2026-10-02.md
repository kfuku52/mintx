# Four-surface candidate loss diagnosis

Evidence under `work/` or machine-absolute paths is stored locally/on QNAP and is excluded from Git. Original receipts are not bundled on GitHub; see [evidence locations and current status](sota_publication_status_2026-10-04.md).

Study protocol: 2026-10-02. The single input scan started at 2026-10-02 14:53:39 UTC. This is a development mechanism diagnosis, not an independent SOTA result or a performance comparison.

The first saved disappearance of the original graph cores is **nomination for AT1G31180.1 / AT5G14200.2 / AT3G53990.2**, and **the component-flow budget for AT2G37180.1 under raw gap threading**. AT2 passes every fixed eligibility gate but its eligible rank17,505 exceeds the16,384 budget. It returns under corrected gap threading. Changes to candidate length caps alone cannot repair cores that are never nominated.

## Scope and reproducibility

Production source was not edited. All candidate choices use frozen v6 inference, whose relevant inference bodies are identical to frozen v8-r2. The corrected read view uses the exact copied v8-r2 correction helper and the saved graph-count initial-solid model. Diagnostic queries are **four existing control outputs**, not formal reference sequences or comparator outputs. They select complete observation components and log rows. They do not enter path generation, ranking, admission, EM, or output assembly.

The native observer loads the frozen primary graph once and reads the 1M paired FASTQ inputs once. Every raw read is corrected before cohort selection, so corrected-only graph hits are retained. R2 is temporarily reversed to its graph-count orientation for correction, restored with its original quality orientation, then reversed once for fragment threading. The resulting 2M reads / 202M bases / 158,171 corrected reads / 190,570 corrected bases reproduce the fixed whole-input v8 oracle.

The scope consists of three **complete physical components with 98,109 unitigs**, containing 501,695 distinct canonical k27 keys. All their competing evidence classes and candidate pools participate in nomination and admission. The 77 query-placed unitigs / 3,607 keys restrict logging only. There are 372,359 selected physical input pairs: 371,706 raw-hit pairs, 372,341 corrected-hit pairs, and 653 corrected-only pairs. The pair log contains 1,273 relevant pairs.

The observer includes original accepted pair links, ambiguous pair links, capture flags, statistics, exact option float bits, component/logging masks, and ordered canonical evidence classes in self-contained gzip caches. Counts, uncompressed byte totals, mandatory completeness footers, and gzip CRCs are verified. A truncated prefix is a failure. It can restart later stages from these caches without another FASTQ read. Classes crossing the retained component boundary are rejected by assertions; rejected mates outside the scope and links to outside endpoints are separately counted. No EM fit or terminal extension runs in this observer.

Artifact entry points, relative to the repository:

- `work/sota-20261002/v6-loss-stage-trace/runs/20261002T145339Z-f905079b0d/execution.json`: completed scan journal, source/binary/input/output SHA256.
- The adjacent `trace/summary.json`, `queries.json`, four `*-stages.jsonl`, `component-pairs.jsonl`, and four `*-evidence.tsv.gz`: authoritative native evidence.
- `work/sota-20261002/v6-loss-stage-diagnosis.json`: exact core/path matches, line-numbered saved stages, exhaustive old-generator seed classes, and actual pair checks.
- `work/sota-20261002/v6-loss-stage-light-summary.json`: smaller extraction for inference review. It retains its source summary SHA.
- `work/sota-20261002/summarize_v6_loss_stage_trace.py`: postprocessor; it never reads FASTQ or nominates candidates.
- `work/sota-20261002/v6-flow-rank-trace/`: separate cached-only observer, preserving the first observer's sources, immutable binary, summaries, and caches.
- `work/sota-20261002/v6-flow-rank-trace/runs/20261002T154517Z-raw_gap-40e652bd4e/execution.json` and `work/sota-20261002/v6-at2-flow-admission-rank.json`: verified cached-only rank replay and the exact AT2 row at line6,951.

The first scan binary SHA256 is `f95e8f0aa9dcc719d84c38882939b4a102cea0b0f20023c8177125753aa4e272`. The graph SHA is `9db119fe70c3cb635218920727f5e29afc725311351a687fda777d772663890c`; initial-solid key model SHA is `39c5cbefd3246d76a5431d61f8705887a9b8cad6040d7a7aadc98b912ef5a184` (7,537,102 sorted unique canonical k27 keys). All individual artifacts have SHA256 entries in the journals. The graph's mean coverage is serialized to three decimals; reproduced core support/path metadata are checked before interpreting these observations.

## Identifying pre-EM cores

The final control sequences include terminal additions. Each core is independently identified as the **unique exact substring** of either orientation of its control sequence with all eight matching preserved fields: read/pair/long support, unitig count, ambiguous transitions, minimum transition support, non-dominant transitions, and unsupported transitions. Abundance and final confidence are excluded because later inference/filter stages can change them. Canonical DNA and canonical oriented-unitig paths are checked separately; graph materialization must reproduce the observed core exactly. Ambiguous core identity remains unknown.

| Diagnostic label | Control transcript | Final bp | Graph core bp | Unitigs | Control core R/P | Final additional bp |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| AT1G31180.1 | MinTx_v2_tx57851 | 1,334 | 1,247 | 34 | 4 / 18 | 87 |
| AT2G37180.1 | MinTx_v2_tx55254 | 1,131 | 1,103 | 31 | 37 / 39 | 28 |
| AT5G14200.2 | MinTx_v2_tx56942 | 1,334 | 1,300 | 34 | 24 / 74 | 34 |
| AT3G53990.2 | MinTx_v2_tx47601 | 935 | 891 | 10 | 0 / 5 | 44 |

All four were uniquely identified. All have long support zero. None approaches the 256-unitig extension cap. Separately, the controlled whole-assembly cap1024-only experiment changed none of expressed recall / all recall / chimeras; cap1024 plus gap threading did not restore the three original expressed losses. A larger cap is not evidence that nomination becomes correct.

## First saved stage

| Diagnostic core | Raw legacy | Raw gap | Corrected legacy | Corrected gap |
| --- | --- | --- | --- | --- |
| AT1G31180.1 | Conservative + expanded; pre-EM present | No nomination from any saved source | Conservative + expanded; pre-EM present | No nomination from any saved source |
| AT2G37180.1 | Conservative + expanded; pre-EM present | Expanded-only, 7 seeds; absent after component-flow admission | Conservative + expanded; pre-EM present | Conservative + expanded; pre-EM present |
| AT5G14200.2 | Conservative + expanded + ambiguous pairs; pre-EM present | No nomination from any saved source | Conservative + expanded + ambiguous pairs; pre-EM present | No nomination from any saved source |
| AT3G53990.2 | Expanded-only; admitted alternative; pre-EM present | No nomination from any saved source | Expanded-only; admitted alternative; pre-EM present | No nomination from any saved source |

“No nomination” covers conservative class, expanded class, ambiguous-pair, and coverage-flow nomination. Exact core absence was verified by both canonical sequence and canonical path. A baseline candidate intentionally does not enter `expanded_excluding_baseline`; this is baseline preservation, not rejection.

AT2 raw-gap exact alternative has R3/P15, weighted support33, non-dominant4, unsupported1, bottleneck coverage23.789, and span1,103bp. It passes every fixed risk/coverage/span gate. Among144,712 alternatives in component0 its objective is2,705.641394, sort rank18,205, and eligible rank17,505. The original selector never reaches it after filling the16,384 eligible-candidate budget: the direct cause is **budget exclusion, not an eligibility rejection**.

The separate cached-only rank observer calls the original selector unchanged and asserts that its logged score/tie/gate projection returns the identical ordered candidates and metadata. All saved stage counts equal the first scan. Removing the new rank rows reproduces the original20,555,863 bytes of stage rows **byte for byte**, checked by SHA256. No additional FASTQ scan occurs. The immutable cached binary SHA is `da4ddf86fbabe962ebe422b0ae8cf964ff65cb9f8ef93346ef1e51816199893d`. A cap increase or relaxed risk threshold has not been tested or proposed as a repair.

Corrected-gap AT2 retains R9/P48, minimum transition support6, unsupported0, and seven conservative generators. The conservative pool preserves it even when the alternative budget is full. Corrected legacy gives R134/P180, minimum2 and unsupported0. These differences are production evidence/model effects, not supplied reference support.

## Same-seed evidence versus extension changes

“Old generators” here means every distinct evidence class that nominated the exact old core in either branch, not only classes contributing to its final conservative support. Thus these support sums can differ from the final core's R/P values.

| Core | Old generator classes | Raw-gap retained classes; R/P | Corrected-gap retained classes; R/P | Same retained seed nominates exact old core under either gap arm |
| --- | ---: | ---: | ---: | --- |
| AT1G31180.1 | 21; R11/P19 | 14; R5/P14 | 14; R5/P14 | No |
| AT2G37180.1 | 18; R37/P39 | 12; R18/P39 | 11; R13/P39 | Expanded only; some seeds |
| AT5G14200.2 | 43; R24/P75 | 38; R21/P72 | 39; R19/P74 | No |
| AT3G53990.2 | 3; R0/P5 | 3; R0/P5 | 3; R0/P4 | No |

This separates class loss from nomination changes. AT3 preserves all three raw classes and every pair support; its core disappears because the extension result changes. AT1 and AT5 have some class replacements, but many unchanged old classes survive and still fail to generate the old core. Losing the old class is insufficient to explain those losses.

The same-seed comparison orients both candidates around the exact same canonical seed, then reports the first changed added token separately on each side. It records the observed extension difference, not yet the private rank decision that caused it.

- AT3 changes the added branch from `u1352±` to `u153519∓`. The old same-seed conservative path is eight unitigs; raw gap gives 896bp/20 unitigs, corrected gap gives 665bp/11 unitigs. None of their expanded nominations contains the exact 891bp core.
- Every retained AT5 conservative generator gives 1,008bp/30 unitigs instead of the old 1,300bp/34-unitig core. Its first changed added branch is `u121830±` to `u121828∓`.
- AT1 changes branches including `u107688±` to `u212163∓` and `u110822±` to `u223345±`; most same-seed conservative outputs are 619bp/21 unitigs. Other retained seeds give 148/720/1,008bp paths. Both gap arms show the same changes.

The inference code review is independent of this trace. Until actual fork votes/beam history are observed, these data do not distinguish strict witness depth, longest supported local context, or four-variant beam exclusion. The generic next implementation hypothesis is to preserve independently compatible phase alternatives through nomination, using bounded distinct-branch representation and explicit raw/corrected evidence provenance. It must not reintroduce a rejected raw literal gap or inject the old sequences.

## Actual pair and read checks

The pair log covers **all support of the old generator classes** for these four cores; cached versus logged read/pair/long totals match exactly, with no unlogged old-generator support. This is stronger than assuming that query-local logs captured all relevant inputs.

The check materializes each saved read path with k27 overlaps. It separately compares the recorded graph/read covered intervals, their signed span difference, both exact endpoint anchors, literal mismatches, and an exact unit-edit distance only for anchored per-read slices of at most256bp. It does not align a dense full candidate pool. The unknown insert between mates is not made into observed read sequence.

| Core old-generator contributors | Logged physical pairs | Legacy covered R1 checks | Legacy covered R2 checks | Gap covered checks |
| --- | ---: | --- | --- | --- |
| AT1G31180.1 | 29 | All29 literal exact | All29 literal exact | All mates exact |
| AT2G37180.1 | 65 | 61 exact; 4 substitution differences | 61 exact; 3 substitution differences; 1 span drift | All mates exact |
| AT5G14200.2 | 87 | All87 literal exact | 82 exact; 5 one-base differences | All mates exact |
| AT3G53990.2 | 5 | All5 literal exact | All5 literal exact | All mates exact |

For AT1, eleven of the29 pairs change their evidence-class outputs under gap threading. Some exact read spans expand into previously unthreaded ends and yield longer/different classes. Example pair #197964 (`DRR016127.2251777`) preserves accepted fragment span157, extends R1 coverage96→99bp, and adds `u90382+,u223345+` before the unchanged old class path. Both covered read spans remain literal exact. This is added exact evidence, not an old coordinate bridge being rejected.

AT3's five raw pair-class outputs are identical between legacy and gap. Their nomination change is upstream of any EM allocation. The old core is not restored by simply retaining these classes because they already remain.

AT5 has eight changed pair-class outputs under raw gap. Pair #165536 (`DRR016127.1882611`) carries a raw R2 T versus old graph A at offset34, minimum unit edit1 with consistent coordinates. Gap keeps the literal exact 67bp side and drops the nonexact connection; same-model correction resolves this read difference. But corrected-gap still loses the old core and retains 39 old classes. Restoring nonexact legacy joins would not address that shared nomination loss.

A second diagnostic compares each full raw read to the complete old control output at its uniquely fixed old graph anchor. AT1 and AT3 have **zero differences inside the old covered read intervals**; all diagnosed full-read differences are at previously uncovered ends. AT3 has five such differences across each mate side in total. A partial exact read can therefore be compatible with more than one extension. These fixed-placement edit minima are hypotheses about compatibility with the old output, not verified sequencing errors, biological truth, or complete physical-fragment certificates.

## Relation to formal recall and remaining unknowns

The raw-gap native evaluation loses expressed AT1G31180.1 / AT2G37180.1 and nonexpressed AT5G14200.2 among these cores. Corrected-gap recovers AT2G37180.1 but still loses AT1/AT5. AT3's **old exact core disappears already in raw gap, while formal AT3 recall is still maintained by a different output**. Its new corrected-gap formal loss is a sequence/large-deletion failure, not simply a newly missing old exact nomination: root reports old935bp versus corrected best853bp with reference CIGAR `341M86D212M2I280M` (old `641M2D276M`). Exact old core loss and bi90 recall loss are different observations.

No global EM fit, competitive prune, acceptance filter, or terminal extension is replayed here. Their counterfactual abundances, decisions, and candidate histories remain **null/unknown**, never zero. Even a retained pre-EM core would not prove its final output or formal recall. The whole-assembly frozen quality comparisons remain authoritative for those claims.

Required next evidence:

1. Audit whether current incoming-merge/outgoing-fork class phases are already explained by the preserved baseline and selected alternatives before proposing phase reservations. Conservative nomination keeps each class seed, so mere local phase coverage may not justify a different complete transcript; it must be measured, not assumed.
2. Use the saved complete caches for bounded old-seed fork vote/beam diagnostics; no additional FASTQ scan.
3. Evaluate a generic nomination/admission repair on frozen whole assemblies, preserving precision/chimera/proper-pair guardrails. Diagnostic labels, target sequences, and old outputs must never become production selection inputs or output unions.

Affected verification: first observer six Rust fixtures and offline release build passed; separate rank observer seven Rust fixtures and offline release build passed; seven Python postprocessor fixtures passed. These cover complete-component competition, logging-mask invariance, original-selector equivalence, link/stat/options/mask cache roundtrip, incomplete-prefix rejection, sequence/path orientation, ambiguous core identity, substitution-versus-coordinate distinctions, and full-read differences outside old anchors. Performance claims are false throughout; mechanism jobs overlapped other authorized work.
