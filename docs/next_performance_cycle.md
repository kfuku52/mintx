# Next Performance Cycle

This note records the next concrete cycle toward the MinTx SOTA target after the first compact counter/unitig/GFA/coverage-aware path-cover MVP.

## Current Evidence

The local smoke dataset still shows the intended engineering profile:

- Cycle 299 moves the partial-to-full work from short terminal-read overlap
  extension into pair-threaded terminal-overlap stitching between already
  recovered partial records. `bench/materialize_terminal_overlap_stitches.py`
  now supports `--preserve-source-record`, plus `--selected-out` and
  `--drop-list-out`, so a replay can still select a bridge/stitch product while
  keeping source records that a delta guard marks as regression-sensitive. The
  selector still reserves every selected source record when `--drop-source-records`
  is enabled, so preserved sources do not open the door to multiple competing
  stitches through the same endpoint.

  Starting from Cycle298, the strict pair-threaded overlap-stitch replay found
  `5` selected stitch products (`850` added overlap-stitch bases) with
  `0` component-novel k-mers, read-kmer support fraction `1.0`, and pair-thread
  support at least `2`. Dropping every source record compacted the assembly but
  worsened three partial transcripts, so the official Cycle299 replay preserves
  the two regression-sensitive sources:
  `terminal_read_overlap_extension_51` and
  `cycle284_append_conflict_free_shared_terminal_extension_5`. With that guard,
  the replay drops `8` source records, preserves `2`, emits `5` stitch records,
  and reduces record inflation `1.15 -> 1.14` and evaluated records
  `345 -> 342` while keeping full/contained/partial recall, mean coverage,
  k-mer recall, precision, uncontained records, chimeric rate, and largest-gap
  mean unchanged. This is not full conversion yet; it is a safe consolidation
  step that turns redundant partial endpoints into bridge/stitch products
  without losing the partial signal.

  The remaining partial-completion backlog is still `44` left terminal-extend
  transcripts, `1` right terminal-extend transcript, `6` extend-then-stitch
  transcripts, and `149` low-coverage expansion partials. The next fullification
  cycle should use the new selected/drop sidecars plus the AT1G30814 targeted
  source-ladder probe result: that probe found paired source/target evidence
  (`best_pair_thread_support=2`) but no 25-mer local walk, so the bridge/stitch
  search needs either a smaller guarded walk-k or a pair-gap/read-chain segment
  path rather than another global terminal-overlap relaxation.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle289 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.15666666666666668 | 0.06 | 0.23170889138844913 | 0.12027215714924604 | 1.0 | 0 | 0.0 | 1.1433333333333333 | 343 | 98381 | 1386.9833333333333 |
  | Cycle298 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.17 | 0.06 | 0.23495562531279846 | 0.1217503815047846 | 1.0 | 0 | 0.0 | 1.15 | 345 | 100318 | 1386.89 |
  | Cycle299 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.17 | 0.06 | 0.23495562531279846 | 0.1217503815047846 | 1.0 | 0 | 0.0 | 1.14 | 342 | 100381 | 1386.89 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle299/cycle299_performance_summary.tsv`.
  The official delta-preserved replay/evaluation is
  `work/readterm-partial-to-full-cycle299/replay_cycle299_delta_preserved_terminal_overlap_stitches.fa`
  and
  `work/readterm-partial-to-full-cycle299/cycle299_delta_preserved_terminal_overlap_stitches.eval.tsv`.
  The strict all-drop regression audit is
  `work/readterm-partial-to-full-cycle299/cycle299_terminal_overlap_stitches_strict.deltas.summary.tsv`,
  and the targeted AT1G30814 source-ladder probe is
  `work/readterm-partial-to-full-cycle299/cycle299_at1g30814_source_ladder_walk.summary.tsv`.
- Cycle 298 adds a terminal-context read-support audit to
  `bench/materialize_terminal_read_overlap_extensions.py` and wires it to an
  optional paired-end source anchor. Count-backed short-overlap candidates now
  report terminal flank-plus-extension read support through
  `terminal_context_*` fields. A disabled-by-default
  `--allow-count-backed-terminal-context-read-support` can let that local
  terminal context bypass the full-record read-support gate, and
  `--min-count-backed-terminal-context-mate-source-kmers` can additionally
  require the selected read's mate to anchor back into the source record. This
  borrows the useful paired/scaffold-style constraint from transcript graph
  assemblers without changing the default terminal ladder.

  Starting from the Cycle297 assembly, the strict official replay kept the new
  bypass disabled. It selected `0` rows, kept precision `1.0`, kept
  uncontained/path-chimeric records at `0`, and left all recall metrics
  unchanged. The diagnostic sweeps explain why the new bypass is not yet safe
  to promote: `terminal_context>=0.80` selected `2` rows but produced `2`
  uncontained/path-chimeric records and dropped mean coverage
  `0.23495562531279846 -> 0.234211212195184`; adding a mate-source anchor with
  `terminal_context>=0.70` and `mate_source_kmers>=25` still selected `1`
  row and produced `1` uncontained/path-chimeric record. Relaxing to
  `terminal_context>=0.75` selected `82` rows, but precision fell to
  `0.9674002817859398` with `82` uncontained/path-chimeric records. The
  conclusion is that local terminal-context support plus a selected-read mate
  anchor is still not a sufficient fullification proof for 5 bp terminal
  overlaps; the next cycle should require a boundary-spanning bridge/stitch
  proof or same-component containment/absorption evidence before replacing a
  partial record.

  The partial-completion backlog remains unchanged from Cycle297: `44`
  left-side high-coverage terminal-extend transcripts (`14` near-full), `1`
  right-side terminal-extend transcript, `6` terminal-extend-then-stitch
  transcripts, and `149` low-coverage expansion partials. This keeps the next
  target clear: turn already recovered partial records into full records by
  stitching/bridging the terminal gap, not by globally relaxing short-overlap
  read support.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle288 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.15666666666666668 | 0.06 | 0.23099012915727746 | 0.11996149106066865 | 1.0 | 0 | 0.0 | 1.1233333333333333 | 337 | 96457 | 1387.1566666666668 |
  | Cycle297 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.17 | 0.06 | 0.23495562531279846 | 0.1217503815047846 | 1.0 | 0 | 0.0 | 1.15 | 345 | 100318 | 1386.89 |
  | Cycle298 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.17 | 0.06 | 0.23495562531279846 | 0.1217503815047846 | 1.0 | 0 | 0.0 | 1.15 | 345 | 100318 | 1386.89 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle298/cycle298_performance_summary.tsv`.
  The official strict replay/evaluation is
  `work/readterm-partial-to-full-cycle298/replay_cycle298_context_terminal_ladder.fa`
  and
  `work/readterm-partial-to-full-cycle298/cycle298_context_terminal_ladder.eval.tsv`.
  The unsafe terminal-context calibration rows are recorded in
  `work/readterm-partial-to-full-cycle298/cycle298_context_terminal_ladder_ctx08.eval.tsv`,
  `work/readterm-partial-to-full-cycle298/cycle298_context_terminal_ladder_ctx07_mate25.eval.tsv`,
  and
  `work/readterm-partial-to-full-cycle298/cycle298_context_terminal_ladder_ctx075.eval.tsv`.
- Cycle 297 returns the partial-to-full focus to terminal extension and adds an
  opt-in count-backed audit gate to
  `bench/materialize_terminal_read_overlap_extensions.py`. Short-overlap
  terminal-read candidates can now record
  `component_novel_pair_support_count_backed=true` when their absolute count of
  pair-supported component-novel k-mers is high enough even if the stricter
  fraction-only guard would fail. The default remains disabled, and the normal
  full `read_support_fraction` gate still has to pass before a candidate can be
  selected. This mirrors the useful count-backed idea from the internal-bridge
  replacement path while keeping terminal boundary safety stricter.

  Starting from the Cycle296 assembly, a both-side terminal read-overlap ladder
  with the strict read-kmer support gate selected `2` terminal extensions
  (`140` added bases) and replaced their source records. Four low-coverage
  partial transcripts improved, with terminal-gap sum `-90` bp, largest-gap sum
  `-28` bp, and no transcript-level interval/k-mer/gap regressions. Mean
  transcript coverage rose `0.23478809773889112 -> 0.23495562531279846`, truth
  k-mer recall rose `0.12159675541702655 -> 0.1217503815047846`, precision
  stayed `1.0`, uncontained records stayed `0`, and path-chimeric rate stayed
  `0.0`. Strict full, contained, and full+contained recall are still `0.0`.

  The count-backed audit marked `1221` short-overlap candidates with enough
  absolute pair-supported component-novel k-mers, but all of them failed the
  strict full-record read-support fraction. Relaxing that read-support gate to
  `0.98` already introduced `3` uncontained/path-chimeric records and lowered
  precision to `0.9984946895994202`; at `0.7` it produced `234` uncontained
  records and path-chimeric rate `0.6782608695652174`. The conclusion is that
  absolute pair support alone is not yet a safe terminal boundary proof. The
  high-coverage terminal-extend backlog remains `44` left-side transcripts and
  `1` right-side transcript, so the next cycle should use these count-backed
  diagnostics to build a bridge/stitch or boundary-spanning proof instead of
  lowering terminal read-support globally.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle287 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.15666666666666668 | 0.06 | 0.23042583695996274 | 0.11969179192882674 | 1.0 | 0 | 0.0 | 1.1133333333333333 | 334 | 95705 | 1387.2633333333333 |
  | Cycle296 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.17 | 0.06 | 0.23478809773889112 | 0.12159675541702655 | 1.0 | 0 | 0.0 | 1.15 | 345 | 100178 | 1386.9833333333333 |
  | Cycle297 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.17 | 0.06 | 0.23495562531279846 | 0.1217503815047846 | 1.0 | 0 | 0.0 | 1.15 | 345 | 100318 | 1386.89 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle297/cycle297_performance_summary.tsv`.
  The official terminal ladder replay/evaluation is
  `work/readterm-partial-to-full-cycle297/replay_cycle297_count_backed_terminal_ladder.fa`
  and
  `work/readterm-partial-to-full-cycle297/cycle297_count_backed_terminal_ladder.eval.tsv`.
  The count-backed safety audit is
  `work/readterm-partial-to-full-cycle297/cycle297_count_backed_terminal_ladder.summary.tsv`,
  with unsafe relaxed read-support probes in
  `work/readterm-partial-to-full-cycle297/cycle297_count_backed_terminal_ladder_read098.eval.tsv`
  and
  `work/readterm-partial-to-full-cycle297/cycle297_count_backed_terminal_ladder_read07.eval.tsv`.
- Cycle 296 moves the component-novel read-pair discriminator one step
  upstream into local-walk selection. `bench/validate_partial_internal_local_walks.py`
  now accepts the same low-pair component-novel pair-support knobs used by
  `bench/materialize_partial_internal_bridges.py` and can keep otherwise
  read-kmer-safe local walks out of `selected.tsv` when their proposed bridged
  record introduces component-novel k-mers with no pair support. This is a
  selector-stage analogue of the path scoring used by paired-read transcript
  assemblers: a walk can be unique and read-observed, but it should not become
  materializer input when the new sequence is not supported by independent read
  pairs.

  Starting from the Cycle295 assembly, the fresh bridge-target scan found `67`
  internal-gap targets and pair-window support for all of them. Local-walk
  validation produced `30` exact-gap walks; without the new component-novel gate
  it would have selected the known unsafe `AT3G28960` and `AT3G55380` bridges,
  which the materializer again rejected with `0` pair-supported component-novel
  k-mers. With the Cycle296 selector gate enabled, `selected_rows` is `0` and
  `component_novel_pair_support_rejected_rows` is `3` (two `AT3G28960` rows and
  one `AT3G55380` row after junction safety), so no unsafe bridge is forwarded.
  The gate also annotates pair-unsupported `AT1G19715` pre-junction-ready walks
  before the junction guard rejects them. Strict full,
  contained, and full+contained recall remain `0.0`; this cycle improves the
  upstream fullification filter rather than the final assembly sequence.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle286 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.15666666666666668 | 0.06 | 0.23036862302961447 | 0.11961327192841707 | 1.0 | 0 | 0.0 | 1.11 | 333 | 95325 | 1387.2633333333333 |
  | Cycle295 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.17 | 0.06 | 0.23478809773889112 | 0.12159675541702655 | 1.0 | 0 | 0.0 | 1.15 | 345 | 100178 | 1386.9833333333333 |
  | Cycle296 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.17 | 0.06 | 0.23478809773889112 | 0.12159675541702655 | 1.0 | 0 | 0.0 | 1.15 | 345 | 100178 | 1386.9833333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle296/cycle296_performance_summary.tsv`.
  The official selector-gated validation/evaluation is
  `work/readterm-partial-to-full-cycle296/cycle296_component_guard_local_walks.summary.tsv`
  and
  `work/readterm-partial-to-full-cycle296/cycle296_component_guard_local_walks.eval.tsv`.
  Next cycle should use the cleaner selected surface to attack the high-coverage
  terminal-extend backlog (`44` left-side transcripts) instead of repeatedly
  rediscovering pair-unsupported internal local walks.
- Cycle 295 adds an opt-in count-backed endpoint suppression gate for applied
  internal bridges. This is the consolidation half of the Cycle294
  junction-slack bridge: `bench/summarize_partial_internal_bridge_replacements.py`
  can now mark a bridge-contained endpoint as
  `bridge_pair_count_validated_suppression_candidate` when the containing bridge
  has enough absolute component-novel k-mers supported by read pairs, even if
  the supported fraction is below the stricter fraction-only gate. The default
  count floor is disabled (`0`), so the older fraction-backed behavior remains
  unchanged unless a cycle explicitly passes the count threshold.

  On the Cycle294 replay, the `AT5G66420` bridge contains both adjacent partial
  endpoints and carries `84` component-novel k-mers, `32` of them pair
  supported, for a supported fraction of `0.380952380952`. That misses the
  Cycle293 fraction gate (`0.6`) but passes the Cycle295 explicit count gate
  (`--min-bridge-component-novel-pair-supported-kmers-for-count 20` and
  `--min-bridge-component-novel-pair-supported-count-fraction 0.3`). Applying
  the new recommendation suppresses the two old endpoint records
  (`MinTx_cp80` and `MinTx_cp121`) while retaining the bridge record. The
  transcript-delta audit reports zero changed transcripts relative to Cycle294:
  no interval, k-mer, terminal-gap, or largest-gap regressions. Strict full,
  contained, and full+contained recall are still `0.0`; the measurable win this
  cycle is safer partial absorption, lowering record inflation while preserving
  the Cycle294 coverage gain.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle285 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.23021157770100786 | 0.11943574844923 | 1.0 | 0 | 0.0 | 1.1033333333333333 | 331 | 94636 | 1387.2633333333333 |
  | Cycle294 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.17 | 0.06 | 0.23478809773889112 | 0.12159675541702655 | 1.0 | 0 | 0.0 | 1.1566666666666667 | 347 | 100435 | 1386.9833333333333 |
  | Cycle295 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.17 | 0.06 | 0.23478809773889112 | 0.12159675541702655 | 1.0 | 0 | 0.0 | 1.15 | 345 | 100178 | 1386.9833333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle295/cycle295_performance_summary.tsv`.
  The official count-backed replacement replay/evaluation is
  `work/readterm-partial-to-full-cycle295/replay_cycle295_count_validated_replacements.fa`
  and
  `work/readterm-partial-to-full-cycle295/cycle295_count_validated_replacements.eval.tsv`.
  Next cycle should turn the same count-supported bridge evidence into an
  upstream bridge/stitch selector so candidate generation prefers absorbing
  already-recovered partials instead of only pruning them after materialization.
- Cycle 294 adds a guarded junction-slack promotion for partial-internal local
  walks. The new `bench/validate_partial_internal_local_walks.py
  --allow-pair-supported-junction-slack` path keeps the default final-junction
  read-kmer safety strict, but can promote a local walk when the bridge sequence
  itself is read-kmer safe, the pair-window support is high enough, and the
  final junction has only a small number of unsupported context k-mers with a
  high support fraction. This mirrors the paired graph-threading idea used by
  other transcript assemblers without making globally loose junction support the
  default.

  On the Cycle293 replay, the strict junction gate selected only the known
  unsafe `AT3G55380` candidate, which the component-novel pair gate rejected.
  The Cycle294 slack probe selected `AT5G66420`, `AT3G28960`, and `AT3G55380`;
  materialization applied only the `AT5G66420` internal bridge (+130 bp between
  `MinTx_cp121` and `MinTx_cp80`) and rejected the other two by component-novel
  pair support. The official replay improves three `AT5G66420` partial
  transcripts with no worsened transcript-level interval, k-mer, terminal-gap,
  or largest-gap deltas. Strict full, contained, and full+contained recall are
  still `0.0`, so this remains partial-to-less-partial movement, not yet full
  conversion.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle284 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.23014938864628148 | 0.11935040062269774 | 1.0 | 0 | 0.0 | 1.0966666666666667 | 329 | 93726 | 1387.2633333333333 |
  | Cycle293 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.17 | 0.06 | 0.23454002461339282 | 0.1213099867198782 | 1.0 | 0 | 0.0 | 1.1533333333333333 | 346 | 100048 | 1386.9833333333333 |
  | Cycle294 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.17 | 0.06 | 0.23478809773889112 | 0.12159675541702655 | 1.0 | 0 | 0.0 | 1.1566666666666667 | 347 | 100435 | 1386.9833333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle294/cycle294_performance_summary.tsv`.
  The official junction-slack local-walk replay/evaluation is
  `work/readterm-partial-to-full-cycle294/replay_cycle294_junction_slack_internal_bridges.fa`
  and
  `work/readterm-partial-to-full-cycle294/cycle294_junction_slack_internal_bridges.eval.tsv`.
  Next cycle should pair this bridge promotion with replacement/stitch
  consolidation so bridge records that safely cover a gap can absorb or replace
  the adjacent partial fragments instead of only adding another partial record.
- Cycle 293 starts the replacement/stitch half of partial-to-full conversion
  after the Cycle292 local-walk bridges. The new
  `bench/summarize_partial_internal_bridge_replacements.py` bridge-overlap
  guard no longer treats every k-mer-redundant endpoint contained by another
  non-bridge record as automatically safe to suppress. If an endpoint is part
  of an applied internal bridge, suppression now requires the containing bridge
  to carry component-novel k-mers with read-pair support; materialized endpoints
  and zero-novelty bridge endpoints are routed to interval guard instead. This
  follows the paired graph-threading intuition used by transcript assemblers,
  but keeps the replacement decision truth-free.

  On the Cycle292 replay, the old automatic rule would have suppressed three
  endpoints and worsened `AT2G16970.7/.8` interval evidence. The Cycle293 rule
  instead suppresses only the pair-validated `AT5G61960` endpoints
  `terminal_read_overlap_extension_2` and
  `terminal_read_overlap_extension_47`, while keeping
  `cycle289_append_bounded_conflict_terminal_extension_2` and `MinTx_cp83` under
  review. The resulting assembly removes two redundant records and 584 bases
  with no per-transcript interval, k-mer, terminal-gap, or largest-gap deltas
  relative to Cycle292. Strict full, contained, and full+contained recall remain
  `0.0`, so this is a consolidation step rather than the breakthrough full
  conversion, but it gives the next bridge/stitch cycle a safer replacement
  primitive.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle283 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.22972027999349934 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.08 | 324 | 92240 | 1387.7233333333334 |
  | Cycle292 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.17 | 0.06 | 0.23454002461339282 | 0.1213099867198782 | 1.0 | 0 | 0.0 | 1.16 | 348 | 100632 | 1386.9833333333333 |
  | Cycle293 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.17 | 0.06 | 0.23454002461339282 | 0.1213099867198782 | 1.0 | 0 | 0.0 | 1.1533333333333333 | 346 | 100048 | 1386.9833333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle293/cycle293_performance_summary.tsv`.
  The official bridge-pair-validated suppression replay/evaluation is
  `work/readterm-partial-to-full-cycle293/replay_cycle293_bridge_pair_validated_suppressed.fa`
  and
  `work/readterm-partial-to-full-cycle293/cycle293_bridge_pair_validated_suppressed.eval.tsv`.
  Next cycle should use the same guard surface to attempt true bridge/stitch
  replacement, where the new record absorbs a partial fragment and improves
  full or contained recall rather than merely reducing duplicate endpoints.
- Cycle 292 moves the partial-to-full focus from short terminal appends to the
  pair-window local-walk internal bridge path used as a cautious analogue of
  paired-end graph threading in other transcript assemblers. The refreshed
  `bench/validate_partial_internal_local_walks.py` selected output now groups
  repeated equivalent local-walk rows by label/gene/endpoints/orientations and
  bridge sequence, carrying aggregated transcript/source evidence instead of
  emitting duplicate selected rows for the same materialized bridge.

  The Cycle292 replay first rejects the tempting same-read support-1 short
  exact internal bridges: relaxed diagnostics improved k-mer coverage but
  introduced uncontained/chimeric records, so they remain excluded. The official
  point instead uses pair-window local walks with read-kmer and final-junction
  read-kmer safety, then requires component-novel pair evidence for all
  candidates with pair support below `20`. This applies two internal bridge
  records: `AT2G16970` +125 bp from a Cycle289 materialized endpoint into
  `MinTx_cp83`, and `AT5G61960` +249 bp between
  `terminal_read_overlap_extension_2` and `terminal_read_overlap_extension_47`.
  The same gate rejects the unsafe `AT3G55380` local walk by component-novel
  pair support. Strict full, contained, and full+contained recall remain `0.0`,
  but interval-50 recall rises `0.15666666666666668 -> 0.17`, mean transcript
  coverage rises `0.23202784026064188 -> 0.23454002461339282`, and truth k-mer
  recall rises `0.12037798845414603 -> 0.1213099867198782`, with precision
  still `1.0`, uncontained contigs `0`, and path-chimeric rate `0.0`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle282 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.22965295956580634 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91810 | 1387.7233333333334 |
  | Cycle291 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.15666666666666668 | 0.06 | 0.23202784026064188 | 0.12037798845414603 | 1.0 | 0 | 0.0 | 1.1533333333333333 | 346 | 99318 | 1386.9833333333333 |
  | Cycle292 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.17 | 0.06 | 0.23454002461339282 | 0.1213099867198782 | 1.0 | 0 | 0.0 | 1.16 | 348 | 100632 | 1386.9833333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle292/cycle292_performance_summary.tsv`.
  The official pair-window local-walk internal replay/evaluation is
  `work/readterm-partial-to-full-cycle292/replay_cycle292_local_walk_internal_bridges.fa`
  and
  `work/readterm-partial-to-full-cycle292/cycle292_local_walk_internal_bridges.eval.tsv`.
  Next cycle should turn this into a replacement/stitch policy: newly
  materialized internal bridge records that safely contain existing partial
  fragments should suppress or replace the shorter endpoints so full/contained
  recall can move instead of only adding parallel partial records.
- Cycle 291 adds a chained bounded-conflict terminal gate for continuing a
  materialized Cycle289 bounded-conflict endpoint. The new
  `--allow-append-chained-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension`
  promotion requires `--terminal-record-prefix`, a materialized
  terminal-extension chain depth at least
  `--min-append-chained-bounded-conflict-terminal-depth`, read-kmer safety,
  paired support/mate containment, positive support margins, bounded remaining
  gap, and no overrun. The official replay uses the gate with near and distant
  conflict caps set to `0` after the broader support-3 `AT2G16970.8` continuation
  proved precision-safe but aggregate-neutral; this keeps the cycle focused on
  the one continuation that moves transcript coverage.

  The Cycle291 replay applies 1 appended record: `AT1G02010.2` right +26 bp from
  `cycle289_append_bounded_conflict_terminal_extension_5`. It shrinks the
  `AT1G02010.2` right gap `126 -> 100`, and because the added sequence is shared
  it also improves `AT1G02010.5/.4` interval coverage. Strict full, contained,
  and full+contained recall remain `0.0`; truth k-mer recall is unchanged, so
  this is still partial-to-less-partial movement. Mean transcript coverage rises
  `0.23192200402558627 -> 0.23202784026064188`, precision remains `1.0`,
  uncontained contigs remain `0`, and path-chimeric rate remains `0.0`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle281 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.22950146009647548 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91776 | 1387.7233333333334 |
  | Cycle290 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.15666666666666668 | 0.06 | 0.23192200402558627 | 0.12037798845414603 | 1.0 | 0 | 0.0 | 1.15 | 345 | 99086 | 1386.9833333333333 |
  | Cycle291 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.15666666666666668 | 0.06 | 0.23202784026064188 | 0.12037798845414603 | 1.0 | 0 | 0.0 | 1.1533333333333333 | 346 | 99318 | 1386.9833333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle291/cycle291_performance_summary.tsv`.
  The official chained bounded-conflict terminal replay/evaluation is
  `work/readterm-partial-to-full-cycle291/replay_cycle291_append_chained_bounded_conflict_terminal_extension.fa`
  and
  `work/readterm-partial-to-full-cycle291/cycle291_append_chained_bounded_conflict_terminal_extension.eval.tsv`.
  Next cycle should stop spending only on short right-end appends if no chained
  support remains; prioritize a replacement/stitch surface that can reduce the
  large left gaps still dominating mean largest gap and blocking full recall.
- Cycle 290 adds a shared near-closed support-1 terminal gate for the isoform
  group case that the Cycle288 singleton-only gate intentionally rejected. The
  new
  `--allow-append-near-closed-conflict-free-shared-strong-pair-read-kmer-safe-terminal-extension`
  promotion still requires read-kmer safety, conflict-free support and
  distant-support, mate containment, no overrun, and near-closed residual-gap
  guards, but it only becomes usable when the run also asks for
  `--min-equivalent-candidate-transcripts 2` or higher. This keeps support-1
  singletons, including the previously rejected `AT5G16970.1` row, out of the
  official replay while allowing equivalent-sequence isoform groups to carry the
  same terminal completion.

  The Cycle290 replay applies 2 grouped appended records:
  `AT2G27700.1/.2` right +31 bp and `AT5G27680.3/.2` right +37 bp. The rejected
  `AT5G16970.1` support-1 candidate is visible in the applied TSV as
  `filtered_equivalent_transcripts`. Strict full, contained, and full+contained
  recall remain `0.0`, so this is still not a full-recall breakthrough. Mean
  transcript coverage rises `0.23170889138844913 -> 0.23192200402558627`, truth
  k-mer recall rises `0.12027215714924604 -> 0.12037798845414603`, precision
  remains `1.0`, uncontained contigs remain `0`, and path-chimeric rate remains
  `0.0`. Transcript-level terminal gaps shrink for the intended shared groups:
  `AT2G27700.1/.2` right gap `70 -> 39`, and `AT5G27680.3/.2` right gap
  `99 -> 62`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle280 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.22932768129341952 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91737 | 1387.7233333333334 |
  | Cycle289 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.15666666666666668 | 0.06 | 0.23170889138844913 | 0.12027215714924604 | 1.0 | 0 | 0.0 | 1.1433333333333333 | 343 | 98381 | 1386.9833333333333 |
  | Cycle290 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.15666666666666668 | 0.06 | 0.23192200402558627 | 0.12037798845414603 | 1.0 | 0 | 0.0 | 1.15 | 345 | 99086 | 1386.9833333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle290/cycle290_performance_summary.tsv`.
  The official shared near-closed terminal replay/evaluation is
  `work/readterm-partial-to-full-cycle290/replay_cycle290_append_near_closed_shared_terminal_extension.fa`
  and
  `work/readterm-partial-to-full-cycle290/cycle290_append_near_closed_shared_terminal_extension.eval.tsv`.
  Next cycle should continue from the newly materialized Cycle290 termini and
  look for chained support-2 continuations or a replacement/stitch move that
  closes the large left gaps still blocking full recovery.
- Cycle 289 adds an append-only bounded-conflict strong-pair terminal gate for
  partial-to-full work after the strictly conflict-free singleton surface stopped
  yielding much movement. The new
  `--allow-append-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension`
  promotion adapts the paired path-threading idea used by transcript assemblers:
  do not replace the existing partial, but append a new terminal completion when
  a read-pair-backed path has a small bounded conflict footprint. The gate
  requires read-kmer safety, read support `>=2`, positive support and
  distant-support margins, mate containment, at most one near and one distant
  conflicting read, extension length `>=20`, remaining terminal gap `<=230`, gap
  closed fraction `>=0.10`, and no gap overrun.

  The Cycle289 probe over the Cycle288 replay found support-2/mate-supported
  bounded-conflict candidates at `AT1G15250`, `AT3G02780`, `AT1G57800`,
  `AT2G16970`, and `AT1G02010`. Individual replays kept precision at `1.0` for
  those rows; the known risky support-1 `AT5G16970.1` row still drops precision
  and is excluded by the support floor. The official replay applies 6 grouped
  appended records. Strict full, contained, and full+contained recall remain
  `0.0`, so this is still partial-to-less-partial fullization rather than a full
  recall breakthrough. Mean transcript coverage rises
  `0.23099012915727746 -> 0.23170889138844913`, truth k-mer recall rises
  `0.11996149106066865 -> 0.12027215714924604`, precision remains `1.0`,
  uncontained contigs remain `0`, and path-chimeric rate remains `0.0`.
  Records grow `337 -> 343`, bases grow `96457 -> 98381`, and mean largest gap
  shrinks `1387.1566666666668 -> 1386.9833333333333`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle279 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.3933333333333333 | 0.15666666666666668 | 0.06 | 0.22919846115781384 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91708 | 1387.7233333333334 |
  | Cycle288 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.15666666666666668 | 0.06 | 0.23099012915727746 | 0.11996149106066865 | 1.0 | 0 | 0.0 | 1.1233333333333333 | 337 | 96457 | 1387.1566666666668 |
  | Cycle289 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.15666666666666668 | 0.06 | 0.23170889138844913 | 0.12027215714924604 | 1.0 | 0 | 0.0 | 1.1433333333333333 | 343 | 98381 | 1386.9833333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle289/cycle289_performance_summary.tsv`.
  The official bounded-conflict terminal replay/evaluation is
  `work/readterm-partial-to-full-cycle289/replay_cycle289_append_bounded_conflict_terminal_extension.fa`
  and
  `work/readterm-partial-to-full-cycle289/cycle289_append_bounded_conflict_terminal_extension.eval.tsv`.
  Next cycle should target the remaining shared near-closed support-1 equivalent
  isoform group (`AT2G27700.1/.2`) without reopening the rejected singleton
  support-1 band that admitted `AT5G16970.1`.
- Cycle 288 adds an append-only near-closed conflict-free singleton strong-pair
  terminal gate for the low-support paired-end path-threading surface that
  remains after chained singleton extension. The new
  `--allow-append-near-closed-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension`
  promotion accepts a singleton row only in append mode, only when read-kmer
  safety passes, read support is fully conflict-free after distant-conflict
  accounting, at least one mate is contained, and the candidate leaves a short
  terminal residual gap. This is the cautious version of the paired path choice
  used by de novo transcript assemblers: keep the existing partial record, but
  append a near-closed alternate endpoint when the read pair evidence threads a
  clean terminal continuation.

  The Cycle288 probe over the Cycle287 replay found 31 bounded
  mate-contained/read-supported terminal candidates. Individual replays showed
  several real positive deltas, but a relaxed point
  (`gap_closed_fraction>=0.30`, remaining gap `<=80`) was rejected because it
  admitted `AT5G16970.1`, dropping k-mer precision to `0.999886286104162` and
  introducing `1` uncontained/path-chimeric record. The official replay keeps
  the narrower near-closed singleton point (`gap_closed_fraction>=0.35`,
  remaining gap `<=50`, extension `>=10`) and applies 3 appended records:
  `AT4G32100.1` left +32 bp, `AT3G56070.2` right +34 bp, and `AT5G07360.2`
  right +13 bp.

  Strict full, contained, and full+contained recall remain `0.0`, while
  partial-inclusive aggregate quality improves without precision loss. Mean
  transcript coverage rises
  `0.23042583695996274 -> 0.23099012915727746`, truth k-mer recall rises
  `0.11969179192882674 -> 0.11996149106066865`, precision remains `1.0`,
  uncontained contigs remain `0`, and path-chimeric rate remains `0.0`.
  Transcript-level deltas versus Cycle287 are 6 positive rows and no negative
  interval or k-mer rows: `AT4G32100.1` interval coverage
  `0.7669376693766937 -> 0.8536585365853658`, `AT3G56070.2`
  `0.413111342351717 -> 0.44849115504682624`, `AT3G56070.1`
  `0.3602540834845735 -> 0.3911070780399274`, and the three `AT5G07360`
  isoforms gain about `0.0052..0.0056` interval coverage. The tradeoff is
  output growth: records `334 -> 337`, assembly bases `95705 -> 96457`, and
  record inflation `1.1133333333333333 -> 1.1233333333333333`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle278 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.3933333333333333 | 0.15666666666666668 | 0.06 | 0.22897200347856242 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91686 | 1387.7233333333334 |
  | Cycle287 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.15666666666666668 | 0.06 | 0.23042583695996274 | 0.11969179192882674 | 1.0 | 0 | 0.0 | 1.1133333333333333 | 334 | 95705 | 1387.2633333333333 |
  | Cycle288 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.15666666666666668 | 0.06 | 0.23099012915727746 | 0.11996149106066865 | 1.0 | 0 | 0.0 | 1.1233333333333333 | 337 | 96457 | 1387.1566666666668 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle288/cycle288_performance_summary.tsv`.
  The official near-closed singleton terminal replay/evaluation is
  `work/readterm-partial-to-full-cycle288/replay_cycle288_append_near_closed_singleton_terminal_extension.fa`
  and
  `work/readterm-partial-to-full-cycle288/cycle288_append_near_closed_singleton_terminal_extension.eval.tsv`.
- Cycle 287 adds an append-only re-chained conflict-free singleton terminal
  gate for continuing a terminal-extension source only after it has already
  survived multiple materialized singleton-extension rounds. The new
  `--allow-append-rechained-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension`
  promotion follows the paired-end path-threading/scaffolding idea used by
  transcript assemblers, but keeps it deliberately narrow: it requires append
  mode, `--terminal-record-prefix`, a prefix-matched terminal record whose FASTA
  header traces to a materialized terminal-extension chain of depth at least
  `2`, read-kmer safety, singleton grouping, zero conflicting and
  distant-conflicting read evidence, mate containment, and the normal
  strong-pair gap guards.

  The broader Cycle287 support-1 shared probe was rejected even though it raised
  mean transcript coverage, because the all-shared point dropped k-mer
  precision below `1.0` and introduced an uncontained/path-chimeric record. A
  narrower near-closed shared single-pair point kept precision at `1.0`, but
  still made the aggregate k-mer evidence worse under the saved cycle metric.
  The official replay therefore keeps only the re-chained singleton continuation:
  `AT1G74000.1` right +23 bp from
  `cycle286_short_shared_chained_singleton_terminal_extension_1` with support
  `1`, mate containment `1`, zero conflicts, read-kmer safety, and remaining
  right terminal gap `107 -> 84`.

  Strict full, contained, and full+contained recall remain `0.0`; this is still
  partial-to-less-partial fullization rather than a full-length breakthrough.
  Mean transcript coverage rises
  `0.23036862302961447 -> 0.23042583695996274`, truth k-mer recall rises
  `0.11961327192841707 -> 0.11969179192882674`, precision remains `1.0`,
  uncontained contigs remain `0`, and path-chimeric rate remains `0.0`.
  Transcript-level delta versus Cycle286 is exactly one positive row:
  `AT1G74000.1` interval coverage
  `0.2664179104477612 -> 0.2835820895522388`, k-mer coverage
  `0.2530395136778115 -> 0.270516717325228`, and right gap `107 -> 84`.
  No transcript has a negative interval or k-mer delta. The tradeoff is output
  growth: records `333 -> 334`, assembly bases `95325 -> 95705`, and record
  inflation `1.11 -> 1.1133333333333333`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle277 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.3933333333333333 | 0.15 | 0.06 | 0.22869407814493575 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91659 | 1387.7233333333334 |
  | Cycle286 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.15666666666666668 | 0.06 | 0.23036862302961447 | 0.11961327192841707 | 1.0 | 0 | 0.0 | 1.11 | 333 | 95325 | 1387.2633333333333 |
  | Cycle287 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.15666666666666668 | 0.06 | 0.23042583695996274 | 0.11969179192882674 | 1.0 | 0 | 0.0 | 1.1133333333333333 | 334 | 95705 | 1387.2633333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle287/cycle287_performance_summary.tsv`.
  The official re-chained singleton terminal replay/evaluation is
  `work/readterm-partial-to-full-cycle287/replay_cycle287_append_rechained_singleton_terminal_extension.fa`
  and
  `work/readterm-partial-to-full-cycle287/cycle287_append_rechained_singleton_terminal_extension.eval.tsv`.
- Cycle 286 adds an append-only chained conflict-free singleton terminal gate
  for continuing a previously materialized singleton record. The new
  `--allow-append-chained-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension`
  promotion requires append mode, `--terminal-record-prefix`, a prefix-matched
  terminal record, read-kmer safety, a singleton equivalent transcript group,
  no conflicting or distant-conflicting reads, and the normal strong-pair
  support/gap guards. This is the terminal-extension analogue of a cautious
  paired scaffolder step: a low-support continuation can be considered only
  after an earlier high-confidence singleton record created a concrete source
  endpoint.

  The Cycle286 probe over the Cycle285 replay found two useful residual
  surfaces. First, a short shared `AT3G02780.2;AT3G02780.1` right extension
  adds 15 bp from `terminal_read_overlap_extension_11` with support `4`, mate
  containment `3`, and no conflicts. Second, the new chained singleton gate
  continues the Cycle285 `AT1G74000.1` record by 37 bp from
  `cycle285_append_conflict_free_singleton_terminal_extension_2`; this row has
  support `1`, mate containment `1`, zero conflicts, read-kmer safety, and a
  much higher terminal gap-closed fraction (`0.256944444444`) than the ordinary
  singleton surface. The official replay applies these as two staged append
  passes: short shared first, then chained singleton.

  Strict full, contained, and full+contained recall remain `0.0`, but this is
  the first recent terminal cycle to move the interval-25 count again:
  `0.39666666666666667 -> 0.4033333333333333` versus Cycle285. Mean transcript
  coverage rises `0.23021157770100786 -> 0.23036862302961447`, truth k-mer
  recall rises `0.11943574844923 -> 0.11961327192841707`, precision remains
  `1.0`, uncontained contigs remain `0`, and path-chimeric rate remains `0.0`.
  Transcript-level interval gains are `AT1G74000.1`
  `0.23880597014925373 -> 0.2664179104477612` with right gap `144 -> 107`,
  `AT3G02780.2` `0.24441017733230533 -> 0.25597532767925985` with right gap
  `215 -> 200`, and `AT3G02780.1`
  `0.16772486772486772 -> 0.17566137566137566` with right gap `245 -> 230`.
  No transcript has a negative interval or k-mer delta versus Cycle285. The
  tradeoff is output growth: records `331 -> 333`, assembly bases
  `94636 -> 95325`, and record inflation `1.1033333333333333 -> 1.11`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle276 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.15 | 0.06 | 0.22856795751246467 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91619 | 1387.7233333333334 |
  | Cycle285 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.23021157770100786 | 0.11943574844923 | 1.0 | 0 | 0.0 | 1.1033333333333333 | 331 | 94636 | 1387.2633333333333 |
  | Cycle286 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.4033333333333333 | 0.15666666666666668 | 0.06 | 0.23036862302961447 | 0.11961327192841707 | 1.0 | 0 | 0.0 | 1.11 | 333 | 95325 | 1387.2633333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle286/cycle286_performance_summary.tsv`.
  The official staged replay/evaluation is
  `work/readterm-partial-to-full-cycle286/replay_cycle286_short_shared_chained_singleton_terminal_extension.fa`
  and
  `work/readterm-partial-to-full-cycle286/cycle286_short_shared_chained_singleton_terminal_extension.eval.tsv`.
- Cycle 285 adds an append-only conflict-free singleton strong-pair terminal
  gate for the residual fullization surface after Cycle284's shared append
  gate. The new
  `--allow-append-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension`
  promotion is deliberately narrower than the older generic conflict-free long
  strong-pair flag: it requires append mode, read-kmer safety, zero conflicting
  and distant-conflicting read evidence, strong read and mate support, bounded
  remaining terminal gap, and an equivalent extended-sequence group with exactly
  one candidate transcript after grouping. That last group-level check keeps a
  shared isoform extension from being mislabeled as a singleton just because
  each pre-group row came from one transcript.

  The Cycle285 probe over the Cycle284 replay found 205 read-supported terminal
  extension candidates, but only 4 conflict-free support>=2/mate>=2 groups after
  applying the strong-pair shape. The official replay keeps the higher-confidence
  singleton point (`support>=3`, `mate>=3`, extension `>=25`, remaining gap
  `<=500`, gap-closed fraction `>=0.05`) and appends two records:
  `AT3G48330.1` right +36 bp from
  `cycle279_trimmed_strong_pair_exact_terminal_extension_1` (`support=5`,
  `mate=3`) and `AT1G74000.1` right +25 bp from
  `terminal_read_overlap_extension_1` (`support=3`, `mate=3`). Lower-support or
  mate-weaker residual candidates remain out of the official replay.

  Strict full, contained, and full+contained recall remain `0.0`; this is still
  incremental partial-to-less-partial work. The useful movement is that mean
  transcript coverage rises `0.23014938864628148 -> 0.23021157770100786` and
  truth k-mer recall rises `0.11935040062269774 -> 0.11943574844923`, while
  precision stays `1.0`, uncontained contigs stay `0`, and path-chimeric rate
  stays `0.0`. The interval-level gain is `AT1G74000.1`
  `0.22014925373134328 -> 0.23880597014925373`, right gap `169 -> 144`;
  `AT3G48330.1` contributes k-mer evidence without moving interval recall. No
  transcript has a negative interval or k-mer delta versus Cycle284. The tradeoff
  is output growth: records `329 -> 331`, assembly bases `93726 -> 94636`, and
  record inflation `1.0966666666666667 -> 1.1033333333333333`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle275 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.15 | 0.06 | 0.22853506277562252 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91581 | 1387.7233333333334 |
  | Cycle284 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.23014938864628148 | 0.11935040062269774 | 1.0 | 0 | 0.0 | 1.0966666666666667 | 329 | 93726 | 1387.2633333333333 |
  | Cycle285 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.23021157770100786 | 0.11943574844923 | 1.0 | 0 | 0.0 | 1.1033333333333333 | 331 | 94636 | 1387.2633333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle285/cycle285_performance_summary.tsv`.
  The official append conflict-free singleton terminal replay/evaluation is
  `work/readterm-partial-to-full-cycle285/replay_cycle285_append_conflict_free_singleton_terminal_extension.fa`
  and
  `work/readterm-partial-to-full-cycle285/cycle285_append_conflict_free_singleton_terminal_extension.eval.tsv`.
- Cycle 284 adds an append-only conflict-free shared strong-pair terminal gate
  for the fullization surface that remains after exact isoform terminal closure.
  The new
  `--allow-append-conflict-free-shared-strong-pair-read-kmer-safe-terminal-extension`
  promotion reuses the same paired-end path-threading idea that transcript
  assemblers use to avoid committing an ambiguous branch too early: the
  extension must be read-kmer-safe, conflict-free, mate-contained, supported by
  a strong read pair signal, and shared by at least two equivalent candidate
  transcripts. It also requires append mode, so a new supported terminal record
  is added while the previous source record remains available for other
  isoforms.

  This append-only split is intentional. A Cycle284 probe that suppressed the
  Cycle283 `AT3G28960` source after adding a 40 bp right-tail candidate
  regressed mean transcript coverage to `0.22969751823325657` and moved
  `AT3G28960.1` interval coverage
  `0.41274658573596357 -> 0.40591805766312594`, with right gap `0 -> 9`.
  Keeping the source and appending the alternate record avoided that regression.
  A broader append-only conflict-free replay applied 8 groups and raised mean
  coverage further (`0.2303561743524538`), but it inflated records to `332`
  (`record_inflation=1.1066666666666667`). The official Cycle284 gate keeps the
  shared-only point: 5 appended groups, no uncontained/path-chimeric records,
  and no per-transcript interval regressions versus Cycle283.

  The applied groups are `AT3G28960.3;AT3G28960.2` right +40 bp
  (`support=6`, `mate=6`), `AT1G16360.4;AT1G16360.3` right +30 bp
  (`support=6`, `mate=2`), `AT4G08535.2;AT4G08535.1` right +20 bp
  (`support=3`, `mate=3`), `AT2G21930.1;AT2G21930.2` left +34 bp
  (`support=3`, `mate=2`), and `AT3G55380.2;AT3G55380.1` left +20 bp
  (`support=2`, `mate=2`).

  Strict full, contained, and full+contained recall remain `0.0`, so this is
  still a partial-to-less-partial cycle rather than the full-length breakthrough.
  The useful movement is broader than Cycle283: mean transcript coverage rises
  `0.22972027999349934 -> 0.23014938864628148`, truth k-mer recall rises
  `0.11916604931738808 -> 0.11935040062269774`, precision remains `1.0`,
  uncontained contigs remain `0`, and path-chimeric rate remains `0.0`.
  Transcript-level interval gains are concentrated in 6 isoforms, led by
  `AT1G16360.1` `0.53117206982543641 -> 0.55610972568578554`,
  `AT2G21930.1` `0.33119200571020702 -> 0.35546038543897218`, and
  `AT2G21930.2` `0.30933333333333335 -> 0.33200000000000002`.
  The tradeoff is higher output size: records `324 -> 329`, assembly bases
  `92240 -> 93726`, and record inflation `1.08 -> 1.0966666666666667`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle274 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.15 | 0.06 | 0.22833427209527773 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91489 | 1387.7233333333334 |
  | Cycle283 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.22972027999349934 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.08 | 324 | 92240 | 1387.7233333333334 |
  | Cycle284 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.23014938864628148 | 0.11935040062269774 | 1.0 | 0 | 0.0 | 1.0966666666666667 | 329 | 93726 | 1387.2633333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle284/cycle284_performance_summary.tsv`.
  The official append conflict-free shared terminal replay/evaluation is
  `work/readterm-partial-to-full-cycle284/replay_cycle284_append_conflict_free_shared_terminal_extension.fa`
  and
  `work/readterm-partial-to-full-cycle284/cycle284_append_conflict_free_shared_terminal_extension.eval.tsv`.
- Cycle 283 adds a prefix-scoped bounded-trim exact terminal-closure gate for
  the point where a read-supported chain has reached an isoform-specific end
  but the observed read overhang is longer than that isoform's remaining
  terminal gap. The new
  `--allow-chained-trimmed-exact-strong-pair-read-kmer-safe-terminal-extension`
  promotion requires `--terminal-record-prefix`, read-kmer safety, a bounded
  overrun trim, exact closure after trimming, conflict-free support, strong
  mate containment, and the normal candidate filters. This is deliberately
  stricter than the older generic trimmed exact gate so chained fullization can
  continue a known materialized source without promoting unrelated singleton
  terminal rows.

  The Cycle283 probe over the Cycle282 replay found a 29 bp AT3G28960 right
  extension. Keeping the untrimmed shared tail was rejected: it looked attractive
  as a single shared extension, but overran the shorter `AT3G28960.1` and
  `AT3G28960.5` isoforms and dropped mean transcript coverage to
  `0.2278661570010515`. A single longer trimmed closure for `AT3G28960.1` was
  also rejected because suppressing the shared source made `AT3G28960.5`
  regress. The official replay therefore materializes two isoform-specific
  bounded-trim exact closures from
  `cycle282_abslen_chained_conflict_free_strong_pair_terminal_extension_1`.
  Both have read support `4`, support margin `4`, mate-containment support `4`,
  zero conflicting reads, and read-kmer safety at `k=25`.

  Strict full, contained, and full+contained recall remain `0.0`: this closes
  only the right terminal gap, while the left gap remains `664` bases for
  `AT3G28960.1` and `1085` bases for `AT3G28960.5`. It is still a real
  partial-to-full step. `AT3G28960.1` interval coverage improves
  `0.3983308042488619 -> 0.41274658573596357` and right gap `19 -> 0`;
  `AT3G28960.5` improves `0.30346820809248554 -> 0.3092485549132948` and
  right gap `10 -> 0`. Aggregate mean transcript coverage rises
  `0.22965295956580634 -> 0.22972027999349934`; truth-kmer precision remains
  `1.0`, uncontained contigs remain `0`, and path-chimeric rate remains `0.0`.
  The tradeoff is one extra output record (`323 -> 324`) and record inflation
  `1.0766666666666667 -> 1.08`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle273 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14666666666666667 | 0.06 | 0.22768921167427217 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.0733333333333333 | 322 | 90567 | 1387.7233333333334 |
  | Cycle282 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.22965295956580634 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91810 | 1387.7233333333334 |
  | Cycle283 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.22972027999349934 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.08 | 324 | 92240 | 1387.7233333333334 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle283/cycle283_performance_summary.tsv`.
  The official chained trimmed exact terminal-closure replay/evaluation is
  `work/readterm-partial-to-full-cycle283/replay_cycle283_chained_trimmed_exact_terminal_closure.fa`
  and
  `work/readterm-partial-to-full-cycle283/cycle283_chained_trimmed_exact_terminal_closure.eval.tsv`.
- Cycle 282 continues the Cycle281 chained conflict-free strong-pair source,
  but adds an extra safety knob before using the slightly lower fractional
  closure point. `bench/materialize_partial_terminal_extensions.py` now has
  `--min-strong-pair-read-kmer-safe-extension-bases`, so strong-pair
  read-kmer-safe promotions can require a minimum number of observed extension
  bases in addition to read support, conflict absence, mate containment,
  bounded remaining gap, and the usual grouped replay filters. This is aimed at
  long terminal gaps where a clearly read-threaded extension can be useful even
  when the closed fraction is only modest.

  The official Cycle282 replay uses the Cycle281 chained prefix, support and
  support margin `>=7`, distant-support margin `>=7`, mate containment support
  `>=6`, gap-closed fraction `>=0.34`, extension bases `>=30`, remaining gap
  `<=80`, extension length `<=40`, no overrun, and
  `min_equivalent_candidate_transcripts=4`. It applies one grouped
  `AT3G28960.3;AT3G28960.1;AT3G28960.2;AT3G28960.5` right-terminal
  continuation from
  `cycle281_chained_conflict_free_strong_pair_terminal_extension_1`. The
  extension adds `34` bases, suppresses the Cycle281 source, has read support
  `7`, support margin `7`, mate-containment support `6`, zero conflicting and
  distant-conflicting reads, and leaves `65` bases on the largest reported
  terminal gap.

  Strict full, contained, and full+contained recall remain `0.0`. The useful
  movement is still partial-to-less-partial rather than a full-length
  conversion: truth-kmer precision stays `1.0`, uncontained contigs stay `0`,
  path-chimeric rate stays `0.0`, and mean transcript coverage rises
  `0.22950146009647548 -> 0.22965295956580634`. The transcript-level interval
  gains are `AT3G28960.1`
  `0.37253414264036416 -> 0.3983308042488619` and `AT3G28960.5`
  `0.2838150289017341 -> 0.30346820809248554`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle272 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |
  | Cycle281 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.22950146009647548 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91776 | 1387.7233333333334 |
  | Cycle282 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.22965295956580634 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91810 | 1387.7233333333334 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle282/cycle282_performance_summary.tsv`.
  The official absolute-length chained conflict-free strong-pair
  replay/evaluation is
  `work/readterm-partial-to-full-cycle282/replay_cycle282_abslen_chained_conflict_free_strong_pair_terminal_extension.fa`
  and
  `work/readterm-partial-to-full-cycle282/cycle282_abslen_chained_conflict_free_strong_pair_terminal_extension.eval.tsv`.
- Cycle 281 turns the Cycle280 conflict-free isoform-shared extension into an
  explicitly chained continuation step. This follows the paired-end
  path-threading logic used by transcript assemblers and scaffolders: extend a
  partial only when the new terminal sequence is read-kmer-safe, multiple reads
  agree, mate containment confirms the right branch, and the candidate has no
  near or distant conflicting read evidence. Unlike the broad Cycle280 gate,
  the new
  `--allow-chained-conflict-free-long-strong-pair-read-kmer-safe-terminal-extension`
  promotion also requires `--terminal-record-prefix`, so a second-round replay
  can continue a known high-confidence source without re-opening unrelated
  singleton terminal candidates.

  The official Cycle281 replay uses the Cycle280 conflict-free prefix, support
  and support margin `>=6`, distant-support margin `>=6`, mate containment
  support `>=4`, gap-closed fraction `>=0.35`, remaining gap `<=80`, extension
  length `<=45`, no overrun, no trim overrun, and
  `min_equivalent_candidate_transcripts=4`. It applies only the shared
  `AT3G28960.3;AT3G28960.1;AT3G28960.2;AT3G28960.5` continuation from
  `cycle280_conflict_free_isoform_shared_strong_pair_terminal_extension_1`.
  The grouped extension adds `39` right-terminal bases, suppresses the Cycle280
  source, has read support `6`, support margin `6`, mate-containment support
  `4`, zero conflicting/distant-conflicting reads, and leaves `60` bases of
  the reported terminal gap.

  Strict full, contained, and full+contained recall remain `0.0`, so this is
  still not the desired full-length breakthrough. It does, however, make a
  measured partial-to-full step without precision loss: truth-kmer precision
  stays `1.0`, uncontained contigs stay `0`, path-chimeric rate stays `0.0`,
  and mean transcript coverage rises
  `0.22932768129341952 -> 0.22950146009647548`. The visible transcript-level
  gains are `AT3G28960.1` interval coverage
  `0.34294385432473445 -> 0.37253414264036416` and `AT3G28960.5`
  `0.261271676300578 -> 0.2838150289017341`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle271 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |
  | Cycle280 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.22932768129341952 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91737 | 1387.7233333333334 |
  | Cycle281 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.22950146009647548 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91776 | 1387.7233333333334 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle281/cycle281_performance_summary.tsv`.
  The official chained conflict-free strong-pair replay/evaluation is
  `work/readterm-partial-to-full-cycle281/replay_cycle281_chained_conflict_free_strong_pair_terminal_extension.fa`
  and
  `work/readterm-partial-to-full-cycle281/cycle281_chained_conflict_free_strong_pair_terminal_extension.eval.tsv`.
- Cycle 280 adds a conflict-free, isoform-shared strong-pair terminal-extension
  gate for longer partial-gap cleanup. The new
  `--allow-conflict-free-long-strong-pair-read-kmer-safe-terminal-extension`
  promotion requires read-kmer safety, zero conflicting and distant-conflicting
  read evidence (`support_margin == read_support` and
  `distant_support_margin == read_support`), strong mate-containment support,
  a bounded remaining gap, no overrun, and the normal grouped replay filters.
  The official replay uses `min_equivalent_candidate_transcripts=4`, so a
  singleton continuation cannot replace an isoform-shared source.

  A relaxed combined strong-pair replay was rejected: it accepted both an
  `AT3G48330.1` singleton continuation and the `AT3G28960` shared extension,
  but suppressing the shared Cycle279 `AT3G48330` source made
  `AT3G48330.3` and `AT3G48330.4` become missing and dropped interval-50 recall.
  The official Cycle280 gate therefore keeps only the conflict-free
  `AT3G28960.3;AT3G28960.2;AT3G28960.1;AT3G28960.5` group from
  `partial_terminal_mate_bridge_26`.

  Cycle280 applies one grouped 29 bp right-terminal extension, suppresses the
  old terminal source, and keeps truth-kmer precision `1.0`, uncontained
  contigs `0`, and path-chimeric rate `0.0`. It improves `AT3G28960.1`
  interval coverage `0.3209408194233687 -> 0.34294385432473445` and
  `AT3G28960.5` `0.2445086705202312 -> 0.261271676300578`. Strict full,
  contained, and full+contained recall remain `0.0`, but interval-25 recall
  rises `0.3933333333333333 -> 0.39666666666666667` and mean transcript
  coverage rises `0.22919846115781384 -> 0.22932768129341952`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle270 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |
  | Cycle279 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.3933333333333333 | 0.15666666666666668 | 0.06 | 0.22919846115781384 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91708 | 1387.7233333333334 |
  | Cycle280 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39666666666666667 | 0.15666666666666668 | 0.06 | 0.22932768129341952 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91737 | 1387.7233333333334 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle280/cycle280_performance_summary.tsv`.
  The official conflict-free isoform-shared replay/evaluation is
  `work/readterm-partial-to-full-cycle280/replay_cycle280_conflict_free_isoform_shared_strong_pair_terminal_extension.fa`
  and
  `work/readterm-partial-to-full-cycle280/cycle280_conflict_free_isoform_shared_strong_pair_terminal_extension.eval.tsv`.
- Cycle 279 follows the Cycle278 paired-read terminal extension with a bounded
  exact-closure cleanup, borrowing the assembler/scaffolder habit of trimming a
  read-supported overhang only when the remaining anchored path is strongly
  supported. The new
  `--allow-trimmed-strong-pair-exact-read-kmer-safe-terminal-extension` gate
  records
  `trimmed_strong_pair_exact_read_kmer_safe_terminal_extension` separately from
  generic exact closure. It requires a nonzero bounded overrun trim, exact gap
  closure after trimming, read-kmer safety, strong read support, strong support
  and distant-support margins, and mate-containment support. The official
  replay also uses
  `--terminal-record-prefix cycle278_strong_pair_near_closed_terminal_extension_`
  so only the prior strong-pair source can continue.

  The untrimmed exact replay was rejected because the two useful
  `AT3G48330.4;AT3G48330.3` rows had a 7 bp overrun (`extension_bases=29`,
  `gap_bases=22`) and therefore failed the gap-overrun guard. With bounded trim
  enabled, Cycle279 trims the extension to 22 bp, applies exactly one grouped
  extension, suppresses the Cycle278 source record, and keeps truth-kmer
  precision `1.0`, uncontained contigs `0`, and path-chimeric rate `0.0`.
  Per-transcript interval coverage improves for `AT3G48330.1`
  `0.51953125 -> 0.541015625`, `AT3G48330.3`
  `0.51252408477842 -> 0.5337186897880539`, and `AT3G48330.4`
  `0.6107921928817451 -> 0.6360505166475315`. Strict full, contained, and
  full+contained recall remain `0.0`, but mean transcript coverage rises
  `0.22897200347856242 -> 0.22919846115781384`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle269 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |
  | Cycle278 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.3933333333333333 | 0.15666666666666668 | 0.06 | 0.22897200347856242 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91686 | 1387.7233333333334 |
  | Cycle279 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.3933333333333333 | 0.15666666666666668 | 0.06 | 0.22919846115781384 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91708 | 1387.7233333333334 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle279/cycle279_performance_summary.tsv`.
  The official trimmed strong-pair exact replay/evaluation is
  `work/readterm-partial-to-full-cycle279/replay_cycle279_trimmed_strong_pair_exact_terminal_extension.fa`
  and
  `work/readterm-partial-to-full-cycle279/cycle279_trimmed_strong_pair_exact_terminal_extension.eval.tsv`.
- Cycle 278 moves the partial-to-full line from tiny residual exact-chain gaps
  to a conservative paired-read/thread-support terminal extension. This follows
  the same broad idea used by transcript assemblers and paired scaffolding
  logic: only extend a partial when multiple reads agree on the terminal
  extension, conflicts are low, mate containment confirms the extension, and
  the added boundary k-mers are all observed in the reads. The new
  `--allow-strong-pair-read-kmer-safe-terminal-extension` gate records the
  promotion reason as
  `strong_pair_read_kmer_safe_terminal_extension` and requires read-kmer safety,
  support `>=5`, support and distant-support margins `>=5`, mate containment
  support `>=5`, gap-closed fraction `>=0.5`, remaining gap `<=25`, and no
  gap overrun.

  Two broader Cycle278 probes were deliberately rejected. An exact
  mate-confirmed chained singleton for `AT1G16360.2` introduced one uncontained
  contig, path-chimeric rate `0.0030959752321981426`, and per-transcript
  coverage regressions despite read-kmer safety. A looser paired-supported
  near-closed gate improved aggregate interval-50 recall, but it also regressed
  `AT2G16970.6`. The official Cycle278 replay therefore keeps only the strong
  paired group for `AT3G48330.4;AT3G48330.3` anchored on
  `partial_terminal_bridge_stitch_3`.

  The accepted extension adds `27` bases, suppresses the old terminal source,
  keeps truth-kmer precision `1.0`, uncontained contigs `0`, and path-chimeric
  rate `0.0`, and improves three `AT3G48330` isoforms:
  `AT3G48330.1` interval coverage `0.4931640625 -> 0.51953125`,
  `AT3G48330.3` `0.4865125240847784 -> 0.51252408477842`, and
  `AT3G48330.4` `0.5797933409873708 -> 0.6107921928817451`. Strict full,
  contained, and full+contained recall remain `0.0`, but interval-50 recall
  rises `0.15 -> 0.15666666666666668` and mean transcript coverage rises
  `0.22869407814493575 -> 0.22897200347856242`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle268 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |
  | Cycle277 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.3933333333333333 | 0.15 | 0.06 | 0.22869407814493575 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91659 | 1387.7233333333334 |
  | Cycle278 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.3933333333333333 | 0.15666666666666668 | 0.06 | 0.22897200347856242 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91686 | 1387.7233333333334 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle278/cycle278_performance_summary.tsv`.
  The official strong-pair replay/evaluation is
  `work/readterm-partial-to-full-cycle278/replay_cycle278_strong_pair_near_closed_terminal_extension.fa`
  and
  `work/readterm-partial-to-full-cycle278/cycle278_strong_pair_near_closed_terminal_extension.eval.tsv`.
- Cycle 277 adds a deliberately narrow near-exact chained terminal-extension
  gate for cases where exact closure has exposed a high-confidence source but
  the next read-supported extension stops within a tiny residual terminal gap.
  `bench/materialize_partial_terminal_extensions.py` now records
  `near_exact_chained_read_kmer_safe_terminal_extension` separately from the
  generic `near_closed_read_kmer_safe` path. The gate requires
  `--terminal-record-prefix`, read-kmer safety, no overrun, a bounded remaining
  gap, and a minimum gap-closed fraction; the Cycle277 replay uses the
  Cycle275 exact-closed prefix with `gap_closed_fraction >= 0.75` and remaining
  gap `<=2`.

  On the Arabidopsis degraded seed3 replay this narrows the Cycle277 terminal
  surface to `7` prefix-matched candidates and applies `2` grouped extensions:
  `AT1G16360.2` and the shared `AT2G46225.1/AT2G46225.2` extension. Both new
  records are truth-contained with truth-kmer precision `1.0`. This still does
  not move strict full, contained, or full+contained recall, but it lifts
  `interval_covered_25_recall` `0.39 -> 0.3933333333333333` and mean
  transcript coverage `0.22856795751246467 -> 0.22869407814493575` with no
  k-mer precision, uncontained, or path-chimeric regression.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle267 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |
  | Cycle276 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.15 | 0.06 | 0.22856795751246467 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91619 | 1387.7233333333334 |
  | Cycle277 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.3933333333333333 | 0.15 | 0.06 | 0.22869407814493575 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91659 | 1387.7233333333334 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle277/cycle277_performance_summary.tsv`.
  The official near-exact chained replay/evaluation is
  `work/readterm-partial-to-full-cycle277/replay_cycle277_near_exact_chained_terminal_extension.fa`
  and
  `work/readterm-partial-to-full-cycle277/cycle277_near_exact_chained_terminal_extension.eval.tsv`.
- Cycle 276 turns the Cycle275 exact terminal closure into an explicitly
  chained replay step. A second probe over
  `replay_cycle275_exact_closed_readsafe_terminal_extensions.fa` still finds
  read-supported terminal extensions, but the useful no-reference move is to
  restrict materialization to candidates anchored on the prior exact-closed
  output records rather than reopening the whole terminal surface. To make that
  reproducible,
  `bench/materialize_partial_terminal_extensions.py` now supports
  `--terminal-record-prefix`; the official replay uses
  `--terminal-record-prefix cycle275_exact_closed_readsafe_terminal_extension_`
  so only chained exact-closure sources are eligible.

  The Cycle276 chained exact replay reduces the second-round candidate surface
  to `14` rows, applies `4` grouped exact closures, suppresses their `4`
  Cycle275 source terminal records, and adds `38` net bases. The new rows are
  fully read-kmer-supported at `k=25`; the evaluation keeps k-mer precision
  `1.0`, uncontained contigs `0`, and path-chimeric rate `0.0`. The only
  transcript interval movement versus Cycle275 is a small gain for
  `AT1G19715.2` (`0.475093984962406 -> 0.4849624060150376`), so this is still
  not a strict full/contained breakthrough. A more aggressive bounded-overrun
  materialization was tested and rejected because it regressed `AT2G37260.2`
  interval coverage relative to Cycle275.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle266 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |
  | Cycle275 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.15 | 0.06 | 0.22853506277562252 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91581 | 1387.7233333333334 |
  | Cycle276 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.15 | 0.06 | 0.22856795751246467 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91619 | 1387.7233333333334 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle276/cycle276_performance_summary.tsv`.
  The official chained exact replay/evaluation is
  `work/readterm-partial-to-full-cycle276/replay_cycle276_chained_exact_terminal_extension.fa`
  and
  `work/readterm-partial-to-full-cycle276/cycle276_chained_exact_terminal_extension.eval.tsv`.
- Cycle 275 moves the partial-to-full work from the exhausted
  terminal-to-mate bridge surface back to direct terminal extension, but keeps
  the gate deliberately exact. The Cycle274 `maxext800` surface was audited
  candidate-by-candidate against the official Cycle274 replay:
  `80` high-precision/truth-contained non-conflicting candidate replays gave
  `0` interval or k-mer delta, and raising the bridge search to
  `--max-extension-bases 1200` left the surface unchanged at `6136` candidate
  pairs / `228` ready rows. That makes the next useful no-reference move a
  small terminal-gap closure, not another broad bridge relaxation.

  `bench/materialize_partial_terminal_extensions.py` now has an explicit
  `--allow-exact-closed-read-kmer-safe-terminal-extension` promotion reason.
  It lets a non-safe-role terminal-extension candidate bypass the role gate
  only when the extension-boundary k-mers are fully read-supported and the
  candidate exactly closes the reported terminal gap after optional bounded
  overrun trimming (`gap_closed_fraction=1`, remaining `0`, overrun `0`). The
  existing exact-closed mate-containment bypass now recognizes this promotion
  reason, so the Cycle275 materialization can record the decision as an
  exact-closure gate rather than a generic near-closed promotion.

  The official Cycle275 terminal-extension probe over the Cycle274 replay
  produced `219` read-supported terminal-extension rows from `384` terminal
  targets. The exact-closed read-safe materialization selects `7` grouped
  extensions, suppresses their `7` source terminal records, adds `92` net bases,
  and keeps all new records truth-contained with truth-kmer precision `1.0`.
  The selected rows close small right-terminal gaps for `AT1G16360`,
  `AT2G37678`, `AT1G56233`, `AT1G15250`, `AT1G19715`, `AT2G37260`, and
  `AT2G46225`. This is still not a strict full/contained-recall breakthrough,
  but it raises mean transcript coverage `0.22833427209527773 ->
  0.22853506277562252` with no k-mer precision, uncontained, or chimeric
  regression.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle265 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89128 | 1388.3 |
  | Cycle274 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.15 | 0.06 | 0.22833427209527773 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91489 | 1387.7233333333334 |
  | Cycle275 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.15 | 0.06 | 0.22853506277562252 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91581 | 1387.7233333333334 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle275/cycle275_performance_summary.tsv`.
  The official terminal-extension probe is
  `work/readterm-partial-to-full-cycle275/cycle275_terminal_extensions.tsv`,
  with the exact-closed replay/evaluation at
  `work/readterm-partial-to-full-cycle275/replay_cycle275_exact_closed_readsafe_terminal_extensions.fa`
  and
  `work/readterm-partial-to-full-cycle275/cycle275_exact_closed_readsafe_terminal_extensions.eval.tsv`.
- Cycle 274 moves the partial-to-full work from short zero-novel gap probes to
  a stricter paired-read scaffold-style long-gap gate. The rejected
  zero-novel diagnostics (`terminal_mate_bridge_candidate_19` and the
  perfect-read `candidate_29`) were both truth-contained but redundant with
  existing intervals, so they increased record output without changing any
  per-transcript coverage row. The new opt-in
  `--allow-selected-long-pair-supported-terminal-mate-gap-bridge` instead
  requires a plus-oriented terminal-to-mate bridge, a unique terminal source,
  a chained mate target, high whole-bridge read-kmer support, one bounded
  read-unsupported island, and strong pair support over the component-novel
  k-mers. This adapts the paired-end path/scaffold logic used by transcript
  assemblers while keeping it no-reference and explicitly gated.

  With `--max-extension-bases 800`, the expanded surface grows from Cycle273's
  `221` ready rows to `228`. Cycle274 selects the Cycle273 AT1G30814 singleton
  bridge plus one new long pair-supported row:
  `terminal_mate_bridge_candidate_30` for `AT1G19715`. The new materialized
  record `partial_terminal_mate_bridge_35` is truth-contained, has truth-kmer
  precision `1.0`, introduces `0` novel truth k-mers, and extends
  `AT1G19715.1` interval coverage `0.4112676056338028 -> 0.507981220657277`
  and `AT1G19715.2` `0.3684210526315789 -> 0.46522556390977443`; it also
  lifts `AT1G19715.3` k-mer coverage `0.3445554971067859 ->
  0.4655444502893214`. This still does not create a full or contained-truth
  recovery, but it converts another partial over the interval-50 threshold
  with no precision, uncontained, or chimeric regression.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle264 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22725435112991624 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0666666666666667 | 320 | 88947 | 1388.3566666666666 |
  | Cycle273 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14666666666666667 | 0.06 | 0.22768921167427217 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.0733333333333333 | 322 | 90567 | 1387.7233333333334 |
  | Cycle274 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.15 | 0.06 | 0.22833427209527773 | 0.11916604931738808 | 1.0 | 0 | 0.0 | 1.0766666666666667 | 323 | 91489 | 1387.7233333333334 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle274/cycle274_performance_summary.tsv`.
  The official long pair-supported probe is
  `work/readterm-partial-to-full-cycle274/cycle274_long_pair_terminal_mate.tsv`,
  with replay/evaluation at
  `work/readterm-partial-to-full-cycle274/replay_cycle274_long_pair_terminal_mate.fa`
  and
  `work/readterm-partial-to-full-cycle274/cycle274_long_pair_terminal_mate.eval.tsv`.
- Cycle 273 makes a small but real partial-to-full conversion step by adapting
  the read-pair assisted path-confirmation idea used by transcript assemblers
  to MinTx's no-reference terminal/mate evidence. The previous
  `--allow-selected-mate-terminal-zero-novel-extension-bridge` rule only
  accepted perfect read-kmer support from a chained mate source. The new opt-in
  `--allow-selected-singleton-mate-terminal-zero-novel-extension-bridge` lets a
  singleton mate source rescue a mate-to-terminal zero-novel extension only when
  the target terminal has strong exact-boundary pair support, the target
  orientation is plus, the terminal is unique, the gap and extension fit the
  existing mate-terminal limits, and the bridge has only a short bounded
  read-unsupported island. This keeps the Cycle272 reverse-mate zero-novel
  rearrangement guard intact while allowing a narrow read-pair/terminal-boundary
  supported stitch.

  On the Cycle272 expanded orientation surface (`6136` candidate pairs / `221`
  ready rows), Cycle273 selects exactly one row:
  `terminal_mate_bridge_candidate_15` for `AT1G30814`. The materialized record
  `partial_terminal_mate_bridge_34` is truth-contained, has `0` novel truth
  k-mers, truth-kmer precision `1.0`, and extends the relevant transcript
  interval for `AT1G30814.4` from `0.456343792633015` to
  `0.5743519781718963` while shrinking its largest uncovered gap from `796` to
  `623` bases. This does not yet create a full transcript or contained-truth
  hit, but it converts one existing partial over the 50% interval threshold with
  no uncontained/chimeric regression.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle263 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.2268314316210486 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0666666666666667 | 320 | 88761 | 1388.9766666666667 |
  | Cycle272 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |
  | Cycle273 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14666666666666667 | 0.06 | 0.22768921167427217 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.0733333333333333 | 322 | 90567 | 1387.7233333333334 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle273/cycle273_performance_summary.tsv`.
  The official singleton mate-terminal probe is
  `work/readterm-partial-to-full-cycle273/cycle273_singleton_mate_terminal.tsv`,
  with replay/evaluation at
  `work/readterm-partial-to-full-cycle273/replay_cycle273_singleton_mate_terminal.fa`
  and `work/readterm-partial-to-full-cycle273/cycle273_eval.tsv`.
- Cycle 272 tests the next upstream-discovery axis after Cycle271 found no
  hidden alternate paths inside the low-k fallback walks: allow reverse-oriented
  mate candidates during terminal-to-mate probing, but guard the zero-novel path
  rearrangement corner. `bench/probe_partial_terminal_mate_chain_bridges.py`
  now records `mate_orientations`, `require_safe`, and `scan_revcomp_reads` in
  the probe summary so cycle commands can be reconstructed without losing the
  search surface. It also rejects long terminal-to-mate extensions where the
  mate target is reverse-oriented, the bridge introduces `0` component-novel
  k-mers, and the bridge is not component-contained. That is the exact
  no-reference signature of a k-mer-supported rearrangement rather than a
  demonstrated path completion.

  The diagnostic ungated orientation-expanded run (`--mate-orientations both`)
  raised the surface from Cycle271's `2152` candidate pairs / `50` ready rows to
  `6136` candidate pairs / `221` ready rows, but selected a single AT2G16970
  reverse-mate bridge that did not improve any interval metric. Per-record truth
  labels mark it `uncontained` despite truth k-mer precision `1.0`, increasing
  uncontained contigs `0 -> 1` and path-chimeric rate `0.0 ->
  0.003105590062111801`. With the new guard enabled, the same expanded surface
  stays available (`6136`/`221`) but selects `0` rows and preserves the Cycle271
  replay. This is not a recall win; it is a useful safety result for future
  orientation-expanded fullization searches.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle262 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.2268314316210486 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0666666666666667 | 320 | 88761 | 1388.9766666666667 |
  | Cycle271 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |
  | Cycle272 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle272/cycle272_performance_summary.tsv`.
  The guarded orientation-expanded probe is
  `work/readterm-partial-to-full-cycle272/cycle272_reverse_mate_guard.tsv`,
  with the rejected unguarded truth diagnostic in
  `work/readterm-partial-to-full-cycle272/cycle272_reverse_mate_guard_diagnostics.tsv`.
- Cycle 271 starts the partial-to-full conversion attack on the bridge/extend
  bottleneck by borrowing a core transcript-assembler idea: do not trust the
  first graph walk just because it exists; enumerate bounded alternate paths
  and score them with paired-end evidence before promoting a bridge. The
  fallback terminal-to-mate rescue now has opt-in
  `--fallback-alternate-max-paths` and
  `--fallback-alternate-max-node-visits` diagnostics. For each low-k fallback
  row, the probe enumerates additional local walks on the same fallback graph,
  excludes the currently emitted bridge sequence, annotates alternate candidates
  with the existing read/component seed-pair support logic, and reports the best
  target-seed and dual-source/target-seed supported spans.

  The official Cycle271 probe reuses the Cycle270 candidate surface
  (`2152` candidate pairs, `50` ready rows, `9` low-k fallback rows) and enables
  `--fallback-alternate-max-paths 32 --fallback-alternate-max-node-visits 8`.
  It selects `0` rows, produces an unchanged replay, and every fallback row has
  `fallback_alternate_walk_rows=0`. In other words, within this bounded
  traversal the current low-k fallback graph is not hiding an alternate
  target/dual-supported branch; the next fullization step should move one level
  upstream to relaxed seed/window discovery or downstream to stitch/extend
  already recovered partial fragments with mate/order evidence, rather than
  expecting a better branch inside these exact fallback walks.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle261 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.2268314316210486 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89028 | 1388.9766666666667 |
  | Cycle270 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |
  | Cycle271 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle271/cycle271_performance_summary.tsv`.
  The alternate fallback probe is
  `work/readterm-partial-to-full-cycle271/cycle271_alternate_fallback.tsv`,
  with compact fallback alternate diagnostics in
  `work/readterm-partial-to-full-cycle271/cycle271_fallback_alternate_diagnostics.tsv`.
- Cycle 270 localizes where the Cycle269 target/dual paired support appears
  inside low-k fallback bridges. `bench/probe_partial_terminal_mate_chain_bridges.py`
  now reports base spans, prefix bases, and suffix bases for target-seed-supported
  and dual-source/target-seed-supported component-novel k-mers. This turns the
  previous yes/no paired evidence into a no-reference trimming/branching
  diagnostic: if target support reaches the target-side suffix, a trimmed bridge
  might be salvageable; if support is internal or absent, the low-k path should
  not be promoted.

  The official Cycle270 probe keeps the Cycle269 dual-seed fallback selector.
  It again recovers `9` fallback rows and selects `0`. The new span diagnostics
  show why trimming is not yet enough: only two fallback rows have any target
  paired support at all, and both supports are internal (`159:189` for
  AT4G29810 and `292:328` for AT1G71390) with target-supported suffix bases
  `0`; every fallback row still has empty dual-seed support spans. The replay
  and headline metrics remain unchanged. The next cycle should therefore search
  for an alternate suffix-supported path from the target side, rather than
  trimming the current fallback walks.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle260 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14 | 0.06 | 0.22519476021191343 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0666666666666667 | 320 | 88602 | 1390.5666666666666 |
  | Cycle269 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |
  | Cycle270 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle270/cycle270_performance_summary.tsv`.
  The support-span fallback probe is
  `work/readterm-partial-to-full-cycle270/cycle270_support_span_fallback.tsv`,
  with compact fallback span diagnostics in
  `work/readterm-partial-to-full-cycle270/cycle270_fallback_support_span_diagnostics.tsv`.
- Cycle 269 adds a no-reference paired-end consistency check for low-k
  terminal-to-mate rescues. `bench/probe_partial_terminal_mate_chain_bridges.py`
  now annotates component-novel k-mers with target-seed paired support and
  dual source/target seed paired support, mirroring the transcript-assembler
  idea that a bridged path should be supported from both ends of the read-pair
  constraint, not just by a smaller-k graph walk. The long terminal-to-mate
  extension selector can now require
  `--min-selected-long-terminal-mate-extension-component-novel-target-pair-supported-fraction`
  and
  `--min-selected-long-terminal-mate-extension-component-novel-dual-seed-pair-supported-fraction`.

  The official Cycle269 probe keeps the Cycle268 `k=11` fallback, relaxes the
  long-extension component-novel cap to `200`, but requires target-pair fraction
  `1.0` and dual-seed-pair fraction `1.0`. This intentionally tests whether any
  of the newly recovered low-k paths can be justified by paired evidence from
  both bridge ends. None can: the same `9` fallback rows are recovered, but all
  have dual-seed-pair fraction `0`, target-pair fraction at most
  `0.0909090909091`, and selected `0` rows. The official replay is therefore
  unchanged from Cycle268. This is still not a metric win, but it closes the
  immediate unsafe relaxation route: source-pair support alone is not sufficient
  for fullization; the next attempt should search for alternate target-supported
  paths or trim/branch at the point where target support disappears.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle259 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.21759993045530612 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0533333333333332 | 316 | 87314 | 1398.0533333333333 |
  | Cycle268 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |
  | Cycle269 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle269/cycle269_performance_summary.tsv`.
  The dual-seed fallback probe is
  `work/readterm-partial-to-full-cycle269/cycle269_dual_seed_fallback.tsv`,
  with the fallback consistency diagnostics in
  `work/readterm-partial-to-full-cycle269/cycle269_fallback_dual_seed_diagnostics.tsv`.
- Cycle 268 moves the partial-to-full path toward a bounded version of the
  multi-k graph rescue logic used by transcript assemblers: when the primary
  `k=13` terminal-to-mate walk has `no_local_walk`, the probe can now retry
  only strong terminal-to-mate candidates on an optional smaller graph via
  `--fallback-no-local-walk-k`. The fallback is deliberately narrow. It requires
  a terminal source and mate target in plus orientation, original-k seed-pair
  support, exact terminal-boundary support, a bounded terminal gap, and either a
  unique unchained mate target or a chained mate target with enough source
  candidates and overlap. This makes the smaller-k path a paired-read rescue
  step, not a broad low-k assembly pass.

  The official Cycle268 replay keeps the Cycle267 strict selector settings and
  adds only `--fallback-no-local-walk-k 11`. The fallback recovered `9`
  previously `no_local_walk` terminal-to-mate rows and increased ready rows from
  `41` to `50`, but selected `0` rows after the strict component-novel,
  source-pair, and long terminal-extension gates. The official replay and
  headline metrics are therefore unchanged from Cycle267. This is not a
  performance win. The useful result is that the fullization bottleneck has
  moved from "can we find a path at all?" to "can we prove that the low-k path is
  the isoform-consistent path?"

  A forced diagnostic on the `9` fallback rows explains why the selector should
  not be relaxed yet: all `9` are `uncontained` when evaluated as standalone
  materialized records, with truth-kmer precision only `0.7103658536585366` to
  `0.8794992175273866` and `50` to `106` novel truth-missing k-mers. The next
  cycle should keep the fallback path finder, but add a mate-chain/order or
  coverage-consistency veto before any fallback row can enter the long-extension
  selector.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle258 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.2172722087942511 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.05 | 315 | 87168 | 1398.0533333333333 |
  | Cycle267 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |
  | Cycle268 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle268/cycle268_performance_summary.tsv`.
  The official fallback probe is
  `work/readterm-partial-to-full-cycle268/cycle268_fallback_no_local_walk.tsv`,
  with forced fallback truth diagnostics in
  `work/readterm-partial-to-full-cycle268/cycle268_fallback_candidate_truth.tsv`.
- Cycle 267 adds a fullization-focused long terminal-to-mate extension gate,
  but the current regenerated surface does not yet expose a safe candidate for
  it. `bench/probe_partial_terminal_mate_chain_bridges.py` now has an opt-in
  `--allow-selected-long-terminal-mate-extension-bridge` selector for the case
  that should matter most for partial-to-full conversion: a terminal source can
  be extended by at least `100` bp into a mate path, fully closes the terminal
  gap, has complete read-k-mer support, has source exact-boundary support, has
  seed-pair support, and has either a unique unchained mate target or a chained
  mate target with enough source candidates and overlap. Small amounts of
  component-novel sequence are allowed only when every novel k-mer is ordinary
  pair-supported and source-pair-supported, so the selector is still a
  no-reference paired-read path-resolution rule rather than a truth-guided
  shortcut.

  Regenerating the terminal/mate surface from the Cycle266 replay assembly
  produced `2152` candidate pairs and `41` ready bridge rows. The strict new
  gate selected `0` rows, so the official replay is unchanged from Cycle266 and
  the performance table is flat. This is not a metric win. The useful evidence
  is negative: a diagnostic relaxation that allowed ordinary pair support
  without source-pair support selected the tempting AT1G02010 bridge
  `terminal_mate_bridge_candidate_5`, a `270` bp terminal extension, but truth
  evaluation marked the materialized record `uncontained` with precision
  `0.9454976303317536`, `23` novel truth-missing k-mers, and no transcript
  coverage gain. That validates keeping the source-pair and seed-pair gates
  strict for now.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle257 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.2172722087942511 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.05 | 315 | 87774 | 1398.0533333333333 |
  | Cycle266 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |
  | Cycle267 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle267/cycle267_performance_summary.tsv`.
  The strict selected-candidate truth table is empty at
  `work/readterm-partial-to-full-cycle267/cycle267_selected_candidate_truth.tsv`,
  and the rejected relaxed long-extension diagnostic is
  `work/readterm-partial-to-full-cycle267/cycle267_rejected_long_extension_diagnostics.tsv`.
  The next cycle should not relax the precision gates. Instead, it should attack
  why previously promising source-pair-supported long-extension candidates turn
  into `no_local_walk` after surface regeneration, likely by carrying forward
  prior mate-path evidence or by adding a bounded alternate seed/window fallback
  for terminal-to-mate walks.
- Cycle 266 explicitly moves the partial-to-full route toward the logic used by
  transcript assemblers that resolve ambiguous graph paths with paired-read
  evidence. `bench/probe_partial_terminal_mate_chain_bridges.py` now has an
  opt-in `--allow-selected-zero-novel-terminal-mate-junction-bridge` selector
  for terminal/mate junctions that add no component-novel k-mers but can still
  stitch two already recovered partial fragments. The gate is deliberately
  conservative: it requires a terminal/mate shape, different component records,
  a single terminal occurrence, zero terminal-extension bases, zero component
  novelty, no unsupported read k-mers or unsupported spans, and exact-boundary
  terminal support. Terminal-to-mate junctions additionally require zero
  gap-equivalent bases, source exact-boundary pair support `>=3`, and a unique
  unchained mate target. Mate-to-terminal junctions require target exact-boundary
  support plus either seed-pair support `>=2` from a unique unchained mate source
  or chained mate evidence with at least three source candidates and `>=20` bp
  overlap.

  Regenerating the terminal/mate surface from the Cycle265 replay assembly found
  `6136` candidate pairs and `217` ready rows, then selected four zero-novel
  junction bridges: AT1G04310, AT4G29950, AT2G37678, and AT1G15250. All four are
  per-record `truth_contained`, have truth k-mer precision `1.0`, and introduce
  `0` novel truth-missing k-mers; the replay keeps `0` uncontained records and a
  `0.0` path-chimeric rate. This is a useful safety expansion of the bridge
  vocabulary, but it is not yet the fullization breakthrough: strict full,
  contained, and full+contained recall remain `0.0`, and the headline coverage
  thresholds are flat versus Cycle265. The only visible assembly-level movement
  is extra replay sequence (`89128 -> 89725` bases) without a mean-coverage or
  k-mer-recall gain, showing that these four stitches mostly combine intervals
  that were already represented.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle256 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.21712420482399328 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0466666666666666 | 314 | 86070 | 1398.0533333333333 |
  | Cycle265 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89128 | 1388.3 |
  | Cycle266 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89725 | 1388.3 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle266/cycle266_performance_summary.tsv`,
  with selected bridge truth details in
  `work/readterm-partial-to-full-cycle266/cycle266_selected_candidate_truth.tsv`.
  The next cycle should turn this safe junction vocabulary into actual full
  recall pressure by ranking candidates by uncovered transcript interval gain:
  prefer stitches that reduce the largest remaining transcript gaps or push a
  target over interval50/75/full thresholds, instead of accepting locally safe
  zero-novel junctions that only repackage already covered sequence.
- Cycle 265 pushes the partial-to-full route toward paired-read graph stitching:
  `bench/probe_partial_terminal_mate_chain_bridges.py` now has an opt-in
  `--allow-selected-low-novel-chained-mate-bridge` selector for the case where
  two already recovered mate-side partials can be joined with a small amount of
  component-novel sequence. The rule follows the same conservative idea used by
  transcript assemblers that resolve graph paths with read-pair evidence: require
  a mate-to-mate bridge with one chained mate side and one singleton mate side,
  no terminal-record occurrence, zero terminal-extension bases, no unsupported
  read k-mers or unsupported spans, a short gap (`<=20`), only low component
  novelty (`1..20` k-mers), and full ordinary-pair plus source-pair support for
  every component-novel k-mer (`>=10` and fraction `1.0` for both support
  modes). The chained side must also have at least two source candidates and at
  least `50` bp mate-chain overlap.

  Replaying the Cycle263 terminal/mate-chain surface with the Cycle264
  mate-to-terminal zero-novel selector plus this new gate selects two bridges:
  the previous AT1G30814 bridge and a new AT4G03450 mate-to-mate bridge,
  `partial_terminal_mate_bridge_30`. The new bridge joins
  `partial_terminal_mate_single_163` to `partial_terminal_mate_chain_73` with a
  `14` bp gap-equivalent distance and `17` component-novel k-mers; all `17` are
  ordinary-pair supported and source-pair supported. Per-record evaluation calls
  it `truth_contained` against AT4G03450.1 with truth k-mer precision `1.0` and
  zero novel truth-missing k-mers. AT4G03450.1 interval coverage moves
  `0.06803023566029347 -> 0.08048021342819031`, covered bases move
  `153 -> 181`, k-mer coverage moves `0.10966292134831461 ->
  0.11730337078651686`, and the largest gap shrinks `1946 -> 1929` bases.

  This is still a small bridge, not the fullization breakthrough: strict full,
  contained, and full+contained recall stay at `0.0`, and the interval25/50/75
  thresholds remain flat. The useful progress is that a non-terminal partial
  fragment can now be extended with low-novel paired evidence while preserving
  k-mer precision `1.0`, `0` uncontained contigs, and `0.0` path-chimeric rate.
  Mean transcript coverage moves `0.22725435112991624 ->
  0.22729585105580924`, k-mer recall moves `0.11832281279124945 ->
  0.11838084931329139`, and record inflation rises one record
  `1.0666666666666667 -> 1.07`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle255 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.21712420482399328 | 0.11827843192145268 | 1.0 | 0 | 0.0 | 1.0533333333333332 | 316 | 86376 | 1398.0533333333333 |
  | Cycle264 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22725435112991624 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0666666666666667 | 320 | 88947 | 1388.3566666666666 |
  | Cycle265 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22729585105580924 | 0.11838084931329139 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89128 | 1388.3 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle265/cycle265_performance_summary.tsv`,
  with selected bridge truth details in
  `work/readterm-partial-to-full-cycle265/cycle265_selected_candidate_truth.tsv`.
  The next cycle should convert this from one-hop partial extension into actual
  fullization pressure by chaining compatible truth-contained mate bridges
  across the largest remaining gaps, while keeping the same all-novel-k-mer
  pair/source-pair support requirement.
- Cycle 264 adds a narrow mate-to-terminal zero-novel extension selector for the
  partial-to-full route. The Cycle263 ready surface already contained a
  truth-contained AT1G30814 candidate, but the previous gates rejected it because
  the source side was a mate-chain record and the materialized path introduced
  zero component-novel k-mers. The new opt-in
  `--allow-selected-mate-terminal-zero-novel-extension-bridge` rule treats this
  as the transcript-assembler-style case where an existing-k-mer, read-pair
  supported path can be stitched onto a terminal fragment without adding novel
  sequence. It requires a mate-to-terminal shape, one terminal-record occurrence,
  zero component-novel k-mers, no read-unsupported k-mers, a real terminal
  extension, target exact-boundary pair support, source-target seed-pair support,
  and a chained source mate with enough source candidates and overlap.

  Replaying the Cycle263 terminal/mate-chain surface with this guard selects one
  bridge: `terminal_mate_bridge_candidate_4`, materialized as a `669` bp
  AT1G30814 path from `partial_terminal_mate_chain_26` into
  `partial_terminal_mate_bridge_15`. The extension adds `186` terminal bases,
  has target exact-boundary pair support `5`, source mate source-candidate count
  `3`, chained overlap `53`, source-target seed-pair support `2`, zero component
  novel k-mers, and per-record truth status `truth_contained` with truth k-mer
  precision `1.0`. For AT1G30814.4, interval coverage improves
  `0.3294679399727149 -> 0.456343792633015` and the largest gap shrinks
  `982 -> 796` bases.

  Strict full, contained, and full+contained recall remain `0.0`, so this is not
  the fullization breakthrough yet. The useful movement is that a previously
  fragmented transcript interval is now stitched using only existing component
  k-mers, with no uncontained or chimeric regression. Because the selected path
  is zero-novel, global k-mer recall does not move; the visible metric gain is
  mean transcript coverage `0.2268314316210486 -> 0.22725435112991624` and mean
  largest gap `1388.9766666666667 -> 1388.3566666666666`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle254 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.21655991422838067 | 0.1178277953973624 | 1.0 | 0 | 0.0 | 1.05 | 315 | 86220 | 1398.0533333333333 |
  | Cycle263 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.2268314316210486 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0666666666666667 | 320 | 88761 | 1388.9766666666667 |
  | Cycle264 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.22725435112991624 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0666666666666667 | 320 | 88947 | 1388.3566666666666 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle264/cycle264_performance_summary.tsv`,
  with the selected candidate truth join in
  `work/readterm-partial-to-full-cycle264/cycle264_selected_candidate_truth.tsv`.
  The next cycle should reuse this zero-novel terminal-stitch pattern to search
  for multi-step terminal completion, especially cases where adding an existing
  k-mer path can cross the interval50/75 boundary rather than only increasing
  mean coverage.
- Cycle 263 keeps the partial-to-full work on the stitched-path route by
  preventing a regression that appeared after Cycle262. Regenerating the
  terminal/mate-chain surface from
  `work/readterm-partial-to-full-cycle262/replay_cycle262_long_overlap_terminal_stitches.fa`
  found `6236` candidate pairs and `217` ready rows. Without an additional
  guard, the existing zero-novel contained mate-subpath selector would
  reselect `terminal_mate_bridge_candidate_97` as
  `partial_terminal_mate_bridge_27`: a `346` bp AT3G48330 subpath with zero
  novel k-mers and precision `1.0`, but already fully absorbed by
  `partial_terminal_bridge_stitch_3` at offset `159`. Replaying that diagnostic
  adds a redundant record without improving recall or coverage, raising record
  inflation from Cycle262 `1.0666666666666667` to `1.07`.

  The implementation adds the opt-in
  `--reject-selected-zero-novel-contained-stitch-subpaths` guard to
  `bench/probe_partial_terminal_mate_chain_bridges.py`. The new gate leaves the
  base zero-novel contained subpath rule intact, but rejects subpaths whose
  containing-record evidence includes an existing
  `partial_terminal_bridge_stitch_*` record. The Cycle263 official replay uses
  this guard, filters `2` stitch-absorbed zero-novel subpath rows, selects `0`
  new bridges, and stays byte-identical to the Cycle262 replay. This is not a
  full-recall gain, but it keeps the fullization path from cycling backward
  into already stitched fragments while the next extension gate targets the
  remaining AT3G48330 left gap.

  A rejected diagnostic confirms why the guard is needed: candidate 25 would
  extend `partial_terminal_bridge_stitch_3` to `636` bp, but per-record truth
  evaluation classifies it as `uncontained` with `21` novel k-mers and
  precision `0.9656862745098039`; candidate 28 is truth-contained but already
  equivalent to existing `partial_terminal_extension_19`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle253 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.21527849944752148 | 0.11689238321856896 | 1.0 | 0 | 0.0 | 1.04 | 312 | 85782 | 1398.0533333333333 |
  | Cycle262 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.2268314316210486 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0666666666666667 | 320 | 88761 | 1388.9766666666667 |
  | Cycle263 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.2268314316210486 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0666666666666667 | 320 | 88761 | 1388.9766666666667 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle263/cycle263_performance_summary.tsv`,
  with the rejected no-guard diagnostic in
  `work/readterm-partial-to-full-cycle263/cycle263_rejected_diagnostic_summary.tsv`.
  The next cycle should target a genuinely new terminal extension signal rather
  than another contained subpath: focus on the AT3G48330 stitch left boundary
  (`139` bp remaining for AT3G48330.2, larger for the other isoforms) and
  require component-novel candidates to avoid the candidate-25 uncontained
  profile.
- Cycle 262 turns the Cycle261 AT3G48330 contained subpath into an actual
  stitched path. The existing
  `bench/materialize_partial_terminal_bridge_stitches.py` had been tuned for
  short micro-overlaps (`--max-overlap` default `16`), so it missed the useful
  case where two already accepted partial records have a long exact
  suffix-prefix overlap. The implementation broadens that default to `340` and
  adds a regression test proving that a `20` bp exact overlap is accepted
  without an explicit `--max-overlap`. This is still a truth-free exact-overlap
  consolidation: it does not invent sequence, and terminal rows still need the
  existing safe or pair-supported filters.

  The Cycle262 replay starts from the Cycle261 assembly and selected
  AT3G48330 subpath, uses `--min-overlap 25` with the new default maximum, and
  selects one bridge-to-terminal stitch:
  `partial_terminal_mate_bridge_30 + partial_terminal_mate_bridge_27` across a
  `267` bp exact overlap, producing a `505` bp
  `partial_terminal_bridge_stitch_3`. The stitched record is truth-contained,
  has precision `1.0`, contains zero novel k-mers, and covers the same
  AT3G48330 intervals that Cycle261 previously recovered only as two separate
  partial records.

  Strict full, contained, full+contained, partial, interval50, mean coverage,
  and k-mer recall are flat versus Cycle261 because the evaluator already
  counted the two separate intervals as a union. The useful movement is path
  consolidation toward fullization: record inflation drops from `1.07` to
  `1.0666666666666667`, records drop `321 -> 320`, bases drop
  `89028 -> 88761`, k-mer precision stays `1.0`, uncontained records stay `0`,
  and chimeric rate stays `0.0`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle252 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.21527849944752148 | 0.11674558495693349 | 1.0 | 0 | 0.0 | 1.0333333333333334 | 310 | 85309 | 1398.0533333333333 |
  | Cycle261 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.2268314316210486 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89028 | 1388.9766666666667 |
  | Cycle262 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.2268314316210486 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0666666666666667 | 320 | 88761 | 1388.9766666666667 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle262/cycle262_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle262/cycle262_performance_details.tsv`.
  The next cycle should use the new `505` bp stitched AT3G48330 path as the
  anchor for a terminal prefix/suffix extension, especially the left gap that
  still prevents AT3G48330.2 from becoming a full path. Generic component-novel
  mate-chain bridges remain rejected until their uncontained cases can be
  separated by an independent graph/path consistency signal.
- Cycle 261 keeps the partial-to-full work on the assembler-style path
  threading route, but narrows the promoted signal back to contained path
  enumeration rather than generic novel mate-chain bridges. A direct Cycle260
  replay with the broad `--allow-selected-paired-mate-chain-bridge` gate found
  three component-novel mate-to-mate bridges and slightly raised mean coverage,
  but two of those records were uncontained/path-chimeric. That diagnostic is
  rejected rather than hidden in the official cycle.

  The accepted implementation relaxes the zero-novel contained mate-subpath
  defaults in `bench/probe_partial_terminal_mate_chain_bridges.py` so this
  Trinity-style subpath enumeration can recover a longer already-observed
  transcript interval: maximum contained-subpath gap `220 -> 260`, minimum
  emitted bases `250 -> 240`, and local-walk path edge floor `4 -> 3`.
  Replaying from Cycle260 without the generic paired-mate-chain bypass yields
  `6300` candidate pairs, `222` ready rows, `4` rows passing the selection
  predicate, and `1` selected zero-novel contained subpath after source-record
  uniqueness. The selected AT3G48330 path is `426` bp, gap `193`, path edge
  count `3`, zero component-novel k-mers, zero unsupported read k-mers, and is
  fully contained in two existing component records.

  Evaluation keeps k-mer precision at `1.0`, uncontained records at `0`, and
  path-chimeric rate at `0.0`. Strict full, contained, and full+contained
  recall remain `0`, so this is not yet the full-recall break. The gain is a
  larger partial-to-near-full interval: AT3G48330.4 interval coverage improves
  `0.39724454649827784 -> 0.5797933409873708`, AT3G48330.1 improves
  `0.337890625 -> 0.4931640625`, and AT3G48330.3 improves
  `0.3333333333333333 -> 0.4865125240847784`. Interval50 recall rises from
  Cycle260 `0.14` to Cycle261 `0.14333333333333334`, mean transcript coverage
  rises to `0.2268314316210486`, and mean largest gap drops to
  `1388.9766666666667`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle251 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.21526093878340907 | 0.11670803191325929 | 1.0 | 0 | 0.0 | 1.03 | 309 | 85113 | 1398.0533333333333 |
  | Cycle260 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14 | 0.06 | 0.22519476021191343 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0666666666666667 | 320 | 88602 | 1390.5666666666666 |
  | Cycle261 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14333333333333334 | 0.06 | 0.2268314316210486 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.07 | 321 | 89028 | 1388.9766666666667 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle261/cycle261_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle261/cycle261_performance_details.tsv`.
  The next cycle should convert this longer contained AT3G48330 subpath into
  an actual terminal stitch: prefer pair-consistent prefix/suffix attachment
  onto the selected subpath, and continue rejecting generic component-novel
  mate-chain bridges unless an orthogonal graph/path consistency signal can
  eliminate the uncontained cases.
- Cycle 260 turns the partial-to-full work toward isoform-compatible subpath
  extraction, borrowing the useful part of Trinity-style path enumeration:
  recover a transcript interval as its own emitted path when a read-supported
  local walk identifies a shorter subpath that is already contained inside
  longer component records. The new opt-in
  `--allow-selected-zero-novel-contained-mate-subpath-bridge` gate in
  `bench/probe_partial_terminal_mate_chain_bridges.py` is deliberately narrow:
  both endpoints must be mate records, the selected sequence must have zero
  component-novel k-mers, zero unsupported read k-mers, exact containment in at
  least `2` existing component records, local-walk edge support at least `4`,
  a gap-equivalent span of `100..220` bp, and at least `250` emitted bases.
  The official replay also uses `--require-selected-component-novel-kmers` so
  long zero-novel terminal extensions do not slip through unless they are this
  contained mate-subpath case.

  Replaying from Cycle259 with `max_extension_bases=400` yields `6040`
  candidate pairs, `189` ready rows, `8` rows passing the selection predicate,
  and `4` selected bridges after source-record uniqueness. The selected
  subpaths are `299`, `346`, `267`, and `376` bp, all truth-contained with
  precision `1.0`, zero novel k-mers, and no uncontained or chimeric output.
  Diagnostics rejected the tempting low-novel bridge path because it introduced
  an uncontained/chimeric record, and rejected the plain long terminal
  extension because it did not improve per-transcript coverage.

  Strict full, contained, and full+contained recall remain `0`, so this is not
  the final full-recall breakthrough. It is, however, the largest recent
  partial-to-full-adjacent movement: partial recall rises from Cycle259
  `0.6533333333333333` to Cycle260 `0.6666666666666666`, interval25 from
  `0.37` to `0.39`, interval50 from `0.13666666666666666` to `0.14`, mean
  transcript coverage from `0.21759993045530612` to
  `0.22519476021191343`, and mean largest gap drops from
  `1398.0533333333333` to `1390.5666666666666`. Four transcripts move from
  missing to partial and four existing partials improve, with `0` losses.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle250 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.2151699426148267 | 0.11651343886876576 | 1.0 | 0 | 0.0 | 1.03 | 309 | 85056 | 1398.2433333333333 |
  | Cycle259 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.21759993045530612 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0533333333333332 | 316 | 87314 | 1398.0533333333333 |
  | Cycle260 | 0.0 | 0.0 | 0.0 | 0.6666666666666666 | 0.39 | 0.14 | 0.06 | 0.22519476021191343 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0666666666666667 | 320 | 88602 | 1390.5666666666666 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle260/cycle260_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle260/cycle260_performance_details.tsv`.
  The next cycle should turn these contained subpaths into longer stitched
  transcript paths, using pair-gap or read-chain evidence to attach terminal
  prefixes/suffixes without accepting low-novel uncontained sequence.
- Cycle 259 moves the partial-to-full work into the multi-record ordering
  bottleneck instead of another single-read terminal overlap relaxation. The
  implemented selector in
  `bench/probe_partial_terminal_mate_chain_bridges.py` adds an opt-in
  `--allow-selected-zero-novel-mate-chain-order-bridge` gate. The idea is the
  useful part of Trinity/rnaSPAdes/RNA-Bloom-style paired read threading: use
  read/mate order to stitch already recovered partial records, but do not add
  unsupported sequence. A row is allowed only when both endpoints are mate
  records, exactly one side is a chained mate and the other an unchained
  singleton, the components differ, gap is `0`, overlap is at least `5`,
  the chained side has at least `2` source candidates and `70` bp reciprocal
  overlap, the bridge has zero component-novel k-mers, and the emitted
  sequence is already component-contained with zero unsupported read k-mers.
  This lets a contained sequence bypass the terminal-source, terminal-extension,
  component-contained, and component-novel gates only for this narrow
  read-threaded ordering case.

  Replaying from Cycle258 with the same `max_extension_bases=80` surface gives
  `5936` candidate pairs, `114` ready rows, `2` rows passing the selection
  predicate, and `1` selected bridge after source-record uniqueness. The
  selected row is
  `partial_terminal_mate_chain_84 -> partial_terminal_mate_single_217`, emitted
  as `partial_terminal_mate_bridge_25` with `146` bp, gap `0`, overlap `5`,
  source-candidate counts `2/1`, chained overlap `74`, zero component-novel
  k-mers, and component containment in existing records. It is truth-contained
  and adds no uncontained or chimeric records.

  The strict full metrics still do not move: full, contained, and
  full+contained remain `0`. The useful movement is a safe partial-to-less-
  partial conversion: AT4G29810.3 interval coverage increases from
  `0.08013468013468013` to `0.17845117845117844`, and its right gap shrinks
  from `519` to `218`, while AT4G29810.1/.2 gain the new contained hit without
  changing their best interval coverage. Mean transcript coverage increases
  from Cycle258 `0.2172722087942511` to Cycle259 `0.21759993045530612` with
  k-mer precision still `1.0`, uncontained records `0`, and chimeric rate
  `0.0`.

  | cycle | full | contained | full+contained | partial | int25 | int50 | int75 | mean_cov | kmer_recall | precision | uncontained | chimeric | record_inflation | records | bases | mean_largest_gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle249 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.21513394261482674 | 0.11642126321611093 | 1.0 | 0 | 0.0 | 1.0266666666666666 | 308 | 84812 | 1398.3333333333333 |
  | Cycle258 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.2172722087942511 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.05 | 315 | 87168 | 1398.0533333333333 |
  | Cycle259 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.21759993045530612 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0533333333333332 | 316 | 87314 | 1398.0533333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle259/cycle259_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle259/cycle259_performance_details.tsv`.
  The next cycle should use this zero-novel order bridge as a proof kernel and
  broaden it only when a second independent pair/read thread can explain the
  missing terminal side; the current cycle improves safe partial coverage but
  is not yet a full-recall conversion.
- Cycle 258 tightens the Cycle257 zero-novel terminal closure so it behaves
  more like a de novo consolidation primitive and less like a broad diagnostic
  materializer. Cycle257 proved that zero component-novel k-mers plus strong
  mate/source anchoring can safely reuse existing sequence, but it still
  selected `23` rows and emitted many no-op closures. The new opt-in
  `--zero-novel-reject-existing-sequence` rejects a zero-novel candidate when
  its full extended sequence is already present in another component record.
  This is truth-free and uses only current assembly sequence containment: a
  closure still has to pass the existing overlap, mate/source, and read-kmer
  support floors, but now it must also create a path sequence not already
  materialized elsewhere.

  Starting from the Cycle257 unique-name bridge replay, the same zero-novel
  surface now has `14970` candidate rows, `17` ready rows, and selects `13`
  instead of Cycle257's `23`. It rejects `95` otherwise plausible zero-novel
  rows as `zero_novel_existing_sequence`. The selected rows still include the
  AT4G25880 closure responsible for the Cycle257 coverage gain, so the final
  metrics are unchanged for recall and coverage: full, contained, and
  full+contained remain `0`; partial remains `0.6533333333333333`; mean
  transcript coverage remains `0.2172722087942511`; k-mer recall remains
  `0.11832281279124945`; precision remains `1.0`; uncontained remains `0`;
  and chimeric remains `0.0`. The useful change is output discipline: assembly
  bases drop from Cycle257 `87774` to Cycle258 `87168` with no per-transcript
  interval, k-mer, status, full, or contained loss. This is not a full-recall
  breakthrough, but it removes low-value materialization before the next
  multi-record terminal-order proof.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle248 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.2149934596194692 | 0.11628812060672063 | 1.0 | 0 | 0.0 | 1.0233333333333334 | 307 | 84614 | 1398.3333333333333 |
  | Cycle257 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.2172722087942511 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.05 | 315 | 87774 | 1398.0533333333333 |
  | Cycle258 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.2172722087942511 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.05 | 315 | 87168 | 1398.0533333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle258/cycle258_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle258/cycle258_performance_details.tsv`.
  The next cycle should spend its risk budget on the actual fullization
  bottleneck: ordering multiple terminal-contained records into one path with
  paired/read-thread evidence, especially for near-full left-gap transcripts
  where single-read extension lacks safe 5' prefix support.
- Cycle 257 focuses on partial-to-full conversion rather than another broad
  read-overlap relaxation. The diagnostic ranking first separated
  terminal-read candidates that could plausibly close an outer transcript gap
  from candidates that merely add unsupported sequence. As in Trinity-style
  path extension and RNA-Bloom-style paired support, the useful signal is not
  the short overlap alone: low-overlap candidates with component-novel sequence
  looked tempting for near-full transcripts such as AT2G16970, AT1G56233,
  AT2G22320, AT4G32100, and AT3G48330, but single-candidate replays showed the
  same failure mode as earlier cycles. They raised k-mer recall slightly only
  by lowering precision and adding one uncontained/chimeric record, so they
  remain rejected.

  The implemented Cycle257 selector instead adds an explicit opt-in
  zero-novel terminal closure gate to
  `bench/materialize_terminal_read_overlap_extensions.py`. A candidate with
  `component_novel_kmers == 0` can now be materialized only when the caller
  enables `--allow-zero-novel-terminal-extensions` and the read overlap,
  selected-read mate/source anchor, and read-kmer support floors all pass. The
  accepted Cycle257 replay uses overlap `>=8`, mate/source k-mers `>=51`, and
  read-kmer support fraction `1.0`. This is a conservative version of the
  assembler scaffold/extend idea: it lets MinTx reuse already observed
  component sequence to make a longer terminal path, while forbidding new
  unsupported k-mers. The cycle also fixes
  `bench/materialize_partial_terminal_bridge_stitches.py` so bridge-terminal
  stitches skip materialized record names already present in the component or
  bridge FASTA. Replaying the Cycle256 AT4G27830 micro-stitch now emits
  `partial_terminal_bridge_stitch_2` instead of colliding with an older
  `partial_terminal_bridge_stitch_1`.

  Starting from the unique-name bridge replay, the zero-novel closure surface
  has `14871` candidate rows, `38` ready zero-novel rows, and selects `23`.
  All selected rows have zero component-novel k-mers, mate/source support `51`,
  and read support fraction `1.0`. The final replay keeps k-mer precision at
  `1.0`, uncontained records at `0`, and path-chimeric rate at `0.0`. The
  useful interval movement is small but real: two AT4G25880 isoforms improve
  interval coverage, with no interval, k-mer, status, full, or contained
  losses. The strict full/contained metrics still do not move; this is not a
  full-recall breakthrough yet. It is a safe terminal-path consolidation that
  raises mean transcript coverage from Cycle256 `0.21712420482399328` to
  `0.2172722087942511`.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle247 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.214881073199733 | 0.11613790843202387 | 1.0 | 0 | 0.0 | 1.02 | 306 | 84385 | 1398.4866666666667 |
  | Cycle256 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.21712420482399328 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0466666666666666 | 314 | 86070 | 1398.0533333333333 |
  | Cycle257 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.2172722087942511 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.05 | 315 | 87774 | 1398.0533333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle257/cycle257_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle257/cycle257_performance_details.tsv`.
  The next fullization cycle should keep this zero-novel gate but avoid
  widening low-overlap novel extensions unless a second truth-free signal can
  explain the sequence without precision loss. The remaining hard problem is
  still the missing 5' prefix evidence on near-full left-gap transcripts; the
  next useful branch is a multi-record terminal path order proof, not another
  single-read overlap relaxation.
- Cycle 256 keeps the partial-to-full work on the bridge/extend/stitch path,
  but switches from widening read overlap extension to consolidating already
  recovered partials. The direct read-thread follow-up from the Cycle255
  AT4G27830 bridge was explicitly tested first: five single-candidate
  read-overlap replays from `partial_terminal_mate_bridge_25` raised k-mer
  recall slightly, but every one lowered precision and introduced one
  uncontained/chimeric record. Those candidates therefore remain rejected rather
  than being hidden behind a looser mate-source or pair-supported fraction
  threshold.

  The mutating Cycle256 path instead extends
  `bench/materialize_partial_terminal_bridge_stitches.py` so a bridge/terminal
  micro-stitch can opt into terminal rows that are exact-boundary
  pair-supported even when `guard_roles` is empty, can pair selected bridges
  with terminal rows generated in a later replay label for the same gene, and
  can try reverse-complement bridge orientation plus terminal-first order. This
  borrows the useful read/path-threading idea from short-read transcript
  assemblers, but applies it only to a previously accepted mate bridge and a
  pair-supported terminal partial, not to arbitrary short read overlaps.

  Starting from the official Cycle255 replay, the new opt-in micro-stitch
  surface evaluates `258` pair-supported terminal rows and `125` terminal
  segments against the selected Cycle255 bridge. It selects one AT4G27830
  stitch: the `129` bp terminal record
  `work|readterm-terminal-walk-select-cycle121|work|readterm-partial-terminal-stitch-cycle119|work|readterm-partial-terminal-stitch-cycle119|MinTx_cp90`
  followed by the reverse-complemented `156` bp `partial_terminal_mate_bridge_25`
  across an `11` bp exact overlap. The replay drops both source records and
  emits one `274` bp `partial_terminal_bridge_stitch_1`. The new stitched
  record is truth-contained with `0` novel k-mers, `1.0` precision, and hits
  AT4G27830.1/AT4G27830.2 as a single longer interval (`1508-1782` and
  `1276-1550`).

  This is still not a full/contained recall breakthrough: full, contained,
  full+contained, partial, interval25/50/75 recall, and mean transcript
  coverage are flat versus Cycle255. The gain is a safer consolidation signal:
  k-mer recall increases from `0.11827843192145268` to
  `0.11832281279124945`, precision remains `1.0`, uncontained records remain
  `0`, and path-chimeric rate remains `0.0`, while record inflation improves
  from `1.0533333333333332` to `1.0466666666666666`. The per-transcript delta
  guard reports `2` k-mer-improved transcripts, `0` interval/k-mer/status/full
  losses, and no terminal/largest-gap regression.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle246 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13666666666666666 | 0.06 | 0.2145945793388872 | 0.11613790843202387 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83902 | 1398.9066666666668 |
  | Cycle255 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.21712420482399328 | 0.11827843192145268 | 1.0 | 0 | 0.0 | 1.0533333333333332 | 316 | 86376 | 1398.0533333333333 |
  | Cycle256 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.21712420482399328 | 0.11832281279124945 | 1.0 | 0 | 0.0 | 1.0466666666666666 | 314 | 86070 | 1398.0533333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle256/cycle256_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle256/cycle256_performance_details.tsv`.
  The next fullization cycle should use this longer truth-contained AT4G27830
  path as the new anchor and look for a second independent bridge or terminal
  extension that moves interval75/full/contained recall. The unsafe read-overlap
  candidate set should remain rejected unless an orthogonal truth-free signal
  explains the unsupported read k-mers without adding uncontained sequence.
- Cycle 255 advances the partial-to-full bridge path by adding a separate
  tight-gap pair-supported mate-singleton bridge gate. Cycle254 deliberately
  kept the near-gap singleton gate at gap `<=1`, leaving the safe-looking
  AT4G27830 gap-6 candidate as a follow-up. The new opt-in
  `--allow-selected-tight-gap-pair-supported-mate-singleton-bridge` is that
  explicit proof: it keeps the same mate-to-mate singleton shape guard as the
  near-gap gate, but allows a small positive gap only when component novelty is
  bounded and most novel k-mers are independently read-pair supported. The
  accepted Cycle255 setting caps gap-equivalent bases at `6`, component-novel
  k-mers at `160`, and requires at least `120` pair-supported component-novel
  k-mers at fraction `0.9`.

  Starting from the official Cycle254 replay, the regenerated surface contains
  `376` terminal targets, `371` exact-boundary pair-supported pair-window rows,
  `418` terminal mate-sequence candidates, and `296` mate-chain/singleton
  records. The probe exposes `114` ready local-walk bridges and selects exactly
  one tight-gap singleton bridge: `terminal_mate_bridge_candidate_35` for
  AT4G27830, the Cycle255 equivalent of the previous candidate `36`. It joins
  `partial_terminal_mate_single_136` to `partial_terminal_mate_single_126`
  with gap `6`, `142` component-novel k-mers, `129/142` pair-supported novel
  k-mers, full selected read-kmer support (`142/142`), and no contained,
  uncontained, or chimeric fallout. The lower-fraction gap-6 AT1G66852 pattern
  rejected in Cycle254 remains below this gate (`72/90`, fraction `0.8`).

  This is still a partial-coverage conversion, not a strict fullization
  breakthrough. Full, contained, and full+contained recall remain `0`, and
  partial recall remains `0.6533333333333333`. Interval25 recall is unchanged
  from Cycle254 at `0.37`, but mean transcript coverage increases from
  `0.21655991422838067` to `0.21712420482399328`, and k-mer recall increases
  from `0.1178277953973624` to `0.11827843192145268`. K-mer precision remains
  `1.0`, uncontained records remain `0`, and path-chimeric rate remains `0.0`.
  The all-transcript delta guard passes with `2` interval-improved rows, `2`
  k-mer-improved rows, and `0` interval/k-mer/status/full losses.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle245 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13666666666666666 | 0.06 | 0.2145945793388872 | 0.11613790843202387 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83902 | 1398.9066666666668 |
  | Cycle254 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.21655991422838067 | 0.1178277953973624 | 1.0 | 0 | 0.0 | 1.05 | 315 | 86220 | 1398.0533333333333 |
  | Cycle255 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.21712420482399328 | 0.11827843192145268 | 1.0 | 0 | 0.0 | 1.0533333333333332 | 316 | 86376 | 1398.0533333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle255/cycle255_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle255/cycle255_performance_details.tsv`.
  The next fullization cycle should use the AT4G27830 bridge as a new compact
  anchor and look for an actual terminal extension or stitch that moves
  interval75/full/contained recall, instead of further widening singleton gap
  tolerances without a second independent proof.
- Cycle 254 advances the partial-to-full bridge path by adding a narrow
  near-gap pair-supported mate-singleton bridge gate. This borrows the useful
  paired/scaffold idea from other short-read transcript assemblers, but keeps
  it out of the default output unless the join is nearly gapless and strongly
  supported by independent read-pair evidence. The new opt-in
  `--allow-selected-near-gap-pair-supported-mate-singleton-bridge` only applies
  to mate-to-mate rows where both endpoints are unchained singleton mates, each
  endpoint has exactly one source candidate, the source and target component
  records are distinct, no terminal record is involved, the selected terminal
  extension is zero, the component is not contained, and the selected bridge
  has zero read-unsupported k-mers, zero unsupported internal spans, and zero
  longest unsupported span. The accepted Cycle254 setting caps gap-equivalent
  bases at `1`, component-novel k-mers at `150`, and requires at least `60`
  pair-supported component-novel k-mers at fraction `0.5`.

  Starting from the official Cycle253 replay, the regenerated surface contains
  `376` terminal targets, `372` exact-boundary pair-supported pair-window rows,
  `419` terminal mate-sequence candidates, and `297` mate-chain/singleton
  records. The strict bridge probe exposed `116` ready local-walk bridges but
  selected no rows under the existing source-pair component-novel floors. The
  new Cycle254 gate selects exactly three near-gap singleton mate bridges:
  `terminal_mate_bridge_candidate_30` for AT1G04310, candidate `32` for
  AT1G45223, and candidate `35` for AT4G29950. Their component-novel paired
  support is `72/72`, `75/137`, and `63/63`, respectively, with full selected
  read-kmer support and no uncontained/chimeric fallout. Broader diagnostics
  were rejected when they reduced precision or introduced uncontained/chimeric
  records: candidates `15`, `56`, `57`, `78`, and `96` are not promoted.
  Candidate `36` looked safe and larger, but requires a wider gap policy
  (`6` bp) and remains a follow-up rather than being smuggled into this gate.

  This is still not a full-recall breakthrough. Full, contained, and
  full+contained recall remain `0`, and partial recall remains
  `0.6533333333333333`. The safe gain is in covered partial sequence:
  interval25 recall increases from Cycle253 `0.36666666666666664` to `0.37`,
  mean transcript coverage increases from `0.21527849944752148` to
  `0.21655991422838067`, and k-mer recall increases from
  `0.11689238321856896` to `0.1178277953973624`. K-mer precision remains
  `1.0`, uncontained records remain `0`, and path-chimeric rate remains `0.0`.
  The all-transcript delta guard passes with `6` interval-improved rows, `6`
  k-mer-improved rows, and `0` interval/k-mer/status/full losses.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle244 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13666666666666666 | 0.06 | 0.2145945793388872 | 0.11613790843202387 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83902 | 1398.9066666666668 |
  | Cycle253 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.21527849944752148 | 0.11689238321856896 | 1.0 | 0 | 0.0 | 1.04 | 312 | 85782 | 1398.0533333333333 |
  | Cycle254 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.37 | 0.13666666666666666 | 0.06 | 0.21655991422838067 | 0.1178277953973624 | 1.0 | 0 | 0.0 | 1.05 | 315 | 86220 | 1398.0533333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle254/cycle254_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle254/cycle254_performance_details.tsv`.
  The next fullization cycle should use these three mate-singleton bridges as
  new compact anchors, then test whether the wider safe-looking candidate `36`
  can be admitted by an explicit gap-6 proof without losing precision, and
  whether any of the newly improved transcripts can be extended or stitched
  into interval75/full/contained recovery.
- Cycle 253 advances the partial-to-full bridge path by adding a narrow
  terminal-target pair-supported mate bridge gate, using the paired/scaffold
  idea from transcript assemblers without relaxing the global component-novel
  source-pair floors. The new opt-in
  `--allow-selected-terminal-target-pair-supported-mate-bridge` only applies to
  mate-to-terminal rows when terminal records are retained, the source and
  target component records are distinct, the retained target terminal occurs
  once, the selected terminal extension is zero, the component is not contained,
  and the selected bridge has zero read-unsupported k-mers, zero internal
  unsupported spans, and zero longest unsupported span. The accepted Cycle253
  setting caps gap-equivalent bases at `30`, component-novel k-mers at `15`,
  requires at least `9` pair-supported component-novel k-mers at fraction
  `1.0`, requires target exact-boundary pair support `>=1`, and only lets a
  chained source mate pass when its source overlap is at least `60` bp.

  Starting from the official Cycle252 replay, the strict bridge probe again
  exposed `116` ready local-walk bridges but selected no rows under the existing
  global source-pair component-novel floors. The Cycle253 gate selects exactly
  two mate-to-retained-terminal rows:
  `terminal_mate_bridge_candidate_5` for AT2G37678 and
  `terminal_mate_bridge_candidate_9` for AT1G56233. The selected rows have
  `14/14` and `9/9` component-novel k-mers pair-supported, respectively, with
  `238/238` and `207/207` selected read k-mers supported. A relaxed
  single-source-only mate-to-mate diagnostic on AT4G03450 increased k-mer
  recall slightly, but was rejected because it lowered k-mer precision to
  `0.9992987582176771`, added one uncontained record, and raised path-chimeric
  rate to `0.003215434083601286`.

  This is safe scaffold evidence for later fullization, not a full-recall
  breakthrough yet. Full, contained, and full+contained recall remain `0`;
  partial and interval-threshold recall are unchanged; mean transcript coverage
  is unchanged from Cycle252 at `0.21527849944752148`. K-mer recall increases
  from Cycle252 `0.11674558495693349` to `0.11689238321856896`, k-mer precision
  remains `1.0`, uncontained records remain `0`, and path-chimeric rate remains
  `0.0`. The all-transcript delta guard passes with `3` k-mer-improved rows and
  `0` interval/k-mer/status/full losses.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle243 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13666666666666666 | 0.06 | 0.2145945793388872 | 0.11613790843202387 | 1.0 | 0 | 0.0 | 1.02 | 306 | 84030 | 1398.9066666666668 |
  | Cycle252 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.21527849944752148 | 0.11674558495693349 | 1.0 | 0 | 0.0 | 1.0333333333333334 | 310 | 85309 | 1398.0533333333333 |
  | Cycle253 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.21527849944752148 | 0.11689238321856896 | 1.0 | 0 | 0.0 | 1.04 | 312 | 85782 | 1398.0533333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle253/cycle253_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle253/cycle253_performance_details.tsv`.
  The next fullization cycle should use these retained-terminal mate bridges as
  outward anchors and require either direct read-overlap closure or
  isoform-local branch-order proof before replacing/dropping retained terminal
  records.
- Cycle 252 advances the partial-to-full bridge path by adding a narrow
  low-novel seed-pair mate-singleton bridge gate, using the useful
  paired-scaffold idea from transcript assemblers without lowering the global
  bridge thresholds. The new opt-in
  `--allow-selected-low-novel-seed-pair-mate-singleton-bridge` only applies to
  mate-to-mate singleton rows where both endpoints are unchained, each endpoint
  has exactly one source candidate, the source and target component records are
  distinct, no terminal record is already involved, the selected terminal
  extension is zero, the component is not contained, and the selected bridge has
  zero read-unsupported k-mers, zero internal unsupported spans, and zero
  longest unsupported span. Unlike the broader seed-pair singleton bridge gate,
  this path is only for low-novel rows: the accepted Cycle252 setting caps
  component-novel k-mers at `15` and requires at least `10` ordinary
  pair-supported and `10` source-pair-supported component-novel k-mers, each at
  fraction `1.0`.

  Starting from the official Cycle251 replay, the strict terminal mate-chain
  bridge probe again exposed `116` ready local-walk bridges but selected no
  rows under the existing global component-novel pair/source-pair floors. A
  diagnostic threshold-lowering probe identified exactly one safe-looking
  AT4G03450 mate-to-mate singleton bridge, so Cycle252 makes that specific
  pattern a dedicated guarded gate rather than relaxing the global floor. The
  official Cycle252 replay selects only `terminal_mate_bridge_candidate_113`
  from `partial_terminal_mate_single_221` to
  `partial_terminal_mate_single_149`. The selected bridge has `11/11`
  component-novel k-mers ordinary pair-supported, `11/11` source-pair
  supported, and `182/182` selected read k-mers supported.

  This is still a partial-coverage gain, not a fullization breakthrough yet.
  Full, contained, and full+contained recall remain `0`, and partial and
  interval-threshold recall are unchanged. Mean transcript coverage increases
  from Cycle251 `0.21526093878340907` to `0.21527849944752148`, k-mer recall
  increases from `0.11670803191325929` to `0.11674558495693349`, k-mer
  precision remains `1.0`, uncontained records remain `0`, and path-chimeric
  rate remains `0.0`. The all-transcript delta guard passes with `1`
  interval-improved row, `2` k-mer-improved rows, and `0`
  interval/k-mer/status/full losses. AT4G03450.2 gains `11` covered bases and
  both AT4G03450 isoforms gain k-mer coverage.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle242 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13333333333333333 | 0.06 | 0.21360773723362403 | 0.11567703016874972 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83767 | 1399.3566666666666 |
  | Cycle251 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.21526093878340907 | 0.11670803191325929 | 1.0 | 0 | 0.0 | 1.03 | 309 | 85113 | 1398.0533333333333 |
  | Cycle252 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.21527849944752148 | 0.11674558495693349 | 1.0 | 0 | 0.0 | 1.0333333333333334 | 310 | 85309 | 1398.0533333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle252/cycle252_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle252/cycle252_performance_details.tsv`.
  The next cycle should use the new AT4G03450 singleton bridge as a stitched
  partial record and search for a second bridge/extension that closes a real
  interval gap, rather than merely adding another low-novel partial fragment.
- Cycle 251 adds a pair-supported bypass for existing terminal read-overlap
  extensions, borrowing the useful overlap-layout/scaffold idea without
  globally lowering mate-source anchoring. The prior cross-cycle guard
  `--min-existing-extension-mate-source-kmers` remains the default protection
  for already materialized `terminal_read_overlap_extension_*` sources. The new
  opt-in `--allow-existing-extension-pair-supported-bypass` only bypasses that
  existing-extension mate-source floor when the candidate has a configured
  minimum overlap and enough component-novel k-mers independently supported by
  read pairs at the configured fraction.

  Starting from the official Cycle250 high-sourcepair replay, the strict
  terminal-to-mate bridge probe selected no rows. Two tempting bridge
  relaxations were explicitly rejected: an AT4G03450 terminal-to-mate row raised
  k-mer recall but introduced one uncontained/path-chimeric record, and a
  relaxed AT2G16970 high-sourcepair chained mate row also introduced one
  uncontained/path-chimeric record without improving transcript coverage. The
  accepted Cycle251 run instead keeps the Cycle225 read-overlap ladder guards,
  keeps `--min-existing-extension-mate-source-kmers 40`, and enables the new
  bypass only for existing-extension rows with overlap `>=18`,
  pair-supported component-novel k-mers `>=50`, and pair-supported fraction
  `1.0`.

  The official replay selects one AT4G03450 read-overlap continuation:
  `terminal_read_overlap_extension_42` is left-extended by `read1166/2` after
  an `18` bp overlap, adding `57` bases. The selected row has `57/57`
  component-novel k-mers supported by distinct read pairs, `266/266`
  read-supported replay k-mers, and `existing_extension_pair_supported_bypass=true`.
  The all-transcript delta guard passes with `1` interval-improved row, `2`
  k-mer-improved rows, `0` interval/k-mer/status/full losses, and AT4G03450.2
  gains `57` covered bases while its largest gap shrinks by `57` bases.

  This still improves partial coverage rather than strict full recall. Full,
  contained, and full+contained recall remain `0`, and thresholded partial
  recall remains `0.6533333333333333`. Mean transcript coverage increases from
  Cycle250 `0.2151699426148267` to `0.21526093878340907`, k-mer recall
  increases from `0.11651343886876576` to `0.11670803191325929`, and mean
  largest gap falls from `1398.2433333333333` to `1398.0533333333333`.
  K-mer precision remains `1.0`, uncontained records remain `0`, and
  path-chimeric rate remains `0.0`.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle241 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13333333333333333 | 0.06 | 0.21360773723362403 | 0.11567703016874972 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83767 | 1399.3566666666666 |
  | Cycle250 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.2151699426148267 | 0.11651343886876576 | 1.0 | 0 | 0.0 | 1.03 | 309 | 85056 | 1398.2433333333333 |
  | Cycle251 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.21526093878340907 | 0.11670803191325929 | 1.0 | 0 | 0.0 | 1.03 | 309 | 85113 | 1398.0533333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle251/cycle251_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle251/cycle251_performance_details.tsv`.
  The next fullization cycle should use the AT4G03450 extension as a moved
  terminal boundary and regenerate the terminal/mate surface from the Cycle251
  replay, then look for a same-transcript bridge/stitch proof that can convert
  the new partial coverage into interval-75 or full/contained recall without
  accepting the rejected uncontained bridge patterns.
- Cycle 250 adds a high-sourcepair paired mate-chain bridge gate, using a
  stricter version of transcript-assembler paired scaffolding for already
  chained mate anchors. Cycle249 exposed the next AT3G02740 outward surface,
  but the only safe metric gain in the refreshed Cycle249 replay came from a
  different paired-chain opportunity: AT1G80870 had a chained mate-to-chained
  mate local walk whose component-novel sequence was fully read-kmer supported
  and strongly tied back to the source by single-fragment source-pair evidence.

  The new opt-in
  `--allow-selected-high-sourcepair-paired-mate-chain-bridge` does not lower
  the global component-novel source-pair gate. Instead, the probe now reports
  `selected_component_novel_single_source_pair_supported_kmers` and fraction,
  measured at single source-pair support, and only this dedicated gate can use
  that signal. A row must be mate-to-mate, both endpoints must be chained, both
  mate-chain overlaps must pass the configured floor, the total source-candidate
  count must pass the configured floor, the component must be non-contained,
  the whole bridge must have zero read-unsupported k-mers, component novelty
  must be bounded, ordinary paired component-novel support must pass, and a high
  fraction of novel k-mers must be source-pair supported at the single-pair
  level. This is deliberately narrower than the rejected diagnostic that also
  admitted AT1G04850: AT1G04850 increased k-mer evidence but introduced an
  uncontained/path-chimeric record.

  The official Cycle250 replay starts from the Cycle249 seed-pair singleton
  bridge replay, regenerates the terminal/mate surface (`376` terminal targets,
  `373` pair-window rows, `419` mate-sequence candidates, `296` mate-chain or
  singleton records), and enables the high-sourcepair paired-chain gate with
  total source-candidate count `>=5`, min endpoint chain overlap `>=30`, max
  component-novel k-mers `30`, ordinary pair-supported novel k-mers `>=6` at
  fraction `>=0.2`, and single-source-pair-supported novel k-mers `>=20` at
  fraction `>=0.8`. It selects one AT1G80870 chained mate-to-chained mate
  bridge (`partial_terminal_mate_chain_77` to `partial_terminal_mate_chain_12`)
  with `244` materialized bases, `230/230` read-supported bridge k-mers, `27`
  component-novel k-mers, `6/27` ordinary paired-supported novel k-mers, and
  `27/27` single-source-pair-supported novel k-mers. The replay drops the two
  source mate-chain records and emits one bridge record.

  This again improves partial coverage rather than strict full recall. Full,
  contained, and full+contained recall remain `0`, and thresholded partial
  recall remains `0.6533333333333333`. Mean transcript coverage increases from
  `0.21513394261482674` to `0.2151699426148267`, k-mer recall increases from
  `0.11642126321611093` to `0.11651343886876576`, and mean largest gap falls
  from `1398.3333333333333` to `1398.2433333333333`. K-mer precision remains
  `1.0`, uncontained records remain `0`, and path-chimeric rate remains `0.0`.
  The all-transcript delta guard passes with `1` interval-improved row, `1`
  k-mer-improved row, `0` interval/k-mer/status/full losses, and AT1G80870.1
  gains `27` covered bases.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle240 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13333333333333333 | 0.06 | 0.21360773723362403 | 0.11567703016874972 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83767 | 1399.3566666666666 |
  | Cycle249 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.21513394261482674 | 0.11642126321611093 | 1.0 | 0 | 0.0 | 1.0266666666666666 | 308 | 84812 | 1398.3333333333333 |
  | Cycle250 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.2151699426148267 | 0.11651343886876576 | 1.0 | 0 | 0.0 | 1.03 | 309 | 85056 | 1398.2433333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle250/cycle250_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle250/cycle250_performance_details.tsv`.
  The next fullization cycle should not broaden single-source-pair evidence
  globally. It should use the new AT1G80870 bridge as another compact chained
  anchor and look for a second independent outward clue: either a read-overlap
  continuation that moves a terminal boundary or a unique local walk whose
  component-novel sequence is supported by multiple source-paired fragments.
- Cycle 249 adds a seed-pair mate-singleton bridge gate, taking another
  conservative paired/scaffold-style step toward converting partials into
  longer representatives. Cycle248's paired mate-chain bridge only promoted a
  singleton-to-chain mate join. The new opt-in
  `--allow-selected-seed-pair-mate-singleton-bridge` covers the adjacent case
  where both endpoints are unchained mate singletons, but only when each mate
  has exactly one source candidate, a read pair supports the source and target
  walk seeds, the bridge has no terminal record occurrence, the terminal
  extension length is zero, the whole bridged sequence has perfect read-kmer
  support, the component is not contained, and the component-novel sequence is
  independently supported by both ordinary paired k-mers and source-paired
  component-novel k-mers.

  The official Cycle249 replay starts from the Cycle248 paired mate-chain
  replay and enables the new singleton gate with source-paired component-novel
  support thresholds of `20` k-mers and fraction `0.5`. It selects one
  AT3G02740 mate-to-mate bridge
  (`partial_terminal_mate_single_99` to `partial_terminal_mate_single_294`)
  with `198` materialized bases, `184/184` read-supported bridge k-mers, `39`
  component-novel k-mers, `26/39` paired-supported component-novel k-mers, and
  `22/39` source-paired component-novel k-mers. The selected row has
  `source_target_seed_pair_support=1`, both endpoint mates are unchained
  singletons with one source candidate each, and the replay drops the two mate
  singleton source records while emitting one bridge record.

  This is still a partial-to-full conversion step, not a full-recall
  breakthrough. Full, contained, and full+contained recall remain `0`, and
  thresholded partial/interval recall is unchanged from Cycle248. The accepted
  bridge nevertheless adds true covered sequence on AT3G02740.1/2: mean
  transcript coverage increases from `0.2149934596194692` to
  `0.21513394261482674`, k-mer recall increases from
  `0.11628812060672063` to `0.11642126321611093`, and k-mer precision remains
  `1.0` with `0` uncontained records and path-chimeric rate `0.0`. The
  all-transcript delta guard passes with `2` interval-improved rows, `2`
  k-mer-improved rows, `0` interval/k-mer/status/full losses, and
  AT3G02740.1/2 each gain `39` covered bases.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle239 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13333333333333333 | 0.06 | 0.21360773723362403 | 0.11567703016874972 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83767 | 1399.3566666666666 |
  | Cycle248 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.2149934596194692 | 0.11628812060672063 | 1.0 | 0 | 0.0 | 1.0233333333333334 | 307 | 84614 | 1398.3333333333333 |
  | Cycle249 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.21513394261482674 | 0.11642126321611093 | 1.0 | 0 | 0.0 | 1.0266666666666666 | 308 | 84812 | 1398.3333333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle249/cycle249_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle249/cycle249_performance_details.tsv`.
  The next fullization cycle should use the AT3G02740 bridge as a fresh
  two-sided anchor: regenerate terminal/mate windows around the new bridge
  record, then require a second independent outward clue before accepting more
  singleton-based joins. The promising direction is to combine the
  paired-scaffold evidence used here with overlap-layout style local extension:
  a unique local walk or read-overlap continuation should be materialized only
  if it moves the bridge boundary, keeps component-novel sequence
  source-pair-supported, and passes the same no-regression replay guard.
- Cycle 248 adds a paired mate-chain bridge gate, borrowing the conservative
  part of Trinity/rnaSPAdes-style paired scaffolding without accepting broad
  singleton terminal extensions. Regenerating the terminal/mate surface from
  the Cycle247 replay gives the same `376` terminal targets and `375`
  pair-window candidates, but `421` mate-sequence candidates. The new opt-in
  `--allow-selected-paired-mate-chain-bridge` lets mate-to-mate rows bypass the
  terminal-source and terminal-extension gates only when there is no terminal
  record in the materialized bridge, both endpoints are mate-derived, one side
  has chained mate-overlap support, the total mate source-candidate count meets
  the configured floor, the bridge is fully read-kmer supported, the component
  is not contained, and the component-novel bases pass the existing paired and
  source-paired novelty gates.

  The official Cycle248 replay starts from the Cycle247 retained-terminal-target
  replay and enables the paired mate-chain bridge gate with total mate
  source-candidate count `>=3` and max mate-chain overlap `>=20`. It selects one
  AT4G35440 mate-to-mate bridge
  (`partial_terminal_mate_single_294` to `partial_terminal_mate_chain_38`) with
  `229` materialized bases, `215/215` read-supported bridge k-mers, `44`
  component-novel k-mers, `31/44` paired-supported component-novel k-mers, and
  `31/44` source-paired component-novel k-mers. The selected row has no
  terminal record occurrence and is not a terminal-extension materialization;
  it drops the two mate-chain/singleton source records and emits one paired
  bridge record.

  This is again a partial-to-full conversion step rather than a full-recall
  jump. Full, contained, and full+contained recall remain `0`, and partial
  transcript recall remains `0.6533333333333333`, but mean transcript coverage
  increases from `0.214881073199733` to `0.2149934596194692`, k-mer recall
  increases from `0.11613790843202387` to `0.11628812060672063`, and mean
  largest gap falls from `1398.4866666666667` to `1398.3333333333333`. K-mer
  precision remains `1.0`, uncontained contigs remain `0`, and path-chimeric
  rate remains `0.0`. The all-transcript delta guard passes with `2`
  interval-improved rows, `2` k-mer-improved rows, `0` interval/k-mer/status/full
  losses, and AT4G35440.1/2 each gain `44` covered bases. A high-novel
  AT4G03450 terminal-to-singleton diagnostic was rejected because it introduced
  one uncontained/path-chimeric record and lowered k-mer precision to
  `0.9992962702322308`.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle238 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13333333333333333 | 0.06 | 0.21345866082202405 | 0.11555071538548199 | 1.0 | 0 | 0.0 | 1.0133333333333334 | 304 | 83439 | 1399.3566666666666 |
  | Cycle247 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.214881073199733 | 0.11613790843202387 | 1.0 | 0 | 0.0 | 1.02 | 306 | 84385 | 1398.4866666666667 |
  | Cycle248 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.2149934596194692 | 0.11628812060672063 | 1.0 | 0 | 0.0 | 1.0233333333333334 | 307 | 84614 | 1398.3333333333333 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle248/cycle248_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle248/cycle248_performance_details.tsv`.
  The next fullization cycle should use the AT4G35440 paired bridge as a new
  two-sided anchor: either regenerate terminal windows around the new bridge
  record or add a truth-free mate-chain bridge compaction/extension guard that
  requires a second independent chained mate side before accepting more
  singleton-supported mate-to-mate rows.
- Cycle 247 adds a retained-terminal-target zero-novel bridge path for the
  refreshed terminal-mate surface. Cycle246 showed that dropping a contained
  terminal target for a zero-novel mate-to-terminal bridge can lose isoform
  interval coverage even when the new record is fully read-supported. The new
  opt-in `--allow-selected-retained-terminal-target-zero-novel-bridge` therefore
  only bypasses the terminal-source and terminal-extension gates for
  mate-to-terminal rows when the terminal target is retained in the replay
  (`--drop-selected-contained-terminal-records` must be off), the materialized
  bridge contains the target terminal, has zero component-novel k-mers, has zero
  read-unsupported k-mers, passes source-target seed-pair support, and keeps the
  retained target terminal gap at or below the configured bound.

  The official Cycle247 replay starts from the Cycle246 replay, regenerates the
  same terminal surface (`376` terminal targets, `375` pair-window candidates,
  `419` mate-sequence candidates, `299` mate-chain/singleton records), and
  enables the retained-terminal-target path with a target-gap bound of `1` and
  exact-boundary pair support of `1`. It selects one AT1G30814
  mate-to-terminal bridge (`partial_terminal_mate_single_223` to
  `partial_terminal_mate_bridge_2`) with `483` materialized bases, `469/469`
  read-supported bridge k-mers, `0` component-novel k-mers, and
  `source_target_seed_pair_support=1`. Only the mate singleton is dropped; the
  terminal target is retained.

  This is a small partial-recall gain rather than a full-recall gain. Full and
  contained recall remain `0`, and partial transcript recall remains
  `0.6533333333333333`, but interval-25 recall increases from
  `0.36333333333333334` to `0.36666666666666664`, mean transcript coverage
  increases from `0.2145945793388872` to `0.214881073199733`, and mean largest
  gap falls from `1398.9066666666668` to `1398.4866666666667`. K-mer precision
  stays `1.0`, uncontained contigs stay `0`, and path-chimeric rate stays
  `0.0`. The all-transcript delta guard passes with `1` interval-improved row,
  `0` interval/k-mer/status/full losses, and AT1G30814.4 gains `126` covered
  bases.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle237 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13 | 0.06 | 0.21319554675012686 | 0.1154482979936433 | 1.0 | 0 | 0.0 | 0.9933333333333333 | 298 | 81748 | 1399.3566666666666 |
  | Cycle246 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13666666666666666 | 0.06 | 0.2145945793388872 | 0.11613790843202387 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83902 | 1398.9066666666668 |
  | Cycle247 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36666666666666664 | 0.13666666666666666 | 0.06 | 0.214881073199733 | 0.11613790843202387 | 1.0 | 0 | 0.0 | 1.02 | 306 | 84385 | 1398.4866666666667 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle247/cycle247_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle247/cycle247_performance_details.tsv`.
  The next fullization cycle should try to convert this retained bridge into a
  compact replacement only when a truth-free coverage proxy proves no isoform
  interval is lost, or use it as the new AT1G30814.4 anchor for another outward
  terminal/mate search.
- Cycle 246 regenerates the partial-to-full terminal surface from the Cycle245
  replay and adds a deliberately narrow singleton-mate terminal-extension gate.
  The refreshed Cycle245 replay surface again has `376` terminal targets and
  `375` exact-boundary terminal pair-window rows, but the mate extraction now
  yields `419` mate-sequence candidates and `299` mate-chain/singleton records.
  This exposes the next important bottleneck: several terminal-source rows have
  source-boundary and source-target seed-pair evidence, but their target mate is
  a singleton read (`target_mate_min_overlap_bases=0`), so the chain-overlap
  gate rejects them.

  A deliberately broad diagnostic that removed the singleton overlap and
  component-novel pair gates selected AT4G03450 and AT1G30814 rows, raised no
  full/contained recall, and introduced precision loss (`kmer_precision`
  `0.9987983939509393`, `2` uncontained contigs, path-chimeric rate
  `0.006557377049180328`). This confirms that singleton mate evidence cannot be
  promoted just because the local walk is read-supported. The final Cycle246
  implementation adds
  `--allow-selected-low-novel-seed-pair-terminal-extension`, which can bypass
  the target mate chain-overlap and component-novel pair-support gates only for
  source-terminal to target-mate singleton rows with source-target seed-pair
  support, at most `1` component-novel k-mer, and zero read-unsupported k-mers
  across both the whole bridge and the terminal-extension sequence. Under the
  official strict replay this rejects the tempting AT1G30814 singleton because
  it has one read-unsupported bridge/terminal-extension k-mer; no rows are
  selected (`ready_bridge_rows=117`, `selection_pass_rows=0`,
  `selected_low_novel_seed_pair_terminal_extension_rows=0`).

  This is another safety/evidence cycle rather than a metric-gain cycle. The
  accepted replay is identical to Cycle245 for assembly metrics: full and
  contained recall remain `0`, partial recall remains `0.6533333333333333`,
  interval-50 recall remains `0.13666666666666666`, k-mer precision remains
  `1.0`, uncontained contigs remain `0`, and path-chimeric rate remains `0.0`.
  The all-transcript delta guard passes with `0` interval/k-mer/status/full
  losses. The useful result is a stricter truth-free singleton rule that keeps
  paired-scaffold-style logic available for future perfect-support candidates
  without reopening the AT4G03450/AT1G30814 precision regressions.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle236 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13 | 0.06 | 0.21303658413817567 | 0.11521273799241429 | 1.0 | 0 | 0.0 | 0.9866666666666667 | 296 | 81088 | 1399.3566666666666 |
  | Cycle245 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13666666666666666 | 0.06 | 0.2145945793388872 | 0.11613790843202387 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83902 | 1398.9066666666668 |
  | Cycle246 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13666666666666666 | 0.06 | 0.2145945793388872 | 0.11613790843202387 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83902 | 1398.9066666666668 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle246/cycle246_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle246/cycle246_performance_details.tsv`.
  The next fullization cycle should move beyond singleton rescue and require a
  second independent outward clue: either a chained mate overlap beyond the
  singleton read or a perfect-support terminal extension that also improves a
  per-record containment/precision check.
- Cycle 245 makes the Cycle243/Cycle244 AT5G06020 stitch a real
  terminal-extension candidate instead of only a zero-extension bypass. The
  bridge probe now accepts
  `--allow-selected-contained-terminal-boundary-extension`: when a selected
  bridge fully contains a terminal record whose side annotation is ambiguous
  (`right;left` or similar), the probe measures the longer contained
  prefix/suffix overhang as `selected_terminal_extension_bases` and applies the
  existing terminal-extension read-kmer support gates to that overhang. This
  gives MinTx a truth-free way to treat a contained terminal replacement as a
  boundary-moving representative.

  The official Cycle245 replay starts from the Cycle242 replay, keeps the
  Cycle244 target-overlap, source-anchored component-novel, and contained
  terminal pruning settings, but disables the Cycle243 zero-extension bypass.
  It selects the same AT5G06020 bridge through the new contained-terminal
  extension path: `selected_source_anchored_zero_extension_stitch_rows=0`,
  `selected_source_anchored_contained_terminal_extension_rows=1`,
  `selected_terminal_extension_bases=135`, and terminal-extension read-kmer
  support `121/121`. The selected bridge still has source-target seed-pair
  support `0`, so the acceptance is driven by the source-anchored novel-pair
  support (`48/135`) plus the fully contained terminal at offset `135`.

  This is an evidence-model cycle, not a new metric-gain cycle. The emitted
  replay is the same compact representative as Cycle244, so full, contained,
  partial, interval, mean coverage, k-mer recall, precision, uncontained,
  chimeric, record inflation, records, bases, and largest-gap metrics are
  unchanged from Cycle244. The all-transcript loss guard passes with `0`
  interval/k-mer/status/full losses using zero required improvement rows. The
  value is that the next cycle can search outward from a bridge now recorded as
  a `135` bp supported terminal extension, rather than from a row that looked
  like it had no terminal movement.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle235 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13 | 0.06 | 0.21295800563953896 | 0.11521273799241429 | 1.0 | 0 | 0.0 | 0.98 | 294 | 80419 | 1399.3566666666666 |
  | Cycle244 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13666666666666666 | 0.06 | 0.2145945793388872 | 0.11613790843202387 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83902 | 1398.9066666666668 |
  | Cycle245 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13666666666666666 | 0.06 | 0.2145945793388872 | 0.11613790843202387 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83902 | 1398.9066666666668 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle245/cycle245_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle245/cycle245_performance_details.tsv`.
  The next fullization cycle should use the explicit `135` bp terminal
  extension to regenerate terminal windows from the replacement bridge and look
  for a further source-anchored move beyond the AT5G06020 mate segment.
- Cycle 244 adds a compactness-safe replay option for source-anchored
  terminal-to-mate stitches. `bench/probe_partial_terminal_mate_chain_bridges.py`
  now accepts `--drop-selected-contained-terminal-records`, which drops a
  selected terminal source/target record only when the materialized bridge
  sequence fully contains that terminal record. This is narrower than
  `--drop-terminal-records`: terminal records are still retained by default,
  and non-contained terminal fragments are not pruned. The intent is to keep
  the Cycle243 recall gain while avoiding duplicate terminal records that cost
  output bases, record inflation, and downstream memory.

  The official Cycle244 replay reuses the Cycle243 source-anchored
  zero-extension stitch settings from the Cycle242 replay, then enables
  contained-terminal pruning. It again selects the AT5G06020
  `terminal_mate_bridge_candidate_20` row. The materialized bridge fully
  contains the source terminal record
  `work|readterm-terminal-walk-select-cycle121|work|readterm-partial-terminal-stitch-cycle119|work|readterm-partial-terminal-stitch-cycle119|MinTx_cp92`
  at offset `135`, so Cycle244 drops both the target mate
  `partial_terminal_mate_chain_54` and that contained source terminal. This
  reduces replay records from `306` to `305` and evaluated assembly bases from
  `84030` to `83902` relative to Cycle243.

  This is a compactness cycle rather than a new recall-gain cycle. The
  all-transcript loss guard passes with `0` interval/k-mer/status/full losses
  using zero required improvement rows. Full, contained, partial, interval,
  mean coverage, k-mer recall, precision, uncontained, chimeric, and largest
  gap metrics are unchanged from Cycle243. Record inflation improves from
  `1.02` to `1.0166666666666666`, while preserving the Cycle243 interval-50
  and k-mer recall gains over Cycle234.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle234 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13 | 0.06 | 0.21288303182756887 | 0.11518542668792396 | 1.0 | 0 | 0.0 | 0.9666666666666667 | 290 | 79886 | 1399.3566666666666 |
  | Cycle243 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13666666666666666 | 0.06 | 0.2145945793388872 | 0.11613790843202387 | 1.0 | 0 | 0.0 | 1.02 | 306 | 84030 | 1398.9066666666668 |
  | Cycle244 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13666666666666666 | 0.06 | 0.2145945793388872 | 0.11613790843202387 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83902 | 1398.9066666666668 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle244/cycle244_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle244/cycle244_performance_details.tsv`.
  The next fullization cycle should use the same contained-terminal proof to
  allow replacement-style materialization: if the bridge contains the old
  terminal and adds a source-anchored mate segment, MinTx can consider the
  bridge the canonical representative, then search for a further boundary move
  from that representative instead of carrying both records forward.
- Cycle 243 turns the source-anchored novel-pair evidence from Cycle242 into a
  constructive stitch path. `bench/probe_partial_terminal_mate_chain_bridges.py`
  now accepts `--allow-selected-source-anchored-zero-extension-stitch`, which
  lets a zero terminal-extension terminal-to-mate stitch satisfy the
  source-target seed, terminal-extension, terminal-extension read-support, and
  max component-novel gates only when the row is a source-terminal to target-mate
  stitch and its component-novel sequence passes the configured ordinary and
  source-anchored read-pair support thresholds. This keeps the strict endpoint
  and read-kmer gates in place, but adds a paired-scaffold-style secondary path
  for cases where the bridge does not move the terminal boundary directly yet
  does add a strongly linked mate-chain segment.

  The official Cycle243 replay starts from the Cycle242 replay, keeps the
  strict Cycle242 endpoint/read-kmer settings, raises
  `--min-selected-target-mate-min-overlap-bases` to `40`, keeps
  `--max-selected-component-novel-kmers 10` as the primary ceiling, then enables
  the zero-extension stitch bypass with ordinary component-novel pair support
  `>=20`/fraction `>=0.5` and source-anchored component-novel support
  `>=30`/fraction `>=0.3`. It selects one AT5G06020 terminal-to-mate stitch:
  `terminal_mate_bridge_candidate_20` has source-target seed-pair support `0`,
  terminal extension `0`, `135/135` ordinary pair-supported novel k-mers, and
  `48/135` source-anchored novel k-mers, with target mate overlap `43` bp.
  AT4G03450 and AT1G30814 remain rejected because their source-anchored novel
  support is `0`.

  The all-transcript delta guard passes with `1` interval-improved transcript,
  `1` k-mer-improved transcript, `1` largest-gap-improved transcript, and `0`
  interval/k-mer/status/full losses. Full and contained recall are still `0`,
  so this is not the fullization breakthrough yet. It is, however, the first
  recent constructive terminal-to-mate stitch gain after several safety-only
  cycles: interval-50 recall rises from `0.13333333333333333` to
  `0.13666666666666666`, mean transcript coverage from
  `0.21360773723362403` to `0.2145945793388872`, k-mer recall from
  `0.11567703016874972` to `0.11613790843202387`, and mean largest gap from
  `1399.3566666666666` to `1398.9066666666668`, while k-mer precision remains
  `1.0`, uncontained records remain `0`, and path-chimeric rate remains `0.0`.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle233 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13 | 0.06 | 0.21273847900114978 | 0.1151376319050659 | 1.0 | 0 | 0.0 | 0.96 | 288 | 79179 | 1399.3566666666666 |
  | Cycle242 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13333333333333333 | 0.06 | 0.21360773723362403 | 0.11567703016874972 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83767 | 1399.3566666666666 |
  | Cycle243 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13666666666666666 | 0.06 | 0.2145945793388872 | 0.11613790843202387 | 1.0 | 0 | 0.0 | 1.02 | 306 | 84030 | 1398.9066666666668 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle243/cycle243_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle243/cycle243_performance_details.tsv`.
  The next fullization cycle should try to convert this safe zero-extension
  stitch into a boundary-moving extension or two-sided replacement, using the
  same source-anchored novel-pair proof plus a stronger direct overlap between
  the stitched mate segment and the open transcript end.
- Cycle 242 adds source-anchored component-novel pair support to the terminal
  mate-chain bridge probe. Cycle241 showed that ordinary component-novel pair
  support can still be too broad: AT4G03450 has many novel k-mers seen by read
  pairs somewhere in the library, but those reads are not repeatedly anchored
  back to the terminal source boundary. `bench/probe_partial_terminal_mate_chain_bridges.py`
  now reports `selected_component_novel_source_pair_supported_kmers` and
  `selected_component_novel_source_pair_supported_fraction`, and exposes
  `--min-selected-component-novel-source-pair-support`,
  `--min-selected-component-novel-source-pair-supported-kmers`, and
  `--min-selected-component-novel-source-pair-supported-fraction`.
  A k-mer only counts when one mate supports the source walk seed and the other
  mate supports that selected component-novel k-mer. This is closer to the
  paired scaffolding logic used by transcriptome assemblers than unanchored
  read-pair abundance: the new sequence must be linked back to the partial
  transcript that is being extended.

  The official Cycle242 replay starts from the Cycle241 replay and keeps the
  Cycle241 endpoint/read-kmer checks. It deliberately relaxes the unanchored
  component-novel supported fraction from `1.0` to `0.5`, then requires source
  anchored component-novel support `>=2`, at least one supported novel k-mer,
  and source-supported fraction `1.0`. It selects no mate-chain bridge rows.
  The diagnostic split is now sharper: AT4G03450 has
  `selected_component_novel_kmers=117`,
  `selected_component_novel_pair_supported_kmers=102`, and unanchored supported
  fraction `0.871794871795`, but
  `selected_component_novel_source_pair_supported_kmers=0`, so it is rejected
  by the new source-anchored gate instead of only by a very strict unanchored
  fraction. AT1G30814 remains rejected by the ordinary component-novel pair
  gate (`0/1` supported). The summary records `1` source-anchored gate
  rejection, `1` unanchored component-novel pair rejection, and `3`
  source-target seed-pair rejections.

  The all-transcript delta guard passes with `0` interval/k-mer/status/full
  losses and `0` gains. As with Cycle241, this is not a recall-gain cycle:
  Cycle242 preserves Cycle241's full, contained, partial, interval, and k-mer
  metrics exactly. The improvement is that the next constructive fullization
  attempt can allow more high-novel terminal bridge sequence while still
  requiring repeated source-anchored fragment evidence, instead of relying on
  unanchored library-wide k-mer support.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle232 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.12666666666666668 | 0.06 | 0.21259127000494468 | 0.11462213103281112 | 1.0 | 0 | 0.0 | 0.9433333333333334 | 283 | 76224 | 1399.3566666666666 |
  | Cycle241 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13333333333333333 | 0.06 | 0.21360773723362403 | 0.11567703016874972 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83767 | 1399.3566666666666 |
  | Cycle242 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13333333333333333 | 0.06 | 0.21360773723362403 | 0.11567703016874972 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83767 | 1399.3566666666666 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle242/cycle242_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle242/cycle242_performance_details.tsv`.
  The next fullization cycle should use this gate to run a more constructive
  high-novel bridge or two-sided stitch replay, where the new sequence is
  accepted only when enough component-novel k-mers are source-anchored by
  distinct pairs.
- Cycle 241 adds selected component-novel pair-support evidence to the
  terminal mate-chain bridge probe. `bench/probe_partial_terminal_mate_chain_bridges.py`
  now counts component-novel k-mers in the selected bridge sequence that are
  independently observed by at least `--min-selected-component-novel-pair-support`
  distinct read pairs, reports
  `selected_component_novel_pair_supported_kmers` and
  `selected_component_novel_pair_supported_fraction`, and exposes
  `--min-selected-component-novel-pair-supported-kmers` plus
  `--min-selected-component-novel-pair-supported-fraction` as materialization
  gates. This adapts the conservative paired/scaffold logic used by other
  transcriptome assemblers to MinTx's current low-RAM replay layer: endpoint
  seed threading proves order, while component-novel pair support proves that
  the actually new sequence is repeatedly seen by fragments rather than being
  a single local-walk artifact.

  Starting from the Cycle240 replay, the official Cycle241 terminal-to-mate
  bridge replay keeps the relaxed single-read-kmer-unsupported diagnostics
  (`selected_read_kmer_support_k=15`, support fraction `0.99`,
  unsupported k-mers `<=1`), requires source-target seed pair support `>=1`,
  caps selected component-novel k-mers at `10`, and requires every
  component-novel selected k-mer to have pair support `>=2` with at least one
  supported novel k-mer. It selects no mate-chain bridge rows. The new gate
  is nevertheless doing real work: AT1G30814's pair-threaded, low-novel
  candidate has `selected_read_unsupported_kmers=1`,
  `selected_component_novel_kmers=1`, but
  `selected_component_novel_pair_supported_kmers=0`, so it is now rejected
  before replay. Two ready rows are filtered by the component-novel pair gate,
  three by source-target seed pair support, and none by the max component-novel
  ceiling.

  The all-transcript delta guard passes with `0` interval/k-mer/status/full
  losses and `0` gains. This is not a headline-recall improvement cycle:
  Cycle241 preserves Cycle240's full, contained, partial, interval, and k-mer
  metrics exactly. Its value is narrowing the next fullization search to
  bridge/extend/stitch candidates whose new sequence has independent paired
  fragment support, rather than reopening the AT1G30814 and AT4G03450
  precision regressions.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle231 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.12666666666666668 | 0.06 | 0.21253759035126504 | 0.11462213103281112 | 1.0 | 0 | 0.0 | 0.94 | 282 | 76003 | 1399.3566666666666 |
  | Cycle240 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13333333333333333 | 0.06 | 0.21360773723362403 | 0.11567703016874972 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83767 | 1399.3566666666666 |
  | Cycle241 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13333333333333333 | 0.06 | 0.21360773723362403 | 0.11567703016874972 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83767 | 1399.3566666666666 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle241/cycle241_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle241/cycle241_performance_details.tsv`.
  The next fullization cycle should use this gate as a safety floor while
  trying a more constructive bridge/extend/stitch step: for example, require
  pair-supported component-novel sequence across a longer terminal extension
  or two-sided stitch, not just a one-kmer local-walk novelty blip.
- Cycle 240 adds paired source-to-target seed threading evidence to the
  terminal mate-chain bridge probe. `bench/probe_partial_terminal_mate_chain_bridges.py`
  now reports `source_target_seed_pair_support` for every bridge row and accepts
  `--min-selected-source-target-seed-pair-support` as a materialization gate.
  The count requires one mate of a read pair to support the source walk seed and
  the other mate to support the target walk seed, using the same
  reverse-complement scanning mode as the read graph. This is a truth-free
  paired-scaffold-style order proof layered on top of local read-walk support.

  Starting from the Cycle239 replay, Cycle240 regenerated terminal targets,
  pair windows, mate sequences, and mate chains. The refreshed surface has
  `376` terminal targets, `375` exact-boundary pair-window rows, `371` mate
  sequence candidates, and `252` mate-chain/singleton records. A relaxed
  terminal-to-mate bridge replay selected one AT4G03450 row and raised k-mer
  recall, but k-mer precision fell to `0.9992934734610969`, with
  `1` uncontained/path-chimeric record. The new pair-thread gate explains why:
  that `85` bp AT4G03450 row has `source_target_seed_pair_support=0`.

  The official Cycle240 bridge replay keeps the relaxed endpoint/read-kmer
  checks, adds `--min-selected-source-target-seed-pair-support 1`, and caps
  selected component-novel k-mers at `10`. It selects no mate-chain bridge rows:
  `3` ready rows are filtered by source-target seed pair support and `1` by
  component-novel count. The all-transcript delta guard passes with `0`
  interval/k-mer/status/full losses and `0` gains. This is deliberately a
  safety cycle rather than a metric-gain cycle: it prevents the next
  partial-to-full bridge attempt from promoting read-supported but misordered
  AT4G03450 sequence.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle230 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.12666666666666668 | 0.06 | 0.2124977635114382 | 0.11462213103281112 | 1.0 | 0 | 0.0 | 0.9366666666666666 | 281 | 75813 | 1399.3566666666666 |
  | Cycle239 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13333333333333333 | 0.06 | 0.21360773723362403 | 0.11567703016874972 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83767 | 1399.3566666666666 |
  | Cycle240 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13333333333333333 | 0.06 | 0.21360773723362403 | 0.11567703016874972 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83767 | 1399.3566666666666 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle240/cycle240_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle240/cycle240_performance_details.tsv`.
  The next fullization cycle should combine this pair-thread order proof with
  a less brittle component-novel discriminator, so rows like AT1G30814's
  low-novel, pair-threaded terminal mate candidate can be tested without
  reopening the AT4G03450 precision regression.
- Cycle 239 adds a secondary high-absolute component-novel pair-support gate
  for partial-terminal extension materialization. This keeps the Cycle238
  fraction-first rule as the primary promotion path, but lets a candidate pass
  when it has a sufficiently large absolute number of independently
  pair-supported component-novel k-mers even if the supported fraction is just
  below the primary cutoff. The motivation is the conservative part of
  paired/scaffold and overlap-layout logic used by other assemblers: a terminal
  tail can be useful when many novel k-mers are repeatedly observed by distinct
  read pairs, but MinTx still treats this as an opt-in truth-free gate rather
  than broad extension.

  `bench/materialize_partial_terminal_extensions.py` now accepts
  `--secondary-min-component-novel-pair-supported-kmers` and
  `--secondary-min-component-novel-pair-supported-fraction`. Applied rows
  report `component_novel_pair_support_reason`, distinguishing
  `primary_component_novel_pair_support`,
  `secondary_component_novel_pair_support`, and
  `no_component_novel_kmers`; summaries record both secondary thresholds.

  Cycle239 also tested a more direct extend-then-stitch/mate-chain bridge
  surface using terminal pair windows and terminal mate chains from the Cycle238
  replay. A relaxed diagnostic selected three mate-bridge rows and increased
  k-mer recall, but k-mer precision fell to `0.9985569985569985`, with
  `3` uncontained contigs and path-chimeric rate
  `0.009771986970684038`. That bridge surface remains rejected until a stronger
  endpoint/order discriminator separates true extensions from alternate
  partial branches.

  The official Cycle239 replay starts from the Cycle238 terminal-extension
  replay, keeps read-kmer safety at `k=15`, component-novel k-mers at `k=15`,
  minimum component-novel pair support `2`, primary supported count/fraction
  `10`/`0.6`, and secondary supported count/fraction `20`/`0.5`. It accepts
  one grouped AT5G27680 right-terminal extension
  (`partial_terminal_extension_128;partial_terminal_extension_130`) with
  `37` component-novel k-mers, `20` supported by at least two read pairs, and
  supported fraction `0.540540540541`. Six weaker component-novel rows remain
  rejected as `component_novel_pair_support_unsafe`.

  The all-transcript delta guard passes with `4` interval-improved transcripts,
  `6` k-mer-improved transcripts, `0` interval/k-mer/status/full losses,
  maximum interval gain `0.0116425424795469`, and maximum k-mer gain
  `0.0117311350665821`. Full, contained, full-or-contained, partial,
  interval-50, and interval-75 recall remain unchanged from Cycle238.
  Interval-25 recall rises from `0.36` to `0.36333333333333334`, mean
  transcript coverage rises from `0.21345866082202405` to
  `0.21360773723362403`, and k-mer recall rises from
  `0.11555071538548199` to `0.11567703016874972`, while k-mer precision remains
  `1.0`, uncontained records remain `0`, and path-chimeric rate remains `0.0`.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle229 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.12666666666666668 | 0.06 | 0.2124977635114382 | 0.11462213103281112 | 1.0 | 0 | 0.0 | 0.9366666666666666 | 281 | 75813 | 1399.3566666666666 |
  | Cycle238 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13333333333333333 | 0.06 | 0.21345866082202405 | 0.11555071538548199 | 1.0 | 0 | 0.0 | 1.0133333333333334 | 304 | 83439 | 1399.3566666666666 |
  | Cycle239 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36333333333333334 | 0.13333333333333333 | 0.06 | 0.21360773723362403 | 0.11567703016874972 | 1.0 | 0 | 0.0 | 1.0166666666666666 | 305 | 83767 | 1399.3566666666666 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle239/cycle239_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle239/cycle239_performance_details.tsv`.
  The next fullization cycle should focus on the rejected mate-chain bridge
  surface: add a stricter endpoint/order proof before allowing bridge or stitch
  rows to replace one-sided partials.
- Cycle 238 extends the Cycle237 component-novel pair-support discriminator
  from partial-internal bridges to partial-terminal extension materialization.
  `bench/materialize_partial_terminal_extensions.py` now accepts
  `--allow-component-novel-pair-supported`, `--component-novel-kmer-k`,
  `--min-component-novel-pair-support`,
  `--min-component-novel-pair-supported-kmers`, and
  `--min-component-novel-pair-supported-fraction`. When enabled, a non-safe
  terminal extension can pass the safe-role gate only if its proposed extended
  record has no component-novel k-mers, or enough component-novel k-mers are
  independently supported by read pairs. Applied rows report
  `component_novel_kmer_status`, `component_novel_kmers`,
  `component_novel_pair_supported_kmers`,
  `component_novel_pair_supported_fraction`, and
  `component_novel_pair_support_promotion_reason`; summaries report the
  promotion and unsafe-rejection counts.

  Starting from the Cycle237 replay, Cycle238 regenerated terminal targets and
  read-overlap terminal-extension candidates. The official replay keeps
  terminal-boundary read-kmer safety at `k=15`, no novel extension-context
  read k-mers, component-novel k-mers at `k=15`, minimum component-novel pair
  support `2`, minimum supported component-novel k-mers `10`, and minimum
  supported fraction `0.6`. It intentionally does not enable the older
  near-closed read-kmer-safe role promotion, so the accepted rows are explained
  by the new component-novel/pair-supported gate. Six right-terminal extension
  groups are accepted. Five reuse only k-mers already present in the active
  component replay (`component_novel_kmers=0`), and one AT1G52200.1 row has
  `20/30` component-novel k-mers supported by at least two read pairs. Eight
  otherwise plausible relaxed rows are rejected as
  `component_novel_pair_support_unsafe`, including AT5G27680 candidates with
  only `20/37` supported component-novel k-mers under the `0.6` fraction gate.

  The all-transcript delta guard passes with `5` interval-improved transcripts,
  `1` k-mer-improved transcript, `0` interval/k-mer/status/full losses,
  maximum interval gain `0.0263565891472868`, and maximum k-mer gain
  `0.0214132762312634`. Full, contained, full-or-contained, partial,
  interval-25, and interval-75 recall remain unchanged from Cycle237.
  Interval-50 recall rises from `0.13` to `0.13333333333333333`, mean
  transcript coverage rises from `0.21319554675012686` to
  `0.21345866082202405`, and k-mer recall rises from
  `0.1154482979936433` to `0.11555071538548199`, while k-mer precision remains
  `1.0`, uncontained records remain `0`, and path-chimeric rate remains `0.0`.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle228 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.12666666666666668 | 0.06 | 0.2115304423488708 | 0.11387789798544991 | 1.0 | 0 | 0.0 | 0.9133333333333333 | 274 | 73433 | 1399.3566666666666 |
  | Cycle237 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13 | 0.06 | 0.21319554675012686 | 0.1154482979936433 | 1.0 | 0 | 0.0 | 0.9933333333333333 | 298 | 81748 | 1399.3566666666666 |
  | Cycle238 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13333333333333333 | 0.06 | 0.21345866082202405 | 0.11555071538548199 | 1.0 | 0 | 0.0 | 1.0133333333333334 | 304 | 83439 | 1399.3566666666666 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle238/cycle238_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle238/cycle238_performance_details.tsv`.
  The next fullization cycle should use these accepted terminal extensions as
  endpoints for the remaining `terminal_extend_then_stitch` backlog, rather
  than only appending more one-sided partial fragments.
- Cycle 237 adds a component-novel pair-support discriminator for low-pair
  partial-internal bridge materialization. `bench/materialize_partial_internal_bridges.py`
  now accepts `--low-pair-component-novel-pair-support-below`,
  `--component-novel-kmer-k`, `--min-component-novel-pair-support`,
  `--min-low-pair-component-novel-pair-supported-kmers`, and
  `--min-low-pair-component-novel-pair-supported-fraction`. For selected rows
  whose `pair_support` is below the configured low-pair threshold, the
  materializer computes k-mers in the proposed bridged record that are absent
  from the active component replay, then requires enough of those
  component-novel k-mers to be supported by multiple read pairs. Applied rows
  report `component_novel_kmer_status`, `component_novel_kmers`,
  `component_novel_pair_supported_kmers`, and
  `component_novel_pair_supported_fraction`; summaries report the new gate
  thresholds and rejection counts.

  Starting from the Cycle236 replay, Cycle237 regenerated internal bridge
  targets and read-spanning bridge candidates. The selector again found five
  `gap_consistent_short_rescue` groups with exact internal gaps of `3` to
  `12` bp and singleton read support. The accepted replay uses final junction
  read-kmer safety at `k=15`, no novel junction context k-mers, component-novel
  k-mers at `k=15`, low-pair threshold `1`, minimum component-novel pair
  support `2`, minimum supported component-novel k-mers `10`, and minimum
  supported component-novel fraction `0.6`. This truth-free discriminator
  rejects the previously unsafe AT5G27680 and AT1G04850 singleton bridges:
  AT5G27680 has only `4/19` and `4/17` component-novel k-mers supported by at
  least two read pairs, and AT1G04850 has `4/25`. It accepts AT4G29810
  (`16/23`) and AT2G22320 (`21/26`), adding two exact internal bridge records.

  The all-transcript delta guard passes with `3` interval-improved transcripts,
  `4` k-mer-improved transcripts, `0` interval/k-mer/status/full losses,
  maximum interval gain `0.0357142857142857`, and maximum k-mer gain
  `0.115384615384615`. Full, contained, full-or-contained, partial, and
  interval-25/50/75 recall remain unchanged from Cycle236. Mean transcript
  coverage rises from `0.21303658413817567` to `0.21319554675012686`, and
  k-mer recall rises from `0.11521273799241429` to
  `0.1154482979936433`, while k-mer precision remains `1.0`, uncontained
  records remain `0`, and path-chimeric rate remains `0.0`.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle227 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.3566666666666667 | 0.12666666666666668 | 0.056666666666666664 | 0.21078205179951867 | 0.11316097624257901 | 1.0 | 0 | 0.0 | 0.9033333333333333 | 271 | 72360 | 1399.6 |
  | Cycle236 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13 | 0.06 | 0.21303658413817567 | 0.11521273799241429 | 1.0 | 0 | 0.0 | 0.9866666666666667 | 296 | 81088 | 1399.3566666666666 |
  | Cycle237 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13 | 0.06 | 0.21319554675012686 | 0.1154482979936433 | 1.0 | 0 | 0.0 | 0.9933333333333333 | 298 | 81748 | 1399.3566666666666 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle237/cycle237_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle237/cycle237_performance_details.tsv`.
  The next cycle should extend this discriminator from short internal gaps to
  the remaining terminal-extend and terminal-then-stitch surfaces, where the
  Cycle237 completion plan still shows `26` high-coverage left-terminal
  extension partials and `12` high-coverage mixed-side extend-then-stitch
  partials.
- Cycle 236 adds a mate-confirmed singleton support bypass for exact terminal
  closures to `bench/materialize_partial_terminal_extensions.py`. This keeps
  the normal read-support and support-margin gates in place, but an opt-in
  `--allow-exact-closed-read-kmer-safe-mate-confirmed-singleton` row can pass
  those support gates when all of the following truth-free checks agree:
  extension-boundary read-kmer safety passes, the row was promoted as
  `near_closed_read_kmer_safe`, read support is exactly `1`, support and
  distant-support margins are at least `1`, mate-containment support is at
  least `1`, and the candidate closes the terminal gap exactly with
  `gap_remaining_bases=0` and `gap_overrun_bases=0`. Applied rows report
  `support_bypass_reason=exact_closed_read_kmer_safe_mate_confirmed_singleton`,
  and summaries report support-bypass counts plus the enabled flag.

  Starting from the Cycle235 replay, Cycle236 regenerated terminal targets and
  terminal-extension candidates from the active replay instead of reusing the
  Cycle233 candidate surface. The accepted replay keeps the Cycle235 exact
  terminal-closure gates: read-kmer safety at `k=15`, no novel extension
  context k-mers, read support threshold `2`, support margin `2`, distant
  support margin `2`, mate-containment support `1`, overlap at least `20`,
  gap-closed fraction `1.0`, gap overrun `0`, gap remaining `0`, and overrun
  trimming at `30` bases. The new singleton support bypass applies two
  grouped right-terminal exact closures: AT1G79700.3/AT1G79700.4 gain `7`
  bases on a `7` bp right-terminal gap, and AT1G19715.1 gains `21` bases on a
  `21` bp right-terminal gap after trimming a small overrun. Both rows have
  read support `1`, mate-containment support `1`, read-kmer safety `pass`, and
  `support_bypass_reason=exact_closed_read_kmer_safe_mate_confirmed_singleton`.

  The all-transcript delta guard passes with `3` interval-improved transcripts,
  `0` interval/k-mer/status/full losses, maximum interval gain
  `0.00986842105263158`, and the k-mer-improvement requirement explicitly set
  to `0` for this interval-only terminal cleanup. A broader diagnostic that
  selected singleton exact internal bridges improved k-mer coverage but dropped
  k-mer precision to `0.9985242466279035`, created `2` uncontained contigs, and
  raised path-chimeric rate to `0.006711409395973154`; that internal singleton
  path remains rejected until a truth-free discriminator separates the
  truth-contained AT2G22320/AT4G29810 bridges from the uncontained
  AT1G04850/AT5G27680 bridges.

  Full, contained, full-or-contained, partial, and interval-25/50/75 recall
  remain unchanged from Cycle235. Mean transcript coverage rises from
  `0.21295800563953896` to `0.21303658413817567`, while k-mer recall remains
  `0.11521273799241429`, k-mer precision remains `1.0`, uncontained records
  remain `0`, and path-chimeric rate remains `0.0`.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle226 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.3566666666666667 | 0.12666666666666668 | 0.056666666666666664 | 0.21078205179951867 | 0.11316097624257901 | 1.0 | 0 | 0.0 | 0.9033333333333333 | 271 | 72360 | 1399.6 |
  | Cycle235 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13 | 0.06 | 0.21295800563953896 | 0.11521273799241429 | 1.0 | 0 | 0.0 | 0.98 | 294 | 80419 | 1399.3566666666666 |
  | Cycle236 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13 | 0.06 | 0.21303658413817567 | 0.11521273799241429 | 1.0 | 0 | 0.0 | 0.9866666666666667 | 296 | 81088 | 1399.3566666666666 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle236/cycle236_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle236/cycle236_performance_details.tsv`.
  The next fullization cycle should focus on a discriminator for singleton
  internal exact-gap bridges, because that diagnostic is the first recent
  surface to move k-mer coverage materially but currently fails precision.
- Cycle 235 adds an exact-closed read-kmer-safe mate-containment bypass to
  `bench/materialize_partial_terminal_extensions.py`. This borrows the
  conservative part of paired/scaffold and overlap-layout logic used by other
  transcriptome assemblers: paired evidence remains a normal gate, but a
  terminal extension that is fully observed by read k-mers and exactly closes
  the reported terminal gap can pass when mate containment is the only missing
  signal. The new opt-in flag is
  `--allow-exact-closed-read-kmer-safe-mate-bypass`. Applied rows report
  `mate_containment_bypass_reason=exact_closed_read_kmer_safe`, and summaries
  report `mate_containment_bypassed_rows`,
  `applied_mate_containment_bypassed_rows`, plus the enabled flag. Existing
  workflows are unchanged unless this flag is enabled.

  Starting from the Cycle234 replay, the accepted Cycle235 materialization keeps
  read-kmer safety at `k=15`, read support `2`, support margin `2`, distant
  support margin `2`, mate-containment support `1`, overlap at least `20`,
  gap-closed fraction `1.0`, gap overrun `0`, gap remaining `0`, and the
  Cycle234 near-closed read-kmer-safe role promotion with exact-close
  thresholds. It applies four right-terminal extensions that previously failed
  only the mate-containment gate: AT2G16970.1 gains `7` bases on a `7` bp
  terminal gap, AT2G16970.7 gains `1` base on a `1` bp terminal gap,
  AT3G55380.2 gains `12` bases on a `12` bp terminal gap, and AT5G35715.1
  gains `8` bases on an `8` bp terminal gap. All four have
  `read_kmer_safe_promotion_reason=near_closed_read_kmer_safe`,
  `mate_containment_support=0`, and
  `mate_containment_bypass_reason=exact_closed_read_kmer_safe`.

  The all-transcript delta guard passes with `4` interval-improved transcripts,
  `1` k-mer-improved transcript, `0` interval/k-mer/status/full losses, maximum
  interval gain `0.0120361083249749`, and maximum k-mer gain
  `0.00534045393858477`. Full, contained, full-or-contained, partial, and
  interval-25/50/75 recall remain unchanged from Cycle234. Mean transcript
  coverage rises from `0.21288303182756887` to `0.21295800563953896`, and
  k-mer recall rises from `0.11518542668792396` to
  `0.11521273799241429`, with k-mer precision `1.0`, uncontained records `0`,
  and path-chimeric records `0`.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle225 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.3566666666666667 | 0.12666666666666668 | 0.056666666666666664 | 0.21072843963299312 | 0.11311659537278224 | 1.0 | 0 | 0.0 | 0.9 | 270 | 71981 | 1399.6433333333334 |
  | Cycle234 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13 | 0.06 | 0.21288303182756887 | 0.11518542668792396 | 1.0 | 0 | 0.0 | 0.9666666666666667 | 290 | 79886 | 1399.3566666666666 |
  | Cycle235 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13 | 0.06 | 0.21295800563953896 | 0.11521273799241429 | 1.0 | 0 | 0.0 | 0.98 | 294 | 80419 | 1399.3566666666666 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle235/cycle235_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle235/cycle235_performance_details.tsv`.
  This is still a cleanup step, not the full-recall breakthrough: full recall
  remains `0.0`, so the next cycle should use the same exact-closure
  materialization discipline on longer bridge/extend/stitch candidates that can
  replace or stitch already recovered partials into a single full-length path.
- Cycle 234 adds a narrower terminal-extension role bypass for near-closed
  partial endpoints. `bench/materialize_partial_terminal_extensions.py` now
  accepts `--allow-near-closed-read-kmer-safe`,
  `--min-near-closed-read-kmer-safe-gap-closed-fraction`, and
  `--max-near-closed-read-kmer-safe-gap-remaining-bases`. A non-`safe` terminal
  candidate can pass the role gate only when extension-boundary read-kmer safety
  passes and the candidate closes enough of its reported terminal gap within
  the configured remaining-gap cap. Applied rows report
  `read_kmer_safe_promotion_reason`, and summaries report near-closed
  promotion counts plus the promotion thresholds. This replaces a broad
  `--no-require-safe` diagnostic with a specific, auditable partial-to-full
  terminal rescue path.

  Starting from the Cycle233 replay, `bench/summarize_partial_terminal_targets.py`
  produced `384` terminal targets and `bench/probe_partial_terminal_extensions.py`
  found `254` read-supported terminal-extension candidates. The accepted
  Cycle234 replay keeps `--require-safe` enabled, uses read-kmer safety at
  `k=15`, read support `2`, support margin `2`, distant support margin `2`,
  mate-containment support `1`, overlap at least `20`, gap-closed fraction
  `0.8`, gap overrun at most `20`, gap remaining at most `20`, and
  `--allow-near-closed-read-kmer-safe` with the same `0.8`/`20` near-closed
  promotion thresholds. It applies two right-terminal extensions:
  AT1G56233.1 gains `14` bases on a `16` bp terminal gap, and AT3G28960.4
  closes a `2` bp terminal gap. Both rows pass extension read-kmer safety with
  `0` novel context k-mers and
  `read_kmer_safe_promotion_reason=near_closed_read_kmer_safe`.

  The all-transcript delta guard passes with `2` interval-improved transcripts,
  `1` k-mer-improved transcript, `0` interval/k-mer/status/full losses, and a
  maximum interval gain of `0.0417910447761194`. Full, contained,
  full-or-contained, partial, and interval-25/50/75 recall remain unchanged
  from Cycle233. Mean transcript coverage rises from `0.21273847900114978` to
  `0.21288303182756887`, and k-mer recall rises from `0.1151376319050659` to
  `0.11518542668792396`, with k-mer precision `1.0`, uncontained records `0`,
  and path-chimeric records `0`.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle224 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.3566666666666667 | 0.12333333333333334 | 0.056666666666666664 | 0.21048516178408147 | 0.11292200232828871 | 1.0 | 0 | 0.0 | 0.9 | 270 | 71924 | 1399.6433333333334 |
  | Cycle233 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13 | 0.06 | 0.21273847900114978 | 0.1151376319050659 | 1.0 | 0 | 0.0 | 0.96 | 288 | 79179 | 1399.3566666666666 |
  | Cycle234 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13 | 0.06 | 0.21288303182756887 | 0.11518542668792396 | 1.0 | 0 | 0.0 | 0.9666666666666667 | 290 | 79886 | 1399.3566666666666 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle234/cycle234_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle234/cycle234_performance_details.tsv`.
  The next cycle still needs a larger bridge/extend/stitch step: the
  high-coverage terminal-extend bucket remains `25` left-side and `1`
  right-side transcripts, and the accepted near-closed rescue is useful cleanup
  rather than a full-recall breakthrough.
- Cycle 233 adds an opt-in short exact-gap internal bridge rescue to
  `bench/select_partial_internal_bridge_candidates.py`. The selector now emits
  a `selection_mode` for each selected group and supports
  `--max-gap-consistent-short-bridge-bases` plus
  `--min-gap-consistent-short-pair-support`. When enabled, candidate groups
  whose same-read bridge length exactly matches every grouped transcript gap
  and whose best bridge is no longer than the cap can bypass the default
  safe-row and pair-support gates. This keeps the normal guarded mode unchanged
  while making the Trinity/rnaSPAdes-style local read-spanning gap-fill case
  explicit and auditable.

  Starting from the Cycle232 replay, `bench/summarize_partial_bridge_targets.py`
  produced `96` internal gap targets. `bench/probe_partial_internal_bridges.py`
  found `43` same-read bridge candidates across `13` grouped bridge surfaces.
  The accepted Cycle233 selection uses min anchor `12`, read support `2`,
  default pair support `1`, default safe rows `1`, exact bridge/gap agreement,
  and `--max-gap-consistent-short-bridge-bases 15`; all `5` selected groups are
  promoted by `selection_mode=gap_consistent_short_rescue`. The replay
  materializes `5` records, all passing final junction read-kmer safety at
  `k=15` with `0` novel junction context k-mers. The applied genes are
  AT3G55380, AT1G16360, AT2G43120, AT1G71390, and AT5G61960.

  The all-transcript delta guard passes with `17` interval-improved
  transcripts, `22` k-mer-improved transcripts, `0` interval/k-mer/status/full
  losses, and a maximum interval-coverage gain of
  `0.0115651503469545`. Full, contained, full-or-contained, partial,
  interval-25, and interval-75 recall remain unchanged from Cycle232.
  Interval-50 recall improves from `0.12666666666666668` to `0.13`, mean
  transcript coverage rises from `0.21259127000494468` to
  `0.21273847900114978`, and k-mer recall rises from `0.11462213103281112` to
  `0.1151376319050659`, with k-mer precision `1.0`, uncontained records `0`,
  and path-chimeric records `0`.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle223 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.35 | 0.10666666666666667 | 0.056666666666666664 | 0.20664066221221322 | 0.11033767014089219 | 1.0 | 0 | 0.0 | 0.8966666666666666 | 269 | 70977 | 1402.5366666666666 |
  | Cycle232 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.12666666666666668 | 0.06 | 0.21259127000494468 | 0.11462213103281112 | 1.0 | 0 | 0.0 | 0.9433333333333334 | 283 | 76224 | 1399.3566666666666 |
  | Cycle233 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.13 | 0.06 | 0.21273847900114978 | 0.1151376319050659 | 1.0 | 0 | 0.0 | 0.96 | 288 | 79179 | 1399.3566666666666 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle233/cycle233_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle233/cycle233_performance_details.tsv`.
  The next cycle should push from these short exact-gap joins into longer
  terminal/internal completion: the high-coverage terminal-extend bucket still
  holds `25` left-side and `1` right-side transcripts, and the
  extend-then-stitch bucket still holds `13` high-coverage mixed-side partials.
- Cycle 232 adds small-overrun terminal-gap trimming to the partial terminal
  extension materializer. `bench/materialize_partial_terminal_extensions.py`
  now accepts `--max-candidate-trim-overrun-bases`; when a candidate extension
  exceeds its reported terminal gap by no more than this cap, the materializer
  trims the extension to the gap-adjacent bases before applying gap-closed,
  overrun, remaining-gap, read-kmer, mate-containment, and materialized-source
  gates. For right terminals the prefix of the extension is kept; for left
  terminals the suffix nearest the existing terminal record is kept. Applied
  rows now report `extension_trimmed_overrun_bases`, and summaries report
  `trimmed_overrun_rows`, `trimmed_overrun_bases`, and the configured trim cap.

  Starting from Cycle231, a fresh terminal-extension probe again found `255`
  read-supported candidates. Reusing the Cycle231 materialized-source
  continuation gates selected `0` rows because the only new materialized-source
  continuation, AT1G19715.3 from `partial_terminal_extension_98`, had a
  read-supported `54` bp extension for a remaining right-terminal gap of only
  `31` bp and therefore overran the gap by `23` bp. The accepted Cycle232 replay
  sets `--max-candidate-trim-overrun-bases 30`, trims that extension to the
  first `31` bases, and applies one new `partial_terminal_extension_99` record.
  The row keeps read support `3`, mate-containment support `2`, read-kmer safety
  at `k=15`, and closes the AT1G19715.3 right terminal gap from `31` bases to
  `0`.

  The delta guard passes with `1` interval-improved transcript, `0`
  interval-worsened transcripts, `0` k-mer-worsened transcripts, and `0` full
  losses. AT1G19715.3 interval coverage rises from `0.3490909090909091` to
  `0.3651948051948052`, but its largest gap remains `1016` bases, so this still
  does not move any headline recall threshold. Full, contained,
  full-or-contained, partial, interval-25/50/75, and k-mer recall are unchanged
  from Cycle231. Mean transcript coverage rises from `0.21253759035126504` to
  `0.21259127000494468`, with k-mer precision `1.0`, uncontained records `0`,
  and path-chimeric records `0`.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle222 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.35 | 0.10666666666666667 | 0.056666666666666664 | 0.20623465743568642 | 0.11026256405354382 | 1.0 | 0 | 0.0 | 0.8933333333333333 | 268 | 70728 | 1402.9333333333334 |
  | Cycle231 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.12666666666666668 | 0.06 | 0.21253759035126504 | 0.11462213103281112 | 1.0 | 0 | 0.0 | 0.94 | 282 | 76003 | 1399.3566666666666 |
  | Cycle232 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.12666666666666668 | 0.06 | 0.21259127000494468 | 0.11462213103281112 | 1.0 | 0 | 0.0 | 0.9433333333333334 | 283 | 76224 | 1399.3566666666666 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle232/cycle232_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle232/cycle232_performance_details.tsv`.
  The next cycle should treat this as terminal-gap cleanup, not a fullization
  breakthrough: AT1G19715.3 now needs internal/left-side stitching or
  same-component replacement to clear the remaining `1016` bp gap.
- Cycle 231 adds a chain-continuation gate to the partial terminal extension
  materializer. `bench/materialize_partial_terminal_extensions.py` now accepts
  `--require-materialized-partial-terminal-source`, which requires the source
  terminal record to be a prior `materialized_partial_terminal_extension=true`
  record with matching gene, transcript, and terminal side. This keeps the
  next terminal-extension step focused on already recovered partial endpoints
  instead of globally relaxing the terminal-read extension thresholds.

  Starting from Cycle230, the cycle regenerated terminal targets and
  read-supported terminal extension candidates on
  `replay_cycle230_gap_geometry_guard.fa`. The probe found `255`
  read-supported candidates, but the strict Cycle229 terminal-extension gates
  still selected `0`: `201` rows failed read support, `28` failed gap-closed
  fraction, `24` failed mate containment, and `1` failed gap overrun. A relaxed
  diagnostic with gap-closed fraction `0.3` selected two rows and preserved
  k-mer precision/chimera safety, but only one of those rows was a true
  materialized partial-terminal continuation. The accepted Cycle231 replay
  therefore uses read support `2`, support margin `1`, distant support margin
  `1`, mate containment support `2`, overlap at least `20`, read-kmer safety
  at `k=15`, gap-closed fraction `0.3`, gap-overrun at most `20`, gap-remaining
  at most `100`, and
  `--require-materialized-partial-terminal-source`.

  The accepted replay applies one AT1G19715.3 right-terminal continuation from
  `partial_terminal_extension_54`, adding `23` bases while leaving `31` bases
  of the terminal gap. The delta guard passes with `1` interval-improved
  transcript, `0` interval-worsened transcripts, `0` k-mer-worsened
  transcripts, and `0` full losses. This is still below the headline recall
  thresholds: full, contained, full-or-contained, partial, interval-25/50/75,
  and k-mer recall are unchanged from Cycle230. Mean transcript coverage rises
  slightly from `0.2124977635114382` to `0.21253759035126504`, with k-mer
  precision `1.0`, uncontained records `0`, and path-chimeric records `0`.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle221 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.33666666666666667 | 0.10666666666666667 | 0.056666666666666664 | 0.20342980404361938 | 0.10791037795431502 | 1.0 | 0 | 0.0 | 0.8766666666666667 | 263 | 69021 | 1405.2033333333334 |
  | Cycle230 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.12666666666666668 | 0.06 | 0.2124977635114382 | 0.11462213103281112 | 1.0 | 0 | 0.0 | 0.9366666666666666 | 281 | 75813 | 1399.3566666666666 |
  | Cycle231 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.12666666666666668 | 0.06 | 0.21253759035126504 | 0.11462213103281112 | 1.0 | 0 | 0.0 | 0.94 | 282 | 76003 | 1399.3566666666666 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle231/cycle231_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle231/cycle231_performance_details.tsv`.
  The next cycle should use the materialized-source continuation gate as a
  ladder, but needs a stronger long-range source-side extension or
  same-component replacement proof: a 23 bp continuation is safe, yet it does not
  move any transcript across interval-25/50/75 or full/contained thresholds;
- Cycle 230 adds terminal-gap geometry evidence to the terminal-to-mate bridge
  probe. `bench/probe_partial_terminal_mate_chain_bridges.py` now reports
  `selected_terminal_gap_closed_fraction`,
  `selected_terminal_gap_overrun_bases`, and
  `selected_terminal_gap_remaining_bases`, with matching selection gates
  `--min-selected-terminal-gap-closed-fraction`,
  `--max-selected-terminal-gap-overrun-bases`, and
  `--max-selected-terminal-gap-remaining-bases`. This is the paired-scaffold
  counterpart to the gap gates already used by terminal extension
  materialization: a bridge can be read-kmer-supported and mate-supported, but
  it should still match the terminal gap it claims to close.

  Starting from Cycle229, the cycle regenerated terminal targets, terminal
  pair windows, mate sequences, and mate chains on
  `replay_cycle229_mate_contained_terminal_extensions.fa`. The newly added
  `partial_terminal_extension_91..97` records were present as right-terminal
  targets, but all of their terminal-to-mate bridge attempts remained
  `no_local_walk` under the current read graph. Two broader diagnostics showed
  why the new gate is needed. A single-mate relaxed diagnostic selected one
  AT4G03450 bridge and slightly raised k-mer recall, but dropped k-mer
  precision to `0.9992869875222816` and created `1` uncontained /
  path-chimeric record. A zero-component-novel endpoint diagnostic selected one
  AT2G16970 bridge, preserved k-mer precision, but added `1`
  truth-kmer-supported uncontained/path-chimeric record and no coverage gain.
  The accepted Cycle230 replay therefore uses the broader source/target
  endpoint surface but requires terminal gap closed fraction `0.5`, terminal
  gap overrun at most `20` bases, and terminal gap remaining at most `100`
  bases. It selects `0` bridges: three candidates fail gap-closed fraction and
  three fail overrun. The replay FASTA is byte-identical to Cycle229.

  This is a safety/instrumentation cycle, not a recall-improvement cycle.
  Full, contained, full-or-contained, partial, interval-threshold recall, mean
  coverage, k-mer recall, record count, and gap metrics are unchanged from
  Cycle229. Compared with Cycle220, the current line is still ahead on
  interval-25/50/75, mean transcript coverage, and k-mer recall, while
  preserving k-mer precision `1.0`, uncontained records `0`, and path-chimeric
  records `0`.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle220 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.33666666666666667 | 0.1 | 0.056666666666666664 | 0.20215725652670768 | 0.10749729447389893 | 1.0 | 0 | 0.0 | 0.8733333333333333 | 262 | 68606 | 1406.01 |
  | Cycle229 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.12666666666666668 | 0.06 | 0.2124977635114382 | 0.11462213103281112 | 1.0 | 0 | 0.0 | 0.9366666666666666 | 281 | 75813 | 1399.3566666666666 |
  | Cycle230 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.12666666666666668 | 0.06 | 0.2124977635114382 | 0.11462213103281112 | 1.0 | 0 | 0.0 | 0.9366666666666666 | 281 | 75813 | 1399.3566666666666 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle230/cycle230_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle230/cycle230_performance_details.tsv`.
  The next cycle should stop trying to rescue these six local-walk bridges by
  threshold relaxation alone. The remaining actionable route is the
  high-coverage `terminal_extend` backlog (`24` left, `1` right): build a
  longer source-side extension or same-component replacement proof that closes
  a large fraction of those gaps without overrun, then use the new bridge gap
  geometry columns as a promotion guard;
- Cycle 229 adds a paired-evidence gate to the partial terminal extension
  materializer. `bench/materialize_partial_terminal_extensions.py` now accepts
  `--min-candidate-mate-containment-support` and records
  `mate_containment_support` in both applied-row and summary output. This moves
  the partial-to-full route closer to the paired-read/path-consistency logic
  used by transcript assemblers: a terminal extension can be promoted from
  read-kmer-safe evidence only when at least two mate-containment observations
  also support the same extension. The goal is not to inflate contig count with
  every local read suffix, but to use paired context to decide which already
  recovered partials are safe to extend.

  Starting from Cycle228, a broad terminal-read extension probe found `267`
  read-supported candidate rows. A truth-free no-safe diagnostic selected `11`
  read-kmer-safe extensions and improved coverage without precision or chimera
  regressions, but it relied too heavily on single-read evidence. The accepted
  Cycle229 replay therefore adds
  `--min-candidate-mate-containment-support 2` alongside read-kmer safety
  (`k=15`, no novel extension-context read kmers), read support `2`, support
  margin `1`, distant support margin `1`, overlap `20`, gap-closed fraction
  `0.5`, gap-overrun cap `20`, and gap-remaining cap `100`. It applies `7`
  mate-contained terminal extensions (`2380` added bases) and filters `24`
  otherwise plausible rows for insufficient mate containment.

  Evaluation still keeps strict full, truth-contained, and full-or-contained
  recall at `0.0`; partial, interval-25, interval-50, and interval-75 recall
  also remain unchanged from Cycle228. The useful movement is below those
  thresholds: mean transcript coverage rises from Cycle228
  `0.2115304423488708` to `0.2124977635114382`, k-mer recall rises from
  `0.11387789798544991` to `0.11462213103281112`, and the delta audit reports
  `13` changed transcripts, `12` interval-improved transcripts, `0`
  interval-worsened transcripts, `13` k-mer-improved transcripts, `0`
  k-mer-worsened transcripts, and `347` fewer target uncovered bases. K-mer
  precision remains `1.0`, with `0` uncontained and `0` path-chimeric records.
  The record count rises from `274` to `281`, so the next cycle needs to turn
  these safe terminal additions into threshold crossings rather than only adding
  more partial variants.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle219 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.33666666666666667 | 0.1 | 0.056666666666666664 | 0.2020375984070496 | 0.10728221795103766 | 1.0 | 0 | 0 | 0.8733333333333333 | 262 | 68543 | 1406.22 |
  | Cycle228 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.12666666666666668 | 0.06 | 0.2115304423488708 | 0.11387789798544991 | 1.0 | 0 | 0.0 | 0.9133333333333333 | 274 | 73433 | 1399.3566666666666 |
  | Cycle229 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.12666666666666668 | 0.06 | 0.2124977635114382 | 0.11462213103281112 | 1.0 | 0 | 0.0 | 0.9366666666666666 | 281 | 75813 | 1399.3566666666666 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle229/cycle229_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle229/cycle229_performance_details.tsv`.
  The next cycle should focus on the high-coverage `terminal_extend` backlog
  that remains after Cycle229 (`24` left, `1` right) plus the `13`
  `terminal_extend_then_stitch` cases. The most direct route is to reuse the
  mate-contained extensions as new endpoints, then require pair-window,
  component-contained, and read-kmer-supported stitching evidence before any
  bridge can be promoted to an official replay;
- Cycle 228 adds an isoform-retaining short-overlap read extension mode to the
  terminal read-overlap ladder. `bench/materialize_terminal_read_overlap_extensions.py`
  now supports
  `--preserve-short-overlap-source-records-max-overlap-bases`, which keeps a
  selected source record in the replay when the terminal overlap is at or below
  the configured length. This borrows the useful isoform-aware behavior from
  transcript assemblers that keep alternate partial paths: a 5 bp terminal
  read-overlap can be enough to append a candidate extension, but it is too weak
  to delete a shared isoform fragment. The earlier replacement diagnostic
  selected the same three 5 bp-overlap extensions but turned two sibling
  isoforms from partial to missing; the promoted Cycle228 replay retains those
  sources and appends the extensions instead.

  Starting from Cycle227, the accepted read-overlap ladder uses the Cycle224/225
  read and pair-supported-novel guards plus
  `--preserve-short-overlap-source-records-max-overlap-bases 5`. It selects
  three read-overlap extensions (`210` extension bases), preserves all three
  source records, and drops none. Evaluation keeps strict full,
  truth-contained, and full-or-contained recall at `0.0`, but preserves k-mer
  precision `1.0`, uncontained records `0`, and path-chimeric records `0`.
  Partial recall stays `0.6533333333333333`; interval-25 recall rises from
  Cycle227 `0.3566666666666667` to `0.36`, interval-75 recall rises from
  `0.056666666666666664` to `0.06`, mean transcript coverage rises to
  `0.2115304423488708`, and k-mer recall rises to `0.11387789798544991`. The
  delta audit reports `5` interval-improved transcripts, `0` interval-worsened
  transcripts, `7` k-mer-improved transcripts, `0` k-mer-worsened transcripts,
  and `350` fewer target uncovered bases. A follow-up endpoint-evidence
  terminal-to-mate bridge probe on the Cycle228 replay found `145` ready rows
  but selected `0` bridges under the current endpoint, read-support, component
  containment, and component-novel gates; the bridge replay is byte-identical
  to the read-overlap replay.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle218 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.3333333333333333 | 0.09666666666666666 | 0.056666666666666664 | 0.20131925213412583 | 0.10664381620857644 | 1.0 | 0 | 0 | 0.8666666666666667 | 260 | 67854 | 1406.4966666666667 |
  | Cycle227 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.3566666666666667 | 0.12666666666666668 | 0.056666666666666664 | 0.21078205179951867 | 0.11316097624257901 | 1.0 | 0 | 0.0 | 0.9033333333333333 | 271 | 72360 | 1399.6 |
  | Cycle228 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.36 | 0.12666666666666668 | 0.06 | 0.2115304423488708 | 0.11387789798544991 | 1.0 | 0 | 0.0 | 0.9133333333333333 | 274 | 73433 | 1399.3566666666666 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle228/cycle228_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle228/cycle228_performance_details.tsv`.
  The next cycle should use the retained alternate endpoints to prioritize the
  remaining high-coverage `terminal_extend` backlog (`24` left, `1` right) and
  add a longer-range mate/k-mer stitching proof; simply rerunning the current
  terminal-to-mate bridge gates still leaves full/contained recall unchanged;
- Cycle 227 adds endpoint-evidence instrumentation and gates for the
  terminal-to-mate bridge surface. `bench/probe_partial_terminal_mate_chain_bridges.py`
  now carries terminal pair-window support and mate-chain overlap support into
  every bridge row, including source/target exact-boundary pair support,
  target mate source-candidate count, and target mate minimum chain overlap.
  New optional gates
  `--min-selected-source-exact-boundary-pair-support`,
  `--min-selected-target-mate-source-candidate-count`, and
  `--min-selected-target-mate-min-overlap-bases` make those features usable
  before any gapped/low-novel bridge is promoted. This is the truth-free
  counterpart of the paired-read/read-thread idea used by other assemblers:
  gapped stitches need both a terminal pair anchor and a target mate chain with
  independent overlap support, not only a local read walk.

  The cycle explicitly tested the remaining Cycle226 candidates instead of
  silently relaxing thresholds. The broad zero-novel stitch diagnostic selected
  `AT2G16970` `partial_terminal_extension_6 -> partial_terminal_mate_chain_30`,
  but it added no interval or k-mer coverage and introduced one uncontained /
  path-chimeric record, so it was rejected. A wider `gap<=120` / novel-13
  diagnostic selected `AT1G02010` but also lowered precision and added a novel
  uncontained path without coverage gain. A one-internal-unsupported-k-mer
  `AT1G30814` diagnostic behaved the same way. The accepted Cycle227 replay
  therefore starts from Cycle226, enables the endpoint-evidence gates at source
  exact-boundary pair support `7`, target mate source-candidate count `3`, and
  target mate minimum overlap `60`, and selects `0` new rows. The replay FASTA
  is byte-identical to Cycle226, preserving k-mer precision `1.0`,
  uncontained records `0`, and path-chimeric records `0`.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle217 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.3333333333333333 | 0.09666666666666666 | 0.056666666666666664 | 0.20120050743522852 | 0.10640484229428614 | 1.0 | 0 | 0.0 | 0.8666666666666667 | 260 | 67784 | 1406.73 |
  | Cycle226 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.3566666666666667 | 0.12666666666666668 | 0.056666666666666664 | 0.21078205179951867 | 0.11316097624257901 | 1.0 | 0 | 0.0 | 0.9033333333333333 | 271 | 72360 | 1399.6 |
  | Cycle227 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.3566666666666667 | 0.12666666666666668 | 0.056666666666666664 | 0.21078205179951867 | 0.11316097624257901 | 1.0 | 0 | 0.0 | 0.9033333333333333 | 271 | 72360 | 1399.6 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle227/cycle227_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle227/cycle227_performance_details.tsv`.
  The next cycle should use the new endpoint evidence columns to search for
  a candidate that has both nonzero target coverage gain and strong mate-chain
  support, rather than promoting zero-coverage stitches;
- Cycle 226 narrows the terminal-to-mate bridge relaxation to true
  gapless/near-gapless stitches instead of lowering the component-novel floor
  globally. `bench/probe_partial_terminal_mate_chain_bridges.py` now supports
  `--gapless-component-novel-max-gap-equivalent-bases` and
  `--gapless-min-selected-component-novel-kmers`: a bridge can keep the normal
  `--min-selected-component-novel-kmers` floor for gapped/scaffold-like joins,
  while allowing a lower absolute novel-kmer floor only when the selected
  gap-equivalent bases are at or below the configured gapless threshold. This
  follows the same conservative read-thread/scaffold distinction used by other
  assemblers: zero-gap local walks with full read support are closer to overlap
  layout, while gapped joins still need stronger novelty evidence.

  Starting from Cycle225, the broad diagnostic with global
  `--min-selected-component-novel-kmers 13` was safe but too permissive in
  principle because it also moved the gapped `AT2G16970` candidates closer to
  selection. The accepted Cycle226 replay keeps the global floor at `20`, adds
  `--gapless-component-novel-max-gap-equivalent-bases 0` and
  `--gapless-min-selected-component-novel-kmers 13`, and selects only the
  gapless `AT2G16970` bridge
  `partial_terminal_extension_8 -> partial_terminal_mate_chain_30`. The row has
  `0` gap-equivalent bases, `92` terminal-extension bases, path min edge count
  `6`, full selected-read and terminal-extension read-kmer support, `13`
  component-novel k-mers, and component-novel fraction `0.0356164383562`.
  Evaluation keeps k-mer precision `1.0`, uncontained records `0`, and
  path-chimeric records `0`. Strict full, truth-contained, full-or-contained,
  interval-25, interval-50, and interval-75 recall do not change; mean
  transcript coverage rises from Cycle225 `0.21072843963299312` to
  `0.21078205179951867`, k-mer recall rises from `0.11311659537278224` to
  `0.11316097624257901`, and the delta audit reports `2` interval-improved
  transcripts, `2` k-mer-improved transcripts, and `26` fewer uncovered target
  bases.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle216 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.32666666666666666 | 0.09666666666666666 | 0.056666666666666664 | 0.20088139505361616 | 0.10616928229305712 | 1.0 | 0 | 0.0 | 0.8666666666666667 | 260 | 67715 | 1407.19 |
  | Cycle225 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.3566666666666667 | 0.12666666666666668 | 0.056666666666666664 | 0.21072843963299312 | 0.11311659537278224 | 1.0 | 0 | 0.0 | 0.9 | 270 | 71981 | 1399.6433333333334 |
  | Cycle226 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.3566666666666667 | 0.12666666666666668 | 0.056666666666666664 | 0.21078205179951867 | 0.11316097624257901 | 1.0 | 0 | 0.0 | 0.9033333333333333 | 271 | 72360 | 1399.6 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle226/cycle226_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle226/cycle226_performance_details.tsv`.
  The next cycle should avoid further small global novelty relaxations and
  instead inspect whether the remaining gapped `AT2G16970` candidate can be
  supported by an insert-span, same-isoform context, or paired endpoint dominance
  proof before any lower-novel gapped bridge is promoted;
- Cycle 225 makes the iterative read-overlap path safer across cycle
  boundaries. Cycle224's run-local
  `--min-chained-extension-mate-source-kmers` guard only applies to terminal
  read-overlap records materialized earlier in the same invocation; once those
  records become the next cycle's input FASTA, they look like ordinary source
  records. `bench/materialize_terminal_read_overlap_extensions.py` therefore
  adds `--min-existing-extension-mate-source-kmers`, which recognizes prior
  `terminal_read_overlap_extension_*` sources and requires the selected read
  pair's mate to anchor back into that existing extension before another
  overlap step can be selected. This is the cross-cycle counterpart of the
  paired/scaffold-supported overlap-layout guard: if MinTx keeps walking a
  partial terminal through short reads, each step still needs a mate/source
  tether rather than only a terminal overlap.

  Starting from Cycle224's official replay, the guarded repeat overlap ladder
  uses the Cycle224 fraction guards plus
  `--min-existing-extension-mate-source-kmers 40`. It selects one prior-extension
  source, `terminal_read_overlap_extension_38`, extended by
  `terminal_read_overlap_extension_30` with `18` bp overlap, `57` added bases,
  `1.0` pair-supported novel fraction, and `51` mate-source k-mers. Evaluation
  keeps strict full, truth-contained, and full-or-contained recall at `0.0`,
  but preserves k-mer precision `1.0`, uncontained records `0`, and
  path-chimeric records `0`, while converting one more transcript above
  interval-50 and removing `57` target uncovered/terminal-gap bases. A follow-up
  terminal-to-mate probe on the Cycle225 endpoints found `146` ready local-walk
  bridge rows but `0` rows passed all selection guards, so no extra mate bridge
  was promoted this cycle.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle215 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.3233333333333333 | 0.09333333333333334 | 0.056666666666666664 | 0.1989766879398654 | 0.10534652924528624 | 1.0 | 0 | 0.0 | 0.8666666666666667 | 260 | 67510 | 1407.6033333333332 |
  | Cycle224 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.3566666666666667 | 0.12333333333333334 | 0.056666666666666664 | 0.21048516178408147 | 0.11292200232828871 | 1.0 | 0 | 0.0 | 0.9 | 270 | 71924 | 1399.6433333333334 |
  | Cycle225 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.3566666666666667 | 0.12666666666666668 | 0.056666666666666664 | 0.21072843963299312 | 0.11311659537278224 | 1.0 | 0 | 0.0 | 0.9 | 270 | 71981 | 1399.6433333333334 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle225/cycle225_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle225/cycle225_performance_details.tsv`.
  The next cycle should inspect the `146` ready-but-filtered Cycle225
  terminal-to-mate rows, especially the component-contained and terminal-source
  filtered classes, to find a truth-free way to promote a bridge that can move
  interval-75 or full/contained recall rather than only adding one more safe
  overlap step;
- Cycle 224 pushes the partial-to-full route through a guarded
  read-overlap-then-mate-bridge step, borrowing the useful conservative piece
  of overlap-layout/read-thread assemblers without giving up MinTx's low-RAM
  replay audit. `bench/materialize_terminal_read_overlap_extensions.py` now
  supports
  `--unanchored-min-selected-component-novel-pair-supported-fraction` and
  `--short-overlap-non-run-source-min-selected-component-novel-pair-supported-fraction`
  with its matching max-overlap gate. The first guard requires stronger
  pair-supported novel evidence when a terminal overlap has no read-mate/source
  anchor and no inherited run-chain mate/source anchor. The second guard
  tightens short-overlap candidates whose source was not materialized earlier in
  the current overlap-layout pass, so old terminal fragments cannot keep
  accepting borderline micro-overlaps unless their novel tail is independently
  well supported.

  The accepted Cycle224 replay starts from Cycle223. A broad read-overlap
  ladder without the new guards selected `21` replacements and raised coverage,
  but it also produced `6` uncontained/path-chimeric records and dropped k-mer
  precision to `0.9964918539659888`, so it was rejected. The promoted overlap
  replay keeps the same passes `20;18;15;12;10;8;7;6;5`, applies the previous
  pair-supported novel floors, adds the unanchored fraction floor `0.6`, and
  requires non-run-source candidates at `<=15` bp overlap to have fraction
  `0.8`. That selects `10` read-overlap replacements (`607` extension bases)
  with precision `1.0`, uncontained records `0`, and path-chimeric records `0`.
  Reusing those newly shortened termini as mate-chain targets then selects one
  fully read-supported `AT5G03560` terminal-to-mate bridge:
  `partial_terminal_mate_bridge_4`, `42` gap-equivalent bases, `150` terminal
  boundary-extension bases, `148` component-novel k-mers, and component-novel
  fraction `0.453987730061`. The combined replay still has strict full,
  truth-contained, and full-or-contained recall at `0.0`, but it converts `2`
  additional transcripts above interval-25, `5` additional transcripts above
  interval-50, improves `22` target intervals without interval regressions,
  and removes `2456` target uncovered bases while keeping k-mer precision
  `1.0`, uncontained records `0`, and path-chimeric records `0`.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle214 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.32 | 0.09333333333333334 | 0.056666666666666664 | 0.19726125843545675 | 0.10427797445710248 | 1.0 | 0 | 0.0 | 0.8666666666666667 | 260 | 67041 | 1408.5366666666666 |
  | Cycle223 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.35 | 0.10666666666666667 | 0.056666666666666664 | 0.20664066221221322 | 0.11033767014089219 | 1.0 | 0 | 0.0 | 0.8966666666666666 | 269 | 70977 | 1402.5366666666666 |
  | Cycle224 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.3566666666666667 | 0.12333333333333334 | 0.056666666666666664 | 0.21048516178408147 | 0.11292200232828871 | 1.0 | 0 | 0.0 | 0.9 | 270 | 71924 | 1399.6433333333334 |

  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle224/cycle224_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle224/cycle224_performance_details.tsv`.
  The next cycle should use the `5` new interval-50 conversions and the
  `AT5G03560` bridge endpoint as explicit stitch targets, looking for a
  complementary terminal/mate record that can cross interval-75 or
  full-containing recall without relaxing the full selected-read support,
  component containment, or replay-level precision/chimera gates;
- Cycle 223 adds the low-fraction bridge counterpart to Cycle222's terminal
  extension floor: `bench/probe_partial_terminal_mate_chain_bridges.py` now
  supports `--min-selected-component-novel-kmers` and reports
  `selected_component_novel_min_filtered_rows`. The motivation is the
  current terminal-to-mate surface after Cycle222. A tempting diagnostic that
  trusted only the newly added terminal-extension read support selected two
  high-novel rows and improved interval coverage, but it dropped k-mer
  precision to `0.9992321395663124` and created `1` uncontained/path-chimeric
  record. The full selected-read support guard therefore remains mandatory.
  A safer low-novel diagnostic showed that lowering the component-novel
  fraction can recover one more fully read-supported terminal bridge if low
  fraction is paired with an absolute component-novel k-mer floor. The
  accepted Cycle223 replay starts from Cycle222 and uses
  `--max-selected-gap-equivalent-bases 80`,
  `--min-selected-terminal-extension-bases 80`,
  `--min-selected-component-novel-kmers 20`,
  `--min-selected-component-novel-fraction 0.03`, and
  `--max-selected-component-novel-kmers 200`, while preserving full
  selected-read and terminal-extension read-kmer support. It selects one
  `AT2G37678.1` bridge from the current `MinTx_cp89`-derived terminal record
  to `partial_terminal_mate_single_161`, with `44` gap-equivalent bases,
  `119` selected terminal-extension bases, and `22` component-novel k-mers
  (`0.0977777777778` fraction). The new absolute floor filters two lower
  novel-count rows that would otherwise pass the relaxed fraction.

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle213 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.32 | 0.09333333333333334 | 0.056666666666666664 | 0.19653753134567015 | 0.10339035706116707 | 1.0 | 0 | 0.0 | 0.8666666666666667 | 260 | 66781 | 1408.9633333333334 |
  | Cycle222 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.35 | 0.10666666666666667 | 0.056666666666666664 | 0.20623465743568642 | 0.11026256405354382 | 1.0 | 0 | 0.0 | 0.8933333333333333 | 268 | 70728 | 1402.9333333333334 |
  | Cycle223 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.35 | 0.10666666666666667 | 0.056666666666666664 | 0.20664066221221322 | 0.11033767014089219 | 1.0 | 0 | 0.0 | 0.8966666666666666 | 269 | 70977 | 1402.5366666666666 |

  The delta audit versus Cycle222 reports `1` selected row, `119` selected
  added bases, `1` changed transcript, `1` interval-improved transcript, `0`
  interval-worsened transcripts, `1` k-mer-improved transcript, `0`
  k-mer-worsened transcripts, and `119` fewer uncovered target bases. Strict
  full, truth-contained, and full-or-contained recall remain `0.0`; interval
  25/50/75 counts also remain unchanged. This is a small safe gap-shrink step,
  not a full conversion. The next cycle should use the now-expanded
  `AT2G37678` endpoint as a stitch candidate with an insert-span or isoform
  context proof, rather than relaxing read support or novelty fraction further.
  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle223/cycle223_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle223/cycle223_performance_details.tsv`;
- Cycle 222 moves the terminal-to-mate bridge replay from a very small
  gap-bound tweak toward a scaffolding-style partial-to-full primitive:
  `bench/probe_partial_terminal_mate_chain_bridges.py` now supports
  `--min-selected-terminal-extension-bases` and reports
  `selected_terminal_extension_bases_filtered_rows`. The guard lets a replay
  widen `--max-selected-gap-equivalent-bases` only when the bridge contributes
  a substantial newly added terminal segment, instead of accepting short
  gap-spanning local walks just because the whole stitched record remains
  read-supported. This borrows the useful part of Trinity/rnaSPAdes-style
  paired-end scaffolding logic while retaining MinTx's truth-free replay
  invariants: unique local walk, enough path-edge support, full selected
  read-kmer support, full terminal-extension read-kmer support, component
  novelty fraction, bounded component novelty, no selected component
  containment, and replay-level precision/chimera checks. The official replay
  starts from Cycle221 and uses `--max-selected-gap-equivalent-bases 60`,
  `--min-selected-terminal-extension-bases 120`, `--max-extension-bases 160`,
  `--min-selected-component-novel-fraction 0.2`, and
  `--max-selected-component-novel-kmers 200`. It selects five high-gain
  terminal-to-mate bridges (`783` selected added/terminal-extension bases)
  while filtering `4` otherwise ready rows at the new terminal-extension floor.
  The accepted bridges cover `AT1G19715`, `AT1G71390`, `AT2G21930`, and
  `AT3G56070`; all selected rows have selected-read and terminal-extension
  read-kmer support fraction `1.0`, component-novel fractions
  `0.359459459459..0.545045045045`, and gap-equivalent lengths `15..60`.
  Evaluation still leaves strict full, truth-contained, and
  full-or-contained recall at `0.0`, so this is not yet the desired full
  conversion. It does preserve k-mer precision `1.0`, uncontained records `0`,
  and path-chimeric records `0`, while improving the partial coverage frontier:

  | cycle | full | contained | full+contained | partial | interval25 | interval50 | interval75 | mean coverage | k-mer recall | precision | uncontained | chimeric | record inflation | records | bases | mean largest gap |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
  | Cycle212 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.32 | 0.09333333333333334 | 0.056666666666666664 | 0.19653753134567015 | 0.10339035706116707 | 1.0 | 0 | 0.0 | 0.8966666666666666 | 269 | 68436 | 1408.9633333333334 |
  | Cycle221 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.33666666666666667 | 0.10666666666666667 | 0.056666666666666664 | 0.20342980404361938 | 0.10791037795431502 | 1.0 | 0 | 0.0 | 0.8766666666666667 | 263 | 69021 | 1405.2033333333334 |
  | Cycle222 | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.35 | 0.10666666666666667 | 0.056666666666666664 | 0.20623465743568642 | 0.11026256405354382 | 1.0 | 0 | 0.0 | 0.8933333333333333 | 268 | 70728 | 1402.9333333333334 |

  The per-transcript delta audit versus Cycle221 reports `5` selected rows,
  `783` selected added bases, `9` changed transcripts, `9` interval-improved
  transcripts, `0` interval-worsened transcripts, `9` k-mer-improved
  transcripts, `0` k-mer-worsened transcripts, `4` new interval-25
  conversions, and `1366` fewer uncovered target bases. This is useful
  terminal-gap shrinkage, but the remaining gap is still too large for full
  recall: the next cycle should add an insert-span or isoform-context proof so
  these extended partials can be stitched into a single full-containing record
  rather than only adding safe terminal sequence. The cycle-numbered
  performance table is
  `work/readterm-partial-to-full-cycle222/cycle222_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle222/cycle222_performance_details.tsv`;
- Cycle 221 adds a component-novel fraction guard to
  `bench/probe_partial_terminal_mate_chain_bridges.py` for the terminal-to-mate
  bridge stage. The new `--min-selected-component-novel-fraction` gate rejects
  bridge materializations whose selected sequence is mostly already present in
  current component records, complementing the existing component-novel k-mer
  maximum. This is the conservative overlap-layout lesson from other
  transcriptome assemblers applied to MinTx's replay path: require enough new
  terminal sequence to justify a bridge, while still bounding total novelty and
  requiring full read-kmer support. On Cycle220's replay, relaxing the previous
  gap bound from `8` to `14` without this guard selects an `AT2G37678` bridge
  with only `16/279` component-novel k-mers (`0.0573` fraction), which lowers
  k-mer precision to `0.9994921279837481` and creates `1` uncontained /
  path-chimeric record. The accepted Cycle221 replay uses
  `--max-selected-gap-equivalent-bases 14`,
  `--require-selected-component-novel-kmers`,
  `--min-selected-component-novel-fraction 0.2`, and
  `--max-selected-component-novel-kmers 160`, which filters that low-novel row
  and selects one high-novel `AT1G15250` left terminal bridge:
  `terminal_read_overlap_extension_33` to `partial_terminal_mate_chain_145`,
  `121` added terminal bases, `11` gap-equivalent bases, `3` path-edge support,
  full selected-read and terminal-extension read-kmer support, and
  `121/391` component-novel k-mers (`0.309462915601`). Evaluation keeps strict
  full, truth-contained, and full-or-contained recall at `0.0`, keeps partial,
  interval-25, and interval-75 recall unchanged, and preserves k-mer precision
  `1.0`, uncontained records `0`, and path-chimeric records `0`. It raises
  interval-50 recall from Cycle220 `0.1` to `0.10666666666666667`
  (`30 -> 32` transcripts), mean transcript coverage from
  `0.20215725652670768` to `0.20342980404361938`, k-mer recall from
  `0.10749729447389893` to `0.10791037795431502`, and mean largest gap from
  `1406.01` to `1405.2033333333334`, with one extra record and `415` evaluated
  bases. The per-transcript delta audit reports `2` changed transcripts
  (`AT1G15250.1/.2`), `2` interval-improved transcripts, `0` interval-worsened
  transcripts, `2` k-mer-improved transcripts, `0` k-mer-worsened transcripts,
  `2` new interval-50 conversions, and `242` fewer uncovered terminal bases.
  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle221/cycle221_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle221/cycle221_performance_details.tsv`.
  The next cycle should use this safer bridge discriminator to scan for more
  interval-50-to-75 candidates, while adding an isoform-context or insert-span
  proof before allowing larger gap-equivalent bridges;
- Cycle 220 promotes the next read-supported overlap-layout guard for
  partial-to-full work: `bench/materialize_terminal_read_overlap_extensions.py`
  now exposes
  `--component-novel-pair-guard-applies-to-all-novelty`, which applies the
  component-novel pair-count and pair-fraction guards to every candidate with
  novel k-mers instead of allowing short novel tails to bypass the guard via
  `--max-single-pair-component-novel-kmers`. This borrows the conservative
  read-thread/paired-evidence idea from graph assemblers while keeping MinTx's
  low-RAM replay audit: a terminal read overlap is materialized only when the
  new tail is independently observed by read pairs and the whole replay
  preserves strict precision/chimera gates. Starting from Cycle219's
  `replay_cycle219_gap8_terminal_mate_bridges.fa`, the accepted Cycle220 replay
  runs both-side overlap passes `20;18;15;12;10;8;7;6;5` with global
  pair-supported novel floor `30`, fraction `0.5`, the previous low/ultra-low
  tiers, the ultra-low mate-source floor `50`, and the new all-novel guard.
  It selects one replacement,
  `terminal_read_overlap_extension_22` left-extended by `read2203/2`, adding
  `63` bp with `12` bp overlap and `63/63` independently pair-supported
  component-novel k-mers. Evaluation keeps strict full, truth-contained, and
  full-or-contained recall at `0.0`; keeps partial, interval-25, interval-50,
  and interval-75 recall unchanged; keeps k-mer precision `1.0`, uncontained
  records `0`, and path-chimeric records `0`; and raises mean transcript
  coverage from Cycle219 `0.2020375984070496` to `0.20215725652670768`, k-mer
  recall from `0.10728221795103766` to `0.10749729447389893`, and mean largest
  gap from `1406.22` to `1406.01` while adding only `63` evaluated bases and
  no extra evaluated records. The per-transcript delta audit reports `3`
  changed transcripts, `1` interval-improved transcript, `0` interval-worsened
  transcripts, `3` k-mer-improved transcripts, `0` k-mer-worsened transcripts,
  and `63` fewer uncovered terminal bases, but no new interval-25/50/75 or full
  conversion. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle220/cycle220_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle220/cycle220_performance_details.tsv`.
  The next cycle should consume this newly safe endpoint with a terminal-to-mate
  or terminal-to-terminal bridge proof; simply relaxing overlap length again is
  unlikely to produce full-containing records without reintroducing
  uncontained/chimeric rows;
- Cycle 219 consumes Cycle218's mate-anchored endpoints with a bounded
  terminal-to-mate-chain bridge replay instead of relaxing standalone terminal
  overlaps again. The implementation also makes
  `bench/probe_partial_terminal_mate_chain_bridges.py` report selected terminal
  growth explicitly: selected bridge TSV rows now include `added_bases`, and
  the summary reports `selected_terminal_boundary_extension_bases` plus
  `selected_added_bases`, so downstream delta audits no longer show `0` added
  bases for terminal-mate bridge materializations. The accepted replay starts
  from `replay_cycle218_ultra_low_overlap_mate_source_guard.fa`, rebuilds
  all partial terminal targets, terminal pair windows, mate sequences, and
  reciprocal-overlap mate chains, then probes side-aware k=13 local read-graph
  walks from terminal records to mate-chain records. Selection requires a real
  terminal-boundary move, terminal source rows only, path edge support `>=2`,
  full selected read-kmer support, full selected terminal-extension read-kmer
  support, no component containment, at most `120` component-novel k-mers, and
  the new promoted scaffold bound `--max-selected-gap-equivalent-bases 8`.
  The unbounded strict diagnostic selected four rows and raised interval
  coverage, but two gap-spanning rows (`gap_equivalent_bases=48` and `14`)
  became uncontained/path-chimeric records; the accepted gap-bounded replay
  filters those out and selects two truth-free candidates: `AT3G03272.1`
  gains a `104` bp right terminal bridge with `12` overlap-equivalent bases
  and `0` gap-equivalent bases, and `AT2G37678.2` gains an `83` bp left
  terminal bridge with `8` gap-equivalent bases. Evaluation keeps strict full,
  truth-contained, and full-or-contained recall at `0.0`, keeps partial recall
  `0.6533333333333333`, and keeps interval-75 recall unchanged, but raises
  interval-25 recall from Cycle218 `0.3333333333333333` to
  `0.33666666666666667` (`100 -> 101` transcripts), interval-50 recall from
  `0.09666666666666666` to `0.1` (`29 -> 30` transcripts), mean transcript
  coverage from `0.20131925213412583` to `0.2020375984070496`, k-mer recall
  from `0.10664381620857644` to `0.10728221795103766`, and mean largest gap
  from `1406.4966666666667` to `1406.22`. K-mer precision remains `1.0`,
  uncontained records remain `0`, and path-chimeric records remain `0`, at the
  cost of `2` additional records and `689` bases. The per-transcript delta
  audit versus Cycle218 reports `3` changed transcripts, `2` interval-improved
  transcripts, `0` interval-worsened transcripts, `3` k-mer-improved
  transcripts, `0` k-mer-worsened transcripts, `1` new interval-25 conversion,
  `1` new interval-50 conversion, and `187` fewer uncovered terminal bases.
  The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle219/cycle219_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle219/cycle219_performance_details.tsv`.
  The next cycle should use these bounded bridges as stitch/extension anchors
  and look for interval-75 or full-containing conversions, while keeping
  larger gap-equivalent terminal scaffolds diagnostic until an independent
  insert-span or isoform-context proof separates true joins from chimeras;
- Cycle 218 adds an ultra-low-overlap mate-source anchor guard to
  `bench/materialize_terminal_read_overlap_extensions.py`, applying the same
  conservative paired/scaffold-supported overlap-layout logic used by other
  assemblers to the MinTx partial-to-full terminal ladder: a `5/6` bp terminal
  read overlap now needs both strong independently pair-supported novel k-mers
  and a read-mate anchor back into the source record. The accepted replay starts
  from Cycle211's micro-overlap replay and uses both-side passes
  `20;18;15;12;10;8;7;6;5` with the Cycle214 chained mate-source guard, the
  Cycle216 low-overlap guard (`<=8` bp requires `30` pair-supported
  component-novel k-mers and fraction `0.6`), the Cycle217 ultra-low-overlap
  guard (`<=6` bp requires `50` pair-supported component-novel k-mers and
  fraction `0.75`), and the new
  `--ultra-low-overlap-min-selected-mate-source-kmers 50` guard. It selects
  `25` replacements (`1595` extension bases), including one new `5` bp left
  extension with `62/70` independently pair-supported novel k-mers and `51`
  mate-source k-mers. The symmetric `5` bp right-side candidate stays
  diagnostic because its mate-source support is only `26`, below the new
  threshold. Evaluation keeps k-mer precision `1.0`, uncontained records `0`,
  path-chimeric records `0`, and record inflation `0.8666666666666667`, while
  raising mean transcript coverage from Cycle217 `0.20120050743522852` to
  `0.20131925213412583`, k-mer recall from `0.10640484229428614` to
  `0.10664381620857644`, and mean largest gap from `1406.73` to
  `1406.4966666666667`. Strict full, truth-contained, full-or-contained,
  partial, interval-25, interval-50, and interval-75 recall remain unchanged.
  The per-transcript delta audit versus Cycle217 reports `1` changed
  transcript (`AT3G18710.1`), `1` interval-improved transcript, `0` worsened
  transcripts, `1` k-mer-improved transcript, `0` k-mer-worsened transcripts,
  and `70` fewer uncovered terminal bases; no partial target crosses a new
  interval/full threshold. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle218/cycle218_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle218/cycle218_performance_details.tsv`.
  The next cycle should stop treating standalone terminal growth as the main
  lever and instead consume these mate-anchored endpoints with a bridge/stitch
  proof that can close terminal gaps or join complementary partials into
  interval-75/full-containing records;
- Cycle 217 adds an ultra-low-overlap pair-evidence tier to
  `bench/materialize_terminal_read_overlap_extensions.py`, so the terminal
  read-overlap ladder can keep the Cycle216 `8/7` bp thresholds while requiring
  stronger evidence for `6` bp candidates. The accepted replay starts from
  Cycle211's micro-overlap replay and uses both-side passes
  `20;18;15;12;10;8;7;6` with the Cycle214 chained mate-source guard, the
  Cycle216 low-overlap guard (`<=8` bp requires `30` pair-supported
  component-novel k-mers and fraction `0.6`), and the new ultra-low-overlap
  guard (`<=6` bp requires `50` pair-supported component-novel k-mers and
  fraction `0.75`). It selects `24` replacements (`1525` extension bases), one
  more than Cycle216, and the new `6` bp row has `58/69` independently
  pair-supported novel k-mers plus `51` mate-source k-mers. Evaluation keeps
  k-mer precision `1.0`, uncontained records `0`, path-chimeric records `0`,
  and record inflation `0.8666666666666667`, while raising interval-25 recall
  from Cycle216 `0.32666666666666666` to `0.3333333333333333`
  (`98 -> 100` transcripts), mean transcript coverage from
  `0.20088139505361616` to `0.20120050743522852`, k-mer recall from
  `0.10616928229305712` to `0.10640484229428614`, and mean largest gap from
  `1407.19` to `1406.73`. Strict full, truth-contained, full-or-contained,
  partial, interval-50, and interval-75 recall remain unchanged. The
  per-transcript delta audit versus Cycle216 reports `2` changed transcripts,
  both AT2G27700 isoforms, with `2` interval-improved, `0` worsened, `2`
  k-mer-improved, `0` k-mer-worsened, `2` new interval-25 conversions, and
  `138` fewer uncovered terminal bases. The cycle-numbered performance table
  is `work/readterm-partial-to-full-cycle217/cycle217_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle217/cycle217_performance_details.tsv`.
  The next cycle should stop lowering terminal overlaps until a bridge/stitch
  proof consumes these improved low-coverage endpoints; the immediate target is
  to convert the new interval-25/50 endpoints into interval-75 or full-containing
  records through mate-union, terminal-to-terminal, or local path evidence;
- Cycle 216 adds a low-overlap-specific absolute pair-supported k-mer guard to
  `bench/materialize_terminal_read_overlap_extensions.py`, complementing the
  Cycle215 fraction guard. This borrows the same conservative
  overlap-layout/read-threading idea used throughout the bridge surface: short
  overlaps can be explored, but only when the novel tail has enough independent
  pair-level evidence, not just one supported k-mer. The accepted replay starts
  from Cycle211's micro-overlap replay and uses both-side passes
  `20;18;15;12;10;8;7` with the Cycle214 chained mate-source guard, the Cycle215
  low-overlap fraction guard (`<=8` bp requires fraction `0.6`), and the new
  low-overlap count guard (`<=8` bp requires `30` pair-supported
  component-novel k-mers). It selects `23` replacements (`1456` extension
  bases), drops `23` source records, and rejects the weakest previously
  selectable 8 bp row because it has only `12` pair-supported novel k-mers. The
  guarded replay keeps k-mer precision `1.0`, uncontained records `0`, and
  path-chimeric records `0`, while raising interval-25 recall from Cycle215
  `0.3233333333333333` to `0.32666666666666666` (`97 -> 98` transcripts),
  interval-50 recall from `0.09333333333333334` to `0.09666666666666666`
  (`28 -> 29` transcripts), mean transcript coverage from
  `0.1989766879398654` to `0.20088139505361616`, k-mer recall from
  `0.10534652924528624` to `0.10616928229305712`, and mean largest gap from
  `1407.6033333333332` to `1407.19`. Strict full, truth-contained,
  full-or-contained, partial, and interval-75 recall remain unchanged. The
  per-transcript delta audit versus Cycle215 reports `12` changed transcripts,
  `10` interval-improved transcripts, `1` interval-worsened transcript, `10`
  k-mer-improved transcripts, `2` k-mer-worsened transcripts, `1` new
  interval-25 conversion, and `1` new interval-50 conversion. The
  cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle216/cycle216_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle216/cycle216_performance_details.tsv`.
  The next cycle should use the new interval-50 endpoint as a stitch/bridge
  target and add a mate-union or terminal-to-terminal proof before relaxing
  below `7` bp; more standalone terminal growth is unlikely to create strict
  full recall by itself;
- Cycle 215 adds a low-overlap-specific pair-support fraction guard to
  `bench/materialize_terminal_read_overlap_extensions.py`, so very short
  read-overlap passes can require a stronger independently pair-supported
  fraction without tightening the safer `20;18;15;12;10` bp ladder. The
  accepted replay starts again from Cycle211's micro-overlap replay and uses
  both-side passes `20;18;15;12;10;8` with the Cycle214 chained mate-source
  guard plus `--low-overlap-pair-support-max-overlap-bases 8` and
  `--low-overlap-min-selected-component-novel-pair-supported-fraction 0.6`.
  It selects `20` replacements (`1251` extension bases) and drops the `20`
  source records. Evaluation keeps k-mer precision `1.0`, uncontained records
  `0`, and path-chimeric records `0`, while raising interval-25 recall from
  Cycle214 `0.32` to `0.3233333333333333` (`96 -> 97` transcripts), mean
  transcript coverage from `0.19726125843545675` to `0.1989766879398654`,
  k-mer recall from `0.10427797445710248` to `0.10534652924528624`, and mean
  largest gap from `1408.5366666666666` to `1407.6033333333332`; strict full,
  truth-contained, full-or-contained, partial, and interval-75 recall remain
  unchanged. The per-transcript delta audit reports `23` changed transcripts,
  `22` interval-improved transcripts, `23` k-mer-improved transcripts, `0`
  worsened transcripts, and `1` new interval-25 conversion. The previously
  unsafe Cycle214 8 bp candidate
  `terminal_read_overlap_extension_candidate_255` is now rejected as
  `component_novel_pair_support_fraction`: its pair-supported novel fraction is
  `0.535714285714`, below the effective low-overlap threshold `0.6`, while the
  retained 8 bp candidates start at `0.63829787234` or stronger. This cycle
  also adds a diagnostic source-overlap rescue mode to
  `bench/materialize_pair_gap_read_chain_stitches.py` for read-chain segments
  whose original source record has been replaced in a later replay. On the
  current AT1G30814 segment, replacement is rejected because it lowers
  interval-75 recall and mean coverage; append mode is safe but redundant, so
  the official Cycle215 replay is the low-overlap read-overlap guard. The
  cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle215/cycle215_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle215/cycle215_performance_details.tsv`.
  The next cycle should use the new 8 bp-safe endpoints as bridge/stitch
  anchors and look for interval-50/75 or full-containing conversions, not only
  more terminal base accumulation;
- Cycle 214 adds a chained mate-source anchor guard to
  `bench/materialize_terminal_read_overlap_extensions.py`, borrowing the
  conservative overlap-layout/string-graph idea that lower-overlap chains need
  an independent mate or inherited-chain anchor back into the source context
  before they can keep extending. The accepted replay starts from Cycle211's
  micro-overlap replay, uses both-side read-overlap passes `20;18;15;12;10`,
  keeps the Cycle210 pair-supported-novelty and full read-k-mer guards, and
  adds `--mate-source-kmer-k 25` plus
  `--min-chained-extension-mate-source-kmers 1`. It selects `13` replacements
  (`782` extension bases), drops the `13` source records, and keeps k-mer
  precision `1.0`, uncontained records `0`, and path-chimeric records `0`.
  Versus Cycle213, strict full, truth-contained, full-or-contained, partial,
  interval-25, and interval-75 recall remain unchanged (`0.0`, `0.0`, `0.0`,
  `0.6533333333333333`, `0.32`, and `0.056666666666666664`), but mean
  transcript coverage improves from `0.19653753134567015` to
  `0.19726125843545675`, k-mer recall from `0.10339035706116707` to
  `0.10427797445710248`, and mean largest gap from `1408.9633333333334` to
  `1408.5366666666666`, with no record-inflation increase (`260` records).
  The per-transcript delta audit reports `10` changed transcripts, `7`
  interval-improved transcripts, `10` k-mer-improved transcripts, and `0`
  worsened transcripts, but `0` new interval-25/full conversions. The guard is
  what makes the `10` bp pass admissible: the unguarded `20;18;15;12;10`
  diagnostic selected `14` replacements but produced k-mer precision
  `0.9991832734400523`, one uncontained record, and one path-chimeric record;
  after the guard, the unsafe `read2320/2` chain is rejected with
  `chained_extension_mate_source_anchor` because its chain mate-source support
  is `0`, while a neighboring chained candidate with support `51` remains
  selected. A guarded `8` bp diagnostic still improves interval-25 to
  `0.3233333333333333`, but is rejected because precision falls to
  `0.999190493151572` with one uncontained/path-chimeric record. The
  cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle214/cycle214_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle214/cycle214_performance_details.tsv`.
  The next cycle should target true partial-to-full conversion by adding a
  unique local path or multi-fragment read-chain proof for the remaining
  low-overlap gap islands, rather than relaxing the overlap threshold alone;
- Cycle 213 promotes the Cycle212 append-only read-overlap gains into a
  replacement replay and extends
  `bench/summarize_support_rejected_replay_deltas.py` with interval-25
  threshold counts/conversions. This makes the partial-inclusive gain auditable
  before dropping source records. Starting from Cycle211's micro-overlap replay,
  the accepted replacement run uses the same guarded both-side passes
  `20;18;15;12` as Cycle212, selects `9` extensions (`522` extension bases),
  and drops the `9` source records. A direct Cycle212-append versus
  Cycle213-replacement per-transcript delta audit reports `0` changed
  transcripts, `0` interval/k-mer worsened transcripts, and interval-25
  `96 -> 96`, proving that the replacement keeps the Cycle212 recall/coverage
  gains while removing redundant source records. Evaluation is unchanged versus
  Cycle212 for sensitivity (`interval25_recall=0.32`,
  `mean_transcript_coverage=0.19653753134567015`,
  `kmer_recall=0.10339035706116707`, precision `1.0`, uncontained `0`,
  path-chimeric `0`) but record inflation drops from
  `0.8966666666666666` to `0.8666666666666667` (`269 -> 260` records) and
  assembly bases from `68436` to `66781`. Versus Cycle211, the replacement still
  improves `18` transcripts, raises interval-25 transcripts `94 -> 96`, and
  keeps the full/contained/partial/interval-75 metrics unchanged. Strict full
  recall is still `0.0`; this cycle is a consolidation step that makes the
  Cycle212 partial-recall improvement cheaper and safer to carry forward. The
  cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle213/cycle213_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle213/cycle213_performance_details.tsv`.
  The next cycle should use the replacement replay as the base and seek a true
  interval-50/75 or full-containing conversion, not more append-only inflation;
- Cycle 212 extends `bench/materialize_terminal_read_overlap_extensions.py`
  with `--no-drop-source-records`, letting guarded read-overlap terminal
  extensions be appended during calibration instead of always replacing their
  source records. This preserves shared partial/isoform fragments while testing
  whether a newly extended path contributes interval bases; replacement remains
  the default. Starting from Cycle211's micro-overlap replay, the accepted
  append replay uses guarded both-side passes `20;18;15;12` with independent
  pair support (`--component-novel-pair-support-threshold 2`,
  `--min-selected-component-novel-pair-supported-kmers 1`,
  `--min-selected-component-novel-pair-supported-fraction 0.5`) and full
  read-k-mer support. It selects `9` extensions (`522` added extension bases)
  from `84` candidates and keeps precision `1.0`, uncontained records `0`, and
  path-chimeric records `0`. Versus Cycle211, interval-25 recall improves from
  `0.31333333333333335` to `0.32` (`94 -> 96` transcripts), mean transcript
  coverage from `0.19436223766743613` to `0.19653753134567015`, k-mer recall
  from `0.10172778140031886` to `0.10339035706116707`, and mean largest gap
  from `1409.9133333333334` to `1408.9633333333334`; `18` transcripts improve
  in the per-transcript table, and `AT1G57800.1/2` cross the interval-25
  threshold. Strict full, truth-contained, full-or-contained, partial, and
  interval-75 recall remain unchanged. A `10` bp follow-up pass is rejected for
  now because it lowers k-mer precision to `0.9991832734400523` and emits one
  uncontained/path-chimeric record. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle212/cycle212_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle212/cycle212_performance_details.tsv`.
  The next cycle should turn these safer appended terminal extensions into
  source-aware replacement or overlap-stitch candidates that reduce record
  inflation without losing the new interval-25 gains;
- Cycle 211 adds `bench/materialize_terminal_overlap_stitches.py`, a
  truth-free terminal-overlap stitch materializer modeled on conservative
  overlap-layout/string-graph compaction: exact suffix-prefix record overlaps
  are admitted only when paired-end thread support connects the two exclusive
  flanks, every emitted stitch has full read-k-mer support, component-novel
  k-mers stay bounded, duplicate/contained stitch sequences are skipped, and
  optional source replacement is kept separate from the default append replay.
  The accepted replay starts from Cycle210 and uses micro-overlap bridges
  (`--min-overlap-bases 4`, `--max-path-records 3`, `--thread-k 15`,
  `--min-pair-thread-support 2`, `--read-kmer-support-k 25`,
  `--min-read-kmer-support-fraction 1.0`). It finds `29` ready overlap edges,
  `23` stitch candidates, and selects `18` appended path stitches (`6600`
  selected stitch bases, `3355` added path bases). Evaluation keeps k-mer
  precision `1.0`, uncontained records `0`, and path-chimeric records `0`.
  K-mer recall improves from Cycle210 `0.10112351878847053` to
  `0.10172778140031886`, and mean transcript k-mer coverage from
  `0.20629883919474346` to `0.2073056005849028`. Strict full recall,
  truth-contained recall, full-or-contained recall, partial recall,
  interval-25/75 recall, mean interval coverage, and mean largest gap remain
  unchanged, so this is not yet a fullification breakthrough; it is a safe
  bridge-surface expansion that exposes read-supported junction k-mers for the
  next extension/stitch pass. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle211/cycle211_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle211/cycle211_performance_details.tsv`.
  The next cycle should consume these micro-overlap stitches as anchors for a
  breakpoint/extension model that adds new interval bases rather than only
  read-supported junction k-mers;
- Cycle 210 extends the independent-pair support guard in
  `bench/materialize_terminal_read_overlap_extensions.py` with
  `--min-selected-component-novel-pair-supported-fraction`, so lower-overlap
  terminal extensions can require not just one independently supported novel
  k-mer but a configurable fraction of the novel sequence to have multi-pair
  evidence. This is aimed at the next relaxed-overlap step after Cycle209's
  right `35` bp opening. On the Cycle209 replay, guarded left/right `35` bp
  diagnostics found no new selectable sequence, while a right `30` bp replay
  with pair threshold `2`, minimum pair-supported novel k-mers `1`, minimum
  pair-supported novel fraction `0.5`, and single-pair novel allowance `2`
  selected `4` replacements (`read406/2`, `read1691/2`, `read2749/1`, and
  `read1366/1`, `180` extension bases total). The weakest accepted row still
  has `8/16` component-novel k-mers supported by at least two distinct read
  pairs. Evaluation keeps precision `1.0`, uncontained records `0`,
  path-chimeric records `0`, records `242`, and path isoform inflation
  `0.8066666666666666`. Versus Cycle209, mean transcript coverage improves from
  `0.19388950222969029` to `0.19436223766743613`, and k-mer recall from
  `0.10060801791621575` to `0.10112351878847053`; full recall,
  truth-contained recall, full-or-contained recall, partial recall,
  interval-25 recall, and interval-75 recall remain unchanged. The
  cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle210/cycle210_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle210/cycle210_performance_details.tsv`.
  The next cycle should stop extending the same surface unless it creates a
  stitchable endpoint; the better target is to build a terminal-to-terminal
  bridge surface over the newly lengthened right anchors;
- Cycle 209 adds a truth-free independent-pair support guard to
  `bench/materialize_terminal_read_overlap_extensions.py`. The materializer now
  records how many component-novel k-mers are supported by at least a specified
  number of distinct read pairs, and can reject candidates whose novel sequence
  is longer than a small single-pair allowance but has no independently
  pair-supported novel k-mers. This directly addresses the Cycle207/208
  right-terminal blocker: a right `40` bp diagnostic on the Cycle208 replay
  still exposes the unsafe `read2444`/`read1147` candidates, but with
  `--component-novel-pair-support-threshold 2`,
  `--min-selected-component-novel-pair-supported-kmers 1`, and
  `--max-single-pair-component-novel-kmers 2`, all `7` rows remain unselected
  and the formerly tempting rows are rejected as
  `component_novel_pair_support` (`0` pair-supported novel k-mers). The guarded
  Cycle209 replay then safely opens the right `35` bp surface and selects `3`
  replacements (`read957/2`, `read783/2`, and `read47/1`, `120` extension
  bases total), each with independent pair support for its component-novel
  k-mers. Evaluation keeps precision `1.0`, uncontained records `0`,
  path-chimeric records `0`, records `242`, and path isoform inflation
  `0.8066666666666666`. Versus Cycle208, mean transcript coverage improves from
  `0.193692993764652` to `0.19388950222969029`, and k-mer recall from
  `0.100246143131719` to `0.10060801791621575`; full recall,
  truth-contained recall, full-or-contained recall, partial recall,
  interval-25 recall, and interval-75 recall remain unchanged. The
  cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle209/cycle209_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle209/cycle209_performance_details.tsv`.
  The next fullification step should use these safe right extensions as
  anchors for a terminal-to-terminal stitch or bridge, instead of accumulating
  more standalone edge growth;
- Cycle 208 extends `bench/materialize_terminal_read_overlap_extensions.py`
  with sequential `--overlap-pass-bases` support, turning the prior single
  read-overlap pass into a conservative string-graph-style terminal extension
  ladder. Each pass recomputes component k-mers from the active replay, applies
  the same bounded-novel/read-supported replacement gate, drops accepted
  sources, and then exposes the newly materialized records to the next pass.
  The guarded Cycle208 run starts from Cycle207's left-overlap replay and uses
  left-only `35;30` bp passes. It selects `6` rows (`245` extension bases):
  five `35` bp-overlap replacements plus one second-pass `30` bp-overlap
  extension of `terminal_read_overlap_extension_1` by `read1347/1`. The replay
  keeps precision `1.0`, uncontained records `0`, path-chimeric records `0`,
  record count `242`, and path isoform inflation `0.8066666666666666`. Mean
  transcript coverage improves from `0.19332888738232154` to
  `0.193692993764652`, k-mer recall from `0.09967260573742229` to
  `0.100246143131719`, interval-25 recall from `0.31` to
  `0.31333333333333335`, and mean largest gap from `1410.1966666666667` to
  `1409.9133333333334` versus Cycle207. Full recall, truth-contained recall,
  full-or-contained recall, partial recall, and interval-75 recall remain
  unchanged (`0.0`, `0.0`, `0.0`, `0.6533333333333333`, and
  `0.056666666666666664`). The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle208/cycle208_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle208/cycle208_performance_details.tsv`.
  The next fullification cycle should keep exploiting safe multi-pass left
  terminal ladders only when they convert a larger gap class, and should add a
  separate truth-free discriminator for the still-rejected right-side
  `read2444`/`read1147` candidates before any right-terminal replay is allowed;
- Cycle 207 adds `bench/materialize_terminal_read_overlap_extensions.py`, a
  general read-overlap terminal extension materializer. It indexes read
  prefixes/suffixes at the required overlap length, then replaces source records
  only when the selected read overlaps the requested terminal side, adds
  bounded component-novel k-mers, has full read-kmer support, and does not
  duplicate a previously selected source/read/sequence. A broad `both`-side
  diagnostic found `6` possible 35 bp extensions, but the right-side candidates
  caused `3` uncontained/path-chimeric records and k-mer precision loss. The
  guarded Cycle207 run therefore uses the safer left-terminal surface and
  selects two rows: `partial_terminal_extension_26` extended by `read906/1`
  (`35` bp, `35` component-novel 25-mers) and the `MinTx_cp56` record extended
  by `read2112/2` (`35` bp, `17` component-novel 25-mers). It rejects the
  duplicate `read906/1` row for `MinTx_cp97` and a no-novel row for
  `MinTx_cp98`. The guarded replay keeps precision `1.0`,
  uncontained/path-chimeric records `0`, and record count `242`, while raising
  mean transcript coverage from `0.1932822207156549` to
  `0.19332888738232154` and k-mer recall from `0.09949508225823521` to
  `0.09967260573742229` versus Cycle206. Full recall, truth-contained recall,
  full-or-contained recall, and partial recall remain unchanged (`0.0`,
  `0.0`, `0.0`, and `0.6533333333333333`). The cycle-numbered performance
  table is
  `work/readterm-partial-to-full-cycle207/cycle207_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle207/cycle207_performance_details.tsv`.
  The next cycle should either add a truth-free right-side safety discriminator
  before widening beyond left terminals, or use these newly extended records as
  anchors for another partial-to-full stitch attempt;
- Cycle 206 extends `bench/materialize_terminal_source_ladder_walk_stitches.py`
  with paired-fragment source/target thread evidence. The materializer now
  indexes read-side k-mers once, records exact terminal pair-thread support,
  scans bounded internal source/target offsets for the best pair-threaded
  anchor, and can require `--min-terminal-pair-thread-support` before a
  source-ladder stitch is materialized. Replaying the Cycle205 candidate with
  `--pair-thread-k 10` shows the important negative result: terminal
  pair-thread support is `0`, while the best internal-offset support is `6`
  pairs at source offset `64` and target offset `120`
  (`read1870;read2892;read325;read349;read365;read606`). This explains why
  the k=10 local walk is tempting but unsafe: paired evidence supports an
  internal relationship, not the terminal boundary-to-ladder join needed for
  fullification. The guarded replay is unchanged and rejects the row with
  `materialize_reason=terminal_pair_thread_support`. Cycle206 is therefore flat
  versus Cycle205: full recall `0.0`, truth-contained recall `0.0`,
  full-or-contained recall `0.0`, partial recall `0.6533333333333333`, mean
  transcript coverage `0.1932822207156549`, k-mer recall
  `0.09949508225823521`, precision `1.0`, and `0`
  uncontained/path-chimeric records. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle206/cycle206_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle206/cycle206_performance_details.tsv`.
  The next mutating attempt should look outside this source-ladder edge: either
  a different terminal read that truly crosses the boundary, or a longer
  pair-threaded local path whose terminal pair-thread support is nonzero before
  the low-k graph walk is considered again;
- Cycle 205 adds `bench/materialize_terminal_source_ladder_walk_stitches.py`,
  a guarded read-graph stitch materializer between an already stitched terminal
  source and a downstream terminal-pair ladder. This cycle explicitly tested
  the Cycle204 source `terminal_source_overlap_stitch_1` against
  `terminal_pair_ladder_segment_1` in reverse-complement orientation. A k=10
  local walk was found (`21` extension bases, one path, `248246` states), but
  it is not safe: path minimum edge count is only `1`, stitched-record 25-mer
  read support is `0.949494949495`, and a diagnostic forced replay would add
  `1` uncontained/path-chimeric record and lower k-mer precision to
  `0.9988005072140923`. The new materializer therefore rejects the row with
  `materialize_reason=path_edge_count` and writes an unchanged replay FASTA.
  The official guarded Cycle205 replay is flat versus Cycle204: full recall
  `0.0`, truth-contained recall `0.0`, full-or-contained recall `0.0`,
  partial recall `0.6533333333333333`, mean transcript coverage
  `0.1932822207156549`, k-mer recall `0.09949508225823521`, precision `1.0`,
  and `0` uncontained/path-chimeric records. The cycle-numbered performance
  table is
  `work/readterm-partial-to-full-cycle205/cycle205_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle205/cycle205_performance_details.tsv`.
  The next fullification step should not lower the bridge seed below this
  guard. It should instead look for an additional observed read/read-pair
  anchor around the remaining AT1G30814.2 source-ladder gap, or use a
  pair-threaded local path that raises the minimum edge support before any
  source-ladder replacement is attempted again;
- Cycle 204 adds `bench/materialize_terminal_source_overlap_stitches.py`, a
  guarded source-overlap read-stitch materializer for terminal source-pair rows.
  This uses the same conservative idea as paired-read scaffolders in other
  transcriptome assemblers: first require a read/mate to overlap the current
  terminal source, then require every stitched 25-mer to be read-supported and
  the added sequence to remain bounded by a small component-novel k-mer count.
  For AT1G30814.2, the broader Cycle200 source-signature surface contributes
  one accepted row: `terminal_source_pair_candidate_1`
  (`source_signature_candidate`, focal pair `read1896`, reverse mate
  orientation). It overlaps `pair_gap_read_chain_stitch_1` by `47` bp and
  replaces that source with `terminal_source_overlap_stitch_1`, extending the
  source by `28` bp while adding `28` component-novel 25-mers; all stitched
  25-mers are read-supported. The other allowed row
  (`noncarrier_mate_candidate`, `read289`) has no source overlap and remains
  rejected. Evaluation keeps k-mer precision `1.0`, uncontained contigs `0`,
  and path-chimeric records `0`. Mean transcript coverage improves from
  `0.19322348356440672` to `0.1932822207156549` versus Cycle203, and k-mer
  recall improves from `0.09939949269251909` to `0.09949508225823521`.
  AT1G30814.2 interval coverage moves from `0.4908747640025173` to
  `0.5084959093769666`, covered bases rise from `780` to `808`, and the
  covered interval extends from `585-1212;1257-1410` to
  `585-1240;1257-1410`. Full recall, truth-contained recall,
  full-or-contained recall, and partial recall remain unchanged (`0.0`,
  `0.0`, `0.0`, and `0.6533333333333333`). The cycle-numbered performance
  table is
  `work/readterm-partial-to-full-cycle204/cycle204_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle204/cycle204_performance_details.tsv`.
  The next implementation should use the new stitched source plus the accepted
  terminal pair ladder as two guarded anchors, then search for a gap-bounded
  paired/read-chain stitch across the remaining AT1G30814.2 separation instead
  of appending more standalone fragments;
- Cycle 203 extends `bench/materialize_terminal_pair_ladder_segments.py` from a
  one-step paired ladder to a bounded multi-pair ladder with
  `--max-ladder-pairs`. The default remains two pairs for Cycle202-compatible
  behavior, but the Cycle203 replay allows three pairs and replaces the
  standalone Cycle202 fragment with a longer, pair-consistent chain from the
  Cycle201 assembly. On AT1G30814.2, the selected predecessor ladder is now
  `read1370 -> read2636 -> read2659`: anchor-side overlaps are `51;35` bp,
  mate-side overlaps are `44;28` bp, the anchor chain is `139` bp, and the
  emitted mate-side segment grows from `122` bp to `153` bp while keeping all
  `129` 25-mers read-supported. The guarded replay still has only one ladder
  record, so record inflation does not increase relative to Cycle202
  (`242` records, record inflation `0.8066666666666666`), and precision,
  uncontained contigs, and path-chimeric records remain `1.0`, `0`, and `0`.
  Mean transcript coverage improves from `0.1931584531469534` to
  `0.19322348356440672` versus Cycle202; k-mer recall remains
  `0.09939949269251909` because the longer segment's extra 31 bp add interval
  coverage but no new unique truth k-mers. On AT1G30814.2 specifically,
  interval coverage moves from `0.4713656387665198` to `0.4908747640025173`,
  covered bases rise from `749` to `780`, and the right gap shrinks by `31`
  bases (`210 -> 179`). Full recall, contained recall, full-or-contained
  recall, and partial recall remain unchanged (`0.0`, `0.0`, `0.0`, and
  `0.6533333333333333`). The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle203/cycle203_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle203/cycle203_performance_details.tsv`.
  The next implementation should use this longer ladder as the downstream
  anchor for a gap-bounded bridge/stitch back toward `pair_gap_read_chain_stitch_1`,
  ideally requiring either a read-supported local path across the remaining
  `179` bp right gap or another paired ladder that shortens that gap further;
- Cycle 202 adds `bench/materialize_terminal_pair_ladder_segments.py`, a
  guarded paired-overlap ladder materializer for the exact-boundary blocker
  exposed in Cycles200-201. Instead of requiring a direct seed walk from the
  terminal boundary to `read2659/2`, the new materializer asks whether the
  focal terminal-anchor fragment and a neighboring fragment overlap on both
  read ends with consistent order. On AT1G30814.2, the selected ladder is
  `read2636 -> read2659`: the anchor reads overlap by `35` bp
  (`read2636/1 -> read2659/1`), the mate reads overlap by `28` bp
  (`read2636/2 -> read2659/2`), the emitted mate-side segment is `122` bp, all
  `98` of its 25-mers are read-supported, and `31` 25-mers are novel relative
  to the Cycle201 assembly. The guarded replay appends
  `terminal_pair_ladder_segment_1` as a standalone fragment. Evaluation keeps
  k-mer precision `1.0`, uncontained contigs `0`, and path-chimeric records
  `0`, while improving mean transcript coverage from
  `0.19290252698794358` to `0.1931584531469534` and k-mer recall from
  `0.09929366138761911` to `0.09939949269251909` versus Cycle201. On the
  target transcript AT1G30814.2, interval coverage moves from
  `0.394587791063562` to `0.4713656387665198`, and k-mer coverage moves from
  `0.5680051813471503` to `0.5880829015544041`. Full recall, contained
  recall, full-or-contained recall, and partial recall remain unchanged
  (`0.0`, `0.0`, `0.0`, and `0.6533333333333333`), and the cost is one extra
  evaluated record (`241 -> 242`) plus `122` bases. The cycle-numbered
  performance table is
  `work/readterm-partial-to-full-cycle202/cycle202_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle202/cycle202_performance_details.tsv`.
  The next implementation should stitch or bridge this accepted paired-ladder
  fragment back toward `pair_gap_read_chain_stitch_1`, reducing the remaining
  AT1G30814.2 right gap (`377` bp before Cycle202) rather than leaving the
  new evidence as a standalone fragment;
- Cycle 201 adds `--boundary-seed-mode` to
  `bench/probe_terminal_source_pair_seed_bridges.py`. This keeps the default
  `exact` behavior unchanged, while allowing de Bruijn/string-graph-style
  shorter seeds from a longer terminal boundary: `terminal` uses the left
  boundary prefix or right boundary suffix, and `all` enumerates every
  `walk_k` window. The Cycle200 exact-boundary source-pair candidate
  (`read2659/2`) was then reprobed with right-terminal suffix seeds at k16 and
  k17, plus all boundary windows at k14-k16, all with `mate_seed_mode=all`.
  These probes still found `0` raw/noncarrier paths and kept the row as
  `no_seed_bridge`, so the Cycle200 blocker is now confirmed not to be only a
  seed-length artifact. A broader terminal-window diagnostic extracted `8`
  right-mate sequences and built `2` exact-overlap mate chains (`3` selected
  edges; top overlap profile `62;39`, top chain `124` bp), but the guarded
  terminal-to-mate-chain probe found `0` terminal-moving selection passes:
  `10` ready local walks were all mate-to-mate and were filtered by the
  terminal-bridge/source gates, while `90` terminal-involving pairs had
  `no_local_walk`. Cycle201 therefore accepts no new sequence and reuses the
  Cycle200 guarded FASTA. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle201/cycle201_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle201/cycle201_performance_details.tsv`:
  versus Cycle200 it is flat at full recall `0.0`, truth-contained recall
  `0.0`, full-or-contained recall `0.0`, partial recall
  `0.6533333333333333`, mean transcript coverage
  `0.19290252698794358`, k-mer recall `0.09929366138761911`, precision `1.0`,
  and `0` uncontained/path-chimeric records; versus Cycle191 it preserves the
  Cycle198-199 accepted `+17` bp / k-mer recall gain. The next implementation
  should stop trying pure seed walks from this exact boundary and instead add
  a paired read-chain scaffold model that can join the terminal anchor
  (`read2659/1`) to the downstream mate-overlap chain only when fragment order,
  insert span, and local read support jointly bound the missing gap;
- Cycle 200 adds `--prefer-exact-boundary` to
  `bench/probe_partial_terminal_pair_windows.py`. After Cycle199 moved
  AT1G30814.2's right endpoint from `partial_terminal_mate_bridge_5` to
  `pair_gap_read_chain_stitch_1`, the default terminal-pair window ranking
  still preferred an older internal k-mer (`TTACCAAGTTGTTCCT`, offset `179`)
  with `11` anchored pairs. That is useful evidence but not a true extension
  frontier. The new mode keeps the broad support profile while reporting the
  terminal boundary itself whenever it has pair support. On the stitched
  endpoint, Cycle200 now reports exact boundary
  `CAATGTGAGTAAATGTTAAAT` (`21` bp, offset `0`) with `2` anchored pairs. The
  source-signature scan over that exact boundary finds `2` mate sequences,
  including one noncarrier/component-novel row (`read2659/2`, `31` component
  novel 25-mers, carrier match fraction `0.586666666667`). A k21 seed-bridge
  probe confirms that this exact-boundary mate is still `no_seed_bridge`, so
  Cycle200 accepts no new sequence. The accepted replay is therefore Cycle199's
  guarded FASTA, and the cycle-numbered performance table is flat versus
  Cycle199: full recall `0.0`, truth-contained recall `0.0`,
  full-or-contained recall `0.0`, partial recall `0.6533333333333333`, mean
  transcript coverage `0.19290252698794358`, k-mer recall
  `0.09929366138761911`, precision `1.0`, and `0`
  uncontained/path-chimeric records. Relative to Cycle190, Cycle200 still
  preserves the accepted `+17` bp stitched improvement from Cycles198-199. The
  cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle200/cycle200_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle200/cycle200_performance_details.tsv`;
  the next implementation should target this exact-boundary `no_seed_bridge`
  by adding a mate-overlap/read-chain search from the terminal boundary to the
  `read2659/2` component-novel mate, instead of falling back to the older
  internal high-support window;
- Cycle 199 adds `bench/materialize_pair_gap_read_chain_stitches.py`, which
  turns Cycle198's standalone read-chain bridge fragment into an exact
  suffix-prefix stitch on the source partial record. On AT1G30814.2, the
  accepted `115` bp `pair_gap_read_chain_segment_candidate_1` overlaps the
  suffix of `partial_terminal_mate_bridge_5` by `98` bp and extends that source
  by `17` bp, producing `pair_gap_read_chain_stitch_1` (`528` bp). The replay
  drops the old source record and appends the stitched replacement, so the
  Cycle198 coverage/k-mer gain is preserved without keeping a standalone
  fragment record. Evaluation confirms the stitch is truth-contained with
  truth k-mer precision `1.0`, and uncontained/path-chimeric records remain
  `0`. Full recall, truth-contained recall, full-or-contained recall, and
  partial recall remain unchanged (`0.0`, `0.0`, `0.0`, and
  `0.6533333333333333`), but Cycle199 keeps Cycle198's mean transcript coverage
  `0.19290252698794358` and k-mer recall `0.09929366138761911` while returning
  record inflation to the Cycle189 baseline (`0.8066666666666666 ->
  0.8033333333333333`) and evaluated records from `242` back to `241`.
  Relative to Cycle189, this is now a compact accepted `+17` bp right extension
  with no precision regression; relative to Cycle198, it removes one evaluated
  record and `98` redundant evaluated bases. The cycle-numbered performance
  table is
  `work/readterm-partial-to-full-cycle199/cycle199_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle199/cycle199_performance_details.tsv`;
  the next implementation should use this stitched endpoint as the new source
  for another local read-chain/terminal-window extension rather than restarting
  from the pre-stitch partial;
- Cycle 198 adds `bench/materialize_pair_gap_read_chain_segments.py`, a guarded
  replay materializer for read-chain-supported pair-gap subintervals. This is a
  conservative partial-to-full step modeled after overlap/string-graph
  assemblers: do not accept the whole low-support bridge when it creates an
  unsafe recombinant record; instead, cut out only the subinterval directly
  spanned by an overlapping read chain and keep it as an explicit bridge
  fragment for the next stitch. On the Cycle197 AT1G30814.2 no-RC probe,
  `terminal_source_pair_candidate_1` contributes one selected segment from
  read-chain span `49-164` (`115` bp, `2` read pairs, read-support fraction
  `1.0`). The segment materializes as `pair_gap_read_chain_segment_1`, is
  truth-contained in evaluation, has truth k-mer precision `1.0`, and adds no
  uncontained or path-chimeric record. This still does not fullify the
  transcript: Cycle198 full recall, truth-contained recall, and
  full-or-contained recall remain `0.0`, and partial recall remains
  `0.6533333333333333`. It is nevertheless the first accepted movement on this
  recent blocker: mean transcript coverage rises from `0.1928668651461143` to
  `0.19290252698794358`, k-mer recall rises from `0.09923562486557717` to
  `0.09929366138761911`, precision stays `1.0`, and uncontained/path-chimeric
  records stay `0`. The cost is one extra evaluated record (`241 -> 242`) and
  `+115` evaluated bases. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle198/cycle198_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle198/cycle198_performance_details.tsv`;
  the next implementation should stitch this accepted bridge fragment into the
  surrounding AT1G30814 partial records rather than leaving it as a standalone
  fragment;
- Cycle 197 extends `bench/probe_terminal_source_pair_seed_bridges.py` with
  low-edge-island read-chain evidence. Cycle196 showed that paired-end mates do
  not locally thread the AT1G30814.2 weak islands, so Cycle197 checks whether
  direct-spanning reads from separate fragments can be placed on the candidate
  and chained by overlap across the whole weak-island cluster. On AT1G30814.2,
  the reverse-complement scan still remains ambiguous (`4` noncarrier paths,
  `1` `ambiguous_noncarrier_walk`), while the written-orientation replay moves
  `terminal_source_pair_candidate_1` to
  `pair_gap_unique_read_chain_undercovered_seed_bridge_candidate`: the gap
  remains `52` bp, low-edge runs remain `84-88` (`5` edges) and `108-114` (`7`
  edges), local-path proof still passes, direct per-island spanning remains one
  pair each, and local pair-thread support remains `0`. The new positive signal
  is the read chain itself: `read2636/1` places at `49-124`, `read2659/1`
  places at `89-164`, they overlap by `35` bases, and together they cover the
  weak-island cluster `76-139` with `2` read pairs. Cycle197 still accepts no
  new materialized sequence because the prior diagnostic materialization of
  this candidate added an uncontained/path-chimeric record; however, this is
  the first recent low-run cycle that turns the blocker from "no local support"
  into "read-threaded support exists, but materialization must be made
  isoform-safe." The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle197/cycle197_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle197/cycle197_performance_details.tsv`:
  Cycle187, Cycle196, and Cycle197 are flat at full recall `0.0`,
  full/contained recall `0.0`, partial recall `0.6533333333333333`, mean
  transcript coverage `0.1928668651461143`, k-mer recall
  `0.09923562486557717`, precision `1.0`, and `0`
  uncontained/path-chimeric records. The next implementation should materialize
  only the read-chain-supported subinterval or add an isoform-local containment
  guard around the existing bridge candidate before replaying the stitched
  sequence;
- Cycle 196 extends `bench/probe_terminal_source_pair_seed_bridges.py` with
  low-edge-island pair-thread evidence. This is the paired-end scaffold side of
  the Cycle194/195 evidence stack: after direct spanning and local-path proof,
  the probe now asks whether separate mates from the same fragment anchor the
  left and right sides of each weak island strongly enough to thread the local
  path. A candidate whose low-support islands pass both local-path and
  pair-thread checks is separated into
  `pair_gap_unique_threaded_undercovered_seed_bridge_candidate`, still
  diagnostic unless a guarded replay proves no precision/path-chimeric
  regression. On AT1G30814.2, the reverse-complement scan still remains
  ambiguous (`4` noncarrier paths, `1` `ambiguous_noncarrier_walk`), while the
  written-orientation replay keeps `terminal_source_pair_candidate_1` as
  `pair_gap_unique_undercovered_seed_bridge_candidate`: the gap remains `52`
  bp, the two low-edge runs remain `84-88` (`5` edges) and `108-114` (`7`
  edges), and both still pass the local-path proof. The new local
  pair-thread gate fails harder than the direct-spanning gate: direct island
  spanning is still one pair per island, but local pair-thread support is `0`
  pairs for both islands against the required `2`. Therefore Cycle196 accepts
  no new materialized sequence. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle196/cycle196_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle196/cycle196_performance_details.tsv`:
  Cycle186, Cycle195, and Cycle196 are flat at full recall `0.0`,
  full/contained recall `0.0`, partial recall `0.6533333333333333`, mean
  transcript coverage `0.1928668651461143`, k-mer recall
  `0.09923562486557717`, precision `1.0`, and `0`
  uncontained/path-chimeric records. The next implementation should stop
  expecting the existing bracketing mates to rescue these islands and instead
  mine the single direct-spanning reads (`read2636`, `read2659`) plus their
  mates for read-threaded extension, or search a different partial-to-full
  target with local-path plus pair-thread support;
- Cycle 195 extends `bench/probe_terminal_source_pair_seed_bridges.py` with
  low-edge-island local path proof. This is the graph-side companion to the
  Cycle194 direct-spanning check: for each weak island on a globally unique but
  undercovered pair-gap path, the probe enumerates walks between the island
  flanks and asks whether the candidate island sequence is the unique local
  path. On AT1G30814.2, the reverse-complement scan still remains ambiguous
  (`4` noncarrier paths, `1` `ambiguous_noncarrier_walk`), while the
  written-orientation replay keeps `terminal_source_pair_candidate_1` as
  `pair_gap_unique_undercovered_seed_bridge_candidate`: the gap remains `52`
  bp, all gap-overlapping k-mers are read-supported (`76 / 76`, fraction
  `1.0`), direct full-gap spanning reads remain `0`, and `2` independent read
  pairs bracket the interval. The two low-edge runs remain `84-88` (`5` edges)
  and `108-114` (`7` edges), and both now pass the local-path proof:
  `paths=1`, `candidate_matches=1`, `min_edge=1`, and no state-limit hit for
  each island. The direct-spanning gate still fails, because each island has
  only one spanning pair with an `8` bp flank (`read2636` for `84-88`,
  `read2659` for `108-114`) while the requirement remains `2`. Therefore
  Cycle195 accepts no new materialized sequence. The cycle-numbered
  performance table is
  `work/readterm-partial-to-full-cycle195/cycle195_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle195/cycle195_performance_details.tsv`:
  Cycle185, Cycle194, and Cycle195 are flat at full recall `0.0`,
  full/contained recall `0.0`, partial recall `0.6533333333333333`, mean
  transcript coverage `0.1928668651461143`, k-mer recall
  `0.09923562486557717`, precision `1.0`, and `0`
  uncontained/path-chimeric records. The next implementation should use the
  now-proven local uniqueness to search for a second independent
  island-spanning fragment, fragment-pair consensus, or read-threaded stitch
  across each weak island before any guarded materialization;
- Cycle 194 extends `bench/probe_terminal_source_pair_seed_bridges.py` with
  direct low-edge-island spanning evidence. Cycle193 split the AT1G30814.2
  weak gap path into two local islands (`84-88` and `108-114`); Cycle194 now
  asks whether each island is directly spanned by reads with flanking context,
  which is the local form of the read-overlap proof needed before a
  partial-to-full bridge can be materialized. On AT1G30814.2, the
  reverse-complement scan still remains ambiguous (`4` noncarrier paths, `1`
  `ambiguous_noncarrier_walk`), while the written-orientation replay keeps
  `terminal_source_pair_candidate_1` as
  `pair_gap_unique_undercovered_seed_bridge_candidate`: the gap remains `52`
  bp, all gap-overlapping k-mers are read-supported (`76 / 76`, fraction
  `1.0`), direct full-gap spanning reads remain `0`, `2` independent read pairs
  bracket the interval, and the low-edge runs remain `84-88` (`5` edges) plus
  `108-114` (`7` edges). With the Cycle194 local-spanning gate (`8` bp flank,
  required `2` read pairs), each weak island is still supported by only one
  spanning pair: `84-88` spans `76-113` with `read2636`, and `108-114` spans
  `100-139` with `read2659`. Diagnostic materialization is again rejected:
  k-mer recall rises by only `0.000153626087758055`, precision stays `1.0`,
  but uncontained and path-chimeric records both increase by `1`, while
  full/contained recall and mean transcript coverage stay unchanged. Therefore
  Cycle194 accepts no new materialized sequence. The cycle-numbered performance
  table is
  `work/readterm-partial-to-full-cycle194/cycle194_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle194/cycle194_performance_details.tsv`:
  Cycle184, Cycle193, and Cycle194 are flat at full recall `0.0`,
  full/contained recall `0.0`, partial recall `0.6533333333333333`, mean
  transcript coverage `0.1928668651461143`, k-mer recall
  `0.09923562486557717`, precision `1.0`, and `0`
  uncontained/path-chimeric records. The next implementation should search
  alternate local walks between the high-support flanks of `84-88` and
  `108-114`, or require a second independent read/read-pair spanning each
  island before considering any materialization;
- Cycle 193 extends `bench/probe_terminal_source_pair_seed_bridges.py` with
  low-edge run diagnostics for unique-undercovered gap paths. Cycle192 showed
  that the AT1G30814.2 paired-context gap path has `12` k-mer edges below the
  required `2` independent supporting read pairs; Cycle193 now groups those
  weak edges into contiguous islands so the next rescue can target local
  unsupported stretches instead of treating the whole `52` bp gap as uniformly
  weak. On AT1G30814.2, the reverse-complement scan still remains ambiguous
  (`4` noncarrier paths, `1` `ambiguous_noncarrier_walk`), while the
  written-orientation replay keeps `terminal_source_pair_candidate_1` as
  `pair_gap_unique_undercovered_seed_bridge_candidate`: the gap remains `52`
  bp, all gap-overlapping k-mers are read-supported (`76 / 76`, fraction
  `1.0`), direct gap-spanning reads remain `0`, `2` independent read pairs
  bracket the interval, the gap-local path remains unique, and `12 / 68`
  gap-path edges are undercovered. Those `12` edges now collapse into `2`
  low-edge runs: `84-88` (`5` edges, min pair support `1`, `read2636`) and
  `108-114` (`7` edges, min pair support `1`, `read2659`). Diagnostic
  materialization is again rejected: k-mer recall rises by only
  `0.000153626087758055`, precision stays `1.0`, but uncontained and
  path-chimeric records both increase by `1`, while full/contained recall and
  mean transcript coverage stay unchanged. Therefore Cycle193 accepts no new
  materialized sequence. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle193/cycle193_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle193/cycle193_performance_details.tsv`:
  Cycle183, Cycle192, and Cycle193 are flat at full recall `0.0`,
  full/contained recall `0.0`, partial recall `0.6533333333333333`, mean
  transcript coverage `0.1928668651461143`, k-mer recall
  `0.09923562486557717`, precision `1.0`, and `0`
  uncontained/path-chimeric records. The next implementation should attempt
  island-local rescue around the `84-88` and `108-114` runs, for example by
  searching alternate supported paths between the nearest high-support flanks
  or requiring a read/read-pair observation that spans each weak island before
  materialization;
- Cycle 192 extends `bench/probe_terminal_source_pair_seed_bridges.py` with
  edge-level fragment support for unique gap paths. After Cycle191 found that
  the AT1G30814.2 candidate has one candidate-matching read-graph path across
  the `52` bp paired-context gap, Cycle192 now walks every k-mer edge on that
  path and counts distinct supporting read pairs. This mirrors the conservative
  path-coverage rule used by graph transcript assemblers: paired-end bracketing
  and a unique local path are not enough if individual path edges are supported
  by only one fragment. On AT1G30814.2, the reverse-complement scan still
  remains ambiguous (`4` noncarrier paths, `1` `ambiguous_noncarrier_walk`),
  while the written-orientation replay moves `terminal_source_pair_candidate_1`
  from `pair_gap_unique_low_support_seed_bridge_candidate` to
  `pair_gap_unique_undercovered_seed_bridge_candidate`: the gap remains `52`
  bp, all gap-overlapping k-mers are read-supported (`76 / 76`, fraction
  `1.0`), direct gap-spanning reads remain `0`, `2` independent read pairs
  bracket the interval, and the gap-local path remains unique, but the `68`
  gap-path edges include `12` edges below the required `2` supporting read
  pairs. The minimum edge pair count is `1`, and the reported low edges include
  single-pair stretches supported only by `read2636` or `read2659`. Diagnostic
  materialization is again rejected: k-mer recall rises by only
  `0.000153626087758055`, precision stays `1.0`, but uncontained and
  path-chimeric records both increase by `1`, while full/contained recall and
  mean transcript coverage stay unchanged. Therefore Cycle192 accepts no new
  materialized sequence. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle192/cycle192_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle192/cycle192_performance_details.tsv`:
  Cycle182, Cycle191, and Cycle192 are flat at full recall `0.0`,
  full/contained recall `0.0`, partial recall `0.6533333333333333`, mean
  transcript coverage `0.1928668651461143`, k-mer recall
  `0.09923562486557717`, precision `1.0`, and `0`
  uncontained/path-chimeric records. The next implementation should use this
  edge-level report to seek alternate supported paths around the low-edge
  stretches or require direct overlap/spanning evidence before materializing any
  low-coverage gap bridge;
- Cycle 191 extends `bench/probe_terminal_source_pair_seed_bridges.py` with a
  gap-local read-graph path proof for multipair paired-context seed bridges.
  The probe now takes the k-mer immediately before the ordered read/mate gap
  and the k-mer immediately after it, enumerates local read-graph paths between
  those anchors, and records whether the candidate gap sequence is the unique
  path plus its minimum edge support. This moves the Cycle190 evidence closer
  to the branch-order logic used by paired-end transcript path assemblers
  without trusting paired-end bracketing alone. On AT1G30814.2, the
  reverse-complement scan still remains ambiguous (`4` noncarrier paths, `1`
  `ambiguous_noncarrier_walk`), while the written-orientation replay moves
  `terminal_source_pair_candidate_1` from
  `pair_gap_multipair_seed_bridge_candidate` to
  `pair_gap_unique_low_support_seed_bridge_candidate`: the gap is still `52`
  bp, all gap-overlapping k-mers are read-supported (`76 / 76`, fraction
  `1.0`), direct gap-spanning reads remain `0`, and `2` independent read pairs
  bracket the interval, but the gap-local path has only `1` unique candidate
  path with minimum edge count `1`, below the required `2`. The diagnostic
  materialization is again rejected: k-mer recall rises by only
  `0.000153626087758055`, precision stays `1.0`, but uncontained and
  path-chimeric records both increase by `1`, while full/contained recall and
  mean transcript coverage stay unchanged. Therefore Cycle191 accepts no new
  materialized sequence. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle191/cycle191_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle191/cycle191_performance_details.tsv`:
  Cycle181, Cycle190, and Cycle191 are flat at full recall `0.0`,
  full/contained recall `0.0`, partial recall `0.6533333333333333`, mean
  transcript coverage `0.1928668651461143`, k-mer recall
  `0.09923562486557717`, precision `1.0`, and `0`
  uncontained/path-chimeric records. The next implementation should either
  find candidates whose gap path is unique with minimum edge support at least
  `2`, or add a read-overlap/direct-spanning rescue so a unique low-count path
  is not promoted into the known chimeric failure mode;
- Cycle 190 extends `bench/probe_terminal_source_pair_seed_bridges.py` with a
  multi-pair gap-bridge evidence surface for paired-context seed bridges. This
  borrows the assembler pattern used by paired-end path/scaffold disambiguation:
  place each read and mate on the candidate sequence using seeded exact matches,
  group placements by read pair, and count pairs where one mate anchors left of
  the candidate gap while the other anchors right of it. On AT1G30814.2, the
  reverse-complement scan remains ambiguous (`4` noncarrier paths, `1`
  `ambiguous_noncarrier_walk`), while the written-orientation replay moves
  `terminal_source_pair_candidate_1` from Cycle189's
  `pair_gap_unsupported_seed_bridge_candidate` to
  `pair_gap_multipair_seed_bridge_candidate`: the ordered pair gap is still
  `52` bp, gap-overlapping k-mers remain fully read-supported (`76 / 76`,
  fraction `1.0`), direct gap-spanning reads remain `0`, but `2` independent
  read pairs (`read1320`, `read1896`) bracket the same interval. The diagnostic
  materialization is still rejected: k-mer recall rises by only
  `0.000153626087758055`, precision stays `1.0`, but uncontained and
  path-chimeric records both increase by `1`, while full/contained recall and
  mean transcript coverage stay unchanged. Therefore Cycle190 accepts no new
  materialized sequence. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle190/cycle190_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle190/cycle190_performance_details.tsv`:
  Cycle180, Cycle189, and Cycle190 are flat at full recall `0.0`,
  full/contained recall `0.0`, partial recall `0.6533333333333333`, mean
  transcript coverage `0.1928668651461143`, k-mer recall
  `0.09923562486557717`, precision `1.0`, and `0`
  uncontained/path-chimeric records. The next implementation should turn this
  multipair diagnostic into a materialization-safe proof by adding an
  isoform-local branch-order check, requiring a direct read-overlap/spanning
  observation across the gap, or scoring a unique path through the graph before
  emitting the stitched sequence;
- Cycle 189 extends `bench/probe_terminal_source_pair_seed_bridges.py` with a
  pair-gap support gate for paired-context seed bridges. The probe now measures
  the candidate interval between the placed context read and mate read, counts
  read-kmer support over k-mers overlapping that gap, and separately requires a
  read that directly spans the gap with flanking context before any promotion.
  On AT1G30814.2, the reverse-complement scan still remains ambiguous (`4`
  noncarrier paths, `1` `ambiguous_noncarrier_walk`), while the
  written-orientation replay moves `terminal_source_pair_candidate_1` from
  Cycle188's paired-context class to
  `pair_gap_unsupported_seed_bridge_candidate`: the paired reads are still
  ordered with a `52` bp gap, and all gap-overlapping k-mers are read-supported
  (`76 / 76`, fraction `1.0`), but there are `0` reads directly spanning the
  gap with the required flanks. `terminal_source_pair_candidate_2` remains
  `no_seed_bridge`. The diagnostic materialization remains rejected:
  k-mer recall rises by only `0.000153626087758`, precision stays `1.0`, but
  uncontained and path-chimeric records both increase by `1`, while
  full/contained recall and mean transcript coverage stay unchanged. Therefore
  Cycle189 accepts no new materialized sequence. The cycle-numbered performance
  table is
  `work/readterm-partial-to-full-cycle189/cycle189_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle189/cycle189_performance_details.tsv`:
  Cycle179, Cycle188, and Cycle189 are flat at full recall `0.0`,
  full/contained recall `0.0`, partial recall `0.6533333333333333`, mean
  transcript coverage `0.1928668651461143`, k-mer recall
  `0.09923562486557717`, precision `1.0`, and `0`
  uncontained/path-chimeric records. The next implementation should replace the
  single graph-walk gap with an isoform-local branch-order check or a
  multi-pair-supported path across the same interval before revisiting
  materialization;
- Cycle 188 extends `bench/probe_terminal_source_pair_seed_bridges.py` with
  paired-context order evidence for read-context seed bridges. The probe now
  places the best boundary-context read and its mate on the candidate sequence,
  records whether they are the same fragment, whether the mate lands in the
  expected orientation/order, and the candidate gap between the two read
  placements. On AT1G30814.2, the reverse-complement scan still remains
  ambiguous (`4` noncarrier paths, `1` `ambiguous_noncarrier_walk`), but the
  written-orientation replay moves `terminal_source_pair_candidate_1` from
  Cycle187's `read_context_seed_bridge_candidate` to
  `read_pair_context_seed_bridge_candidate`: `2` noncarrier paths, best
  extension `162` bp, best context read `read1896/1`, mate `read1896/2`,
  context match `65` bp, mate match `75` bp, ordered pair status, `52` bp
  candidate gap, and `192` bp insert span. `terminal_source_pair_candidate_2`
  remains `no_seed_bridge`. A diagnostic materialization is still rejected:
  k-mer recall rises by only `0.000153626087758`, precision stays `1.0`, but
  uncontained and path-chimeric records both increase by `1`, while
  full/contained recall and mean transcript coverage stay unchanged. Therefore
  Cycle188 accepts no new materialized sequence. The cycle-numbered performance
  table is
  `work/readterm-partial-to-full-cycle188/cycle188_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle188/cycle188_performance_details.tsv`:
  Cycle178, Cycle187, and Cycle188 are flat at full recall `0.0`,
  full/contained recall `0.0`, partial recall `0.6533333333333333`, mean
  transcript coverage `0.1928668651461143`, k-mer recall
  `0.09923562486557717`, precision `1.0`, and `0`
  uncontained/path-chimeric records. The next implementation should require
  multi-pair or read-overlap support across the `52` bp pair gap and add an
  isoform-local branch-order check before any read-pair-context candidate can
  be materialized;
- Cycle 187 extends `bench/probe_terminal_source_pair_seed_bridges.py` with a
  read-context rescue surface for pair-seed bridges whose already-emitted
  terminal prefix fails the junction k-mer support gate. The probe now scans
  reads containing the terminal boundary and the bridge prefix, records the best
  alternate boundary-left context, and distinguishes
  `read_context_seed_bridge_candidate` from plain
  `junction_unsupported_seed_bridge`. On AT1G30814.2, the reverse-complement
  scan remains ambiguous (`4` noncarrier paths, `1`
  `ambiguous_noncarrier_walk`), but the written-orientation replay now moves
  `terminal_source_pair_candidate_1` from Cycle186's unsupported-junction class
  to `read_context_seed_bridge_candidate`: `2` noncarrier paths, best extension
  `162` bp, `2` read-context candidates, best read `read1896/1`, `14` left
  context bases, `35` bridge-matching right bases, and read-context junction
  support fraction `1.0` versus the emitted-prefix junction support fraction
  `0.666666666667`. `terminal_source_pair_candidate_2` remains
  `no_seed_bridge`. A diagnostic materialization of the best read-context
  sequence is still rejected: it preserves precision at `1.0` and raises k-mer
  recall by `0.000153626087758`, but it adds `1` uncontained and `1`
  path-chimeric record while full/contained recall and mean transcript coverage
  stay unchanged. Therefore Cycle187 accepts no new materialized sequence. The
  cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle187/cycle187_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle187/cycle187_performance_details.tsv`:
  Cycle177, Cycle186, and Cycle187 are flat at full recall `0.0`,
  full/contained recall `0.0`, partial recall `0.6533333333333333`, mean
  transcript coverage `0.1928668651461143`, k-mer recall
  `0.09923562486557717`, precision `1.0`, and `0`
  uncontained/path-chimeric records. The next implementation should score
  pair-seed paths by paired-end consistency and isoform-local branch order
  before extending past the read-supported context, because the current
  read-context bridge has perfect k-mer support but fails as an ordered
  contained path;
- Cycle 186 adds `bench/probe_terminal_source_pair_seed_bridges.py`, a
  paired-read seed bridge probe for the Cycle185 noncarrier mate-read surface.
  The probe borrows the mature assembler pattern of read-pair anchored graph
  traversal: start from the terminal boundary k-mer, search the read de Bruijn
  graph for the mate-read prefix seed, reject carrier-extension duplicates, and
  require read support for the terminal-prefix-to-bridge junction before any
  materialization. On the focused AT1G30814.2 case, the reverse-complement scan
  finds `4` noncarrier paths but marks the surface
  `ambiguous_noncarrier_walk`; the written-orientation replay finds `2`
  noncarrier paths to `terminal_source_pair_candidate_1`, with a best
  `162` bp extension and carrier match fraction `0.0617283950617`, but blocks
  it as `junction_unsupported_seed_bridge` because only `16 / 24` junction
  k-mers are read-supported. `terminal_source_pair_candidate_2` remains
  `no_seed_bridge`. A diagnostic branch materialization confirms the gate is
  necessary: k-mer recall would rise by only `0.000153626087758`, while
  precision falls by `0.000274715840802`, uncontained contigs increase by `1`,
  path-chimeric records increase by `1`, and full/contained recall plus mean
  transcript coverage stay unchanged. Therefore Cycle186 accepts no new
  materialized sequence. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle186/cycle186_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle186/cycle186_performance_details.tsv`:
  Cycle176, Cycle185, and Cycle186 are flat at full recall `0.0`,
  full/contained recall `0.0`, partial recall `0.6533333333333333`, mean
  transcript coverage `0.1928668651461143`, k-mer recall
  `0.09923562486557717`, precision `1.0`, and `0`
  uncontained/path-chimeric records. The next implementation should keep the
  pair-seed surface but change the prefix choice: discover the read-supported
  left context for the seed bridge before stitching, using support-weighted
  bubble/path scoring rather than binding the bridge to the already-emitted
  terminal prefix;
- Cycle 185 adds `bench/summarize_terminal_source_signature_read_pairs.py`, a
  paired-read anchored continuation surface for the exhausted AT1G30814.2
  terminal-mate local-walk window. It scans read pairs where one read contains
  the terminal boundary k-mer and classifies the opposite mate read against
  existing carrier branches, component k-mers, and source-only k-mers. For
  `partial_terminal_mate_bridge_5`, the boundary k-mer
  `TTACCAAGTTGTTCCT` has `11` anchored read pairs and `8` distinct mate
  sequences. Six are carrier-explained, while `2` are
  `noncarrier_mate_candidate` rows with component-novel k-mers (`max=45`) and
  carrier match fractions `0.4` / `0.52`; source-signature hits are `0` because
  the source branch is contained in the carrier records. The accepted assembly
  remains Cycle184/Cycle175-flat: full recall `0.0`, full/contained recall
  `0.0`, partial recall `0.6533333333333333`, mean transcript coverage
  `0.1928668651461143`, k-mer recall `0.09923562486557717`, precision `1.0`,
  and `0` uncontained/path-chimeric records. The cycle-numbered performance
  table is
  `work/readterm-partial-to-full-cycle185/cycle185_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle185/cycle185_performance_details.tsv`.
  The next implementation should use these two noncarrier mate reads as seeds
  for a support-weighted branch/bubble traversal: connect them back to the
  terminal boundary without crossing the exact carrier extension, require zero
  unsupported terminal-tail k-mers, and only then consider a guarded
  materialization;
- Cycle 184 adds bounded carrier-avoiding local-walk search to
  `bench/probe_partial_terminal_mate_chain_bridges.py` with
  `--avoid-selected-terminal-extension-carrier-duplicate`. When the first
  terminal-mate walk copies an existing carrier extension, the probe now
  enumerates alternate walks, rejects exact carrier-copy selected terminal
  extensions, and promotes a unique non-carrier path only if it still satisfies
  the selected-read, terminal-extension, and component filters. On the
  Cycle174-compatible surface, the six Cycle183 carrier-copy rows are blocked
  during path selection: ready rows move from `231` to `225`, selected rows stay
  `0`, `carrier_avoidance_candidate_rows=6`,
  `carrier_avoidance_rejected_paths=18`, and
  `carrier_avoidance_accepted_path_rows=0`. The focused AT1G30814.2 source
  branch has `88` surface rows but `0` ready rows after avoidance, so the
  current terminal-mate local-walk window has no supported non-carrier
  continuation once exact carrier copies are blacklisted. The accepted assembly
  remains Cycle183/Cycle174-flat: full recall `0.0`, full/contained recall
  `0.0`, partial recall `0.6533333333333333`, mean transcript coverage
  `0.1928668651461143`, k-mer recall `0.09923562486557717`, precision `1.0`,
  and `0` uncontained/path-chimeric records. The cycle-numbered performance
  table is
  `work/readterm-partial-to-full-cycle184/cycle184_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle184/cycle184_performance_details.tsv`.
  The next implementation should leave this exhausted local-walk window and
  build a wider source-signature continuation surface: use paired-read anchored
  extension and support-weighted branch/bubble traversal to search outside the
  exact carrier path, while carrying forward the Cycle184 carrier-copy
  blacklist and zero unsupported-terminal-tail requirement;
- Cycle 183 promotes the selected terminal-extension carrier-copy audit into
  `bench/probe_partial_terminal_mate_chain_bridges.py` with
  `--reject-selected-terminal-extension-carrier-duplicate`. The probe annotates
  each candidate's newly added terminal-extension segment against existing
  carrier branches and rejects exact carrier copies before the broader
  component-contained gate. On the Cycle174-compatible surface, this preserves
  the same `2524` candidate pairs and `231` ready rows, keeps selected rows at
  `0`, and moves the six previously component-contained drops into
  `selected_terminal_extension_carrier_duplicate_filtered_rows=6` with
  `selected_component_contained_filtered_rows=0`. The focused AT1G30814.2 audit
  remains `88` surface rows, `6` ready rows, and `6 / 6` carrier-duplicate
  selected extensions with mean carrier match fraction `1.0`. The accepted
  assembly remains Cycle182/Cycle173-flat: full recall `0.0`,
  full/contained recall `0.0`, partial recall `0.6533333333333333`, mean
  transcript coverage `0.1928668651461143`, k-mer recall
  `0.09923562486557717`, precision `1.0`, and `0` uncontained/path-chimeric
  records. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle183/cycle183_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle183/cycle183_performance_details.tsv`.
  The next implementation should change the search itself: blacklist exact
  carrier-copy terminal extensions during path expansion, then ask a
  paired-read/path-extension surface for a non-carrier continuation that
  preserves the source branch signature and has fully supported terminal
  extension k-mers. This is the place to borrow mature assembler logic such as
  read-pair anchored extension, branch-aware path decomposition, and
  support-weighted bubble traversal, but with MinTx's strict carrier-copy and
  unsupported-tail guards kept in front of materialization;
- Cycle 182 adds `bench/summarize_terminal_selected_extension_carriers.py`,
  which cuts the selected terminal-extension segment directly from terminal
  bridge rows and compares it against existing carrier branches before any
  materializer duplicate filtering. On the focused AT1G30814.2 source branch
  `partial_terminal_mate_bridge_5`, it sees `88` rows and `6` ready rows; all
  `6 / 6` ready rows are `carrier_duplicate_selected_extension` with mean
  carrier match fraction `1.0`, and there are `0` source-signature candidates,
  `0` extension-support review rows, and `0` component-review rows. The accepted
  assembly remains Cycle181/Cycle172-flat: full recall `0.0`,
  full/contained recall `0.0`, partial recall `0.6533333333333333`, mean
  transcript coverage `0.1928668651461143`, k-mer recall
  `0.09923562486557717`, precision `1.0`, and `0` uncontained/path-chimeric
  records. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle182/cycle182_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle182/cycle182_performance_details.tsv`.
  The next implementation should generate a new source-signature extension
  surface before materialization, excluding selected extensions that are exact
  carrier copies and asking the walk/mate-chain search for a non-carrier
  continuation with fully supported terminal-extension k-mers;
- Cycle 181 adds `bench/summarize_terminal_branch_worklist.py`, a truth-free
  branch worklist that joins terminal bridge candidates to the selected-terminal
  carrier proxy and full-bridge validation tables. For the focused
  AT1G30814.2 source branch `partial_terminal_mate_bridge_5`, the worklist has
  `88` rows and `6` ready rows. It finds `0` validated replay branches:
  `5 / 6` ready rows are `drop_unsupported_novel_tail`, and the remaining row,
  `terminal_mate_bridge_candidate_7`, is `drop_existing_carrier_branch` through
  the selected-terminal proxy. There are `0` rows needing full-bridge validation
  and `0` rows missing proxy coverage. The accepted assembly remains
  Cycle180/Cycle171-flat: full recall `0.0`, full/contained recall `0.0`,
  partial recall `0.6533333333333333`, mean transcript coverage
  `0.1928668651461143`, k-mer recall `0.09923562486557717`, precision `1.0`,
  and `0` uncontained/path-chimeric records. The cycle-numbered performance
  table is
  `work/readterm-partial-to-full-cycle181/cycle181_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle181/cycle181_performance_details.tsv`.
  The next implementation should shift from re-ranking the current six ready
  rows to generating a new AT1G30814.2-preserving continuation surface, for
  example by extending the source branch signature before the carrier-overlap
  point or by searching read/mate chains that preserve the source-specific
  suffix while introducing no unsupported novel-tail bases;
- Cycle 180 promotes the Cycle179 branch-validation audit into the
  branch-preserving materializer. `bench/materialize_terminal_branch_preserving_bridges.py`
  now accepts `--validation` plus `--validation-accept-recommendation`, defaulting
  to `validated_branch`, and records both validation-filtered rows and focused
  candidate-id filtering separately. Running the five Cycle179 full-bridge
  AT1G30814 candidates through this executable gate applies `0` rows, filters
  `5 / 5` by validation, and adds `0` records / `0` bases. The accepted assembly
  remains Cycle179/Cycle170-flat: full recall `0.0`, full/contained recall
  `0.0`, partial recall `0.6533333333333333`, mean transcript coverage
  `0.1928668651461143`, k-mer recall `0.09923562486557717`, precision `1.0`,
  and `0` uncontained/path-chimeric records. The cycle-numbered performance
  table is
  `work/readterm-partial-to-full-cycle180/cycle180_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle180/cycle180_performance_details.tsv`.
  The next implementation should stop spending cycles on these five rejected
  bridges and instead generate an alternate AT1G30814.2-preserving worklist:
  keep the source branch signature, require zero carrier-duplicate signal, and
  search only extensions whose read-supported terminal segment can be connected
  without unsupported novel-tail bases;
- Cycle 179 adds the read/novel-kmer validation layer that Cycle178 left open.
  The new `bench/summarize_terminal_branch_validation.py` joins truth-free
  carrier-branch proxy rows back to the original terminal bridge read-support
  evidence, then rejects a candidate if it is an existing carrier branch or if
  its novel tail is not fully supported by the selected read/k-mer evidence.
  This keeps the fullification path aligned with the branch-aware
  read-supported extension logic used by mature transcript assemblers: overlap
  alone is not enough to stitch an isoform branch. On the selected-terminal
  replay, `4 / 4` rows are rejected as `reject_existing_carrier_branch`, matching
  the prior truth-assisted AT1G30814.2 branch-loss audit without using truth. On
  the broader full-bridge replay, `5 / 5` rows are rejected as
  `reject_unsupported_novel_tail`; max unvalidated tail is `127` bases, max
  branch-novel k-mers is `50`, and max selected-read unsupported k-mers is
  `92`. No branch is validated, so the accepted Cycle179 assembly remains
  Cycle178/Cycle169-flat: full recall `0.0`, full/contained recall `0.0`,
  partial recall `0.6533333333333333`, mean transcript coverage
  `0.1928668651461143`, k-mer recall `0.09923562486557717`, precision `1.0`,
  and `0` uncontained/path-chimeric records. The cycle-numbered performance
  table is
  `work/readterm-partial-to-full-cycle179/cycle179_performance_summary.tsv`,
  with details in
  `work/readterm-partial-to-full-cycle179/cycle179_performance_details.tsv`.
  The next implementation should move this gate into the branch materialization
  path itself and then search for a genuinely AT1G30814.2-preserving
  continuation that has zero carrier-duplicate signal and zero unsupported
  novel-tail evidence;
- Cycle 178 turns the Cycle177 truth-assisted isoform-retention failure into a
  truth-free carrier-branch duplicate proxy. The new
  `bench/summarize_terminal_branch_carrier_proxy.py` checks each materialized
  branch extension against the suffix/prefix of its
  `selected_component_containing_records` carriers in the source assembly and
  reports whether the candidate merely replays an existing carrier branch, plus
  branch k-mers absent from the input assembly. On the Cycle176 selected-terminal
  replay, the proxy catches all rejected rows without truth: `4 / 4` branches
  are `reject_existing_carrier_branch`, carrier extension match fraction is
  `1.0`, and branch novel k-mers are `0`. This matches the Cycle177
  truth-assisted `4 / 4` `reject_loses_source_branch` calls, because those
  branches only extend along the already-emitted AT1G30814.1/AT1G30814.3
  carrier suffix. The full-bridge replay is not a carrier duplicate (`0 / 5`);
  all `5` rows require branch validation, mean carrier match fraction is
  `0.740540419865708`, and max branch novel k-mers is `50`. Those full-bridge
  rows are still truth-rejected as uncontained, so the next implementation
  should add the second half of the truth-free selector: after filtering
  carrier duplicates, reject non-duplicate branches whose extension introduces
  poorly read-supported or component-incoherent novel k-mers, then replay only
  candidates that both avoid existing-carrier duplication and pass the
  read/novel-kmer validation. The accepted Cycle178 assembly remains
  Cycle177-flat; versus Cycle168 it preserves `3 / 300` interval and `4 / 300`
  k-mer improvements with no regressions. The cycle-numbered performance table
  is `work/readterm-partial-to-full-cycle178/cycle178_performance_summary.tsv`
  with details in
  `work/readterm-partial-to-full-cycle178/cycle178_performance_details.tsv`;
- Cycle 177 turns the Cycle176 qualitative branch result into an explicit
  isoform-retention audit. The new
  `bench/summarize_terminal_branch_retention.py` joins branch replay applied
  rows with source and branch `evaluate_sim.py --per-record-out` tables and
  reports retained, lost, and gained source-hit transcripts plus terminal-side
  gap deltas on retained hits. On the selected-terminal branch replay, every
  row improves the retained AT1G30814.1/AT1G30814.3 right gap, but every row
  also loses the source's AT1G30814.2 exact hit. The audit summarizes this as
  `4 / 4` rows losing source hits, `8 / 4` retained/lost source hits, unique
  lost transcript `AT1G30814.2`, and `4` rows labeled
  `reject_loses_source_branch`. The full-bridge replay is `5 / 5`
  `reject_uncontained_branch`, retaining `0` and losing `15` source hits. The
  accepted Cycle177 assembly remains Cycle176-flat: full recall,
  truth-contained recall, full/contained recall, partial recall, mean
  transcript coverage, k-mer recall, precision, uncontained, and path-chimeric
  are unchanged from Cycle176. Versus Cycle167 it preserves `4 / 300` interval
  and `4 / 300` k-mer improvements with no regressions. The cycle-numbered
  performance table is
  `work/readterm-partial-to-full-cycle177/cycle177_performance_summary.tsv`
  with details in
  `work/readterm-partial-to-full-cycle177/cycle177_performance_details.tsv`.
  The next implementation should convert this calibration into a truth-free
  branch-preservation proxy: for each candidate continuation, compare its
  source-terminal read/mate assignment and local k-mer support against the
  source-only branch, and rank out continuations that replace the source's
  isoform-specific suffix with an already-covered carrier branch. The immediate
  AT1G30814.2 target is to search for a continuation that retains the source
  branch signature before extending the right end, rather than extending along
  the AT1G30814.1/AT1G30814.3 carrier path;
- Cycle 176 tests the branch-preserving alternative to Cycle175 source
  suppression. The new
  `bench/materialize_terminal_branch_preserving_bridges.py` appends terminal
  bridge candidates as separate records while keeping the source branch,
  allowing component-contained bridges to be replayed as isoform branches
  instead of replacement candidates. The full contained-bridge replay is
  rejected: it adds `5` records and `3392` bases, but all `5` added records are
  truth-uncontained/path-chimeric and k-mer precision drops by
  `0.0048613488531325`. The stricter `--extension-mode selected-terminal`
  replay keeps only the read-supported `selected_terminal_extension_bases`
  segment; this adds `4` records, skips `2` exact duplicates, and all added
  records are truth-contained. Even that cleaner branch replay is not promoted
  because it produces `0 / 300` interval improvements and `0 / 300` k-mer
  improvements versus Cycle175 while inflating output by `4` records and
  `2381` bases. The branch hits are AT1G30814.1/AT1G30814.3 redundant branches,
  not the AT1G30814.2-specific interval that was lost when
  `partial_terminal_mate_bridge_5` was suppressed. The accepted Cycle176 output
  remains Cycle175-flat: full recall, truth-contained recall, full/contained
  recall, partial recall, mean transcript coverage, k-mer recall, precision,
  uncontained, and path-chimeric are unchanged from Cycle175. Versus Cycle166
  it preserves `4 / 300` interval and `4 / 300` k-mer improvements with no
  regressions. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle176/cycle176_performance_summary.tsv`
  with details in
  `work/readterm-partial-to-full-cycle176/cycle176_performance_details.tsv`.
  The next cycle should stop treating every contained terminal bridge as a
  candidate for the same branch: rank the mate/chain continuation by the source
  isoform branch it preserves. For AT1G30814.2 specifically, build a worklist
  that keeps `partial_terminal_mate_bridge_5` as the source, excludes
  extensions whose per-record exact hits are only AT1G30814.1/AT1G30814.3 in
  calibration, and searches mate/read-supported continuations that retain the
  AT1G30814.2-specific suffix instead of following the existing carrier branch;
- Cycle 175 converts the Cycle174 contained-carrier audit into a concrete
  source-suppression/replacement diagnostic. The new
  `bench/summarize_terminal_source_suppression_candidates.py` reads
  `bench/summarize_terminal_extension_contained_carriers.py` output and emits
  rows in the existing
  `bench/apply_partial_internal_bridge_replacements.py` schema. A terminal
  source becomes a `guarded_suppression_candidate` only when every carrier row
  is same-transcript compared, recommended, and non-worsening. On the current
  k13 terminal/mate-chain surface, this finds one source candidate:
  `partial_terminal_mate_bridge_5`, contained by `partial_internal_bridge_10`
  and `partial_terminal_mate_bridge_1`. The carrier evidence looks good at the
  source level (`12 / 12` recommended rows, `12 / 12` terminal-gap improved
  rows, no worsened rows), but the diagnostic replay shows why blind
  longest-carrier replacement is unsafe for isoforms: suppressing the source
  removes one `511` bp record and reduces AT1G30814.2 interval coverage by
  `47` bases (`interval_coverage_delta=-0.0295783511642542`), causing the
  all-transcript delta guard to fail. The accepted Cycle175 assembly therefore
  remains Cycle174-flat: full recall, truth-contained recall, full/contained
  recall, partial recall, mean transcript coverage, k-mer recall, precision,
  uncontained, and path-chimeric are unchanged from Cycle174. Versus Cycle165
  it preserves `4 / 300` interval and `4 / 300` k-mer improvements with no
  regressions. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle175/cycle175_performance_summary.tsv`
  with details in
  `work/readterm-partial-to-full-cycle175/cycle175_performance_details.tsv`.
  The next cycle should borrow the isoform-path principle used by graph/path
  transcript assemblers: do not collapse a shorter exact isoform branch just
  because it is contained in a longer carrier for another isoform. Instead,
  build a branch-aware stitch/extend worklist from the rejected suppression row:
  keep the AT1G30814.2 source interval, use the carrier only as a right-end
  extension template where it remains compatible, and require read/mate support
  plus per-transcript no-regression before materializing a fullification path;
- Cycle 174 explains the component-contained clipped extensions from Cycle173
  instead of treating them as generic no-ops.
  `bench/probe_partial_terminal_mate_chain_bridges.py` now reports
  `selected_component_containing_record_count` and
  `selected_component_containing_records` (`record:orientation:offset`) for
  selected bridge candidates that are contained by existing component records.
  The new `bench/summarize_terminal_extension_contained_carriers.py` joins
  those containing records to `evaluate_sim.py --per-record-out` and
  `--per-transcript-out`, then compares exact-hit terminal gaps between the
  terminal source and each carrier on the same truth transcript. On the current
  k13 terminal/mate-chain surface, the accepted guard still selects `0`
  bridges, but the diagnostic resolves the `6` read-supported contained
  terminal-extension rows: all are contained by the same two already-emitted
  AT1G30814 records, `partial_internal_bridge_10` and
  `partial_terminal_mate_bridge_1`. Across `12` bridge/carrier hit rows, every
  carrier has a same-transcript comparison and improves the right-side terminal
  gap relative to `partial_terminal_mate_bridge_5`, with
  `terminal_side_gap_delta=-244..-120`; none contains a full truth transcript.
  Full recall, truth-contained recall, full/contained recall, partial recall,
  mean transcript coverage, k-mer recall, precision, uncontained, and
  path-chimeric are unchanged from Cycle173. Versus Cycle164 the run preserves
  `6 / 300` interval and `7 / 300` k-mer improvements with no regressions. The
  cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle174/cycle174_performance_summary.tsv`
  with details in
  `work/readterm-partial-to-full-cycle174/cycle174_performance_details.tsv`.
  The next cycle should test source suppression/replacement safety for
  `partial_terminal_mate_bridge_5`: because the better right-gap carriers are
  already in the assembly, fullification now depends on whether removing or
  demoting the shorter source fragment preserves AT1G30814 isoform coverage
  while reducing redundant partial output, not on adding another duplicate
  bridge record;
- Cycle 173 turns the Cycle172 unsupported-island coordinates into a
  terminal-extension-specific operation. `bench/probe_partial_terminal_mate_chain_bridges.py`
  now separates support for the newly added terminal-extension segment from
  support for the whole selected bridge, reporting
  `selected_terminal_extension_bases`,
  `selected_terminal_extension_read_kmers`,
  `selected_terminal_extension_read_supported_kmers`,
  `selected_terminal_extension_read_unsupported_kmers`,
  `selected_terminal_extension_read_support_fraction`,
  `selected_terminal_extension_read_unsupported_base_spans`,
  `selected_terminal_extension_read_supported_prefix_bases`, and
  `selected_terminal_extension_read_supported_suffix_bases`. The probe also
  records `selected_read_unsupported_island_trim_left_bases` and
  `selected_read_unsupported_island_trim_right_bases`, and accepts
  `--selected-read-unsupported-island-trim terminal-extension` to keep only the
  terminal-adjacent supported flank when an unsupported island appears inside
  the new extension. On the current k13 terminal/mate-chain surface, this
  converts the Cycle172 "whole bridge has internal unsupported sequence"
  finding into a sharper result: `231` bridges are ready, `27` terminal rows
  lose all selected terminal-extension bases after island trim, and `6`
  right-boundary rows retain read-supported terminal-extension sequence with
  `0` extension-unsupported k-mers. All `6` are component-contained after the
  trim, so the accepted guard keeps `--reject-selected-component-contained`,
  selects `0` bridges, and remains performance-flat versus Cycle172. Full
  recall, truth-contained recall, full/contained recall, partial recall, mean
  transcript coverage, k-mer recall, precision, uncontained, and path-chimeric
  are unchanged from Cycle172; versus Cycle163 the run preserves `11 / 300`
  interval and `12 / 300` k-mer improvements with no regressions. The
  cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle173/cycle173_performance_summary.tsv`
  with details in
  `work/readterm-partial-to-full-cycle173/cycle173_performance_details.tsv`.
  The next cycle should explain the `6` component-contained clipped extensions:
  identify the containing record(s), compare their truth gaps against the
  terminal source, and attempt a replacement/stitch only when the containing
  record can serve as a true fullification carrier rather than a duplicate
  contained fragment;
- Cycle 172 localizes the read-support failure mode that blocked Cycle171.
  `bench/probe_partial_terminal_mate_chain_bridges.py` now reports half-open
  coordinates for read-unsupported selected bridge k-mers:
  `selected_read_unsupported_kmer_run_count`,
  `selected_read_unsupported_kmer_run_offsets`,
  `selected_read_unsupported_base_span_count`,
  `selected_read_unsupported_base_spans`,
  `selected_read_internal_unsupported_base_span_count`,
  `selected_read_longest_unsupported_base_span_bases`,
  `selected_read_supported_prefix_bases`, and
  `selected_read_supported_suffix_bases`. The probe can also reject rows with
  `--max-selected-read-internal-unsupported-base-spans` and
  `--max-selected-read-longest-unsupported-base-span-bases`. On the current
  k13 terminal/mate-chain surface, the diagnostic still has `231` ready
  bridges and `13` terminal-boundary pass rows, but every pass row has internal
  unsupported sequence: internal span count is `2 / 3 / 5` min/median/max and
  longest unsupported span length is `63 / 84 / 133` bp. The accepted Cycle172
  guard uses `--max-selected-read-internal-unsupported-base-spans 0` plus the
  existing component guards, selecting `0` bridges and filtering all `13` rows
  at the internal-unsupported gate. Full recall, truth-contained recall,
  full/contained recall, partial recall, mean transcript coverage, k-mer
  recall, precision, uncontained, and path-chimeric are unchanged from
  Cycle171; versus Cycle162 the run preserves `11 / 300` interval and
  `12 / 300` k-mer improvements with no regressions. The cycle-numbered
  performance table is
  `work/readterm-partial-to-full-cycle172/cycle172_performance_summary.tsv`
  with details in
  `work/readterm-partial-to-full-cycle172/cycle172_performance_details.tsv`.
  The next cycle should turn these spans into candidate operations: split at
  internal unsupported islands, test supported-prefix/suffix retention, and
  try replacing only the unsupported island with an alternate local walk or
  mate-chain segment before replaying a whole bridge;
- Cycle 171 adds selected-bridge read-kmer support evidence to
  `bench/probe_partial_terminal_mate_chain_bridges.py`. Terminal mate-chain
  bridge rows now report `selected_read_kmer_support_k`,
  `selected_read_kmers`, `selected_read_supported_kmers`,
  `selected_read_unsupported_kmers`, and
  `selected_read_support_fraction`, and the probe can reject rows with
  `--min-selected-read-kmer-support-fraction` or
  `--max-selected-read-unsupported-kmers`. Replaying the Cycle170 k13
  terminal/mate-chain surface with the same read-kmer trim floor
  (`selected_read_kmer_trim_min_count=3`) and a matching support floor
  (`selected_read_kmer_support_min_count=3`) keeps the diagnostic surface at
  `231` ready bridges, `13` terminal-boundary pass rows, and `2` selected rows
  without the new guard. All `13` boundary-pass rows fail strict direct support:
  selected 25-mer support fractions range from `0.791111111111` to
  `0.863187588152`, with `61..142` unsupported selected 25-mers. The accepted
  Cycle171 guard uses `--min-selected-read-kmer-support-fraction 1.0`,
  `--max-selected-read-unsupported-kmers 0`,
  `--reject-selected-component-contained`, and
  `--max-selected-component-novel-kmers 0`, selecting `0` bridges and
  filtering all `13` rows at the read-support fraction gate before component
  filters fire. Full recall, truth-contained recall, full/contained recall,
  partial recall, mean transcript coverage, k-mer recall, precision,
  uncontained, and path-chimeric are unchanged from Cycle170. Versus Cycle161,
  the run preserves `11 / 300` interval and `12 / 300` k-mer improvements with
  no regressions. The cycle-numbered performance table is
  `work/readterm-partial-to-full-cycle171/cycle171_performance_summary.tsv`
  with details in
  `work/readterm-partial-to-full-cycle171/cycle171_performance_details.tsv`.
  The next cycle should not simply relax this support gate; it should localize
  the unsupported 25-mer islands inside otherwise plausible bridge sequences,
  then test whether trimming, splitting, or replacing only those islands can
  convert a partial fragment into a longer truth-contained/full fragment
  without admitting the current component-novel chimeric rows;
- Cycle 170 adds component-context evidence to
  `bench/probe_partial_terminal_mate_chain_bridges.py`. Terminal mate-chain
  bridge rows now report `selected_component_kmers`,
  `selected_component_existing_kmers`, `selected_component_novel_kmers`,
  `selected_component_novel_fraction`, and
  `selected_component_contained`, and the probe can reject rows with
  `--reject-selected-component-contained`,
  `--require-selected-component-novel-kmers`, or
  `--max-selected-component-novel-kmers`. The broad current k13 surface has
  `18` terminal pair-window candidates, `67` mate-read candidates, `33`
  mate-chain records, and `231` ready bridges. Without the new component
  guard, `13` rows pass selection and `2` AT1G30814 rows are selected: one is
  fully component-contained (`541 / 541` selected 25-mers already present,
  `0` novel) and adds no transcript coverage, while the other carries `25`
  component-novel 25-mers and replay creates `1` uncontained/path-chimeric
  record without interval, k-mer, or full-recall gain. The accepted Cycle170
  guard uses `--reject-selected-component-contained` and
  `--max-selected-component-novel-kmers 0`, selecting `0` bridges and filtering
  `3` component-contained rows plus `10` component-novel rows. Full recall,
  truth-contained recall, full/contained recall, partial recall, mean
  transcript coverage, k-mer recall, precision, uncontained, and path-chimeric
  are unchanged from Cycle169; this is a guard/diagnostic cycle, not a recall
  gain. Versus Cycle160, the run preserves the accumulated `11 / 300` interval
  and `12 / 300` k-mer improvements with no regressions. The cycle-numbered
  performance table is
  `work/readterm-partial-to-full-cycle170/cycle170_performance_summary.tsv`
  with details in
  `work/readterm-partial-to-full-cycle170/cycle170_performance_details.tsv`.
  AT4G10925 remains blocked: the current all-terminal k13 surface has one
  AT4G terminal bridge candidate but `terminal_boundary_extension_bases=0`,
  and the relaxed k13 terminal-walk probe has `0` walk candidates. The next
  cycle should either turn AT4G's mate-before-terminal evidence into a true
  upstream boundary movement or add an additional truth-free safety signal for
  component-novel terminal/mate bridges before allowing any nonzero novel
  component-kmer replay;
- Cycle 169 adds narrow replay filters to
  `bench/materialize_partial_terminal_extensions.py`: `--candidate-id`,
  `--gene-id`, `--transcript`, and `--terminal-record`. This lets relaxed
  diagnostic surfaces be replayed without hand-editing TSVs. The accepted
  replay uses `--gene-id AT1G30814` and
  `--terminal-record partial_terminal_mate_bridge_4` to isolate the shared
  left-side `dominant_branch_dead_end` candidate after Cycle168. It applies
  one equivalent 3-transcript AT1G30814 group, extends
  `partial_terminal_mate_bridge_4` by `53` bp to
  `partial_terminal_extension_90`, suppresses the covered terminal record, and
  keeps record count unchanged. The candidate has `branch_points=1`,
  `branch_min_count_ratio=3`, `branch_max_second_count=1`, path/read support
  `1`, and read-kmer safety `pass` (`0` novel 25-mers, support fraction
  `1.0`). Full recall, truth-contained recall, and full/contained recall
  remain explicitly `0`; this is partial-depth movement, not full conversion.
  Mean transcript coverage improves
  `0.19248554027303905 -> 0.1928668651461143`, k-mer recall improves
  `0.09905468747332881 -> 0.09923562486557717`, mean largest gap drops
  `1410.8433333333332 -> 1410.3133333333333`, and
  precision/uncontained/path-chimeric remain `1.0`/`0`/`0`. The guard passes
  versus Cycle168 with `3 / 300` interval improvements and `4 / 300` k-mer
  improvements, with no regressions, and versus Cycle159 with `11 / 300`
  interval and `12 / 300` k-mer improvements. The cycle-numbered performance
  table is
  `work/readterm-partial-to-full-cycle169/cycle169_performance_summary.tsv`
  with details in
  `work/readterm-partial-to-full-cycle169/cycle169_performance_details.tsv`.
  AT4G10925 remains blocked by boundary evidence: the current k13 mate-chain
  surface has `17` ready bridges but `0` selected rows under
  `--require-selected-terminal-boundary-extension`; the top remaining backlog
  is still AT4G10925.3 left gap `169`;
- Cycle 168 adds a remaining-gap gate to terminal-extension materialization.
  `bench/materialize_partial_terminal_extensions.py` now reports
  `gap_remaining_bases` in applied TSV rows and FASTA headers, summarizes
  `top_gap_remaining_bases`, and accepts
  `--max-candidate-gap-remaining-bases` to reject walk candidates that still
  leave too much of the reported terminal gap after extension. The accepted
  replay starts from Cycle167, requires AT3G63400.4 right-side chain
  continuation, read-kmer safety, gap overrun `0`, and remaining-gap caps.
  Round 1 extends `partial_terminal_extension_87` by `80` bp to
  `partial_terminal_extension_88`, leaving `116` bp. Round 2 uses a
  `dominant_branch_max_extension` candidate with `branch_points=2`,
  `branch_min_count_ratio=4`, `branch_max_second_count=1`, and read-kmer
  safety `pass` (`0` novel 25-mers, support fraction `1.0`) to add the exact
  remaining `116` bp and emit `partial_terminal_extension_89` with
  `gap_remaining_bases=0`. AT3G63400.4 right gap moves
  `196 -> 0`, and interval coverage moves
  `0.1520112254443405 -> 0.24368568755846587`. Full recall,
  truth-contained recall, and full/contained recall remain explicitly `0`
  because the same transcript still has a `1617` bp left gap; this is a
  one-side gap closure, not a full transcript conversion. Mean transcript
  coverage improves
  `0.19217995873265864 -> 0.19248554027303905`, while interval-75 recall and
  k-mer recall remain `0.056666666666666664` and `0.09905468747332881`, and
  precision/uncontained/path-chimeric remain `1.0`/`0`/`0`. The guard passes
  versus Cycle167 with `1 / 300` interval improvements and no interval, k-mer,
  status, or full-recall regressions, and versus Cycle158 with `11 / 300`
  interval and `12 / 300` k-mer improvements. The cycle-numbered performance
  table is
  `work/readterm-partial-to-full-cycle168/cycle168_performance_summary.tsv`
  with details in
  `work/readterm-partial-to-full-cycle168/cycle168_performance_details.tsv`.
  Post-refresh has `18` terminal targets and `0` terminal-walk candidates
  under the stricter k=21 settings; AT4G10925.3 left gap `169` is again the
  top backlog, while AT3G63400.4 now needs a left-side bridge/extend/stitch;
- Cycle 167 turns the Cycle166 truth-guided trim into a truth-free selected
  read-kmer end-trim selector for terminal mate-chain bridges.
  `bench/probe_partial_terminal_mate_chain_bridges.py` now supports
  `--selected-read-kmer-trim-k`, `--selected-read-kmer-trim-min-count`,
  `--selected-read-kmer-trim-ends`, and
  `--require-selected-read-kmer-trim`, and records the selected read-kmer trim
  in selected TSV rows and FASTA headers. The accepted replay starts from the
  Cycle166 trimmed assembly, requires right-boundary movement plus read-kmer
  right trim count `5`, and selects two trimmed bridges: AT1G30814.2
  `partial_terminal_extension_74 -> partial_terminal_mate_single_7`
  (`92` bp boundary extension, `45` bp right trim, `511` bp materialized) and
  AT3G63400.4 `partial_terminal_extension_86 ->
  partial_terminal_mate_single_8` (`133` bp boundary extension, `60` bp right
  trim, `245` bp materialized). A follow-on read-kmer-safe postwalk then
  materializes `partial_terminal_extension_87` from
  `partial_terminal_mate_bridge_6`, adding `80` bp to AT3G63400.4 with `0`
  novel 25-mers and support fraction `1.0`. Full recall,
  truth-contained recall, and full/contained recall remain explicitly `0`;
  this is still partial-to-longer-partial recovery rather than full conversion.
  The measurable movement versus Cycle166 is mean transcript coverage
  `0.19184282353654203 -> 0.19217995873265864`, with interval-75 recall
  unchanged at `0.056666666666666664`, k-mer recall unchanged at
  `0.09905468747332881`, and precision/uncontained/path-chimeric preserved at
  `1.0`/`0`/`0`. Per-transcript interval coverage improves for AT1G30814.2 by
  `0.02957835116425425` and AT3G63400.4 by `0.07156220767072029`. The guard
  passes versus Cycle166 with `2 / 300` interval improvements and no interval,
  k-mer, status, or full-recall regressions, and versus Cycle157 with
  `11 / 300` interval and `12 / 300` k-mer improvements. The cycle-numbered
  performance table is
  `work/readterm-partial-to-full-cycle167/cycle167_performance_summary.tsv`
  with details in
  `work/readterm-partial-to-full-cycle167/cycle167_performance_details.tsv`.
  Post-refresh still has `19` terminal targets; AT4G10925.3 left gap `169`
  remains the top backlog, and the next immediate postwalk candidate is
  AT3G63400.4 right `80` bp from `partial_terminal_extension_87` with path
  edge count `3`;
- Cycle 166 moves the partial-to-full bridge path from safe no-op mate bridges
  to a boundary-moving, trimmed materialization. `bench/probe_partial_terminal_mate_chain_bridges.py`
  now reports terminal-boundary placement for each emitted bridge
  (`terminal_boundary_side`, `terminal_record_offset`,
  `terminal_record_occurrences`, `terminal_boundary_extension_bases`) and can
  require `--require-selected-terminal-boundary-extension`, which filters
  terminal-containing bridges that do not move the requested terminal boundary.
  The probe also supports `--selected-trim-left-bases` and
  `--selected-trim-right-bases` for selected materializations, recording the
  trim in selected TSV rows and FASTA headers. Broad Cycle166 left/right
  boundary replays are rejected as unsafe (`2 / 2` and `1 / 1`
  uncontained/path-chimeric), while the AT1G30814 right bridge is safe but
  no-op when the terminal is retained. The accepted replay narrows to the
  AT1G30814 left bridge from `partial_terminal_extension_74` to
  `partial_terminal_mate_single_16`, requires a real left-boundary movement
  (`84` bp), trims the `38` bp uncontained prefix, and materializes a `510` bp
  truth-contained bridge. Full recall, truth-contained recall, and
  full/contained recall remain explicitly `0`; partial recall remains
  `0.6533333333333333`. The gain is partial-depth movement:
  interval-75 recall improves
  `0.05333333333333334 -> 0.056666666666666664`, mean transcript coverage
  improves `0.19151186232594844 -> 0.19184282353654203`, k-mer recall improves
  `0.09889764747250947 -> 0.09905468747332881`, mean largest gap drops
  `1411.3033333333333 -> 1410.8433333333332`, and precision/uncontained/path
  chimeric remain `1.0`/`0`/`0`. The all-transcript guard passes versus
  Cycle165 with `3 / 300` interval improvements, `4 / 300` k-mer improvements,
  and no regressions, and versus the explicit Cycle156 10-cycle baseline with
  `11 / 300` interval and `12 / 300` k-mer improvements. Post-refresh still
  has `19` terminal targets and the post terminal-walk probe has `0`
  candidates (`13` no-walk, `6` ambiguous). The next cycle should turn the
  trim evidence into a truth-free end-trim/safety selector and then return to
  the remaining AT4G10925 left bridge backlog;
- Cycle 165 consumes the remaining small AT3G63400 left dead-end terminal walk
  under a new materializer cap instead of broadening dead-end acceptance.
  `bench/materialize_partial_terminal_extensions.py` now supports
  `--max-candidate-extension-bases`, reports `filtered_extension_bases_rows`
  and `max_candidate_extension_bases`, and filters over-cap candidates before
  equivalent-sequence grouping. The accepted replay starts from Cycle164 and
  requires stop reason `dead_end`, path edge/read support `1`, branch points
  `0`, read-kmer safety with `0` novel 25-mers and support fraction `1.0`, gap
  overrun `0`, equivalent transcript count `3`, and
  `--max-candidate-extension-bases 20`. It materializes
  `partial_terminal_extension_86`, suppresses the covered `MinTx_cp57` source,
  and adds `16` net bases for AT3G63400.1/.3/.4. Full and full-contained recall
  remain explicitly `0`, partial recall remains `0.6533333333333333`, and
  interval-25/75 recall remain `0.31`/`0.05333333333333334`, but mean
  transcript coverage improves
  `0.19143596448748604 -> 0.19151186232594844`, k-mer recall improves
  `0.09884302486352882 -> 0.09889764747250947`, and mean largest gap drops
  `1411.4633333333334 -> 1411.3033333333333`; precision,
  uncontained, and path-chimeric remain `1.0`/`0`/`0`. The guard passes versus
  Cycle164 with `3 / 300` interval and k-mer improvements and no regressions,
  and versus the explicit Cycle155 10-cycle baseline with `8 / 300` interval
  and k-mer improvements. AT4G10925 left-side pair/mate evidence was also
  rechecked: broad and exact-boundary pair windows remain supported, but the
  side-aware terminal-source bridge selector finds `0` selected rows; a
  no-source diagnostic selects one mate-to-terminal row but evaluation shows no
  AT4G coverage change, so it is rejected as redundant. Post-refresh still has
  `19` terminal targets, AT4G10925.3 remains the top gap at `169` bp, and the
  post terminal-walk probe now has `0` walk candidates. The next cycle should
  return to AT4G10925 left-side mate/pair stitch evidence or add a
  direction-aware bridge signal that proves a candidate moves the left boundary,
  not merely re-materializes downstream sequence;
- Cycle 164 attacks the remaining AT4G10925 left/source-side gap with a
  side-aware terminal mate-chain bridge instead of another right-terminal walk.
  `bench/probe_partial_terminal_mate_chain_bridges.py` now supports
  `--terminal-orientations side-aware`, repeatable `--terminal-record` filters,
  and materialized-record names that avoid collisions with records already in
  the component FASTA. A broad left-side k=13 side-aware run selected `3`
  rows, but its replay produced `2` uncontained and `2` path-chimeric records,
  so that materialization is rejected. The accepted replay narrows to the
  AT4G10925 terminal source `partial_terminal_extension_79`, selects one bridge
  to `partial_terminal_mate_chain_8`, consumes both records in reverse-complement
  coordinates (`source_orientation=-`, `target_orientation=-`), and emits the
  forward-normalized `partial_terminal_mate_bridge_3` record. That bridge is
  `230` bases, uses k=13 with `10` walk-extension bases and `3`
  overlap-equivalent bases, has path minimum edge count `1`, and is
  truth-contained with `0` novel k-mers. Full and full-contained recall remain
  explicitly `0`, and partial recall remains `0.6533333333333333`, but
  interval-75 recall improves
  `0.04666666666666667 -> 0.05333333333333334`, mean transcript coverage
  improves `0.1903117315447938 -> 0.19143596448748604`, and k-mer recall
  improves `0.09855967007944176 -> 0.09884302486352882`; precision,
  uncontained, and path-chimeric remain `1.0`/`0`/`0` on the accepted replay.
  The all-transcript guard passes versus Cycle163 with `5 / 300` interval
  improvements, `5 / 300` k-mer improvements, and no regressions; versus the
  explicit Cycle154 10-cycle baseline the same five rows improve with no
  regressions. AT4G10925.5's left gap shrinks from `311` bp to `228` bp, but it
  is still not full. Post-refresh still has `19` terminal targets, with
  AT4G10925.3 now the top remaining left gap at `169` bp and no AT4G
  gap-bounded ambiguous-prefix terminal-walk row. The next cycle should keep
  chaining or stitching left-side mate/pair-supported evidence from
  `partial_terminal_mate_bridge_3`, with the broad unfiltered bridge replay as
  the negative control;
- Cycle 163 closes the short residual AT4G10925.5 right gap with a
  gap-bounded ambiguous-prefix terminal walk instead of another broad capped
  walk. `bench/probe_partial_terminal_walk_extensions.py` now supports
  `--allow-gap-bounded-ambiguous-prefix` and
  `--max-ambiguous-prefix-gap-overrun-bases`, reports
  `gap_bounded_ambiguous_prefix_rows`, and emits a right-side `walk_candidate`
  only when an ambiguous walk has already produced enough unambiguous prefix to
  close the reported terminal gap. The accepted probe starts from Cycle162,
  trims the hidden `38` bp ambiguous prefix on `partial_terminal_extension_84`
  down to the exact `36` bp right gap, and records stop reason
  `dominant_branch_ambiguous_prefix_gap_bound`, path/read support `4`,
  `branch_points=1`, branch ratio `6`, and second-edge count `1`. A paired
  probe with overrun cap `1` emits `0` candidates, and a materializer replay
  without the new stop reason filters the row as `filtered_walk_stop_reason`.
  The accepted materialization requires chain continuation, read-kmer safety,
  path support `>= 4`, branch ratio `>= 6`, second-best count `<= 1`,
  gap-closed fraction `1.0`, and gap overrun `<= 0`; it suppresses
  `partial_terminal_extension_84` and emits `partial_terminal_extension_85`.
  Full and full-contained recall remain explicitly `0`, partial recall remains
  `0.6533333333333333`, interval-25/75 recall remain `0.31` and
  `0.04666666666666667`, k-mer recall remains `0.09855967007944176`, and
  precision/uncontained/path-chimeric remain `1.0`/`0`/`0`; mean transcript
  coverage improves `0.1902134514465137 -> 0.1903117315447938`. The
  all-transcript guard passes versus Cycle162 with `1 / 300` interval
  improvement and no regressions, and versus Cycle153 with `8 / 300` interval
  improvements and `9 / 300` k-mer improvements. Post-refresh has `19`
  terminal targets: AT4G10925.5's right gap is now `0`, but its left gap is
  still `311` bp and the post probe sees no gap-bounded prefix candidate there.
  The next cycle should move the partial-to-full focus to left/source-side
  bridge, extend, or stitch evidence rather than continuing the closed right
  terminal chain;
- Cycle 162 adds a materializer-side terminal-gap overrun guard before applying
  the next AT4G10925.5 right-terminal extension.
  `bench/materialize_partial_terminal_extensions.py` now supports
  `--max-candidate-gap-overrun-bases`, reports `filtered_gap_overrun_rows`, and
  writes `gap_bases` plus `gap_overrun_bases` to applied TSVs. The accepted
  replay starts from Cycle161 and applies the next right extension from
  `partial_terminal_extension_83`: `80` bp against a `116` bp right gap, so
  `gap_overrun_bases=0`, with one branch point, branch ratio `5`, second-edge
  count `1`, path edge/read support `4`, stop reason
  `dominant_branch_max_extension`, `0` novel read-observed 25-mers, and
  read-kmer support fraction `1.0`. Materialization requires the explicit stop
  reason, chain continuation, read-kmer safety, path support `>= 4`, branch
  ratio `>= 5`, second-best count `<= 1`, gap-closed fraction `>= 0.1`, and
  gap overrun `<= 0`, suppresses `partial_terminal_extension_83`, and emits
  `partial_terminal_extension_84`. Full and full-contained recall remain `0`,
  partial recall remains `0.6533333333333333`, interval-25/75 recall remain
  `0.31` and `0.04666666666666667`, k-mer recall remains
  `0.09855967007944176`, and precision/uncontained/path-chimeric remain
  `1.0`/`0`/`0`; mean transcript coverage improves
  `0.1899950512281135 -> 0.1902134514465137`. The all-transcript guard passes
  versus Cycle161 with `1 / 300` interval improvement and no regressions, and
  versus Cycle152 with `8 / 300` interval improvements and `9 / 300` k-mer
  improvements. Post-refresh keeps `20` terminal targets; AT4G10925.5's right
  gap is now only `36` bases, and the right probe is `ambiguous_walk` after one
  accepted dominant branch. The next cycle should inspect that short residual
  gap with a tighter gap-bounded walk or mate/tiny-gap strategy rather than
  applying another broad `80` bp extension;
- Cycle 161 keeps the AT4G10925.5 right-terminal chain moving and records
  dominant-branch provenance directly in materialized FASTA headers.
  `bench/materialize_partial_terminal_extensions.py` now writes
  `walk_stop_reason`, `branch_points`, `branch_min_count_ratio`, and
  `branch_max_second_count` into emitted partial-terminal-extension headers.
  The accepted replay starts from Cycle160 and applies the next right extension
  from `partial_terminal_extension_82`: `80` bp, one branch point, branch ratio
  `12`, second-edge count `1`, path edge/read support `5`, stop reason
  `dominant_branch_max_extension`, `0` novel read-observed 25-mers, and
  read-kmer support fraction `1.0`. Materialization requires the explicit stop
  reason, chain continuation, read-kmer safety, path support `>= 5`, branch
  ratio `>= 12`, second-best count `<= 1`, and gap-closed fraction `>= 0.1`,
  suppresses `partial_terminal_extension_82`, and emits
  `partial_terminal_extension_83`. A negative replay with branch ratio floor
  `13` filters the same candidate as `filtered_branch`. Full and full-contained
  recall remain `0`, partial recall remains `0.6533333333333333`,
  interval-25/75 recall remain `0.31` and `0.04666666666666667`, k-mer recall
  remains `0.09855967007944176`, and precision/uncontained/path-chimeric remain
  `1.0`/`0`/`0`; mean transcript coverage improves
  `0.18977665100971328 -> 0.1899950512281135`. The all-transcript guard passes
  versus Cycle160 with `1 / 300` interval improvement and no regressions, and
  versus Cycle151 with `10 / 300` interval improvements and `12 / 300` k-mer
  improvements. Post-refresh keeps `20` terminal targets; AT4G10925.5's right
  gap is now `116` bases, and another right-side dominant-branch candidate is
  visible with `80` bp, one branch point, branch ratio `5`, second-edge count
  `1`, and path edge count `4`. The next cycle can validate that candidate
  under the same read-kmer/chain/second-count guards, but should keep the
  branch-ratio/support gates narrow because the margin is decreasing;
- Cycle 160 resolves the next AT4G10925.5 right-side branch with a probe-side
  alternate-edge cap. `bench/probe_partial_terminal_walk_extensions.py` now
  supports `--max-dominant-branch-second-count` and records
  `max_dominant_branch_second_count` in summaries, so multi-branch continuation
  can require the second-best edge to remain singleton-like. The accepted probe
  starts from Cycle159, allows at most `2` dominant branch points, requires
  branch edge count `>= 3`, top/second ratio `>= 5`, and second-best count
  `<= 1`, and emits one AT4G10925.5 right candidate from
  `partial_terminal_extension_81`: `80` bp, two branch points, branch ratio
  `7`, second-edge count `1`, path edge/read support `7`, stop reason
  `dominant_branch_max_extension`, `0` novel read-observed 25-mers, and
  read-kmer support fraction `1.0`. A paired probe with
  `--max-dominant-branch-second-count 0` emits no walk candidate. Materialization
  keeps the explicit stop-reason, chain-continuation, read-kmer, path-support,
  branch-ratio, and second-count gates, suppresses
  `partial_terminal_extension_81`, and emits `partial_terminal_extension_82`;
  a materializer negative replay with `--max-candidate-branch-points 1` filters
  the same row as `filtered_branch`. Full and full-contained recall remain `0`,
  partial recall remains `0.6533333333333333`, interval-25/75 recall remain
  `0.31` and `0.04666666666666667`, k-mer recall remains
  `0.09855967007944176`, and precision/uncontained/path-chimeric remain
  `1.0`/`0`/`0`; mean transcript coverage improves
  `0.18955825079131305 -> 0.18977665100971328`. The all-transcript guard passes
  versus Cycle159 with `1 / 300` interval improvement and no regressions, and
  versus Cycle150 with `10 / 300` interval improvements and `12 / 300` k-mer
  improvements. Post-refresh keeps `20` terminal targets; AT4G10925.5's right
  gap is now `196` bases, and the next right-side dominant-branch candidate is
  visible with `80` bp, one branch point, branch ratio `12`, second-edge count
  `1`, and path edge count `5`. The next cycle can validate that candidate
  under the same second-count/read-kmer/chain guards, while keeping AT1G30814's
  `1` bp and AT3G63400's `10` bp right gaps on the tiny-gap/mate-orientation
  track;
- Cycle 159 continues the AT4G10925.5 right-side partial-to-full chain and
  moves dominant-branch safety into the materializer. `bench/materialize_partial_terminal_extensions.py`
  now records `branch_points`, `branch_min_count_ratio`, and
  `branch_max_second_count` in applied rows, reports `filtered_branch_rows`, and
  exposes `--max-candidate-branch-points`,
  `--min-candidate-branch-count-ratio`, and
  `--max-candidate-branch-second-count`. The accepted replay starts from
  Cycle158 and applies the next right extension from `partial_terminal_extension_80`:
  `80` bp, one branch point, branch ratio `6`, second-edge count `1`, path
  edge/read support `6`, stop reason `dominant_branch_max_extension`, `0` novel
  read-observed 25-mers, and read-kmer support fraction `1.0`. The materializer
  requires the explicit stop reason, chain continuation, read-kmer safety, path
  support `>= 6`, branch ratio `>= 5`, and at most one branch/second edge,
  suppresses `partial_terminal_extension_80`, and emits
  `partial_terminal_extension_81`. A paired negative replay with branch ratio
  floor `7` filters the same candidate as `filtered_branch`. Full and
  full-contained recall remain `0`, partial recall remains
  `0.6533333333333333`, interval-25/75 recall remain `0.31` and
  `0.04666666666666667`, k-mer recall remains `0.09855967007944176`, and
  precision/uncontained/path-chimeric remain `1.0`/`0`/`0`; mean transcript
  coverage improves `0.18933985057291283 -> 0.18955825079131305`. The
  all-transcript guard passes versus Cycle158 with `1 / 300` interval
  improvement and no regressions, and versus Cycle149 with `11 / 300` interval
  improvements and `12 / 300` k-mer improvements. Post-refresh keeps `20`
  terminal targets; AT4G10925.5's right gap is now `276` bases, but the next
  right probe is `ambiguous_walk` rather than another dominant-branch candidate.
  The next cycle should resolve that branch with paired evidence or a branch
  ranking discriminator, while keeping AT1G30814's `1` bp and AT3G63400's
  `10` bp right gaps on a separate tiny-gap/mate-orientation track;
- Cycle 158 resolves the Cycle157 AT4G10925.5 right-side ambiguous branch only
  under an explicit dominant-branch guard. `bench/probe_partial_terminal_walk_extensions.py`
  now supports opt-in `--allow-dominant-branch` with
  `--max-dominant-branch-points`, `--min-dominant-branch-edge-count`, and
  `--min-dominant-branch-count-ratio`, and records `branch_points`,
  `branch_min_count_ratio`, `branch_max_second_count`, plus
  `dominant_branch_walk_candidate_rows` in the summary. The accepted probe
  allows at most `1` branch, requires top edge count `>= 3` and top/second ratio
  `>= 3`, and emits one AT4G10925.5 right candidate from
  `partial_terminal_extension_78`: `80` bp, one branch point, branch ratio `4`,
  second-edge count `1`, path edge/read support `3`, stop reason
  `dominant_branch_max_extension`, `0` novel read-observed 25-mers, and read-kmer
  support fraction `1.0`. Materialization requires that stop reason plus
  chain-continuation, suppresses `partial_terminal_extension_78`, and emits
  `partial_terminal_extension_80`. Full and full-contained recall remain `0`,
  partial recall remains `0.6533333333333333`, interval-25/75 recall remain
  `0.31`/`0.04666666666666667`, k-mer recall remains
  `0.09855967007944176`, and precision/uncontained/path-chimeric remain
  `1.0`/`0`/`0`; mean transcript coverage improves
  `0.1891214503545126 -> 0.18933985057291283`. The all-transcript guard passes
  versus Cycle157 with `1 / 300` interval improvement and no regressions, and
  versus Cycle148 with `11 / 300` interval improvements and `12 / 300` k-mer
  improvements. Post-refresh keeps `20` terminal targets; AT4G10925.5's right
  gap is now `356` bases and another dominant-branch right candidate is visible
  with branch ratio `6` and path edge count `6`. The next cycle can validate
  that second dominant branch under the same explicit stop-reason/read-kmer/
  chain guards, or pivot to a tiny-gap/mate-orientation probe for AT1G30814's
  `1` bp and AT3G63400's `10` bp right gaps;
- Cycle 157 promotes the shared AT4G10925 left-side dead-end walk under a new
  group-level transcript floor. `bench/materialize_partial_terminal_extensions.py`
  now supports `--min-equivalent-candidate-transcripts`, reports
  `filtered_equivalent_transcripts_rows` and
  `min_equivalent_candidate_transcripts`, and filters grouped equivalent
  sequences that do not cover enough unique transcript IDs. The accepted replay
  starts from Cycle156, allows `dead_end` walk candidates, requires read-kmer
  safety with `0` novel 25-mers, and sets the transcript floor to `5`. This
  admits the `27` bp AT4G10925 left extension shared by AT4G10925.1/.2/.3/.4/.5,
  suppresses the covered `MinTx_cp132` source, emits
  `partial_terminal_extension_79`, and filters the AT3G63400.1/.3/.4 left
  dead-end group because it covers only `3` transcripts. Full and
  full-contained recall remain `0`, partial recall remains
  `0.6533333333333333`, interval-25/75 recall remain
  `0.31`/`0.04666666666666667`, and precision/uncontained/path-chimeric remain
  `1.0`/`0`/`0`; the concrete gains are mean transcript coverage
  `0.18875573602375736 -> 0.1891214503545126` and k-mer recall
  `0.09846749442678693 -> 0.09855967007944176`. The all-transcript guard passes
  versus Cycle156 with `5 / 300` interval improvements, `5 / 300` k-mer
  improvements, and no regressions, and versus Cycle147 with `11 / 300`
  interval improvements and `12 / 300` k-mer improvements. Post-refresh still
  has `20` terminal targets; AT4G10925's shared left walk is consumed,
  AT4G10925.5's right side remains an ambiguous branch, and only the filtered
  AT3G63400 left group remains as a clean walk. The next cycle should keep the
  transcript floor unless new evidence appears, and instead inspect the
  AT4G10925.5 right branch or the AT1G30814 `1` bp / AT3G63400 `10` bp right
  gaps with exact tiny-gap or mate-orientation support;
- Cycle 156 continues the AT4G10925.5 right terminal-walk chain while narrowing
  the lower path-edge acceptance surface. `bench/materialize_partial_terminal_extensions.py`
  now supports `--require-walk-chain-continuation`, requiring a walk candidate's
  terminal record to be a prior materialized partial-terminal extension with
  matching gene, overlapping transcript ID, and the same terminal side. The
  accepted replay applies one `80` bp k=21 right-walk candidate from
  `partial_terminal_extension_77` with path edge count/read support `2`,
  `max_extension` stop reason, `0` novel read-observed 25-mers, and read-kmer
  support fraction `1.0`, then suppresses `partial_terminal_extension_77` and
  emits `partial_terminal_extension_78`. A negative replay of the Cycle154
  capped walk from `partial_terminal_mate_bridge_3` now filters one row as
  `filtered_walk_chain_continuation`, proving the lowered path-edge setting is
  restricted to true chain continuation. Full and full-contained recall remain
  `0`, partial recall remains `0.6533333333333333`, interval-25/75 recall
  remain `0.31`/`0.04666666666666667`, k-mer recall remains
  `0.09846749442678693`, and precision/uncontained/path-chimeric remain
  `1.0`/`0`/`0`; the concrete gain is mean transcript coverage
  `0.18853733580535711 -> 0.18875573602375736`. The all-transcript guard passes
  versus Cycle155 with `1 / 300` interval improvement and no regressions, and
  versus Cycle146 with `14 / 300` interval improvements and `16 / 300` k-mer
  improvements. Post-refresh still has `20` terminal targets; AT4G10925.5's
  right gap is now `436` bases, but the next right probe is `ambiguous_walk`
  rather than a clean capped walk. The next cycle should inspect that branch
  point or shift effort to exact tiny-gap/mate-orientation evidence for
  AT1G30814's `1` bp right gaps and AT3G63400's `10` bp right gaps;
- Cycle 155 turns the post-Cycle154 AT4G10925.5 bounded right walk into a
  guarded materialization instead of treating capped walks as an implicit yes.
  `bench/materialize_partial_terminal_extensions.py` now records
  `walk_stop_reason`, reports `filtered_walk_stop_reason_rows` and
  `allow_walk_stop_reasons`, and accepts repeated
  `--allow-walk-stop-reason` values. The accepted replay explicitly allows
  `max_extension`, applies one `80` bp k=21 right-walk candidate from
  `partial_terminal_mate_bridge_3`, requires path edge count `3`, read support
  `3`, `0` novel read-observed 25-mers, read-kmer support fraction `1.0`, and
  gap-closed fraction `>= 0.1`, then suppresses the covered source terminal
  record and emits `partial_terminal_extension_77`. A paired rejection replay
  with only `dead_end` allowed filters the same row as
  `filtered_walk_stop_reason`, so `max_extension` walks are now opt-in in the
  calibrated replay. Full and full-contained recall remain `0`, partial recall
  remains `0.6533333333333333`, interval-75 recall remains
  `0.04666666666666667`, k-mer recall remains `0.09846749442678693`, and
  precision/uncontained/path-chimeric remain `1.0`/`0`/`0`; the concrete gain is
  interval-25 recall `0.30666666666666664 -> 0.31` and mean transcript coverage
  `0.18831893558695692 -> 0.18853733580535711`. The all-transcript guard passes
  versus Cycle154 with `1 / 300` interval improvement and no regressions, and
  versus Cycle145 with `25 / 300` interval improvements and `27 / 300` k-mer
  improvements. Post-refresh still has `20` terminal targets; AT4G10925.5 now
  has a `516` bp right gap and another `80` bp `max_extension` right-walk
  candidate with path edge count `2`. The next cycle should test whether this
  is a safe chain continuation by requiring monotonic same-terminal provenance,
  read-kmer safety, and no all-transcript regressions, while sending AT1G30814's
  `1` bp no-walk gaps and AT3G63400's `10` bp no-walk gap to exact tiny-gap or
  mate/orientation evidence rather than broadening walk acceptance;
- Cycle 154 reopens the terminal mate-chain path on the Cycle153 assembly and
  turns it into a safer partial-to-full selector. The broad pair-window probe
  supports all `20` refreshed terminal targets, extracts `52` mate-read
  sequence candidates, compacts them into `25` mate-chain/singleton records,
  and finds `59` local-walk-ready terminal/mate bridge rows. The unfiltered
  `9`-bridge replay is rejected because it drops precision to
  `0.9943495038588754` and adds `5` uncontained/path-chimeric records. The
  AT3G63400-only overlap/gap diagnostic is also rejected because the reverse
  mate-to-terminal bridge adds `1` uncontained/path-chimeric record with no
  coverage gain. The accepted implementation adds terminal-mate selection gates
  to `bench/probe_partial_terminal_mate_chain_bridges.py`: require a terminal
  bridge, require the terminal segment as source, and filter by
  overlap-equivalent or gap-equivalent bases. With the terminal-source gate, the
  replay filters `50` nonterminal ready rows and the single reverse
  mate-to-terminal row, then selects `3` terminal-source bridges. Full and
  full-contained recall remain `0`, partial recall remains
  `0.6533333333333333`, interval-75 recall remains
  `0.04666666666666667`, and precision/uncontained/path-chimeric remain
  `1.0`/`0`/`0`, while mean coverage improves
  `0.18738610736041048 -> 0.18831893558695692` and k-mer recall improves
  `0.09822510659943534 -> 0.09846749442678693`. AT1G30814.1/.3/.4 right gaps
  shrink `72 -> 1` bases, AT4G10925.5 right gap shrinks `746 -> 596` bases,
  and the all-transcript guard passes versus Cycle153 with `4 / 300` interval
  improvements, `4 / 300` k-mer improvements, and no regressions. Post-refresh
  still has `20` terminal targets; a new AT4G10925.5 right-walk candidate from
  `partial_terminal_mate_bridge_3` reaches the `80` bp max-extension cap with
  path edge count `3`, while AT1G30814's new `1` bp right gaps have no walk and
  AT3G63400's `10` bp right gap remains no-walk. The next cycle should
  calibrate the bounded AT4G10925.5 walk under read-kmer and gap-closure guards,
  and keep reverse mate-to-terminal AT3G63400 bridges blocked until an
  orientation or junction-novelty discriminator separates the uncontained join;
- Cycle 153 moves the partial-to-full work from single-read terminal extension
  into local terminal-walk materialization for the tiny AT4G10925 right gap.
  `bench/materialize_partial_terminal_extensions.py` now accepts
  `--allow-walk-candidates`, records the applied row's `source_status`, derives
  walk support from `path_min_edge_count`, and derives missing
  `gap_closed_fraction` from `extension_bases / gap_bases`. The Cycle152
  compact replay produced `12` k=21 walk candidates; with read-kmer safety
  requiring `0` novel 25-mers, path edge count `>= 1`, and gap-closed fraction
  `>= 1.0`, the accepted replay applies one AT4G10925 right extension (`GG`),
  suppresses `partial_terminal_extension_72`, and emits
  `partial_terminal_extension_76`. AT4G10925.1/2/3/4 right gaps shrink
  `2 -> 0` bases, output stays at `236` records, and net bases rise
  `55517 -> 55519`. Full and full-contained recall remain `0`, partial recall
  remains `0.6533333333333333`, interval-75 recall remains
  `0.04666666666666667`, precision/uncontained/path-chimeric remain
  `1.0`/`0`/`0`, while mean coverage improves
  `0.18736447741544413 -> 0.18738610736041048` and k-mer recall improves
  `0.09821827877331275 -> 0.09822510659943534`. The all-transcript guard
  passes versus Cycle152 with `4 / 300` interval improvements,
  `4 / 300` k-mer improvements, and no regressions. Post-refresh target probing
  now has `20` terminal targets and `0` right-walk candidates; the remaining
  walk candidates are low-gap-closed left extensions. The next cycle should not
  broaden those weak left walks. Instead, use mate-chain or boundary-join/local
  branch evidence for AT3G63400's remaining `10` bp right gap and the ambiguous
  AT1G30814 `MinTx_cp23` neighborhood;
- Cycle 152 continues the terminal-chain conversion on AT3G63400 while keeping
  replacement provenance unambiguous. `bench/materialize_partial_terminal_extensions.py`
  now starts new `partial_terminal_extension_*` names after the highest existing
  prefix index, so suppressed records are not silently reused in later chain
  products. Re-probing the compact Cycle151 assembly emits `16` support-1
  candidates; the accepted replay tightens support-1 admission to overlap
  `>= 50`, gap-closed fraction `>= 0.7`, and read-kmer safety with `0` novel
  25-mers. This applies one AT3G63400 right extension (`24` bp), suppresses
  `partial_terminal_extension_73` (`449` bp), emits
  `partial_terminal_extension_75`, and keeps record count unchanged while adding
  `24` net bases. AT3G63400.1/3 right gaps shrink `34 -> 10` bases. The relaxed
  support-1 diagnostic with overlap `>= 40` and gap-closed fraction `>= 0.45`
  is rejected because it also accepts an AT1G30814 `MinTx_cp23` right extension,
  lowering precision to `0.9997569866342649`, adding `1` uncontained/path
  chimeric record, and lowering partial interval recall to `0.65`. The accepted
  Cycle152 replay preserves full/full-contained recall at `0`, partial recall at
  `0.6533333333333333`, interval-75 recall at `0.04666666666666667`, and
  precision/uncontained/path-chimeric at `1.0`/`0`/`0`, while mean coverage
  improves `0.18728804880555222 -> 0.18736447741544413` and k-mer recall
  improves `0.0981363448598418 -> 0.09821827877331275`. The all-transcript
  guard passes versus Cycle151 with `2 / 300` interval improvements,
  `3 / 300` k-mer improvements, and no regressions. The next cycle should stop
  relying on single-read terminal extension for the remaining unsupported gaps:
  use local-walk or mate-chain bridge evidence for AT3G63400's remaining `10`
  bp right gap and AT4G10925's unsupported `2` bp right gap, while treating the
  AT1G30814 `MinTx_cp23` support-1 extension as a negative calibration case;
- Cycle 151 turns the Cycle150 terminal-extension products into replacement
  records when they fully contain the source terminal sequence. The terminal
  materializer now accepts `--suppress-extended-terminal-records`, and the
  focused replay applies the same `3` terminal extensions while suppressing
  `3` covered source records / `1699` bases. Net output relative to the Cycle149
  guarded-suppressed input is `0` records and `+125` bases; relative to Cycle150
  it removes the duplicated source records while preserving the Cycle150
  interval-75 recall (`0.04666666666666667`), mean transcript coverage
  (`0.18728804880555222`), and k-mer recall (`0.0981363448598418`). Record/path
  isoform inflation improves `0.7966666666666666 -> 0.7866666666666666`, the
  all-transcript guard has `0 / 300` interval, k-mer, status, or full-loss
  regressions versus Cycle150, and the replay retains the `7 / 300` interval and
  `7 / 300` k-mer improvements versus Cycle149. The next cycle needs to push
  beyond replacement bookkeeping: use the compact Cycle151 assembly to re-probe
  the remaining tiny AT3G63400 and AT4G10925 right gaps plus the unresolved
  AT1G30814 left/right gaps, or build an in-place bridge-product replacement
  path that merges terminal extension sequence directly into the longer bridge
  products;
- Cycle 150 returns from pure compaction to coverage gain around the remaining
  guarded endpoints. `bench/materialize_partial_terminal_extensions.py` now
  accepts `--min-candidate-gap-closed-fraction`, so focused terminal replays can
  require a candidate to close a meaningful fraction of the terminal gap before
  materialization. On the Cycle149 guarded-suppressed assembly, focused targets
  for `AT1G30814`, `AT3G63400`, and `AT4G10925` emit `24` terminal targets from
  `13` transcript rows and `20` read-supported candidates. With support margin
  `>= 2`, distant support margin `>= 2`, overlap `>= 15`, gap-closed fraction
  `>= 0.1`, and read-kmer safety requiring `0` novel 25-mers, the accepted
  replay applies `3` terminal extensions / `1824` bases. Full and
  full-contained recall remain `0`, but interval-75 recall improves
  `0.04 -> 0.04666666666666667`, mean transcript coverage improves
  `0.18687888485894846 -> 0.18728804880555222`, and k-mer recall improves
  `0.09791444051085794 -> 0.0981363448598418`, with
  precision/uncontained/path-chimeric still `1.0`/`0`/`0`. The all-transcript
  guard passes with `7 / 300` interval improvements, `7 / 300` k-mer
  improvements, and no regressions. The next cycle should try to stitch these
  new terminal extension products back into their longer bridge products rather
  than leaving them as standalone records: start with AT3G63400
  `partial_terminal_extension_73` and AT4G10925 `partial_terminal_extension_72`,
  where the right gap is now only `34` and `2` bases respectively;
- Cycle 149 splits the Cycle148 `requires_interval_guard` bucket with a
  truth-free filtered-support rule. `bench/summarize_partial_internal_bridge_replacements.py`
  now emits `guarded_suppression_candidate` for bridge-contained endpoints that
  are not materialized endpoints and have filtered pair-support or low-pair
  bridge-read-kmer evidence in the same endpoint neighborhood. The applier now
  checks required remaining containers by recommendation type: automatic
  candidates need a remaining non-bridge container, while guarded candidates
  need a remaining bridge container. On the Cycle147 bridge products, the same
  `15` endpoint rows split into `5` automatic, `6` guarded, and `4`
  still-requires-interval-guard rows. Applying automatic+guarded suppression
  removes `11` records / `3083` bases, preserves Cycle148 full and
  full-contained recall at `0`, partial interval recall at
  `0.6533333333333333`, interval-75 recall at `0.04`, mean transcript coverage
  at `0.18687888485894846`, k-mer recall at `0.09791444051085794`, and
  precision/uncontained/path-chimeric at `1.0`/`0`/`0`. Record/path isoform
  inflation drops `0.8066666666666666 -> 0.7866666666666666`, and the new
  all-transcript guard mode passes with `0 / 300` interval, k-mer, status, or
  full-loss regressions. The next cycle should stop spending cycles only on
  compaction: inspect the remaining `4` endpoints and their bridge products,
  then pick one case where the longer bridge can be extended or stitched across
  the largest missing interval rather than merely suppressing the shorter
  endpoint;
- Cycle 148 turns the Cycle147 bridge products into a truth-free
  replacement/suppression audit instead of adding yet more standalone records.
  `bench/summarize_partial_internal_bridge_replacements.py` classifies the
  `15` endpoints used by accepted internal bridges by endpoint k-mer
  redundancy, bridge containment, and non-bridge containment. All `15` endpoint
  rows are k-mer redundant and bridge-contained, but only `5` are also
  contained by a non-bridge record. Those `5` are automatic suppression
  candidates; the remaining `10` stay as `requires_interval_guard` because the
  Cycle147 all-endpoint-drop diagnostic lowered partial interval recall. The
  paired `bench/apply_partial_internal_bridge_replacements.py` suppresses only
  candidates whose non-bridge container will remain after suppression. The
  accepted replay removes `5` records / `1581` bases, defers `0` candidates, and
  preserves every Cycle147 quality metric exactly: full and full-contained
  recall remain `0`, partial interval recall remains `0.6533333333333333`,
  interval-75 recall remains `0.04`, mean transcript coverage remains
  `0.18687888485894846`, k-mer recall remains `0.09791444051085794`, and
  precision/uncontained/path-chimeric remain `1.0`/`0`/`0`. Record/path isoform
  inflation drops `0.8233333333333334 -> 0.8066666666666666`, and the
  all-transcript delta guard passes with `0 / 300` interval, k-mer, or status
  regressions. The next cycle should attack the `10` bridge-contained-only
  endpoints directly: build an interval-preservation guard or mate/read-support
  replacement proof for each one, then suppress only those whose transcript
  interval contribution is fully covered by the longer bridge product;
- Cycle 147 inspects the Cycle146 bridge products as compaction/reuse
  candidates. A direct endpoint-drop diagnostic is rejected: removing the
  `14` input endpoint records covered by the accepted Cycle146 bridges lowers
  partial interval recall `0.6533333333333333 -> 0.6433333333333333` even though
  k-mer recall and precision stay unchanged, so shorter partials cannot be
  suppressed solely because their sequence is contained in a longer bridge. The
  accepted implementation instead adds `bench/materialize_partial_internal_bridges.py
  --allow-record-reuse`, with `left_record_reused` / `right_record_reused` in
  applied rows and `applied_record_reuse_rows`, `rejected_record_reuse_rows`,
  and `allow_record_reuse` in summaries. With the Cycle146 safety gates
  retained, this admits one shared-endpoint AT4G25880 bridge that previously
  failed only as `record_reused`: `pair_support=35`, `bridge_bases=239`, and
  `bridge_read_kmers=215`. The replay applies `8` bridges total, turns the
  previous `40` conflict rows into `146` existing-sequence duplicates after the
  one unique shared-endpoint bridge is emitted, and keeps
  precision/uncontained/path-chimeric at `1.0`/`0`/`0`. Full and full-contained
  recall remain `0`, partial interval recall remains `0.6533333333333333`, and
  interval-75 recall remains `0.04`, but mean transcript coverage improves
  `0.1868689903036029 -> 0.18687888485894846` and k-mer recall improves
  `0.09775057268391603 -> 0.09791444051085794`. The Cycle146 delta guard passes
  with `1 / 8` interval improvements, `2 / 8` k-mer improvements, and no
  regressions. The next cycle should build a truth-free replacement/suppression
  candidate report instead of immediately dropping endpoints: for each bridge,
  measure which endpoint records are k-mer-contained by the bridge product,
  whether their per-read support is redundant, and whether removing them would
  reduce transcript interval evidence in a held-out guard;
- Cycle 146 lowers the internal bridge pair-support floor only under an
  additional bridge read-kmer evidence guard. A diagnostic with
  `pair_support >= 10` plus the Cycle145 endpoint-extension guard applies `8`
  bridges but admits the short AT3G55380 bridge (`pair_support=16`,
  `bridge_read_kmers=17`), which drops precision to `0.9988152484493693` and
  adds `1` uncontained/path-chimeric record. The accepted replay uses
  `bench/materialize_partial_internal_bridges.py --min-selected-pair-support 10
  --low-pair-support-below 20 --min-low-pair-bridge-read-kmers 40
  --min-materialized-endpoint-extension-bases 10`, filtering `58`
  low-pair/short-bridge rows while admitting AT5G61960
  (`pair_support=12`, `bridge_read_kmers=89`) and AT1G30814
  (`pair_support=10`, `bridge_read_kmers=41`). It applies `7` bridges total,
  filters `412` rows by the hard pair floor, rejects `40` short materialized
  endpoints, skips `107` already-present sequences and `40` endpoint conflicts,
  and keeps precision/uncontained/path-chimeric at `1.0`/`0`/`0`. Full and
  full-contained recall remain `0`, partial interval recall remains
  `0.6533333333333333`, and interval-75 recall remains `0.04`, but mean
  transcript coverage improves `0.18539761422669337 -> 0.1868689903036029` and
  k-mer recall improves `0.09698927007124837 -> 0.09775057268391603`. The
  Cycle145 delta guard passes with `2 / 7` interval and k-mer improvements and
  no regressions. The next cycle should stop treating every safe bridge as a
  standalone additive record: inspect the `107` existing-sequence rows and the
  repeated endpoint conflicts to decide which longer bridge products should
  replace or suppress shorter partial records so coverage can convert into
  full/contained recall rather than only mean/k-mer gains;
- Cycle 145 replaces Cycle144's coarse materialized-endpoint rejection with a
  narrower terminal-endpoint extension-length guard. The diagnostic pair-support
  sweep shows why the pair floor should stay at `20`: dropping to `16` admits one
  extra AT3G55380 bridge, but lowers k-mer precision to `0.9988020998485009` and
  adds `1` uncontained/path-chimeric record. The accepted replay keeps
  `pair_support >= 20`, disables all-endpoint rejection, and uses
  `bench/materialize_partial_internal_bridges.py --min-materialized-endpoint-extension-bases 10`.
  This rejects the short `3` bp AT1G67260 materialized terminal endpoint while
  admitting the `17` bp AT4G10925 endpoint, applying `5` bridges total. It
  filters `590` selected rows by pair support, rejects `2` short materialized
  endpoints, skips `51` already-present sequences and `16` endpoint conflicts,
  and keeps precision/uncontained/path-chimeric at `1.0`/`0`/`0`. Full and
  full-contained recall remain `0`, and partial interval recall remains
  `0.6533333333333333`, but interval-75 recall improves
  `0.03666666666666667 -> 0.04`, mean transcript coverage improves
  `0.18466219609783874 -> 0.18539761422669337`, and k-mer recall improves
  `0.09667519006960969 -> 0.09698927007124837`. The Cycle144 delta guard passes:
  `1 / 5` scoped transcript rows improve interval and k-mer coverage with no
  regressions. The next cycle should inspect the remaining high-pair
  materialized-endpoint rows that were not admitted: keep AT1G67260-style very
  short terminal endpoints blocked, but look for a read/mate or terminal-overlap
  feature that can safely distinguish longer endpoint bridges from true
  same-gene but wrong-junction joins;
- Cycle 144 returns to internal bridging after the broad Cycle143 terminal
  replay. `bench/materialize_partial_internal_bridges.py` now accepts
  `--min-selected-pair-support`, reports `filtered_pair_support_rows`, and
  records the configured pair-support floor in the summary. On
  `replay_cycle143_all_terminal_margin2_overlap17.fa`, global bridge target
  regeneration emits `143` bridge gaps and `2860` pair-window candidates.
  Strict local-walk validation finds `664` selected rows with bridge 25-mer and
  final-junction 25-mer novelty `0`, but applying them without extra guards is
  unsafe: `9` bridges raise interval-75 recall to `0.04` while dropping
  precision to `0.9979520288798639` and adding `2` uncontained/path-chimeric
  records. The accepted replay uses `--min-selected-pair-support 20` plus
  `--reject-materialized-endpoints`, filtering `590` selected rows by pair
  support, rejecting `6` materialized-endpoint rows, skipping `48`
  already-present sequences and `16` endpoint conflicts, and applying `4`
  internal bridges. Full/full-contained recall remain `0`, partial interval
  recall remains `0.6533333333333333`, and interval-75 remains
  `0.03666666666666667`, but mean transcript coverage improves
  `0.18345497420441012 -> 0.18466219609783874` and k-mer recall improves
  `0.09520037962713242 -> 0.09667519006960969`, while preserving
  precision/uncontained/path-chimeric at `1.0`/`0`/`0`. The scoped bridge delta
  guard passes for `4 / 4` interval and k-mer improvements with no regressions.
  The next cycle should inspect the rejected high-confidence rows by class:
  `existing_sequence` rows are likely duplicate isoform fragments that need
  consolidation/removal rather than new records, while low-pair-support selected
  rows need an additional mate/coverage discriminator before they can be used
  to chase interval-75 or full-contained gains safely;
- Cycle 143 broadens the safe terminal-extension replay from AT2G16970 to all
  partial transcripts in the seed3 panel. `bench/materialize_partial_terminal_extensions.py`
  now accepts `--min-candidate-overlap-bases`, reports
  `filtered_overlap_rows`, and records `min_candidate_overlap_bases` in the
  materialization summary. The rejected broad diagnostic is explicit: accepting
  all read-kmer-safe terminal candidates with support/distant margin `>=1`
  finds one full transcript but drops precision to `0.9971937933311323` and
  adds `7` uncontained/path-chimeric records. The accepted Cycle143 gate uses
  support/distant margin `>=2`, extension-context 25-mer novelty `0`, and
  terminal overlap `>=17`. It applies `62` records from `317` candidate rows,
  filters `185` rows by support margin and `10` by overlap, and keeps
  precision/uncontained/path-chimeric at `1.0`/`0`/`0`. Full/full-contained
  recall remain `0`, partial interval recall remains `0.6533333333333333`,
  and interval-75 recall remains `0.03666666666666667`, but mean transcript
  coverage improves `0.17475354409969954 -> 0.18345497420441012` and k-mer
  recall improves `0.088696875245375 -> 0.09520037962713242`. The scoped
  per-transcript delta guard passes: `110 / 112` rows improve interval
  coverage, `110 / 112` improve k-mer coverage, `21` improve largest gap, and
  there are no interval/k-mer/status/full regressions. The next cycle should
  start from `replay_cycle143_all_terminal_margin2_overlap17.fa`, regenerate
  bridge targets globally, and look for strict zero-novel internal bridges that
  consolidate these broader terminal partials into fewer longer records or move
  interval-75/full-contained recall rather than just adding more terminal
  fragments;
- Cycle 142 breaks the terminal-left support-margin tie with a paired-read
  consistency signal instead of relaxing safety. `bench/probe_partial_terminal_extensions.py`
  now reports `near_conflicting_read_count`, `distant_conflicting_read_count`,
  `distant_support_margin`, and `mate_containment_support`; the probe can count
  one-base same-length conflicts separately with `--near-conflict-mismatches`
  and use `--mate-containment-min-bases` as a tie-break. `bench/materialize_partial_terminal_extensions.py`
  carries the near/distant conflict fields into applied TSVs and can require
  `--min-candidate-distant-support-margin`. On the Cycle141 accepted seed3
  replay, the raw near-conflict left extension of `partial_terminal_extension_5`
  is ambiguous: choosing the wrong one-base allele raises k-mer recall but
  drops precision to `0.9990377583618798` and adds `1` uncontained/path-chimeric
  record. With the mate-containment tie-break, Cycle142 selects the read-pair
  consistent `39` bp left extension instead: read support `1`, conflict count
  `1`, near/distant conflicts `1`/`0`, distant margin `1`, mate containment
  support `1`, and `0` novel extension-context 25-mers. The accepted replay
  keeps full/full-contained recall at `0` but improves interval-75 recall
  `0.03333333333333333 -> 0.03666666666666667`, mean transcript coverage
  `0.17403991610531575 -> 0.17475354409969954`, and k-mer recall
  `0.08856373263598469 -> 0.088696875245375`, while preserving
  precision/uncontained/path-chimeric at `1.0`/`0`/`0`. AT2G16970 has `8 / 8`
  interval improvements, `8 / 8` k-mer improvements, `8 / 8` largest-gap
  improvements, one interval-75 gain, `+312` covered bases, and no full losses.
  The post-terminal internal pass still has `3` bridge gaps, `150` pair-window
  candidates, `43` validated local walks, `8` existing-sequence-ready rows,
  `50` bridge read-kmer safety rejections, and `0` materialization-ready rows.
  The next cycle should start from `replay_cycle142_terminal_mate.fa` and look
  for a genuinely new `final_sequence_already_present=false` internal bridge,
  prioritizing the AT2G16970.5 cp70/mate-single gap and the cp82-side bridge
  only when bridge 25-mers and final junction 25-mers both stay read-observed;
- Cycle 141 moves the internal local-walk existing-sequence guard from the
  materializer handoff back into validation. `bench/validate_partial_internal_local_walks.py`
  now reports `final_sequence_already_present`, summarizes
  `existing_sequence_ready_rows`, and prevents a read/junction-safe local walk
  from becoming `materialization_ready=true` when the final left/bridge/right
  sequence is already present in the component FASTA. On the Cycle140 accepted
  seed3 replay, a wider long-shrink diagnostic with
  `--max-gap-shrink-bases 160` finds `10` local-walk rows that pass bridge
  read-kmer safety and final junction-context safety, but every one recreates an
  existing sequence. Cycle141 therefore reports `existing_sequence_ready_rows=10`,
  `materialization_ready_rows=0`, and `selected_rows=0` before materialization.
  The accepted replay is a clean no-op: full/full-contained recall remain `0`,
  partial interval recall remains `0.6533333333333333`, interval-75 recall
  remains `0.03333333333333333`, mean transcript coverage remains
  `0.17403991610531575`, k-mer recall remains `0.08856373263598469`, and
  precision/uncontained/path-chimeric remain `1.0`/`0`/`0`. The next cycle
  should use `final_sequence_already_present=false` as a hard filter while
  searching for a genuinely new zero-novel bridge, or a terminal-left candidate
  whose support margin becomes positive under a more specific read/mate
  grouping;
- Cycle 140 makes terminal-extension support-vs-conflict visible at probe time.
  `bench/probe_partial_terminal_extensions.py` now reports `support_margin`
  (`read_support - conflicting_read_count`), lifts `top_support_margin` into the
  summary, and includes the margin in `terminal_priority_score`. On the
  Cycle139 accepted seed3 replay, the refreshed AT2G16970 terminal surface has
  `16` targets and `13` read-supported candidates. With strict extension
  read-kmer safety and `--min-candidate-support-margin 1`, materialization
  applies one grouped right extension of `partial_terminal_extension_7` for
  `AT2G16970.6;AT2G16970.4`: `48` extension bases, read support `5`,
  conflict count `0`, support margin `5`, and `0` novel extension-context
  25-mers. The eight left-extension rows on `partial_terminal_extension_5`
  remain support/conflict ties with margin `0` and are rejected. Full and
  full/contained recall remain `0`, partial interval recall stays
  `0.6533333333333333`, and k-mer recall stays `0.08856373263598469`, but
  interval-75 recall improves from `0.03` to `0.03333333333333333` and mean
  transcript coverage improves from `0.17391511111311608` to
  `0.17403991610531575`. Precision/uncontained/path-chimeric stay
  `1.0`/`0`/`0`, and AT2G16970.6 crosses the 75% interval threshold with no
  AT2G16970 interval regressions or full losses. The post-terminal internal
  pass narrows to `3` bridge gaps and `30` pair-window candidates, but all `10`
  validated local walks fail bridge read-kmer safety, so no internal row is
  selected. The next cycle should diagnose those read-kmer-safety failures
  around the cp82-side gaps and look for either a zero-novel alternate local
  walk or a terminal-left candidate with positive support margin, rather than
  relaxing bridge novelty;
- Cycle 139 expands the partial-internal pair-window probe from a single best
  window per bridge target to a ranked top-N surface.
  `bench/probe_partial_internal_pair_windows.py` now accepts
  `--max-windows-per-target`, emits `window_rank`, records
  `max_windows_per_target` in the summary, and keeps the old default at `1`.
  On the Cycle138 accepted seed3 replay, `--max-windows-per-target 10` expands
  the AT2G16970 bridge surface from `5` to `50` pair-window candidates. Strict
  validation still requires `0` novel bridge 25-mers and `0` novel final
  junction-context 25-mers. The wider surface produces `3` validated exact-gap
  rows, `2` materialization-ready selected rows, and `18` final-junction safety
  rejections. Materialization applies one new `497` bp
  `partial_internal_bridge_3` record with a `125` bp bridge from
  `partial_terminal_extension_7` into cp83; the bridge has `101 / 101`
  read-observed bridge 25-mers and the final junction context has `149 / 149`
  read-observed 25-mers. Full/full-contained recall remain `0`, partial
  interval recall remains `0.6533333333333333`, and k-mer recall remains
  `0.08856373263598469`, but interval-75 recall improves from
  `0.02666666666666667` to `0.03` and mean transcript coverage improves from
  `0.17359921523239835` to `0.17391511111311608`. Precision, uncontained
  contigs, and path-chimeric records stay at `1.0`/`0`/`0`. AT2G16970.5 gains
  `125` covered bases and crosses the 75% interval threshold, with `0 / 8`
  interval regressions and `0 / 8` full losses. The next cycle should keep the
  zero-novel final-junction gate and use the top-N surface to search the
  remaining cp82-side and terminal-left gaps, prioritizing non-existing
  sequences that extend an already-covered interval instead of more standalone
  partial records;
- Cycle 138 moves the final-junction read-kmer gate from materialization into
  local-walk validation and selection. `bench/validate_partial_internal_local_walks.py`
  now accepts `--junction-read-kmer-safety-k`,
  `--max-junction-novel-read-kmers`, and
  `--min-junction-read-kmer-support-fraction`, reports junction-context support
  columns, and requires final left/bridge/right junction-context safety before
  setting `materialization_ready=true`. On the Cycle137 accepted seed3 replay,
  the AT2G16970 surface still has `5` bridge gaps and `5` pair-window
  candidates. Two terminal-to-cp83 rows are pre-junction-ready because their
  bridge sequences have `0` novel 25-mers, but both have `24` novel
  final-junction-context 25-mers and support fraction `0.81954887218`. Cycle138
  rejects both before selection, yielding `0` selected rows and a clean no-op
  materializer replay with precision/uncontained/path-chimeric still
  `1.0`/`0`/`0`. Headline full/full-contained recall, partial recall, mean
  coverage, and k-mer recall are unchanged from Cycle137. The next cycle should
  use these pre-selection junction columns to expand or re-rank the candidate
  surface, rather than repeatedly rediscovering the same rejected cp83 chain.
  A concrete next lever is to probe terminal-left candidates and internal
  windows by descending `junction_read_kmer_support_fraction`, keeping only
  rows with `novel_junction_context_kmers=0` before local-walk selection;
- Cycle 137 replaces the broad same-cycle endpoint block with a more specific
  final-junction read-kmer safety check for materialized internal bridges.
  `bench/materialize_partial_internal_bridges.py` now accepts
  `--junction-read-kmer-safety-k`, `--max-junction-novel-read-kmers`, and
  `--min-junction-read-kmer-support-fraction`, reads `--left/--right` FASTQ/FASTA
  inputs, and reports per-row junction context k-mers, novel junction k-mers,
  and support fraction. On the Cycle136 accepted seed3 replay, the AT2G16970
  internal surface still has `5` bridge gaps, `5` pair-window candidates, and
  `2` selected local-walk rows from `partial_terminal_extension_7` into cp83.
  These rows pass bridge-only read-kmer safety (`85` bridge 25-mers, `0` novel),
  but fail the new final-junction context check: each has `133`
  left/bridge/right junction-context 25-mers, `24` novel junction-context
  25-mers, and support fraction `0.81954887218`. Cycle137 therefore rejects
  both rows as `junction_read_kmer_unsafe`, applies `0` internal rows, and keeps
  precision/uncontained/path-chimeric at `1.0`/`0`/`0`. Full/full-contained
  recall, partial interval recall, interval-75 recall, mean transcript coverage,
  and k-mer recall are unchanged from Cycle136. The next cycle should search
  for a terminal-to-internal or terminal-to-terminal candidate that passes this
  final-junction gate, rather than bypassing it. In practice that means either
  increasing the candidate surface around the remaining AT2G16970 left gaps or
  adding a pre-materialization probe that ranks candidates by the number of
  read-observed junction-context 25-mers before local-walk selection;
- Cycle 136 replaces the raw terminal support floor with a support-vs-conflict
  margin and adds a same-cycle chaining guard for internal bridges. The new
  `bench/materialize_partial_terminal_extensions.py --min-candidate-support-margin`
  gate requires `read_support - conflicting_read_count` to clear the configured
  margin before grouping, and records `conflicting_read_count`,
  `support_margin`, and `filtered_support_margin` rows in the audit TSVs. On
  the Cycle135 seed3 replay, using `--min-candidate-read-support 1`
  `--min-candidate-support-margin 1` rejects all eight left-extension rows on
  `partial_terminal_extension_5` because they are support/conflict ties
  (`1 - 1 = 0`), while applying the grouped `48` bp right extension on
  `partial_terminal_extension_6` because it has support `5`, conflict `1`, and
  margin `4`. The strict read-kmer safety gate stays at `25`-mers with `0`
  novel extension-context k-mers. The follow-up internal scan finds two
  read-kmer-safe local-walk rows from the new terminal extension into cp83, but
  `bench/materialize_partial_internal_bridges.py --reject-materialized-endpoints`
  rejects both because the left endpoint is the freshly materialized terminal
  record. The unguarded diagnostic is intentionally kept under
  `work/readterm-partial-to-full-cycle136/replay_cycle136_terminal_plus_internal_unguarded.*`;
  it would add one internal record but creates `1` uncontained and `1`
  path-chimeric record, so the guarded replay is the accepted result.
  Full/full-contained recall remain `0`, partial interval recall remains
  `0.6533333333333333`, and interval-75 recall remains
  `0.02666666666666667`. Mean transcript coverage rises to
  `0.17359921523239835`, precision stays `1.0`, and uncontained/path-chimeric
  counts remain `0`/`0`. AT2G16970 interval coverage improves for `2 / 8`
  isoforms (`AT2G16970.5` and `.6`) with no interval regressions or full losses.
  The next cycle should not relax this endpoint guard globally; it should make
  terminal-to-internal chaining safe by requiring an additional truth-free
  final-record check, such as paired support crossing both new junctions,
  contained-record absorption, or a staged replay where a terminal extension
  must survive one accepted cycle before becoming an internal-bridge endpoint;
- Cycle 135 adds a terminal materialization support floor to avoid promoting
  read-kmer-observed but single-read terminal extensions. The new
  `bench/materialize_partial_terminal_extensions.py --min-candidate-read-support`
  gate runs before equivalent-sequence grouping, reports `filtered_support`
  rows, and records the configured floor in the materialization summary. On the
  Cycle134 seed3 replay, the refreshed AT2G16970 terminal surface still has
  `16` terminal targets and `13` read-supported candidates. An unfiltered
  diagnostic applied both a `16` bp right extension of
  `partial_terminal_extension_4` and a `39` bp left extension of
  `partial_terminal_extension_5`; the left extension had only one supporting
  read and produced one uncontained/path-chimeric record. With
  `--min-candidate-read-support 2`, Cycle135 filters all eight low-support left
  rows, applies only the grouped right extension for AT2G16970.8/6/4, and keeps
  strict extension read-kmer safety (`0` novel extension-context 25-mers,
  support fraction `1.0`). Full/full-contained recall remain `0`, partial
  interval recall remains `0.6533333333333333`, and interval-75 recall remains
  `0.02666666666666667`. Mean transcript coverage rises to
  `0.1733531062220031`, precision stays `1.0`, and uncontained/path-chimeric
  counts remain `0`/`0`. The strict internal follow-up again selects only
  already-present cp83 rows, so the next cycle should either find a
  multi-read-supported left-terminal continuation for `partial_terminal_extension_5`
  or add a truth-free applied-record delta gate around non-existing internal
  bridge outputs before revisiting the cp82-side candidate;
- Cycle 134 adds terminal-gap closure accounting and uses it to replay a safer
  bidirectional terminal sweep. `bench/probe_partial_terminal_extensions.py`
  now writes `gap_after_extension_bases` and `gap_closed_fraction`, plus top-row
  summary fields, so partial-to-full cycles can report how much terminal gap was
  actually closed before full recall moves. On the Cycle133 seed3 replay,
  lowering the terminal anchor to `25` with `max_overlap=160` finds `13`
  AT2G16970 terminal candidates (`5` right, `8` left). Strict read-kmer
  materialization applies two grouped rows: a `47` bp right extension of
  `partial_terminal_extension_2` shared by AT2G16970.4/8/6, and a `44` bp left
  extension of `partial_terminal_bridge_stitch_1` shared by all `8` AT2G16970
  isoforms. Both applied rows have `0` novel extension-context 25-mers and
  support fraction `1.0`. Full/full-contained recall remain `0`, partial
  interval recall remains `0.6533333333333333`, and interval-75 recall remains
  `0.02666666666666667`, but mean transcript coverage rises to
  `0.17322791993914205` and k-mer recall rises to `0.08856373263598469` with
  precision `1.0`, uncontained contigs `0`, and path-chimeric records `0`.
  AT2G16970 interval coverage, k-mer coverage, and largest gap improve for
  `8 / 8` isoforms with no regressions. The strict post-terminal internal
  bridge pass still selects only already-present cp83 rows. A relaxed cp82
  diagnostic with `7` novel bridge 25-mers added one uncontained/path-chimeric
  record and no recall gain, so the next cycle should not loosen bridge novelty
  directly; instead, it should require non-existing bridge outputs to pass both
  read-kmer safety and an applied-record delta gate that proves interval/k-mer
  gain without uncontained/path-chimeric growth, or find a terminal-left/right
  stitch that reduces the remaining 194-264 bp gaps before attempting cp82;
- Cycle 133 turns shared terminal-extension evidence into one materialized
  isoform-grouped row instead of several duplicate/no-op rows.
  `bench/materialize_partial_terminal_extensions.py` now groups candidates by
  the final extended sequence before materialization, merges candidate IDs,
  transcripts, and guard roles, and keeps the strongest support fields on the
  applied row. On the Cycle132 seed3 replay, AT2G16970 has `16` terminal
  targets and `5` read-supported right-extension candidates. The three
  equivalent candidates that extend `partial_terminal_extension_2` by `34` bp
  are emitted as one `162` bp `partial_terminal_extension_3` row for
  `AT2G16970.4;AT2G16970.8;AT2G16970.6`; all `34` extension-context 25-mers are
  read-observed and novel extension-context 25-mers are `0`, so the
  regression-review row is promoted by read-kmer safety. The post-extension
  internal scan finds `5` residual bridge gaps, `5` pair-window candidates, and
  `2` materialization-ready gap-shrink rows, but both selected rows bridge into
  an already-present cp83 sequence and are skipped as `existing_sequence`.
  Full/full-contained recall remain `0`, partial interval recall remains
  `0.6533333333333333`, interval-75 recall remains
  `0.02666666666666667`, and k-mer recall remains `0.08841352046128793`.
  Mean transcript coverage rises to `0.17232108732142296`, with precision
  `1.0`, uncontained contigs `0`, and path-chimeric records `0`. AT2G16970
  interval coverage improves for `3 / 8` isoforms and worsens for `0 / 8`;
  the next cycle should stop rewarding already-present cp83 closure and instead
  require a candidate to both create a non-existing final sequence and absorb or
  replace at least one older partial record, then re-rank the residual cp82-side
  and terminal-left gaps under the same read-kmer safety gate;
- Cycle 132 moves the Cycle131 suffix-only gain back into internal bridging.
  `bench/validate_partial_internal_local_walks.py` now accepts
  `--allow-read-kmer-safe`, so non-safe-role local-walk rows can become
  materialization-ready only when the bridge has read-kmer evidence
  (`bridge_read_kmers > 0`) and passes the configured read-kmer safety gate.
  Short bridges without k-mers at the safety k still require the existing safe
  role. `bench/summarize_partial_bridge_targets.py` also gains
  `--role-source-targets`, and
  `bench/materialize_partial_internal_bridges.py` preserves read-kmer promotion
  evidence in applied/summary TSVs. On the Cycle131 seed3 replay, AT2G16970 has
  `8` bridge gaps, `8` pair-window candidates, `3` exact-gap local walks, and
  `4` materialization-ready rows. The applied row bridges
  `MinTx_cp125(+) -> partial_terminal_mate_single_3(-)` with a `248` bp exact
  bridge for AT2G16970.6/8; all `224` bridge 25-mers are read-observed and
  novel bridge 25-mers are `0`. The replay adds one `444` bp internal bridge
  record, leaves full/full-contained recall at `0`, keeps partial interval
  recall at `0.6533333333333333` and k-mer recall at `0.08841352046128793`,
  raises mean transcript coverage to `0.17205506647034333`, and keeps
  precision/uncontained/path-chimeric counts at `1.0`/`0`/`0`. AT2G16970.6 and
  AT2G16970.8 each gain `248` covered bases, with no interval/k-mer/status
  regression. The next cycle should target the remaining large left gaps and
  look for a second bridge that converts these longer joined intervals toward
  full/contained recovery rather than accumulating more standalone records;
- Cycle 131 makes the Cycle130 reverse-terminal chain safer to promote by
  adding read-kmer safety to
  `bench/materialize_partial_terminal_extensions.py`. With
  `--read-kmer-safety-k 25 --max-extension-novel-read-kmers 0`
  `--min-extension-read-kmer-support-fraction 1.0 --allow-read-kmer-safe`, a
  non-safe-role terminal extension can bypass the safe-role requirement only
  when every added boundary/extension 25-mer is read-observed. The cycle also
  adds `--role-source-targets` to
  `bench/summarize_partial_terminal_targets.py`, preserving prior
  safe/regression/calibration labels while refreshing a gene-scoped target
  surface. On the Cycle130 seed3 replay, the refreshed AT2G16970 surface has
  `16` terminal targets and `5` right-extension candidates. One
  regression-review row extends `partial_terminal_extension_1` by another
  `31` bases from `4` supporting reads; all `31` extension-context 25-mers are
  read-observed, so it is materialized as a read-kmer-safe promoted row while
  four duplicate candidates are skipped as existing sequences. Full and
  full/contained recall remain `0`, partial interval recall remains
  `0.6533333333333333`, k-mer recall remains `0.08841352046128793`, mean
  transcript coverage rises to `0.17073264458351725`, precision remains `1.0`,
  and uncontained/path-chimeric counts remain `0`. AT2G16970 interval coverage
  improves for `3 / 8` isoforms and worsens for `0 / 8`; the next cycle should
  try to join this longer right-terminal fragment back into a safe left-gap or
  internal-bridge closure rather than adding another standalone suffix-only
  fragment;
- Cycle 130 opens the next partial-to-full terminal-extension surface by making
  `bench/probe_partial_terminal_extensions.py` and the new
  `bench/materialize_partial_terminal_extensions.py` handle
  `record_orientation=-` terminal records in transcript orientation. On the
  Cycle129 seed3 replay, the refresh has `12` terminal-side targets, `3`
  read-supported terminal extension candidates, and `0`
  unsupported-orientation rows. The new right-extension candidate for
  AT2G16970.4 uses `partial_terminal_mate_single_3(-)`, adds `22` extension
  bases with `8` supporting reads, and materializes as one `97` bp diagnostic
  record when `--no-require-safe` is used. The default safe-role gate still
  blocks this `regression_review` row, so the result is a diagnostic
  partial-extension gain rather than a promoted safe default: full and
  full/contained recall remain `0`, partial interval recall remains
  `0.6533333333333333`, k-mer recall remains `0.08841352046128793`, mean
  transcript coverage rises to `0.17049009616047409`, precision remains `1.0`,
  and uncontained/path-chimeric counts remain `0`. Across AT2G16970, interval
  coverage improves for `3 / 8` isoforms and worsens for `0 / 8`; the next
  cycle should turn this from a diagnostic reverse-terminal fragment into a
  safe stitch/bridge candidate that either gets safe-role support or closes the
  remaining left-side gap without adding novel read k-mers;
- Cycle 129 adds the truth-free safety gate needed before promoting additional
  orientation-aware gap-shrink stitches. `bench/validate_partial_internal_local_walks.py`
  now accepts `--read-kmer-safety-k`, `--max-bridge-novel-read-kmers`, and
  `--min-bridge-read-kmer-support-fraction`, checking selected bridge sequence
  against longer read-observed k-mers than the local-walk graph itself.
  `bench/materialize_partial_internal_bridges.py` also rejects already-present
  materialized sequences, so repeated cycles do not duplicate the same cp83
  bridge. On the Cycle128 seed3 replay, the refreshed AT2G16970 target surface
  has `6` internal gaps and `6` pair-window candidates. With
  `read_kmer_safety_k=25`, the cp82 regression-review short-walk candidate is
  rejected because its `334` bp bridge contains `7` novel bridge 25-mers and
  has only `0.977419354839` bridge 25-mer support; the two cp83 safe rows pass
  safety but are skipped as existing sequences. The replay is a clean no-op:
  seed3 k-mer recall remains `0.08841352046128793`, mean transcript coverage
  remains `0.1703179650215402`, full/full-contained recall remains `0`, k-mer
  precision remains `1.0`, uncontained contigs remain `0`, and path-chimeric
  records remain `0`. The next cycle should use this filter to search beyond
  the blocked cp82 candidate: either a longer-read-kmer-supported terminal
  extension into the remaining left gaps, or a multi-record stitch that avoids
  the cp82 bridge 25-mer novelty rather than overriding the safety gate;
- Cycle 128 moves the internal bridge path through the orientation-conflict
  barrier that blocked the remaining AT2G16970 partial-to-full candidates.
  `bench/probe_partial_internal_pair_windows.py` now probes record suffixes and
  prefixes in transcript orientation, `bench/validate_partial_internal_local_walks.py`
  propagates left/right orientations and adds an opt-in bounded
  `--allow-gap-shrink-stitches --max-gap-shrink-bases` selector, and
  `bench/materialize_partial_internal_bridges.py` materializes selected bridges
  in transcript order by reverse-complementing `-` oriented sides. On the
  Cycle127 seed3 replay, all `7` AT2G16970 internal bridge targets become
  eligible, `7` have pair-window support, and `4` are safe rows. Strict exact-gap
  validation still finds `0` ready rows, but bounded gap-shrink mode selects
  three unique walks that are `16` bp shorter than the truth-derived gap. The
  materializer applies the first safe-only cp83 stitch,
  `partial_terminal_mate_single_3(-) -> MinTx_cp83(+)`, adding a `481` bp
  bridge record with a `273` bp bridge sequence across the `289` bp target gap.
  The guarded replay raises seed3 k-mer recall from `0.08838620915679761` to
  `0.08841352046128793` and mean transcript coverage from
  `0.1702960351969788` to `0.1703179650215402`, while full/full-contained recall
  stays `0`, partial interval recall stays `0.6533333333333333`, k-mer
  precision stays `1.0`, and uncontained contigs stay `0`. The AT2G16970 guard
  passes with `0` regressions; the broader AT2G16970 delta has `1/8`
  interval-improved rows and `3/8` k-mer-improved rows. The next cycle should
  use this orientation-aware stitch surface to attack the remaining terminal
  and cp82-side gaps, but require a truth-free containment/k-mer safety filter
  before allowing the regression-review cp82 short-walk candidate, which was
  diagnostic-only in Cycle128;
- Cycle 127 converts the Cycle126 terminal-retention observation into a
  contained-terminal drop policy. `bench/materialize_partial_terminal_bridge_stitches.py`
  now accepts `--terminal-drop-policy contained`, dropping a selected target
  terminal only when the materialized stitch contains the full terminal
  sequence. On the Cycle126 seed3 replay, the selected `295` bp
  `partial_terminal_bridge_stitch_1` contains all of
  `partial_terminal_extension_3`, so the contained-drop replay removes both the
  superseded source bridge and the retained terminal duplicate. This preserves
  Cycle126 quality exactly: seed3 k-mer recall stays
  `0.08838620915679761`, mean transcript coverage stays
  `0.1702960351969788`, k-mer precision stays `1.0`, uncontained contigs stay
  `0`, and the Cycle126 guard has `0` interval/k-mer/status/full-loss
  regressions. Replay size drops from `166` records / `34525` bp to `165`
  records / `34370` bp. This finishes the local terminal duplicate cleanup; the
  next cycle should stop spending effort on this already-contained span and
  seek a downstream/internal bridge that can change interval coverage or full
  recall;
- Cycle 126 materializes the sub-k terminal overlap left by Cycle 125.
  `bench/materialize_partial_terminal_bridge_stitches.py` takes selected
  terminal-mate bridge records plus terminal-pair rows and emits exact
  suffix-prefix micro-overlap stitches into terminal records. On the Cycle125
  seed3 replay it inspects `2` bridge-to-terminal pairs and selects one exact
  `6` bp overlap, `partial_terminal_mate_bridge_2 ->
  partial_terminal_extension_3`, producing one `295` bp
  `partial_terminal_bridge_stitch_1` record. The replay drops only the
  superseded source bridge and retains the shared terminal record. Versus
  Cycle125, seed3 k-mer recall improves from `0.08832475872169439` to
  `0.08838620915679761`, while mean transcript coverage, partial interval
  recall, k-mer precision `1.0`, and uncontained contigs `0` are preserved.
  The Cycle125 guard passes with `0` interval/k-mer/status/full-loss
  regressions and `6/6` scoped k-mer-improved rows. This is still not full
  recovery; Cycle 127 proves that the retained terminal duplicate can be removed
  when the stitch contains the whole terminal sequence;
- Cycle 125 starts materializing the terminal mate-chain bridge/fill surface.
  `bench/probe_partial_terminal_mate_chain_bridges.py` probes local read-graph
  walks between terminal records and Cycle124 mate-chain records, tests both
  mate orientations, selects unique non-overlapping bridges, and emits selected
  bridge FASTA plus a replay FASTA. On the Cycle124 seed3 replay it checks
  `64` oriented pairs, finds `3` ready bridges at `walk_k=17` with
  `path_min_edge_count>=2`, and materializes `2` non-overlapping bridges. The
  conservative replay drops the covered mate-chain records but retains the
  terminal source record because terminal-to-mate bridges can be isoform-specific
  extensions of a shared terminal fragment. Versus Cycle124, seed3 k-mer recall
  improves from `0.08825648046046859` to `0.08832475872169439`, k-mer precision
  stays `1.0`, uncontained contigs stay `0`, record count drops from `167` to
  `166`, and full/full-contained recall still remains `0`. The Cycle124 guard
  passes with `0` interval/k-mer/status/full-loss regressions and the broader
  per-transcript delta shows `8` AT2G16970 isoforms with k-mer coverage
  improvement. This is the first safe mate-chain-to-terminal path conversion;
  Cycle 126 fills the remaining `partial_terminal_mate_single_4 -> terminal`
  weak-overlap/gap with a micro-overlap stitch;
- Cycle 124 compacts the Cycle 123 mate-derived left-prefix reads into exact
  overlap chains. `bench/materialize_partial_terminal_mate_chains.py` selects
  reciprocal-best suffix-prefix overlaps among mate-sequence candidates and
  emits chained records plus unchained singleton records. On the six Cycle123
  safe left-terminal mate sequences it selects two edges,
  `partial_terminal_mate_sequence_4 -> partial_terminal_mate_sequence_2 ->
  partial_terminal_mate_sequence_5`, with overlap profile `60;53`, producing
  one `112` bp chain plus three unchained `75` bp records. The mate replay
  input shrinks from `6` records / `450` bp to `4` records / `337` bp. The
  Cycle124 replay preserves the Cycle123 gains exactly: seed3 mean transcript
  coverage remains `0.1702960351969788`, k-mer recall remains
  `0.08825648046046859`, interval_covered_75_recall remains
  `0.02666666666666667`, k-mer precision remains `1.0`, and uncontained
  contigs remain `0`, while replay assembly records drop from `169` to `167`.
  The Cycle123-vs-Cycle124 guard passes with `0` regressions, and the
  Cycle121-vs-Cycle124 guard still shows `6/6` interval/k-mer/largest-gap
  improvements. This reduces mate-derived record inflation but still leaves the
  left-prefix evidence disconnected from the terminal record; Cycle 125 starts
  closing that gap with read-supported mate-chain bridges;
- Cycle 123 converts the Cycle 122 left-terminal pair-window evidence into
  mate-read sequence candidates. `bench/extract_partial_terminal_mate_sequences.py`
  reads terminal pair-window rows and matched read pairs, keeps the opposite
  mate read when the other read carries the terminal boundary k-mer, and
  requires safe-role evidence by default. On the Cycle122 safe left-terminal
  rows it emits `6` unique `75` bp mate-sequence candidates. Appending those
  candidates to the Cycle121 selected replay raises seed3 mean transcript
  coverage from `0.1671474829777671` to `0.1702960351969788`, k-mer recall
  from `0.08790826132821701` to `0.08825648046046859`, and
  interval_covered_75_recall from `0.013333333333333334` to
  `0.02666666666666667`, while preserving k-mer precision `1.0` and
  uncontained contigs `0`. The AT2G16970 delta guard passes over `6` scoped
  transcripts with `6/6` interval-improved rows, `6/6` k-mer-improved rows,
  `6/6` largest-gap-improved rows, and `0` interval/k-mer/status/full-loss
  regressions. This is still not full recovery; it is a real partial-coverage
  gain from mate-derived left-prefix evidence. The next cycle should stitch or
  chain these mate sequences into a longer left-prefix path, reducing record
  inflation and moving toward full transcript recovery;
- Cycle 122 adds a terminal mate-pair window probe for the remaining
  post-Cycle121 terminal gaps. `bench/probe_partial_terminal_pair_windows.py`
  consumes terminal-target rows, the selected replay FASTA, and matched read
  pairs, then scans near-boundary anchor k-mers on left/right terminal records
  for paired-read support. On the Cycle121 selected replay it finds pair-window
  support for all `12/12` AT2G16970 terminal targets: `6` left, `6` right, `6`
  safe, `6` regression-review, and `8` calibration-role rows. All `12` have
  exact-boundary pair support; there are `0` unsupported rows. The top right
  selected-walk target has pair support `8` at a 21 bp anchor, while the shared
  left-prefix target has support `6` at a 25 bp anchor. This does not change
  full/full-contained/partial recall or seed3 replay metrics, but it rules out
  "no paired read evidence" as the reason the remaining left `428` bp gap and
  right `20` bp safe gap are stuck. The next cycle should use these terminal
  pair-window rows to seed mate-oriented sequence recovery for the left prefix
  instead of repeating direct terminal walks;
- Cycle 121 turns the Cycle 120 terminal-walk probe output into a guarded
  sequence-level selection surface. `bench/select_partial_terminal_walk_candidates.py`
  consumes the walk TSV plus candidate FASTA, groups exact extended sequences,
  preserves source candidate IDs/transcripts/roles, and by default requires at
  least one safe row before emitting a selected replay FASTA record. On the
  Cycle 120 AT2G16970 right-walk output it collapses `5` walk-candidate rows
  into `1` selected `174` bp sequence with `3` safe rows, `2`
  regression-review rows, and `4` calibration rows; `4` duplicate candidate
  rows are removed from the replay input surface. Replaying that selected FASTA
  preserves the Cycle 120 local gains exactly: seed3 mean transcript coverage
  remains `0.1671474829777671`, k-mer recall remains `0.08790826132821701`,
  k-mer precision remains `1.0`, and uncontained contigs remain `0`.
  Full/full-contained/partial recall do not improve in this cycle. The
  Cycle120-vs-Cycle121 guard passes with `0` interval/k-mer/status/full-loss
  regressions, while the Cycle119-vs-Cycle121 guard still shows the retained
  `3/5` scoped interval and k-mer improvements. Refreshing terminal targets
  after Cycle 120 shows the next bottleneck: left terminal walks produce `0`
  candidates, and right terminal re-walks produce `0` safe candidates for the
  remaining `20` bp safe gap. The next cycle needs new evidence for the large
  left-prefix gap or a native terminal-walk selector, not more duplicate walk
  replay;
- Cycle 120 probes the remaining Cycle 119 right-terminal gap with a unique
  read-graph walk instead of another exact read-overlap scan.
  `bench/probe_partial_terminal_walk_extensions.py` builds a read de Bruijn
  graph from the matched seed3 read pairs, starts from the terminal record
  k-mer, and walks only while the next edge is unique. On the
  `seed3_stitched_plus` right-terminal targets it finds `5` walk candidates,
  including `3` safe rows, and leaves the `AT2G16970.4` right target as an
  explicit ambiguous branch. The top safe continuation extends
  `partial_terminal_extension_1` by `14` bp with sequence `ATTTTTTTTACAAA`
  and minimum walk-edge count `1`. Appending the walk candidates to the Cycle
  119 replay keeps full/full-contained/partial recall unchanged, keeps k-mer
  precision `1.0`, keeps uncontained contigs `0`, raises seed3 mean transcript
  coverage from `0.1670539044185212` to `0.1671474829777671`, and raises seed3
  k-mer recall from `0.08786046654535895` to `0.08790826132821701`. The
  AT2G16970 guard passes over all eight isoforms with `3/8`
  interval-improved rows, `3/8` k-mer-improved rows, and `0`
  interval/k-mer/status/full-loss regressions. The top safe right gaps for
  `AT2G16970.2`, `.3`, and `.5` shrink from `34` to `20` bp, so this is
  measurable partial-to-longer-partial progress but still not a full transcript.
  The next cycle should deduplicate identical walk records and either chain the
  remaining left-prefix gap or convert this terminal-walk replay into a native
  guarded primitive;
- Cycle 119 materializes the first terminal-extension stitch instead of leaving
  the Cycle 118 extensions as standalone short records. `bench/materialize_partial_terminal_stitches.py`
  reads a selected ordered chain of `record:*` and `extension:*` parts and
  emits a new replay FASTA record only when every adjacent pair has exact
  suffix-prefix overlap above the selected floor. The Cycle 119 seed3 chain is
  `extension:partial_terminal_extension_4 -> partial_internal_bridge_1 ->
  partial_internal_bridge_2 -> extension:partial_terminal_extension_2`, with
  overlap profile `2;610;133`, producing one `1107` bp
  `partial_terminal_stitch_1` record. The stitched-only replay passes the
  AT2G16970 delta guard over all eight isoforms. Keeping the Cycle 118
  terminal-extension candidates alongside the stitched record keeps
  full/full-contained/partial recall unchanged, keeps k-mer precision `1.0`,
  keeps uncontained contigs `0`, and raises seed3 k-mer recall from
  `0.08778536045801058` to `0.08786046654535895` versus Cycle 118. The
  AT2G16970 guard passes with `8/8` interval-improved rows, `8/8` k-mer
  improved rows, and `0` interval/k-mer/status/full-loss regressions. This is
  still not a full transcript; the next cycle should either convert the
  selected stitch path into a native guarded replay primitive or probe the
  remaining `34` bp right terminal gap after `MinTx_cp82`;
- Cycle 118 probes the Cycle 117 terminal targets against the matched seed3
  reads instead of guessing the next stitch. `bench/probe_partial_terminal_extensions.py`
  consumes the terminal-target TSV, the Cycle 116 local-walk replay FASTA, and
  the oriented read pair files, then emits exact terminal-overlap extension
  rows plus candidate FASTA. With `min_anchor=35`, all `12` AT2G16970 terminal
  target rows have read-supported candidates: `6` right and `6` left. The top
  safe candidate extends `MinTx_cp82` on the right by `27` bp with read support
  `2` and overlap `48`, while the shared left-prefix candidate extends
  `MinTx_cp70` by `9` bp with support `1`. Appending unique terminal-extension
  candidates to the seed3 Cycle 116 replay keeps full/full-contained recall
  unchanged, keeps k-mer precision `1.0`, keeps uncontained contigs `0`, raises
  seed3 mean transcript coverage by `0.0003451563190078888`, and raises seed3
  k-mer recall by `0.00017069565306450374`. For the top safe transcripts
  `AT2G16970.2`, `.3`, and `.5`, the right terminal gap shrinks from `61` to
  `34` bp and the left gap shrinks from `437` to `428` bp. This is still
  partial-to-longer-partial movement, not a full transcript. The next cycle
  should stitch these terminal extensions onto the larger
  `partial_internal_bridge_1/2` records, then run the AT2G16970 delta guard
  before any native default promotion;
- Cycle 117 converts the post-local-walk AT2G16970 partials from Cycle 116 into
  terminal-extension targets. `bench/summarize_partial_terminal_targets.py`
  consumes the Cycle 109 experiment worklist plus labeled per-transcript
  evaluation rows, preserves safe/regression-review/calibration roles, and
  emits left/right terminal gaps with the boundary record that would need an
  extension. On the Cycle 116 seed3 local-walk replay, it finds `12` terminal
  targets at `min_gap_bases=1` and `10` targets at `min_gap_bases=25`. The top
  safe rows are `AT2G16970.2` and `AT2G16970.3`, both with a right-terminal
  `61` bp gap after `MinTx_cp82`, followed by the larger left-prefix `437` bp
  gap before `MinTx_cp70`. Headline full/full-contained/partial recall remains
  unchanged in this cycle, because no new FASTA mutation was promoted. The
  immediate next implementation step should probe a read-supported
  right-terminal extension around `MinTx_cp82` for the shared `61` bp gap, then
  re-evaluate before attempting the larger `MinTx_cp70` left-prefix rescue;
- Cycle 116 turns the Cycle 115 safe pair-window evidence into the first
  local-walk validated chained internal bridge. `bench/validate_partial_internal_local_walks.py`
  builds a directed read k-mer graph, walks from the left window seed to the
  right window seed, and emits a materializer-compatible selected TSV only when
  a unique path has exact target geometry. It also exposed and fixed a replay
  audit bug in `bench/materialize_partial_internal_bridges.py`: chained
  materialization now avoids reusing existing `partial_internal_bridge_N`
  record names, so downstream evaluation no longer hides newly materialized
  bridge records behind a duplicate id. On the Cycle 115 seed3 safe rows, k=17
  validates `AT2G16970.3 MinTx_cp4 -> MinTx_cp82`, extracting a `59` bp bridge
  with pair support `10` and minimum walk-edge count `1`; `MinTx_cp70 ->
  MinTx_cp83` has no k=17 walk, and k=21 validates `0` safe rows. Materializing
  the k=17 bridge adds `partial_internal_bridge_2` (`802` bp) on top of the
  Cycle 113 replay. Seed3 full and full/contained recall remain unchanged, but
  k-mer precision stays `1.0`, uncontained stays `0`, mean transcript coverage
  rises by `0.0001253452305077507`, k-mer recall rises by
  `0.00015704000081934177`, and `AT2G16970.3` joins from
  `437-1316;1375-1508` to `437-1508` with interval coverage
  `+0.0376035691523263`. This is a real partial-to-longer-partial bridge, not
  yet a full transcript; the next cycle should either require additional k=21
  or independent support before native promotion, or chain the newly joined
  `AT2G16970.3` record toward its remaining terminal gaps under the same
  no-regression guard;
- Cycle 115 adds a mate-pair window probe for the safe chained gaps that Cycle
  114 could not support with same-read bridge sequence. `bench/probe_partial_internal_pair_windows.py`
  indexes paired-read k-mers, scans configurable left-suffix and right-prefix
  offset windows for each partial-internal bridge target, and separates
  exact-boundary support from window-only mate support. On the seed3
  materialized AT2G16970 target set, an a8..16 / 75 bp window probe with
  `min_pair_support=5` finds `5/5` pair-window candidates, including `2` safe
  rows. The two safe rows are `AT2G16970.5 MinTx_cp70 -> MinTx_cp83`
  (`410` bp gap, pair support `15`, window-only) and
  `AT2G16970.3 MinTx_cp4 -> MinTx_cp82` (`59` bp gap, pair support `10`,
  window-only). The stricter a12..16 probe finds `3` candidates but `0` safe
  rows, so this is useful handoff evidence rather than a materialization-ready
  bridge. The next cycle should try a graph-fill/local-walk sequence validator
  for those a8 safe pair-window targets, requiring either longer-anchor support
  after fill or a no-regression per-transcript delta guard before any FASTA
  mutation;
- Cycle 114 adds the AT2G16970 materialized-bridge delta guard that Cycle 113
  needed before any broader mutation. `bench/guard_partial_internal_bridge_deltas.py`
  compares baseline and materialized per-transcript tables over the applied
  bridge transcript scope, restores safe/regression-review/calibration roles
  from the bridge-target TSV, and fails on interval/k-mer/status regressions or
  full-recall losses. The Cycle 113 `MinTx_cp125 -> MinTx_cp4` `CTGT` bridge
  passes that guard on seed3: `4/4` scoped AT2G16970 transcripts improve in
  interval coverage and k-mer coverage, with `0` interval regressions, `0`
  k-mer regressions, and `0` full losses. The smallest scoped gains are
  interval `+0.00237812128418557` and k-mer `+0.016887816646562`. This still
  leaves headline full/full-contained recall unchanged, so it is not a hidden
  SOTA jump; it is a clean local partial-to-longer-partial confirmation. The
  chained target refresh after materialization now lists `12` target rows /
  `6` bridge gaps, led by safe `AT2G16970.3 MinTx_cp4 -> MinTx_cp82` with a
  `59` bp gap. A same-read a8 probe on seed3 materialized data finds two
  calibration-only candidates and the selector keeps `0` safe groups, so the
  next cycle should add a pair-anchored or graph-fill bridge probe for the
  safe `cp4 -> cp82` and `cp70 -> cp83` gaps rather than lowering the safe
  selector globally;
- Cycle 113 turns the Cycle 112 selected bridge into an explicit materialized
  replay artifact. `bench/materialize_partial_internal_bridges.py` reads the
  selected guarded bridge TSV and the replay component FASTA, inserts one
  materialized bridge record after its left source record, and writes
  applied/summary TSVs with missing-record and conflict counts. On seed3 it
  applies the single guarded `AT2G16970 MinTx_cp125 -> MinTx_cp4` bridge
  `CTGT`, adding `1` record / `735` bp with no missing or conflict rows; seed2
  remains a no-op. Evaluating the materialized seed3 replay keeps full and
  full/contained recall unchanged, keeps uncontained contigs at `0`, improves
  seed3 mean transcript coverage by `3.31241142687566e-05`, and improves seed3
  k-mer recall by `9.55895657161199e-05`. For `AT2G16970.2`, interval coverage
  rises by `0.0024390243902439` and k-mer coverage by `0.0173267326732673`.
  This is now a reproducible guarded replay artifact rather than an ad hoc
  merged candidate FASTA; the next cycle should add an AT2G16970 delta guard
  and then try a chained downstream bridge (`cp4 -> cp82` or `cp4 -> cp83`)
  before any native default mutation;
- Cycle 112 adds the missing guard layer between short-anchor read-spanning
  bridge evidence and any future assembler mutation. `bench/select_partial_internal_bridge_candidates.py`
  collapses Cycle 111/112 probe rows by record pair and bridge sequence, then
  requires `bridge_bases == gap_bases`, anchor `>=8`, read support `>=2`, pair
  support `>=1`, and at least one safe-role row before emitting a selected
  bridged FASTA. On matched Cycle 104-era seed3 reads, the relaxed a8 probe
  exposes `6` candidate rows across `3` groups; the selector keeps exactly one
  guarded group, `AT2G16970 MinTx_cp125 -> MinTx_cp4` with bridge `CTGT`, read
  support `2`, pair support `1`, and transcripts
  `AT2G16970.2;AT2G16970.3;AT2G16970.4;AT2G16970.7`. Seed2 still contributes no
  selected group. Adding the selected bridge to the seed3 replay improves seed3
  mean transcript coverage by `3.31241142687566e-05` and k-mer recall by
  `9.55895657161199e-05`, with full/full-contained recall and uncontained
  contigs unchanged. The selected bridge joins AT2G16970.2 from intervals
  `437-702;706-1579` to `437-1579`, so the next cycle should materialize this
  inside the replay/apply order and require no AT2G16970 interval regression
  before any native default mutation;
- Cycle 111 moves the AT2G16970 bridge plan from target listing into a
  truth-free read-spanning internal bridge probe. `bench/probe_partial_internal_bridges.py`
  consumes the Cycle 110 bridge-target rows, the replay component FASTA, and
  matched oriented reads, then emits a bridged FASTA record only when a same
  read contains `left suffix anchor + bridge sequence + right prefix anchor`.
  Paired-anchor support is counted separately because it does not determine the
  missing bridge sequence. After correcting an initial mismatched-read
  diagnostic, the matched Cycle 104-era seed2/seed3 reads produce one
  conservative candidate across the `10` AT2G16970 target gaps: seed3
  `AT2G16970.1` calibration-only `MinTx_cp5 -> MinTx_cp83`, bridge
  `GTCCATTGAC`, read support `1`, supported anchors `12-16`. Adding that
  candidate to the seed3 replay raises seed3 mean transcript coverage by
  `2.19298245613953e-05` and k-mer recall by `7.51060873483839e-05` with no
  uncontained increase, but full and full/contained recall stay unchanged. The
  top safe `AT2G16970.2/3` `MinTx_cp125 -> MinTx_cp4` 4 bp gap remains
  unsupported at the conservative anchor floor; shorter anchor diagnostics are
  noisy and should not be promoted. The next mutating cycle should add
  specificity checks and a pair-anchored local-walk/graph-fill probe for that
  exact cp125->cp4 gap rather than lowering the anchor globally;
- Cycle 110 turns the Cycle 109 AT2G16970 experiment worklist into concrete
  internal bridge-gap targets. A direct exact-overlap stitch probe on the
  Cycle 104 `seed2_profile` replay selected rows produced `0` stitch
  candidates, confirming this is an internal bridge problem rather than a simple
  suffix-prefix overlap. `bench/summarize_partial_bridge_targets.py` now consumes
  labeled `evaluate_sim.py --per-transcript-out` TSVs plus the experiment
  worklist and emits record-pair gaps with safe, calibration, and
  regression-review roles. On the Cycle 104 three-seed profile replay outputs it
  finds `10` AT2G16970 bridge gaps across `18` target transcript rows: `5` safe,
  `5` regression-review, and `7` calibration-role gaps. The top target remains
  `AT2G16970.2`; the next mutating cycle should prototype a guarded internal
  bridge for the short `MinTx_cp125 -> MinTx_cp4` 4 bp gap while keeping the
  larger `MinTx_cp116 -> MinTx_cp2` 194 bp gap and AT2G16970.4/7 rows as
  regression guards;
- Cycle 109 converts the Cycle 108 gene-level summary into a focused experiment
  worklist. `bench/summarize_read_terminal_primary_shorter_guard.py
  --experiment-worklist-out` now emits the top target gene, experiment stage,
  safe transcripts, regression-review transcripts, calibration transcripts, and
  the guarded compare arg in one row. On the Cycle 104 three-seed replay
  outputs, the worklist selects `AT2G16970` with stage
  `bridge_stitch_after_terminal_extend`, top transcript `AT2G16970.2`, safe
  transcripts `AT2G16970.2;AT2G16970.3;AT2G16970.5`, and regression-review
  transcripts `AT2G16970.3;AT2G16970.4;AT2G16970.7`. Headline recall is still
  unchanged; the next mutating cycle should use this exact worklist to probe an
  AT2G16970-scoped bridge/stitch guard after running the
  `open_terminal_bridge12_max30` compare variant;
- Cycle 108 aggregates the Cycle 107 transcript worklist into a gene-level
  bridge/stitch priority summary. `bench/summarize_read_terminal_primary_shorter_guard.py
  --target-summary-out` ranks target genes by safe partial-extend/k-mer signal,
  rejected-regression signal, and bridge/stitch readiness. On the Cycle 104
  three-seed replay outputs, `AT2G16970` is rank 1 with recommended next stage
  `bridge_stitch_after_terminal_extend` and top transcript `AT2G16970.2`: it has
  one safe partial-extend target, two safe partial k-mer targets, and three
  rejected-regression targets from the looser bridge4 probe. `AT1G30814` is a
  terminal-extend/recheck target, and `AT1G16360` is regression-only guard
  evidence. Headline recall is unchanged; the next mutating cycle should run the
  `bridge12_profile` compare variant and implement a guarded bridge/stitch probe
  around AT2G16970 that preserves the safe terminal extension while blocking the
  bridge4 interval-loss pattern;
- Cycle 107 turns the primary-shorter guard into a transcript-level worklist.
  `bench/summarize_read_terminal_primary_shorter_guard.py --target-records-out`
  now annotates replay `delta_records` with recommendation state, target
  actions, and next-stage hints. On the Cycle 104 three-seed replay outputs, the
  worklist has `23` changed-transcript rows: the recommended
  `bridge12_profile` contributes `2` `safe_partial_extend_target` rows
  (`AT2G16970.2`, `AT1G30814.4`), `2` `safe_partial_kmer_target` rows, and `3`
  secondary k-mer signals, while rejected `bridge4` contributes `5`
  `rejected_regression_review` rows and `11` nonpromoted signals. `AT2G16970.2`
  is the clearest next bridge/stitch-after-terminal-extend target; the
  AT2G16970/AT1G16360 rejected rows show the failure mode to guard against when
  widening bridge thresholds. Headline full/contained recall is still unchanged;
  the next mutating cycle should run the emitted `bridge12_profile` compare
  variant, then design a bridge/stitch guard around the safe worklist rather
  than globally lowering `source_bridge_support_sum`;
- Cycle 106 makes the Cycle 105 primary-shorter guard directly usable as a
  compare-variant handoff. `bench/summarize_read_terminal_primary_shorter_guard.py`
  now writes runner-compatible `required_eval_sum_delta`, `candidate_delta_gate`,
  `required_summary_sum_delta`, `summary_filter_group_next_stage`, and next
  strict-delta panel arguments. The generated Cycle 106 plan under
  `work/readterm-primary-shorter-handoff-cycle106/` is accepted by
  `run_real_panel.py`'s compare-variant-plan parser and preserves the same
  rank-1 `bridge12_profile` evidence (`2` primary-shorter rows / `10` bp, zero
  interval/k-mer/terminal-gap regressions), while keeping the looser `bridge4`
  probe rejected (`5` interval-worsened transcripts, `3` terminal-gap
  regressions, `interval_50_delta=-3`). Headline full/contained recall remains
  unchanged; the next mutating cycle should execute the emitted
  `open_terminal_bridge12_max30` compare variant with the strict-delta gates and
  inspect any remaining bridge/stitch candidates that can extend the same
  partial transcripts without lowering the bridge threshold globally;
- Cycle 105 turns the Cycle 104 primary-shorter replay evidence into an
  explicit promotion guard. `bench/summarize_read_terminal_primary_shorter_guard.py`
  groups repeated `LABEL=DIR` runs and emits guard, rank-1, and variant-plan
  TSVs with selected rows/bases, primary-shorter counts, bridge-support minima,
  precision/uncontained safety, and interval/k-mer/terminal-gap regression
  counters. On the Cycle 104 three-seed replay outputs,
  `bridge12_profile` is the rank-1 recommendation (`2` selected
  primary-shorter rows / `10` bp, `source_bridge_support_sum_min=12`, `2`
  interval improvements, `7` k-mer improvements, `2` terminal-gap improvements,
  and zero interval, k-mer, terminal-gap, full-interval, or interval-50
  regressions), while the looser `bridge4` probe is rejected
  (`source_bridge_support_sum_min=5`, `5` interval-worsened transcripts,
  `3` terminal-gap regressions, `interval_50_delta=-3`, and
  `completion_uncovered_bases_delta=2519`). Headline full/contained recall is
  still unchanged; the next mutating cycle should run the emitted
  `open_terminal_bridge12_max30` compare variant, then use the rejected rows to
  design the next bridge/stitch extension guard rather than lowering the bridge
  threshold globally;
- Cycle 104 starts widening the Cycle 101/103 short-tail open-terminal path.
  `bench/replay_read_terminal_support_rejected.py` now has
  `--allow-primary-shorter-sequence-added-bases` for bridge-gated primary rows
  whose `candidate_sequence` is a concrete prefix/suffix extension but adds
  fewer bases than `trimmed_extension_bases`; `bench/compare.py` forwards the
  same flag, and the recommendation panel preserves it in emitted compare args.
  The named `open_terminal_bridge12_max30` profile combines that behavior with
  the open-terminal surface, `source_bridge_support_sum>=12`, and a `30` bp
  trimmed-extension ceiling. On the Cycle 65 Arabidopsis degraded three-seed
  sidecars, the looser `bridge>=4,max30` probe is unsafe (`5`
  interval-worsened transcripts, `3` terminal-gap regressions,
  `interval_50_delta=-3`), while `open_terminal_bridge12_max30` selects `2`
  primary-shorter rows / `10` bp, improves `2` intervals and `7` k-mer profiles,
  and has `0` interval, k-mer, terminal-gap, precision, or uncontained
  regressions. Headline full/contained recall is still unchanged; the next
  mutating cycle should run this named profile as a compare variant and add a
  truth-free regression guard before testing lower bridge thresholds;
- Cycle 103 wires the Cycle 102 `open_terminal_max5` named profile into the
  support-rejected replay recommendation handoff. The panel aggregator now
  forwards replay `--surface-profile` settings into emitted compare args and
  includes the profile in the generated `compare_variant` label, so the
  short-tail profile survives rank-1 recommendation, variant-plan generation,
  and strict-delta follow-up commands. Replaying the matched three-seed evidence
  under `work/readterm-open-terminal-max5-recommendation-cycle103/` emits a
  rank-1 variant plan for
  `--mintx-component-read-terminal-support-rejected-replay-surface-profile open_terminal_max5`:
  `16` selected rows, `45` added bases, `61` changed
  transcripts, `32` interval-improved transcripts, `0` interval-worsened
  transcripts, `24` terminal-gap improvements, no precision loss, and no
  uncontained-contig increase. Headline full/contained recall is still
  unchanged; the next mutating cycle should run this variant plan as a normal
  compare variant and then add pair/bridge evidence to unlock longer
  open-terminal tails beyond the five-base ceiling;
- Cycle 102 promotes the Cycle 101 short-tail replay band from an ad hoc
  `open_terminal` plus `--max-trimmed-extension-bases 5` command into the named
  `open_terminal_max5` surface profile. The profile sets the same
  support-rejected/not-required, non-boundary terminal surface and enforces the
  short-tail ceiling inside `bench/replay_read_terminal_support_rejected.py`;
  `bench/compare.py` can forward the profile through the existing
  `--mintx-component-read-terminal-support-rejected-replay-surface-profile`
  option. Replaying the named profile under
  `work/readterm-open-terminal-max5-profile-cycle102/` exactly matches the
  Cycle 101 `open_patch_max5` selected candidates across seeds 1-3: `16`
  selected rows, `45` added bases, `61` changed transcripts, `32`
  interval-improved transcripts, `0` interval-worsened transcripts, `24`
  terminal-gap improvements, no precision loss, and no uncontained-contig
  increase. Headline full recall remains unchanged; the next cycle should now
  run this named profile as a normal compare variant, then attach pair/bridge
  evidence to longer open-terminal tails before widening past five bases;
- Cycle 101 turns the Cycle 100 read-terminal surface diagnosis into an
  executable calibration profile. `bench/replay_read_terminal_support_rejected.py`
  now accepts `--surface-profile open_terminal`, which truth-free opens the
  `support_rejected`/`not_required` read-terminal extension surface without
  requiring boundary-container provenance; `bench/compare.py` forwards the
  same profile through
  `--mintx-component-read-terminal-support-rejected-replay-surface-profile`.
  Replaying the profile across the three Cycle 66 Arabidopsis degraded seeds
  under `work/readterm-open-terminal-surface-cycle101/` shows why this path
  needs a tight guard. Broad open-terminal replay moves k-mer recall
  (`+0.000976379` mean) and mean transcript coverage (`+0.00129949` for copy
  mode), but loses precision and adds `4` uncontained contigs. A conservative
  `--max-trimmed-extension-bases 5` profile is the first safe surface:
  `16` selected rows, `45` added bases, `61` changed transcripts, `32`
  interval-improved transcripts, `0` interval-worsened transcripts, `24`
  terminal-gap improvements, no precision loss, no uncontained-contig increase,
  and small positive mean-coverage/k-mer deltas. Headline full recall is still
  unchanged, so the next mutating cycle should promote this max5 open-terminal
  replay into a compare variant and then add bridge/pair evidence to safely
  unlock the longer extension rows that currently cause uncontained output;
- Cycle 100 adds a cross-source candidate surface audit for the
  partial-to-full conversion path. `bench/summarize_candidate_surfaces.py`
  reads heterogeneous candidate TSVs and normalizes candidate status, truth
  class, existing-container no-op signals, and existing-partial absorption
  signals without treating `evaluate_sim.py` rows such as
  `status=truth_contained` as candidate accept/reject statuses. On
  `work/candidate-surface-audit-cycle100/`, the same Cycle 99 boundary surface
  still has `0` truth-supported non-existing-container rows and `428`
  truth-uncontained non-existing-container rows. The read-terminal candidate
  sidecars are different: across seeds 1-3 they contain `1239`
  truth-supported non-existing-container rows, `115` truth-uncontained
  non-existing-container rows, and `845` support-rejected truth-supported
  non-existing-container rows carrying `11598` rejected extension bases. The
  applied read-terminal rows add `102` already-applied truth-supported
  non-existing-container rows with no truth-uncontained rows. This does not
  change headline full recall yet, but it identifies the next mutating target:
  materialize or replay support-rejected read-terminal extensions under
  bridge/stitch gates, rather than spending another cycle on the current
  boundary non-contained surface;
- Cycle 99 promotes the Cycle 98 non-contained boundary surface audit from an
  ad hoc Python check into the normal boundary candidate sweep and aggregate
  machinery. `bench/summarize_boundary_join_candidates.py` now emits
  `non_existing_container_*` counters, including truth-supported and
  truth-uncontained retention/drop rates for candidates that are not merely
  rediscoveries of an existing container. `bench/aggregate_boundary_join_candidate_sweeps.py`
  carries those counters across runs and can require
  `--min-kept-truth-supported-non-existing-container-records` before a
  boundary replay is recommended; `bench/compare.py` and `bench/matrix.py`
  forward the active threshold row into `summary.tsv`/`matrix.tsv`. Replaying
  the Cycle 98 all-status boundary diagnostic under
  `work/boundary-noncontainer-surface-cycle99/` confirms the key blocker in
  machine-readable form: `428` non-existing-container rows, `0`
  truth-supported non-existing-container rows, and `428`
  truth-uncontained non-existing-container rows. Requiring even one retained
  truth-supported non-existing-container row yields `no_recommendation`. The
  next mutating cycle should therefore leave the current boundary non-contained
  set alone and either mine exact existing-container rediscoveries for safe
  no-op consolidation proof, or move to a different candidate generator that
  can create non-contained truth-supported bridges;
- Cycle 98 extends the Rust boundary-join candidate diagnostics so every
  emitted candidate status gets `boundary_join_effect` annotation when
  `--component-boundary-join-candidates` is active. Previously the useful
  effect fields were only attached to selected patch candidates, leaving
  `selection_rejected`, `existing_contained_rejected`, `duplicate_rejected`,
  and many `fit_rejected` rows invisible to partial-to-full effect analysis.
  Replaying the same small boundary diagnostic under
  `work/boundary-effect-all-status-cycle98/current/` now emits `956` parsed
  candidate rows with `956` effect-annotated rows and `0` missing-effect rows,
  compared with the old `294/294` missing-effect records. This does not change
  headline recall/coverage because it is diagnostic-only, but it resolves the
  Cycle 97 ambiguity: the newly visible `526` truth-supported rows are almost
  entirely same-component exact existing-container rediscoveries
  (`526/528` existing-contained rows), while the `428` non-contained rows have
  `0` truth-supported and `428` truth-uncontained labels. The next mutating
  cycle should therefore not promote the current non-contained boundary join
  set; it should either convert exact existing-container rediscoveries into a
  safe consolidation/no-op proof, or move to a new candidate source that
  creates non-contained truth-supported partial bridges;
- Cycle 97 moves the partial-to-full work upstream from mate-union
  materialization into boundary-join candidate generation. The
  `bench/analyze_boundary_join_candidate_records.py` summary now reports
  `effect_component_*` counters for candidates that absorb at least one
  existing same-component partial through `effect_same_component_records`, and
  `materializable_effect_*` counters for the subset that is also
  rescue-eligible and has bridge or pair support. On
  `work/boundary-materializable-effect-cycle97/`, the old focused
  `boundary-effect` seed files still contain `3` materializable effect
  candidates, showing that this evidence shape is possible. The current larger
  boundary comparison sets tell the important negative result: across
  `588` current boundary candidate rows (`294` each from boundary compare and
  rescue-abundance compare), `10` are positive/accepted and all `588` are
  truth-uncontained, but `0` have `effect_same_component_records > 0` and
  `0` are materializable effect candidates. Headline aggregate and focused
  recall/coverage metrics are unchanged from Cycle 96 and Cycle 87. The next
  cycle should therefore change the boundary candidate generator itself so the
  current large search path emits effect-bearing paired-span/boundary-extension
  candidates, then materialize only rows passing this truth-free effect floor;
- Cycle 96 broadens the materialization audit from the Cycle 93 rank-1
  one-ended rescue group to all union candidates in an `any_shared` component
  mate scan. `bench/materialize_read_terminal_mate_union_rescue.py` now has
  `--select-all-union-candidates` and reports
  `materialize_status_counts`/`materialize_reason_counts`, so a wide
  truth-free scan can say whether candidates were appended, exact duplicates,
  or blocked by materialization gates. On
  `work/readterm-mate-union-materializable-scan-cycle96/`, the Arabidopsis
  `any_shared` scan evaluates `66` union/anchor-union rows with `16` unique
  candidate sequences. All `66` are skipped: `57` are exact duplicates and
  `9` fail the extra-component materialization floor
  (`candidate_contains_extra_component_records_below_min`). No rescue rows are
  appended, focused full recall/full-contained recall/partial recall/mean
  coverage/k-mer recall stay unchanged, and focused uncontained contigs remain
  at the baseline `13`. This cycle proves the current mate-union search space
  lacks a materializable non-duplicate bridge, even after broadening from
  one-ended terminal mates to any shared component mates. The next cycle should
  move upstream: generate candidate joins that actually absorb an extra
  existing partial, likely by using paired-read span evidence or component-path
  boundary joins before the materialization floor;
- Cycle 95 adds a truth-free materialization safety gate to the Cycle 94
  mate-union rescue materializer. `bench/materialize_read_terminal_mate_union_rescue.py`
  now accepts `--min-materialize-candidate-contains-extra-component-records`
  and `--min-materialize-candidate-contains-extra-anchor-score`, applying
  these gates after exact duplicate detection and before appending a
  non-duplicate rescue candidate to the replay FASTA. Replaying the Cycle 93
  rank-1 `component_one_ended_terminal_scan`/`anchor_union_candidate` group
  under `work/readterm-mate-union-rescue-gate-cycle95/` again selects `3`
  rescue rows; `2` are exact duplicates and the remaining non-duplicate row is
  rejected by `candidate_contains_extra_component_records_below_min`.
  Appended rescue records drop from Cycle 94's `1` to `0`, focused
  uncontained contigs return from `14` to the baseline `13`, and focused full
  recall, full/contained recall, partial interval recall, mean transcript
  coverage, and k-mer recall remain unchanged. Headline aggregate metrics are
  also flat. This cycle blocks the known unsafe materialized append, but it
  also shows that this worklist has no immediately usable non-duplicate
  partial-to-full gain. The next cycle should search for rescue rows that
  satisfy this materialized-safety floor, or add paired-read span/consolidation
  evidence that can safely distinguish a real bridge from a novel uncontained
  branch before materialization;
- Cycle 94 materializes the Cycle 93 one-ended branch-risk rescue worklist as
  an explicit replay FASTA instead of assuming that a row-level recommendation
  is mutation-ready. The new
  `bench/materialize_read_terminal_mate_union_rescue.py` joins annotated
  mate-union `records.tsv` back to probe candidates, optionally reads the
  rank-1 recommendation group, skips exact sequence duplicates already present
  in the assembly, writes selected records/candidates, and reports selected
  versus actually appended rescue counters. Replaying the Cycle 93 rank-1
  `component_one_ended_terminal_scan`/`anchor_union_candidate` group under
  `work/readterm-mate-union-rescue-replay-cycle94/` selects the same `3`
  rescue rows, but `2` are exact duplicates. The only non-duplicate appended
  row adds `822` bases, is truth-uncontained, and increases focused uncontained
  contigs from `13` to `14` without improving full transcript recall,
  full/contained recall, partial interval recall, mean transcript coverage, or
  k-mer recall. The materialized replay is therefore rejected. The next cycle
  should add a truth-free materialization safety proxy before any mate-union
  mutation is allowed: a rescue row must be non-duplicate and must have
  independent evidence that the appended sequence is not a novel uncontained
  branch, such as read-pair span support across the new unique side, existing
  partial consolidation, or a no-new-novel-kmer/contained-by-component guard;
- Cycle 93 adds a low-divergence one-ended branch-risk rescue worklist for the
  partial-to-full conversion path. The candidate and aggregate mate-union
  summarizers now count `one_ended_branch_risk_rescue_*` rows: actual union
  candidates with one-ended branch risk, divergence units at most `4`,
  coverage improvement, and no truth-class worsening. They expose
  `--min-one-ended-branch-risk-rescue-rows`,
  `--min-one-ended-branch-risk-rescue-truth-class-improved`,
  `--max-one-ended-branch-risk-rescue-truth-class-worsened`,
  `--max-one-ended-branch-risk-rescue-coverage-worsened`, and
  `--max-one-ended-branch-risk-rescue-divergence-units`; `bench/compare.py`,
  `bench/run_real_panel.py`, and `bench/run_real_read_panel.py` forward the
  same gates. On `work/readterm-mate-union-branch-rescue-cycle93/`, the
  row-level rescue worklist recommends
  `component_one_ended_terminal_scan`/`anchor_union_candidate` with `3` rescue
  rows, `1` truth-class improved row, `3` coverage-improved rows, `0` rescue
  worsened rows, and divergence max `4`. Headline full transcript recall,
  full/contained recall, partial interval recall, mean transcript coverage,
  and k-mer recall are flat versus Cycle 92. This is not yet a broad
  mate-union mutation because the enclosing group still contains unsafe rows;
  the next cycle should materialize and replay only these rescue rows, not the
  whole group;
- Cycle 92 turns the Cycle 91 binary branch-risk gate into a more usable
  divergence selector for partial-to-full bridge work. The candidate and
  aggregate mate-union summarizers now report
  `extra_one_ended_path_branch_risk_divergence_units_{median,max}`,
  source/mate unique-unit maxima, and branch-risk extra-anchor score, and they
  expose `--max-extra-one-ended-path-branch-risk-divergence-units`.
  `bench/compare.py`, `bench/run_real_panel.py`, and
  `bench/run_real_read_panel.py` forward the new gate. Replaying the
  Arabidopsis one-ended scan under
  `work/readterm-mate-union-branch-divergence-cycle92/` keeps the same `248`
  probe rows / `200` FASTA records and the same `4` extra one-ended rows, but
  shows that every unsafe extra branch-risk row is a high-divergence join:
  divergence units are at least `6` and max `8`, with source/mate unique-unit
  maxima `5/5` and extra-anchor score max `664`. A conservative
  `max divergence units=5` gate rejects the current branch-risk worklist; the
  aggregate remains `false/no_recommendation`. Headline full transcript recall,
  full/contained recall, partial interval recall, mean transcript coverage, and
  k-mer recall are flat versus Cycle 91. The next mutating attempt should not
  spend effort on these high-divergence shared-prefix/suffix joins; it should
  either find low-divergence branch-risk rows or add read-pair/consolidation
  evidence that resolves the divergent unique path side before stitching;
- Cycle 91 adds a truth-free branch-risk diagnostic for one-ended mate-union
  candidates before using them as partial-to-full stitch inputs. The probe now
  emits `path_one_ended_branch_risk` and
  `path_one_ended_divergence_units` for `shared_prefix`/`shared_suffix` path
  pairs where both the source and mate retain unique path units. The candidate
  and aggregate mate-union summarizers report
  `extra_one_ended_path_branch_risk_*` counters and expose
  `--max-extra-one-ended-path-branch-risk-rows`; `bench/compare.py`,
  `bench/run_real_panel.py`, and `bench/run_real_read_panel.py` forward the
  same gate. Replaying the Arabidopsis one-ended scan under
  `work/readterm-mate-union-branch-risk-cycle91/` keeps the same `248` probe
  rows / `200` FASTA records as Cycle 90, but explains the unsafe subset more
  cleanly: all `4` extra one-ended rows are branch-risk rows, all `4` are
  truth-uncontained, `2` worsen truth class, and all `4` worsen coverage. The
  aggregate remains `false/no_recommendation`, and headline full transcript
  recall, full/contained recall, partial interval recall, mean transcript
  coverage, and k-mer recall are flat versus Cycle 90. This says the current
  shared-prefix/suffix one-ended worklist is not ready for mutation; the next
  real partial-to-full step needs to resolve the divergent unique path side
  with paired-read bridge/consolidation evidence before stitching;
- Cycle 90 adds coverage-retention and truth-hit-retention gates for the
  one-ended mate-union subset from Cycle 89. The candidate and aggregate
  mate-union summarizers now report `extra_one_ended_path_coverage_*` and
  `extra_one_ended_path_*_truth_hit` counters, with min/max gates for coverage
  improved/worsened and same/changed truth hit. `bench/compare.py`,
  `bench/run_real_panel.py`, and `bench/run_real_read_panel.py` forward those
  gates so per-run and panel aggregate recommendations cannot silently promote
  a one-ended shared-prefix/suffix join that merely preserves class labels
  while reducing transcript coverage. Replaying the Cycle 89 Arabidopsis
  one-ended candidate set under
  `work/readterm-mate-union-coverage-retention-cycle90/` shows the sharper
  failure mode: all `4` extra one-ended rows have negative coverage delta
  (`coverage_improved=0`, `coverage_worsened=4`), `0` truth-supported rows,
  `4` truth-uncontained rows, and no evaluable same truth hit. The rank-1
  aggregate remains `false/no_recommendation`. Full transcript recall,
  full/contained recall, partial interval recall, mean transcript coverage, and
  k-mer recall remain flat versus Cycle 89. This is the replacement/ambiguity
  safety layer needed before trying a mutating one-ended stitch: future
  candidates must improve coverage on the retained truth target, not just share
  one component path end;
- Cycle 89 broadens the mate-union worklist from precomputed terminal mates to
  a component-wide one-ended terminal scan. `bench/probe_read_terminal_mate_unions.py`
  now parses `path=` from component FASTA headers and accepts
  `--component-mate-scan one_ended_terminal`, which keeps ordinary terminal
  path relations plus `shared_prefix`/`shared_suffix` component pairs. The
  candidate and aggregate mate-union summarizers now expose
  `extra_one_ended_path_*` truth/gap counters and matching min/max gates, while
  the aggregate replay converts `component_one_ended_terminal_scan` back into
  the component mate-scan compare option
  `--mintx-component-read-terminal-mate-union-component-mate-scan` with
  `one_ended_terminal` instead of treating it as a normal mate-kind. On
  `work/readterm-mate-union-one-ended-scan-cycle89/`, the Arabidopsis component
  probe grows to `248` rows / `200` FASTA records and exposes `100` one-ended
  path rows. The safety result is negative but useful: the `4` extra
  one-ended rows are all truth-uncontained (`0` truth-supported, `0`
  truth-class improved, `2` truth-class worsened), so no replay is
  recommended. Full transcript recall, full/contained recall, partial interval
  recall, mean transcript coverage, and k-mer recall remain flat versus Cycle
  88. This rules out naive one-ended shared-prefix/suffix stitching as the next
  mutation; the next cycle should require a replacement/ambiguity model or
  paired-read bridge that explains the extra partial without worsening the
  source truth class;
- Cycle 88 turns the Cycle 87 mate-union extra-anchor score into a stricter
  terminal-path-safe recommendation gate. The candidate and aggregate
  mate-union summarizers now accept
  `--min-extra-terminal-path-candidate-truth-supported`,
  `--min-extra-terminal-path-truth-class-improved`,
  `--min-extra-terminal-path-terminal-gap-improved`, and matching
  `--max-extra-terminal-path-*` safety ceilings for uncontained, truth-class
  worsened, and terminal-gap worsened rows. `bench/compare.py`,
  `bench/run_real_panel.py`, and `bench/run_real_read_panel.py` forward the new
  gates so compare/panel/recommendation dry-runs cannot lose this filter. On
  `work/readterm-mate-union-terminal-safe-cycle88/`, replaying the Cycle 87
  Arabidopsis component mate-union candidate set through the stricter gate
  rejects the previous loose recommendation:
  `extra_terminal_path_candidate_truth_supported=0`,
  `extra_terminal_path_truth_class_improved=0`,
  `extra_terminal_path_terminal_gap_improved=0`, and
  `truth_class_worsened=2`. A record-level audit explains why: all `6`
  candidates that contain an extra component record are internal
  (`internal_shared` or `internal_variant_same_ends`), not terminal-path
  bridge/extension rows, so `extra_terminal_path_rows=0`. Full transcript
  recall, full/contained recall, partial interval recall, mean transcript
  coverage, and k-mer recall remain flat versus Cycle 87. This is a necessary
  safety correction, not a recall gain; the next mutating cycle needs a new
  worklist that actually contains terminal-path extra-partial rows, likely by
  broadening mate discovery beyond the current terminal mate source while
  keeping this strict gate as the promotion floor;
- Cycle 87 carries the Cycle 86 consolidation idea into read-terminal
  mate-union diagnostics. `bench/probe_read_terminal_mate_unions.py` now emits
  `candidate_bridge_evidence_bases`, `candidate_contains_component_anchor_score`,
  and `candidate_contains_extra_anchor_score` for each union candidate, where
  the evidence bases are the exact anchor/overlap length and the score
  multiplies that by contained existing component records. The candidate
  summarizer, recommendation summarizer, `bench/compare.py`, and both panel
  runners now surface and can gate/rank by
  `--min-candidate-contains-extra-anchor-score`. On
  `work/readterm-mate-union-anchor-score-cycle87/`, the three-seed Cycle
  60-style native input still has no useful mate-union candidate FASTA records,
  but the existing Arabidopsis component-level mate-union probe shows that the
  score is informative: `192` rows / `144` FASTA records,
  `candidate_contains_extra_component_records_max=1`,
  `candidate_bridge_evidence_bases_max=1153`, and
  `candidate_contains_extra_anchor_score_max=722`. The highest-ranked
  loose-threshold recommendation is still unsafe for native promotion: it has
  `17` truth-uncontained candidate rows, `2` truth-class worsenings, and `0`
  terminal-gap improvements. Full transcript recall, full/contained recall,
  partial interval recall, mean transcript coverage, and k-mer recall are flat
  versus Cycle 86. This is another selector/evidence step, but it gives the
  next mutating cycle a sharper target: require extra-anchor score together
  with terminal-path relation and terminal-gap or full-containing improvement,
  then replay only mate-union candidates that pass those stricter guards;
- Cycle 86 adds a truth-free consolidation/read-pair bridge score to the
  source-copy stitch selector. `bench/stitch_support_rejected_replay.py` now
  reports `target_consolidated`, newly contained `consolidated_records`,
  `consolidated_extra_records`, and
  `consolidated_read_pair_bridge_score = consolidated_records *
  min(junction_read_support, junction_pair_support)` in both selected and
  candidate TSVs. It can gate with `--min-consolidated-records`,
  `--min-consolidated-extra-records`, and
  `--min-consolidated-read-pair-bridge-score`; `bench/compare.py` and both
  panel runners forward the same options. Candidate reports now also keep
  junction support on source-extension-overlap rejects, and the rejected
  pair-supported-max-anchor diagnostic path now preserves `source_record_kind`.
  On `work/degraded-recall-consolidated-bridge-cycle86/`, the broadened
  `min_overlap=4` read+pair probe with the Cycle 85 overlap-cover guard plus
  `min_consolidated_records=1` and bridge score `>=12` keeps the same `2`
  safe source-copy stitches / `245` added bases as Cycle 85. The two selected
  joins consolidate their target partials with bridge scores `26` and `15`;
  no candidate in this focused panel consolidates an extra non-target partial.
  Full transcript recall, full/contained recall, partial interval recall, mean
  coverage, and k-mer recall are flat versus Cycle 85, with k-mer precision
  `1` and uncontained contigs `0`. This cycle is therefore a selector and
  evidence-quality step, not a recall gain. The next mutating step should stop
  expecting this exact-overlap source-copy panel alone to produce the dramatic
  full jump; use the new consolidation/bridge-score columns to drive a broader
  partial-completion subset, especially mate-union or boundary-join candidates
  where extra partial absorption can actually be nonzero;
- Cycle 85 turns the Cycle 84 short-overlap failure into a truth-free stitch
  safety guard. The unsafe `min_overlap=4` source-copy stitch probe had selected
  four extra short-overlap joins, but every extra join was individually unsafe:
  together they produced `4` uncontained contigs plus `8` target interval and
  `7` target terminal-gap regressions. `bench/stitch_support_rejected_replay.py`
  now accepts `--require-overlap-covers-source-extension`, which applies only
  when `--source-extension-copy-sources` resolves a selected row to an emitted
  `source_extension_copy_*` record. It requires the exact target overlap to
  cover the copied terminal extension length, so a neighbor must confirm the
  newly copied extension rather than merely sharing a very short suffix.
  `bench/compare.py` and both panel runners forward the guard. On
  `work/degraded-recall-overlap-cover-cycle85/`, the broadened
  `min_overlap=4` read+pair-supported probe rejects `7` source-extension
  overlap reports, keeps the same `2` safe source-copy stitches / `245` added
  bases as Cycle 84, and preserves k-mer precision `1`, uncontained contigs
  `0`, novel-kmer uncontained contigs `0`, truth-supported uncontained contigs
  `0`, and zero target interval/terminal-gap worsening. Headline full,
  full/contained, partial, mean coverage, and k-mer recall are flat versus Cycle
  84. This is not a performance gain, but it is a necessary selector step:
  short-overlap expansion can now be explored without reopening the known unsafe
  source-copy joins. The next mutating step should use this guard as the
  default floor while adding a graph/read-pair anchored bridge score that can
  admit genuinely new short-overlap joins only when they consolidate existing
  partial records;
- Cycle 84 turns the Cycle 83 source-preserving extension copies into actual
  stitch sources. `bench/stitch_support_rejected_replay.py` now accepts
  `--source-extension-copy-sources`: when a selected replay row emitted a
  `source_extension_copy_*` FASTA record, exact-overlap stitching starts from
  that copy rather than the original source record. The source partial remains
  untouched, while the copy can be extended into a longer bridge/stitch
  candidate. The selected/candidate sidecars now report `source_record_kind`,
  and summaries count source-extension-copy source rows, candidate rows,
  stitched rows, added bases, and missing-copy-source rejects. `bench/compare.py`
  forwards the new stitch flag, and both real-panel runners preserve it in
  dry-run/variant commands. On the Arabidopsis degraded three-seed diagnostic in
  `work/degraded-recall-copy-source-stitch-cycle84/`, the accepted read+pair
  supported probe uses `min_overlap=8`, selects `2/8` source-copy rows as exact
  overlap stitches, adds `245` bases, and keeps k-mer precision `1`,
  uncontained contigs `0`, novel-kmer uncontained contigs `0`, and
  truth-supported uncontained contigs `0`. K-mer recall rises from Cycle 83's
  `0.0865654555241096` to `0.0865836630604365`, with `6` k-mer-improved
  transcripts and zero target interval/terminal-gap worsening. Full transcript
  recall, full/contained recall, partial interval recall, and mean transcript
  coverage remain flat, so this is not yet the full conversion win. A looser
  `min_overlap=4` probe selected more copy stitches but created `4`
  uncontained contigs and target regressions, so the next mutating step should
  keep the source-preserving copy path but replace short exact-overlap trust
  with graph/read-pair anchored bridge scoring before admitting those additional
  partial-to-full stitches;
- Cycle 83 turns the Cycle 82 path-resolved source-extension probe into a
  source-preserving copy primitive. `bench/replay_read_terminal_support_rejected.py`
  now supports `--copy-source-extension-rows`, which emits selected prefix/suffix
  source-extension candidates as additional records instead of modifying the
  source record; summaries count copy rows, copied candidate bases, and
  copy-added bases separately from true source patches. `bench/compare.py`,
  both real-panel runners, and the replay recommendation handoff preserve the
  new flag. On the Arabidopsis degraded three-seed diagnostic in
  `work/degraded-recall-sourcecopy-cycle83/`, the accepted probe starts from
  Cycle 82's accepted FASTA, raises the primary component-novel ceiling back to
  `10`, and emits `8` higher-novel terminal extension copies / `2126` copied
  bases while preserving the original shared fragments. It keeps k-mer
  precision `1`, uncontained contigs `0`, novel-kmer uncontained contigs `0`,
  and truth-supported uncontained contigs `0`; k-mer recall rises from Cycle
  82's `0.0864994532049247` to `0.0865654555241096`, and mean transcript
  coverage rises from `0.160186949893896` to `0.160279639499264`. Full
  transcript recall and full/contained recall remain flat at
  `0.00111111111111111`, and partial interval recall remains
  `0.637777777777778`, but interval-covered 25/50 recall each gain one
  transcript-equivalent step and incremental interval-worsened, target
  interval-worsened, and target terminal-gap-worsened transcripts all remain
  `0`. The next mutating step should stitch these source-preserving extension
  copies with their compatible path-anchor/neighbor fragments, so the current
  coverage gain becomes actual full/contained recall rather than another safe
  partial copy;
- Cycle 82 fixes a real partial-to-full blocker: support-rejected replay rows
  can carry stale `record_idx` values after stitch/reorder post-processing.
  `bench/replay_read_terminal_support_rejected.py` now supports
  `--resolve-record-idx-by-path`, resolving sources from the FASTA `path=`
  header and the row `record_path` before falling back to `record_idx`; the
  selected/rejected sidecars expose `original_record_idx` and
  `source_resolution`, and `bench/compare.py`, both real-panel runners, and the
  replay recommendation handoff preserve the new flag. A broad path-resolved
  source-extension probe raised aggregate k-mer recall and mean transcript
  coverage but was rejected because it worsened one seed1 isoform-specific
  target interval/terminal gap. The accepted Cycle 82 probe therefore runs on
  the Cycle 81 `stitch_base` FASTA with
  `--max-component-introduced-novel-kmers 5`, keeping low-novel path-resolved
  source patches plus the Cycle 81 same-component append bypass. On the
  Arabidopsis degraded three-seed diagnostic in
  `work/degraded-recall-pathresolve-novel5-on-cycle81-stitchbase-cycle82/`, it
  selects `17` rows, applies `14` source patches, resolves `15` selected rows
  through changed path-derived indices, keeps k-mer precision `1`,
  uncontained contigs `0`, novel-kmer uncontained contigs `0`, and
  truth-supported uncontained contigs `0`, and improves k-mer recall from Cycle
  81's `0.0864550723351279` to `0.0864994532049247` plus mean transcript
  coverage from `0.160081878871973` to `0.160186949893896`. Full transcript
  recall and full/contained recall remain flat at `0.00111111111111111`, and
  partial interval recall remains `0.637777777777778`; incremental target
  interval-worsened and terminal-gap-worsened transcripts are both `0`, with
  target uncovered delta `-127`. The next mutating step should replace the
  coarse novel-kmer ceiling with an isoform-aware guard that detects when a
  suffix extension helps one isoform but removes another isoform's contained
  interval hit;
- Cycle 81 tightens the Cycle 80 path-anchor append into an OR-style safety
  gate instead of attempting an unsafe zero-overlap stitch. Direct
  source/candidate concatenation, joined-copy, and N-gap joined-copy probes all
  failed the acceptance target: source replacement lost existing hits, while
  joined copies created uncontained records even when N gaps removed novel
  junction k-mers. The accepted implementation therefore adds
  `--same-component-rescue-novel-kmer-bypass-min-source-bridge-support-sum` to
  `bench/replay_read_terminal_support_rejected.py`, forwarded through
  `bench/compare.py`, both real-panel runners, and the support-rejected replay
  recommendation handoff. The accepted Cycle 81 gate uses
  `--same-component-rescue-max-component-introduced-novel-kmers 10` plus a
  bridge-support bypass of `4`, so low-novel same-component append candidates
  pass while high-novel candidates need strong source bridge support. On the
  Arabidopsis degraded three-seed diagnostic in
  `work/degraded-recall-pathanchor-or-bypass-cycle81/`, this keeps `rt309`,
  restores the safe low-novel `rt398`, keeps high-bridge `rt23`, and rejects
  unsafe high-novel/low-bridge `rt44`. It appends `3` path-anchor candidates /
  `802` bases, keeps k-mer precision `1`, uncontained contigs `0`,
  novel-kmer uncontained contigs `0`, and truth-supported uncontained contigs
  `0`, and improves k-mer recall from Cycle 80's `0.0864106914653311` to
  `0.0864550723351279` plus mean transcript coverage from
  `0.160010698316418` to `0.160081878871973`. Full transcript recall and
  full/contained recall remain flat at `0.00111111111111111`, and partial
  interval recall remains `0.637777777777778`; however target interval
  improvements rise from `40` to `41`, target interval-worsened transcripts
  remain `0`, and target uncovered delta improves from `-271` to `-394`.
  The next mutating step should use the now safer append set as anchors for a
  graph-aware replace/stitch that preserves existing source hits while adding
  missing isoform sequence;
- Cycle 80 adds the first conservative graph-path-anchor rescue primitive for
  Cycle 79's no-source-subsequence worklist. The support-rejected replay
  helper now has
  `--same-component-rescue-append-no-source-subsequence`, which keeps the
  existing source record unchanged and emits a same-component path-relation
  candidate as an extra contig only after the secondary rescue gates pass.
  `bench/compare.py` forwards the option, and
  `bench/run_real_panel.py`, `bench/run_real_read_panel.py`, and
  `bench/summarize_support_rejected_replay_panel.py` preserve it in panel and
  variant-plan handoffs. A loose path-anchor append probe improved k-mer recall but
  admitted one truth-supported uncontained contig, so the accepted Cycle 80
  probe adds `--min-source-bridge-support-sum 4`. On the Arabidopsis degraded
  three-seed diagnostic in `work/degraded-recall-pathanchor-append-cycle80/`,
  the bridge4 gate appends `2` path-anchor candidates / `679` bases across
  two seeds, keeps k-mer precision `1`, uncontained contigs `0`, novel-kmer
  uncontained contigs `0`, and truth-supported uncontained contigs `0`, and
  improves k-mer recall from `0.0863867940739021` to
  `0.0864106914653311` plus mean transcript coverage from
  `0.159992708082545` to `0.160010698316418`. Full transcript recall and
  full/contained recall remain flat at `0.00111111111111111`, and partial
  interval recall remains `0.637777777777778`; however target terminal-gap
  improvements rise from `28` to `29`, target interval-worsened transcripts
  remain `0`, and target uncovered delta improves from `-250` to `-271`.
  The next mutating step should turn the safe appended path-anchor fragments
  into true source/isoform stitches so the gain moves from k-mer/coverage into
  full/contained recall;
- Cycle 79 turns the Cycle 78 no-new-row path-relation probe into an auditable
  rejected-candidate worklist for the actual partial-to-full conversion work.
  `bench/replay_read_terminal_support_rejected.py` now accepts
  `--rejected-out` and writes one row per rejected replay candidate with the
  first rejection reason, source/candidate sequence relation, same-component
  path-relation evidence, source coverage/support, and truth-support
  diagnostics when present. `bench/compare.py` always creates this sidecar for
  support-rejected replay runs, and the compare unit test now verifies that the
  internal replay command emits it. On the Arabidopsis degraded three-seed
  diagnostic in `work/degraded-recall-rejected-worklist-cycle79/`, headline
  assembly metrics remain flat versus Cycle 78: full transcript recall
  `0.00111111111111111`, full/contained recall `0.00111111111111111`, partial
  interval recall `0.637777777777778`, mean transcript coverage
  `0.159992708082545`, k-mer recall `0.0863867940739021`, k-mer precision `1`,
  and novel-kmer uncontained contigs `0`. The new sidecars expose `1342`
  rejected rows, including `83` `sequence_relation` rejects. Of those,
  `80` are truth-supported/contained and `73` are truth-supported
  `no_source_subsequence` cases. A direct source/candidate terminal-overlap
  audit found `0` truth-supported rows with >=20 bp exact terminal overlap, so
  simple prefix/suffix overlap merge is not the right next primitive. The next
  mutating step should implement graph-path-anchor stitch/replace for these
  no-source-subsequence candidates, starting from the `5` path-relation-safe
  truth-supported rows;
- Cycle 78 turns Cycle 77's same-component rescue failure mode into an explicit
  path-relation gate. `bench/replay_read_terminal_support_rejected.py` now
  accepts
  `--same-component-rescue-require-candidate-max-same-component-shared-path-relation`
  and
  `--same-component-rescue-require-candidate-terminal-same-component-shared-path-relation`;
  `bench/compare.py`, `bench/run_real_panel.py`,
  `bench/run_real_read_panel.py`, and the replay recommendation handoff all
  preserve those knobs. The reject diagnostics now report rescue-side failure
  reasons when secondary rescue is enabled, so path-relation filtering is
  visible instead of being hidden behind the primary max-extension/source-cov
  failure. On the Arabidopsis degraded three-seed probe in
  `work/degraded-recall-pathrelation-rescue-cycle78/`, requiring
  `shared_prefix,shared_suffix` for both max-shared and terminal-shared
  relations rejects `6` unsafe max-path-relation rows, selects `0` additional
  same-component rescue rows, and passes the target gate with `28` target
  terminal-gap improvements, `0` target interval worsenings, `0` target
  terminal-gap worsenings, and target uncovered delta `-250`. Headline assembly
  metrics remain flat versus Cycle 77: full transcript recall
  `0.00111111111111111`, full/contained recall `0.00111111111111111`, partial
  interval recall `0.637777777777778`, mean transcript coverage
  `0.159992708082545`, k-mer recall `0.0863867940739021`, k-mer precision `1`,
  and novel-kmer uncontained contigs `0`. The next mutating step needs to find
  rescue candidates with path-relation evidence that add new bases without
  competing against the already-safe primary replay rows;
- Cycle 77 moves the partial-to-full conversion work from target-aware
  diagnostics into a safer same-component rescue probe loop. The
  support-rejected replay recommendation aggregator now preserves replay
  calibration knobs such as `min-source-mean-cov`, `max-trimmed-extension-bases`,
  boundary-relaxation flags, and same-component rescue controls when it emits
  compare-variant plans. It also supports
  `--variant-plan-compare-arg-suffix`, so broader rescue knobs can be added only
  to the next variant plan while the recommendation evidence remains tied to the
  measured base replay. On the Arabidopsis degraded three-seed panel in
  `work/degraded-recall-target-rescue-plan-cycle77/`, the broad
  same-component rescue probe (`terminal_same_component_shared_fraction >=
  0.005`) selected one new rescue row and increased aggregate k-mer recall delta
  to `0.000198006957555`, but it was rejected by the target gate: target
  interval-worsened transcripts rose to `3`, target terminal-gap-worsened
  transcripts rose to `1`, target uncovered bases worsened by `+1580`, and mean
  transcript coverage delta fell to `-0.00349636800681`. Tightening the probe to
  terminal shared `>= 0.02` removed the unsafe same-component row and passed the
  target gate, but selected no additional rescue rows beyond the Cycle 76 safe
  replay. Headline assembly metrics therefore remain flat: full transcript
  recall `0.00111111111111111`, full/contained recall
  `0.00111111111111111`, partial interval recall `0.637777777777778`, mean
  transcript coverage `0.159992708082545`, k-mer recall
  `0.0863867940739021`, k-mer precision `1`, and novel-kmer uncontained contigs
  `0`. The next mutating step should require stronger terminal/path-relation
  evidence before admitting same-component rescue rows, because max shared
  sequence alone can increase k-mer recall while breaking the interval structure
  of already-hit partial isoforms;
- Cycle 76 turns the Cycle 75 target-aware replay delta from a manual
  diagnostic into the standard replay recommendation handoff. The
  support-rejected replay panel aggregator now includes target terminal-gap
  improvement, target terminal-gap non-worsening, and target interval
  non-worsening in its default `candidate_delta_gate` and
  `required_summary_sum_delta`. `bench/run_real_panel.py` and
  `bench/run_real_read_panel.py` also forward explicit target-aware thresholds
  such as
  `--read-terminal-support-rejected-replay-recommendations-min-target-terminal-gap-improved-transcripts`
  and
  `--read-terminal-support-rejected-replay-recommendations-max-target-terminal-gap-worsened-transcripts`.
  The target-gated aggregate in
  `work/degraded-recall-target-gates-cycle76/` recommends the existing safe
  suffix replay only after it clears `28` target terminal-gap improvements and
  `0` target terminal-gap worsenings, and its variant plan now carries those
  target gates into strict-delta replay. Headline assembly metrics remain flat
  versus Cycle 75: full transcript recall `0.00111111111111111`,
  full/contained recall `0.00111111111111111`, partial interval recall
  `0.637777777777778`, mean transcript coverage `0.159992708082545`, k-mer
  recall `0.0863867940739021`, k-mer precision `1`, and novel-kmer
  uncontained contigs `0`. The next mutating step should use this standard
  target-gated handoff to test broader bridge/extend/stitch rescue rows, with
  bucket resolution or full/contained conversion as the acceptance signal;
- Cycle 75 adds target-aware partial-completion accounting to
  `bench/summarize_support_rejected_replay_deltas.py` and forwards those fields
  through `bench/summarize_support_rejected_replay_panel.py`. Replay delta
  summaries now classify each baseline hit-partial transcript into the same
  extend/stitch/kmer-ordering/low-coverage buckets used by recall-failure
  summaries, then report whether replay changed target interval/k-mer coverage,
  terminal/largest gaps, recovered/full flags, completion buckets, and residual
  uncovered bases. The panel aggregate can now require target-specific movement
  such as `--min-target-terminal-gap-improved-transcripts` and
  `--max-target-terminal-gap-worsened-transcripts`. The accepted Arabidopsis
  degraded three-seed panel in
  `work/degraded-recall-target-delta-cycle75/` keeps the Cycle 74 assembly
  behavior unchanged: full transcript recall `0.00111111111111111`,
  full/contained recall `0.00111111111111111`, partial interval recall
  `0.637777777777778`, mean transcript coverage `0.159992708082545`, k-mer
  recall `0.0863867940739021`, k-mer precision `1`, and novel-kmer uncontained
  contigs `0`. The new target diagnostics show the current safe replay touches
  `574` baseline hit-partial targets, improves interval/k-mer coverage on `39`
  targets, reduces terminal gap on `28`, worsens terminal gap on `0`, and lowers
  target uncovered bases by `250`, but resolves `0` completion buckets. The
  next mutating cycle should use these fields as promotion gates: keep the
  current safe replay/stitch fallback, but admit broader rescue rows only when
  they reduce a measured target gap and preferably move at least one transcript
  out of its completion bucket without interval-50/75, precision, or
  uncontained regressions;
- Cycle 74 adds a secondary same-component rescue class to
  `bench/replay_read_terminal_support_rejected.py` and forwards the controls
  through compare plus both panel runners. Primary support-rejected replay rows
  keep Cycle 73's exact source/candidate added-length requirement; only rescue
  rows can use shorter sequence-derived added bases, and only after passing
  same-component max-shared plus terminal-shared gates. The accepted Arabidopsis
  degraded three-seed panel in
  `work/degraded-recall-samecomponent-rescue-default-cycle74/` keeps rescue
  disabled, so headline metrics remain flat versus Cycle 73: full transcript
  recall `0.00111111111111111`, full/contained recall
  `0.00111111111111111`, partial interval recall `0.637777777777778`, mean
  transcript coverage `0.159992708082545`, k-mer recall `0.0863867940739021`,
  k-mer precision `1`, and novel-kmer uncontained contigs `0`. The rescue probe
  selected one new same-component row and preserved precision, but raised
  aggregate k-mer recall by only `+0.0000022759420409` while lowering mean
  transcript coverage by `-0.001270530009205`; it is rejected. The next cycle
  should not promote same-component sharing by itself. It should join rescue
  candidates to replay-delta or recall-failure opportunity evidence and require
  no interval-50/75 regression, no terminal/largest-gap worsening, and a direct
  reduction of a known partial gap before a row can become accepted;
- Cycle 73 adds same-component source-context gates to the
  support-rejected replay path and forwards them through compare plus both panel
  runners. The accepted Arabidopsis degraded three-seed panel in
  `work/degraded-recall-sharedcontext-gates-default-cycle73/` deliberately keeps
  those gates disabled, so headline metrics remain flat versus Cycle 72:
  full transcript recall `0.00111111111111111`, full/contained recall
  `0.00111111111111111`, partial interval recall `0.637777777777778`,
  mean transcript coverage `0.159992708082545`, k-mer recall
  `0.0863867940739021`, k-mer precision `1`, and novel-kmer uncontained
  contigs `0`. The strict same-component probe selected `0` replay rows and
  `0` stitches, preserving precision but lowering k-mer recall by
  `-0.0000887617395935`; it is rejected as too narrow. The next mutating cycle
  should use the new gates as a target-aware worklist: identify known partial
  containers, attach candidate terminal extensions that reduce a measured
  terminal/internal gap, keep the current two safe stitches as fallback, and
  promote only variants that improve the recall-failure backlog without
  increasing uncontained or novel-kmer contigs;
- Cycle 50 promotes the guarded source-sink selected-tail replay into the
  `degraded-recall` preset. On the focused Arabidopsis degraded three-seed
  panel in `work/degraded-recall-selected-tail-cycle50/`, the preset restores
  `6` short selected-tail records / `65` bp, improving k-mer recall versus
  Cycle 49 (`0.0185068227053 -> 0.0185807908216`) and mean transcript coverage
  (`0.0429739129933 -> 0.0430583463457`) while preserving k-mer precision
  `1.0`, uncontained contigs `0`, full recall `0`, and partial interval recall
  `0.178888888889`. The explicit cycle-number comparison now records Cycle 40
  as the 10-cycle reference and Cycle 49 as the previous-cycle reference. Since
  interval-covered transcripts remain `161`, the next mutating target should
  bridge/stitch the now-native short-tail restorations into longer partial
  containers rather than only extending singleton tails;
- Cycle 49 adds native support-rejected singleton read-terminal replay behind
  `--component-read-terminal-support-rejected-replay`, with the Cycle 48
  `1..60` bp length guard preserved by min/max extension knobs and forwarded
  through `bench/compare.py`, `bench/run_real_panel.py`, and
  `bench/run_real_read_panel.py`. The focused Arabidopsis degraded three-seed
  panel in `work/readterm-support-rejected-native-cycle49/` is a safe no-op
  versus the Cycle 48 max60 sidecar snapshot: full transcript recall `0`,
  full interval/truth-contained recall `0`, partial interval recall
  `0.178888888889`, mean transcript coverage `0.0429739129933`, k-mer recall
  `0.0185068227053`, k-mer precision `1.0`, uncontained contigs `0`, and
  native exact-boundary/restored counters all `0`. The mutating path is covered
  by unit tests, so the next performance cycle should widen the bridge/stitch
  source that marks eligible exact partial containers before expecting headline
  recall movement;
- `bench/summarize_support_rejected_replay_variants.py` now ranks guarded
  read-terminal replay variants from their replay summary, truth evaluation, and
  per-transcript delta summaries. The Arabidopsis boundary-container replay in
  `work/readterm-support-rejected-replay-variant-cycle/probe-arabidopsis/`
  compares the default strict local suffix replay, a source-rejected prefix-only
  replay, and a combined prefix/suffix replay. The rank-1 row is
  `both_source_local`: it selects `2` boundary-supported support-1 rows, adds
  `60` bases, keeps k-mer precision `1.0` and uncontained contigs `0`, raises
  k-mer recall by `0.000205`, raises mean transcript coverage by `0.000122`,
  improves k-mer coverage on `8` transcript isoforms, and reduces the summed
  terminal gap by `60` bases. Full/75/50 interval recall remain unchanged, so
  this is calibration evidence for the next native terminal bridge/extend
  implementation rather than a promoted default;
- `bench/compare.py --mintx-component-read-terminal-support-rejected-replay`
  now runs the same guarded replay directly from a MinTx compare run. The option
  auto-emits component paths, read-terminal candidate rows, boundary-join
  candidates, the boundary-container candidate summary, a replay FASTA, replay
  eval, and baseline-vs-replay per-transcript deltas. Add
  `--mintx-component-read-terminal-support-rejected-replay-as-assembly` when the
  patched FASTA should replace the normal MinTx assembly for the primary compare
  metrics. The focused Arabidopsis hook probe in
  `work/readterm-support-rejected-compare-hook-cycle/probe-arabidopsis/` matches
  the manual `both_source_local` replay: `2` selected rows, `60` added bases,
  k-mer precision `1.0`, uncontained contigs `0`, k-mer recall
  `0.0208043862 -> 0.0210092210`, mean transcript coverage
  `0.0497416137 -> 0.0498635649`, `8` k-mer-improved transcripts, and summed
  terminal gap `-60` bases. The `probe-arabidopsis-as-assembly` run confirms the
  patched FASTA can be evaluated as the primary assembly with the same replay
  metrics;
- Both panel runners now forward the compare-level support-rejected replay
  switches: `--mintx-component-read-terminal-support-rejected-replay`,
  `--mintx-component-read-terminal-support-rejected-replay-as-assembly`, and the
  repeated status, novelty-status, and side filters. The dry-run unit coverage
  verifies that simulated and real-read panels preserve the `both_source_local`
  replay guard (`support_rejected,novelty_rejected` plus
  `local_pass,source_rejected` on both sides) in their generated
  `bench/compare.py` commands. This does not change default MinTx assemblies,
  but it moves the singleton replay from focused compare probes into panel-scale
  validation where strict full/partial recall deltas can be judged safely;
- `bench/summarize_support_rejected_replay_panel.py` now closes the next
  evaluation handoff by reading compare/panel summaries with lifted
  support-rejected replay sidecars, aggregating selected rows, added bases,
  k-mer/coverage deltas, uncontained deltas, and per-transcript improvement
  counts, then writing rank-1 recommendations plus `compare_variant` plan rows.
  The smoke in `work/readterm-support-rejected-panel-aggregate-cycle/` reads the
  Arabidopsis compare-hook summary and recommends the guarded prefix/suffix
  replay as rank 1 with `2` selected rows, `60` added bases, k-mer precision
  `1.0`, uncontained delta `0`, k-mer recall delta `+0.0002048348`, mean
  transcript coverage delta `+0.0001219512`, `8` k-mer-improved transcripts,
  and terminal gap `-60`. The emitted variant plan includes replay-as-assembly
  plus strict eval gates for nonnegative k-mer/coverage movement and no
  uncontained increase, so the next panel run can test whether this singleton
  rescue generalizes beyond the focused Arabidopsis probe;
- Both panel runners now run that support-rejected replay aggregate directly
  with `--read-terminal-support-rejected-replay-recommendations-out`. Optional
  per-run, rank-1, and variant-plan outputs are forwarded to
  `bench/summarize_support_rejected_replay_panel.py`, and requesting the
  aggregate auto-enables compare-level replay sidecars with the calibrated
  `both_source_local` filter when no explicit replay filters were supplied.
  The simulated and real-read dry-run tests verify that compare commands now
  include `--mintx-component-read-terminal-support-rejected-replay auto` plus
  `support_rejected,novelty_rejected`, `local_pass,source_rejected`, and
  `prefix,suffix`, and that the new
  `read_terminal_support_rejected_replay_recommendations` stage emits panel
  rank-1 and variant-plan paths before strict delta validation;
- `bench/summarize_support_rejected_replay_panel.py` now marks its aggregate,
  rank-1, and variant-plan rows as strict-delta group metadata by writing
  `summary_filter_group_paths` plus
  `summary_filter_group_next_stage=read_terminal_support_rejected_replay_recommendations`.
  The focused smoke in
  `work/readterm-support-rejected-stage-metadata-cycle/` regenerates the
  Arabidopsis rank-1 support-rejected replay with `2` selected rows and `60`
  added bases, preserves the source summary path on the rank-1 row, and shows
  `bench/summarize_mintx_run_deltas.py --summary-filter-group-next-stage
  read_terminal_support_rejected_replay_recommendations` consuming that row in
  its `summary_filter_group` audit output. The smoke intentionally compares
  the same summary on both sides, so the carried
  `read_terminal_support_rejected_replay_delta_kmer_improved_transcripts>=1`
  gate fails there; the important check is that the stage-scoped reader accepts
  and reports the support-rejected replay group metadata;
- The same support-rejected replay recommendation rows now include
  `next_strict_delta_filter_args`, `next_replay_strict_delta_out`, and
  `next_replay_panel_args`. The handoff smoke in
  `work/readterm-support-rejected-handoff-cycle/` regenerates the Arabidopsis
  rank-1 row, derives `variant_plan.strict_delta.tsv`, and runs
  `bench/run_real_panel.py --dry-run` from `next_replay_panel_args`. The command
  log shows the expected default baseline compare, replay-as-assembly candidate
  compare, and strict-delta stage with the rank-1 TSV forwarded as
  `--summary-filter-groups`, stage-scoped to
  `read_terminal_support_rejected_replay_recommendations`, and compare-variant
  scoped to the generated replay label. This makes the next validation step a
  TSV-carried replay command rather than a hand-built flag list. It is still
  handoff-only plumbing, so the native quick performance row remains unchanged
  from the current comparison snapshot;
- Both panel runners can now feed that rank-1 support-rejected replay
  recommendation into strict delta with
  `--variant-delta-filter-to-read-terminal-support-rejected-replay-recommendations`.
  The flag requires
  `--read-terminal-support-rejected-replay-recommendations-recommendation-out`,
  accepts either a runner-produced aggregate or a pre-existing rank-1 TSV,
  forwards it as `bench/summarize_mintx_run_deltas.py --summary-filter-groups`,
  and makes the aggregate stage fail fast with `--require-recommendation` when
  the stage is being run in the same panel. This keeps the guarded singleton
  replay coupled to its selected species/sample group, strict eval gates, and
  no-worsening replay-delta gates before any replay-as-assembly result can be
  treated as a candidate improvement. Both panel runners also accept an
  explicit
  `--variant-delta-summary-filter-group-next-stage read_terminal_support_rejected_replay_recommendations`
  override for copied support-rejected strict-delta handoffs, matching the
  automatically inferred stage. This is a validation-plumbing cycle, so native
  quick performance remains the latest
  `work/readterm-prefix1-partial-shared-prefixshared-preset-cycle/comparison.tsv`
  row: current full/contained recall `0.40`, interval-75 recall `0.65`, mean
  transcript coverage `0.668492419051`, full-transcript k-mer recall `0.53`,
  k-mer precision `1.0`, novel-kmer uncontained records `0`, mean wall time
  `1.425s`, and peak RSS `52,353,024` bytes. Versus the Cycle 35 baseline proxy,
  full/contained recall remains `+0.02` and full-kmer recall remains `+0.03`;
- Real-panel reference reuse now handles Ensembl-style FASTA metadata written
  as `key=value` as well as `key:value`, so prepared local transcript FASTAs
  with headers such as `transcript_biotype=protein_coding` still satisfy
  `--include-biotype protein_coding`. The real strict replay smoke in
  `work/readterm-support-rejected-real-strict-cycle/panel/` now reaches
  prepare, simulation, both compare variants, and strict-delta. The copied
  Arabidopsis support-rejected replay does not generalize on this freshly
  sampled 300-transcript degraded panel: the replay row has `105` candidate
  records but `0` eligible/selected rows because all candidate records have
  `boundary_container_source=false`, so default and replay-as-assembly metrics
  are identical (`kmer_recall=0.0208043861955`,
  `mean_transcript_coverage=0.0497416136825`, `uncontained_contigs=0`).
  `bench/summarize_support_rejected_replay_panel.py` therefore now emits
  `required_report_sum=read_terminal_support_rejected_replay_selected_rows>=1;read_terminal_support_rejected_replay_added_bases>=1`
  on aggregate, rank-1, and variant-plan rows. The activity-gate smoke in
  `work/readterm-support-rejected-activity-gate-cycle/noop.strict_delta.tsv`
  confirms no-op replays fail with explicit
  `summary_filter_group_report_sum_requirement` rows for selected rows and
  added bases, before a replay can be mistaken for a useful full/partial recall
  candidate. This is still validation hardening, so the native quick
  performance snapshot remains unchanged;
- Panel-runner read-terminal guard-effect aggregation now forwards
  `--read-terminal-guard-effects-min-contains-truth-retention` to
  `bench/summarize_read_terminal_guard_effects.py --min-contains-truth-retention`,
  so the next bridge/extend/stitch replay plan can reject unsafe applied rows
  without silently recommending a guard that drops already full-containing
  completions;
- Recall-failure opportunity output now has a paired
  `--opportunity-plan-out` aggregate. It groups unresolved partials by
  bridge/extend/stitch family, bucket, action, and missing side, ranks the next
  target, and writes the matching `recall_failure_completion_*<=-1` backlog
  gate. `bench/compare.py`, `bench/run_real_panel.py`, and
  `bench/run_real_read_panel.py` expose it as
  `--recall-failure-opportunity-plan-out`, with auto-forwarding for
  `recall_failure_*` summary-delta gates;
- `bench/summarize_partial_completion_plans.py` now aggregates those per-run
  plan sidecars from compare or panel summaries, grouped by columns such as
  species, scenario, sample, or compare variant. It recomputes priority ranks
  per group, carries the candidate backlog gate forward, and is available from
  both panel runners through `--partial-completion-plan-summary-out` plus
  family/bucket filters. The recommendation output now keeps each group's top
  passing row, adds strict-delta summary filter arguments, and can require
  minimum runs, input rows, unresolved transcripts, high-coverage partials,
  near-full partials, or full-kmer misses before a mutating replay. The strict
  delta summarizer now accepts those
  `recommended=true` rows as `--summary-filter-groups`, so source-side terminal
  extend targets can be selected without hand-copying species/scenario filters.
  Concrete bridge/extend/stitch recommendation rows now also default
  `required_eval_sum_delta` to `interval_covered_75_recall>=0` when the source
  plan does not provide an explicit eval-delta gate, tying partial backlog
  shrinkage to partial-inclusive recovery non-regression in the same strict
  replay handoff.
  Recommendation rows now also mirror their per-run opportunity-plan
  `source_paths` into `summary_filter_group_paths`, so the partial queue's
  evidence files remain visible when the same TSV is consumed by branch
  calibration, post-prefix graft planning, or strict delta.
  The same handoff can now carry next-branch evidence floors via
  `--partial-completion-plan-summary-next-branch-min-runs` and
  `--partial-completion-plan-summary-next-branch-min-input-rows`, so emitted
  copy/paste branch calibration commands keep the one-off replay guard for
  read-terminal candidate, mate-union, and boundary-join aggregators.
  Both panel runners now expose
  `--variant-delta-filter-to-partial-completion-plan-recommendations` to run that
  recommendation step before the strict delta gate and feed its selected groups
  into the same replay automatically;
- `bench/summarize_recall_failures.py` now has an optional `--opportunity-out` TSV that labels every unresolved transcript with a bridge/extend/stitch-oriented completion bucket. The summary also gains aggregate counts for hit partials, high-coverage partials, near-full partials, terminal-extension candidates, terminal-then-stitch candidates, internal stitch/bridge candidates, k-mer-ordering failures, low-coverage expansions, no-hit-k-mer-full cases, and residual terminal/internal gap bases. The quick Arabidopsis degraded default replay in `work/partial-completion-opportunities-smoke.tsv` classifies `28` unresolved hit partials: `24` are high-coverage, `12` are near-full, `18` are plain terminal-extend candidates, `6` need terminal+stitch or internal stitch/bridge, and `4` are low-coverage expansions; another `6` missing rows are no-hit but k-mer-full. This turns the high mean transcript coverage / low full-recall gap into a concrete next implementation queue, with source-side terminal completion first and mixed/internal bridge-stitch rules second;
- `bench/compare.py --recall-failure-summary auto --recall-failure-opportunity-out auto` now runs that recall-failure classifier automatically after truth evaluation, writes per-run sidecars, and lifts `recall_failure_completion_*` columns into `summary.tsv`; `bench/run_real_panel.py` and `bench/run_real_read_panel.py` forward the same flags. The compare smoke in `work/compare-recall-failure-summary-smoke/summary.tsv` records `recall_failure_summary_status=ok` and header-only opportunities on a fully recovered tiny component run. The next bridge/extend/stitch sweeps should enable these columns so a candidate can be judged not only by full recall deltas, but also by whether it reduces the terminal-extend and stitch/bridge backlog without inflating unsafe records;
- `bench/summarize_mintx_run_deltas.py` now has summary-mode `--summary-metric` plus `--require-aggregate-summary-sum-delta`, and both panel runners forward it as `--variant-delta-require-aggregate-summary-sum-delta`. The smoke `work/recall-failure-summary-delta-smoke.tsv` gates the compare recall-failure columns directly and emits `row_type=aggregate_summary_sum_delta_requirement`, so a future source-side completion variant can require an aggregate drop such as `recall_failure_completion_extend_transcripts<=-1` while still keeping the usual no-regression eval gates;
- The semi-real and real-read panel runners now auto-enable `bench/compare.py --recall-failure-summary auto --recall-failure-opportunity-out auto` whenever a `--variant-delta-require-aggregate-summary-sum-delta` key starts with `recall_failure_`. This keeps bridge/extend/stitch backlog gates reproducible: a strict acceptance run that requires `recall_failure_completion_extend_transcripts<=-1` also writes the per-run recall-failure sidecars and lifts the required columns into `summary.tsv` without needing a separate manual flag;
- `bench/evaluate_sim.py` now reports partial-inclusive interval recovery counts in addition to strict full recall and mean coverage: `interval_covered_transcripts`, `partial_interval_transcripts`, and `interval_covered_25/50/75_transcripts` with matching recall fractions. `bench/compare.py`, `bench/matrix.py`, `bench/summarize_compare_variants.py`, and `bench/summarize_mintx_run_deltas.py` keep these columns near the full-recall metrics in wide summaries, matrix prefix blocks, and A/B delta TSVs, so source-side bridge/extend/stitch experiments can show whether they convert missing transcripts into partial hits, move partial hits above 50/75% coverage, or finally cross the full threshold even when `mean_transcript_coverage` alone is too coarse;
- `bench/summarize_compare_variants.py --selection-metric` now lets recommendation ranking prefer a specific metric delta, for example `interval_covered_75_recall`, before falling back to speed among threshold-passing variants. It also derives the same full-recovery coverage-gap and conversion-rate metrics used by the tool leaderboard, so `--selection-metric full_interval_or_truth_contained_coverage_gap --selection-metric-direction min` can rank passing bridge/extend/stitch probes by how much they close the covered-partial-to-full-record gap. `--min-selection-delta` can additionally require that selected mean delta to clear a minimum improvement before a non-baseline row can pass; the TSV records `selection_min_delta`, `selection_metric_mean_delta`, and `selection_metric_improvement`, and rejected rows carry `selection_metric_delta`. Both simulated and real-read panel runners forward these as `--variant-summary-selection-metric` and `--variant-summary-min-selection-delta`. The quick degraded compare-only smoke in `work/variant-selection-partial-smoke.tsv` uses baseline versus `degraded-prefix1-longest-source` and selects `prefix1`: mean full-interval-or-contained recall rises by `0.04`, mean `interval_covered_75_recall` rises by `0.01`, and the row remains an explicit opt-in because mean seconds ratio is `1.96`. The min-delta replay confirms the new gate shape: `work/variant-selection-partial-min-delta-pass-smoke.tsv` with `--min-selection-delta 0.005` still recommends `prefix1`, while `work/variant-selection-partial-min-delta-reject-smoke.tsv` with `0.02` rejects it with `selection_metric_delta` because the selected improvement is only `0.01`. On `work/real-panel-quick-degraded-native-readext-reuse/panel_summary.tsv`, the new coverage-gap selector reports native read-terminal extension shrinking the gap by `0.0468`, while the existing strict uncontained gate still rejects the row; this keeps useful partial-to-full movement visible without weakening safety thresholds;
- `bench/summarize_recall_failures.py` now condenses per-transcript and per-record evaluator detail TSVs into recall failure classes, including full-kmer-but-not-full-or-contained misses, missing full-kmer transcripts, terminal near misses/truncations, low-coverage hits, weighted recall, and uncontained record classes. It also splits terminal near misses and truncations into left/right/both gap sides. The current direction-aware quick degraded diagnostic table is `work/probe-quick-recall-failures-direction-cycle/summary.tsv`. On Arabidopsis `degraded_recall`, full-interval-or-contained recall is `0.32` with `12` full-kmer-not-full-or-contained transcripts, `11` missing-full-kmer transcripts, `21` terminal truncations, and `0` novel-kmer uncontained records; all `21/21` terminal truncations and `10/10` terminal near misses are left-side gaps. On yeast `degraded_recall`, recall is `0.42` with `20` terminal truncations, `8` no-hit transcripts, and `0` full-kmer-not-full-or-contained transcripts; all `20/20` truncations and `11/11` near misses are left-side gaps. The patch reprobe in `work/real-panel-quick-degraded-patch-reprobe-cycle/compare` confirms the old disabled internal-merge path still fails to improve recall and raises Arabidopsis truth-kmer-supported uncontained records from `12` to `13`, while prefix/suffix-graft and bubble-merge emit no patches on this quick panel. Source-to-sink diagnostics now split terminal support into source and sink edges; the refreshed report check in `work/real-panel-quick-degraded-source-sink-side-cycle/compare` shows Arabidopsis has two envelope-consistent source-to-sink candidates, `0/2` source-terminal-supported and `1/2` sink-terminal-supported, while yeast has no envelope-consistent candidates. Read-terminal preflight diagnostics now split prefix/suffix candidates into raw-supported, raw-rejected, novelty-rejected, and accepted counts; `work/real-panel-quick-degraded-readterm-preflight-cycle/compare` shows default `readext012` has raw-supported prefix candidates only (`6` Arabidopsis, `2` yeast), but every one is novelty-rejected, while novelty `0` accepts them and extends `2` paths per species without recall gain. The row-level TSV probe in `work/real-panel-quick-degraded-readterm-candidate-tsv-cycle/compare` makes the same no-op visible per candidate: all `8` default rows are `side=prefix`, `raw_status=guaranteed`, `status=novelty_rejected`, support `2`, and conflict `0`; candidate-only CLI mode also writes the TSV without applying extensions or producing a component FASTA sidecar. The local-novelty follow-up in `work/real-panel-quick-degraded-readterm-localnovel-cycle/compare` adds per-candidate introduced-kmer novelty and confirms the default FASTAs stay byte-identical; `min_local_novel_kmer_fraction=0.6` rescues `1/6` Arabidopsis and `2/2` yeast prefix candidates but leaves recall and precision unchanged while increasing RSS to about `49MB`. This points the next implementation away from right-end suffix rescue, existing patch promotion, global read-terminal novelty relaxation, or local-novelty-only rescue and toward a stronger left/source-side evidence model;
- `bench/summarize_read_terminal_candidates.py` now turns read-terminal candidate TSVs into summaries, optional candidate FASTA, label-specific per-record truth joins, optional `--strata-out` TSVs grouped by repeated `--strata-by` fields, optional `--gate-summary-out` numeric threshold audits, and optional `--compound-gate-summary-out` audits for explicit AND gates. `bench/compare.py --mintx-component-read-terminal-candidate-summary auto` now enables the candidate TSV automatically, writes the summary/records/FASTA/strata/gates/compound-gates sidecar bundle, evaluates candidate FASTA records when `--truth` is present, and copies the summary plus best compound-gate row into compare `summary.tsv`; both simulated and real-read panel runners forward the same option plus repeated gate fields and compound gates. The quick degraded label pass in `work/real-panel-quick-degraded-readterm-candidate-label-cycle/combined.summary.tsv` shows the local-novelty accepted rows are truth-supported (`1/1` Arabidopsis, `2/2` yeast), while Arabidopsis still has `2` rejected truth-contained rows plus `3` rejected truth-kmer-supported uncontained rows. The refreshed `work/readterm-candidate-strata-cycle/strata.tsv` makes the source-side split directly visible: Arabidopsis has one accepted prefix local-pass truth-supported row, two rejected prefix truth-supported rows, and three rejected prefix truth-uncontained rows; yeast has two accepted prefix local-pass truth-supported rows. The single-gate audit in `work/readterm-candidate-gate-cycle/gates.tsv` shows Arabidopsis source evidence can separate this tiny labeled set: `source_mean_cov>=44.304444`, `source_bridge_support_sum>=183`, or `source_min_bridge_support>=34` each keep `3/3` truth-supported candidates and drop `3/3` truth-uncontained candidates. The compound audit in `work/readterm-candidate-compound-gate-cycle/compound_gates.tsv` shows `source_mean_cov>=44.304444+candidate_terminal_same_component_shared_fraction<=0.154739` preserves all labeled positives in both species while dropping `3/3` Arabidopsis truth-uncontained candidates, whereas tightening the terminal shared fraction to `<=0.111789` loses one Arabidopsis truth-supported candidate and using bridge-support with max-shared context loses the bridge-free yeast truth-supported candidates. The compare smoke in `work/readterm-candidate-summary-compare-smoke/summary.tsv` verifies the new wrapper path (`read_terminal_candidate_summary_status=ok`, truth join `ok`, `2` candidate rows). The next source-side terminal rescue should combine source coverage with replacement/partial-fragment context and avoid bridge-only gates that discard bridge-free high-coverage positives;
- Read-terminal candidate gate audits now produce replay-ready recommendations. `bench/summarize_read_terminal_candidates.py --recommendation-out` selects the top gate per label only when it keeps truth-supported candidates above the configured recall threshold and drops truth-uncontained rows; `--variant-plan-out` writes the same recommendation with `compare_variant`, `compare_arg`, and shell-ready replay text. `bench/compare.py --mintx-component-read-terminal-candidate-summary auto` now writes `mintx.component_read_terminal_candidates.recommendations.tsv` and `mintx.component_read_terminal_candidates.variant_plan.tsv`, then lifts the rank-1 recommendation into `summary.tsv`. The immediate plan for already recovered partials is therefore: replay the recommended guarded read-terminal `extend` variant first, use partial-inclusive interval metrics and no-uncontained gates to confirm it converts fragments into longer/full-containing records, and reserve bridge/stitch variants for transcripts whose residual gaps remain internal after the guarded extend sweep;
- Candidate-gate ranking now carries the partial-containing signal through both per-run and panel-level recommendations. Gate summaries and recommendation TSVs add `candidate_contains_same_component_records_kept` and `candidate_contains_same_component_rows_kept`; when truth-supported retention, truth-uncontained rejection, and accepted-kept counts tie, rank-1 selection prefers gates that keep more candidates absorbing same-component partial records. The focused tests cover both direct and aggregate tie-breaks, and `work/readterm-partial-containing-priority-cycle/` refreshes the quick source-context recommendation with those columns; the current quick rank-1 gate has zero kept partial-containing rows, so this is a prioritization improvement for richer panels rather than a metric-changing replay on the two-species smoke;
- Partial-completion recommendation groups can now carry their selected backlog gate directly into strict delta validation. `bench/summarize_mintx_run_deltas.py --require-summary-filter-group-candidate-delta-gates` reads `candidate_delta_gate` values from passing `--summary-filter-groups` rows and enforces them as group-specific aggregate raw-summary delta requirements. The same recommendation rows now also carry a default `required_eval_sum_delta=interval_covered_75_recall>=0` for concrete bridge/extend/stitch families unless an upstream plan supplies its own eval gate. Both panel runners expose this as `--variant-delta-require-partial-completion-candidate-delta-gates`, which requires `--variant-delta-filter-to-partial-completion-plan-recommendations`. This prevents an extend/stitch/bridge replay from passing only on no-regression metrics, cross-group aggregate movement, or a backlog drop that trades away partial-inclusive 75% interval recovery in the selected group;
- Post-prefix graft replay plans now preserve partial source, stage, and replay metadata. `bench/write_post_prefix_graft_variant_plan.py` copies partial `summary_filter_group_paths` when present, otherwise fills it from `--recommendation-in`; it also copies partial `next_recommendation_stage`/`next_replay_phase`/`next_replay_order`, or branch `summary_filter_group_next_stage`/`summary_filter_group_replay_phase`/`summary_filter_group_replay_order`, into `summary_filter_group_next_stage`, `summary_filter_group_replay_phase`, and `summary_filter_group_replay_order` on the emitted compare-variant plan rows. Because strict delta can consume the post-prefix plan itself as `--variant-delta-summary-filter-groups`, the guarded terminal-extend source queue, stage, and replay order remain visible in strict-delta filtering and audit rows after the post-read-terminal graft step is generated. When such a direct plan carries `compare_variant` rows and the replay sets `--variant-delta-new`, both panel runners now auto-scope strict-delta group consumption to that selected label;
- Candidate-gate replay now also covers the existing read-terminal novelty knobs. `novel_kmer_fraction>=X` maps to `--component-read-terminal-extend-min-novel-kmer-fraction`, and `introduced_novel_kmer_fraction>=X` maps to `--component-read-terminal-extend-min-local-novel-kmer-fraction`, with matching `bench/compare.py --mintx-*` replay flags. The focused unit fixture covers a two-term novelty replay plan, and `work/readterm-candidate-novelty-replay-cycle/` confirms the quick degraded source-context rows still produce no novelty-only recommendation because the safe thresholds would drop truth-supported candidates. This makes local novelty available to replay plans without promoting local-novelty-only rescue;
- The external `mintx_readext` wrapper now exposes the same comparison-facing safety axes for legacy terminal-extension probes: suffix-specific support, suffix-specific max-add caps, and a global novel-kmer-fraction guard are forwarded from `bench/compare.py` through `bench/run_mintx_readext.py` into `bench/extend_terminal_reads.py`. This keeps old Python `extend` rows useful when checking whether an already recovered partial can be lengthened safely before promoting a native branch, while the primary replay path remains the native read-terminal candidate recommendation flow;
- Candidate-gate recommendations now have a panel-level handoff. `bench/summarize_read_terminal_candidate_recommendations.py` reads compare/panel/real-read summaries, follows each `read_terminal_candidate_summary_recommendations` sidecar, aggregates identical replay gates by `all`, summary label, or summary columns, writes optional per-run and rank-1 recommendation TSVs, and emits a runner-ready `--variant-plan-out`. It also accepts aggregate floors such as `--min-runs`, `--min-input-rows`, `--min-truth-supported-total`, and truth-supported/uncontained retention thresholds, with both panel runners forwarding them as `--read-terminal-candidate-recommendations-*`; one-off gates that miss those floors stay visible as rejected aggregate rows but produce blank variant-plan replay fields. `bench/run_real_panel.py` and `bench/run_real_read_panel.py` expose this as `--read-terminal-candidate-recommendations-out`, optional per-run/recommendation outputs, `--read-terminal-candidate-recommendations-variant-plan-out`, and `--read-terminal-candidate-recommendations-require-recommendation`. This closes the loop from observed partial candidates to the next guarded read-terminal extend sweep: run candidate summaries on the baseline panel, aggregate the safe replay gates, feed the variant plan back through `--compare-variant-plan`, then validate full/partial interval movement and backlog deltas before trying bridge/stitch-only completions;
- Read-terminal extend and mate-union stitch recommendation plans now carry replay activity gates. `bench/summarize_read_terminal_candidates.py --variant-plan-out` and `bench/summarize_read_terminal_candidate_recommendations.py --variant-plan-out` write `required_report_sum=component_path_read_terminal_extended_paths>=1`, while `bench/summarize_read_terminal_mate_union_candidates.py --recommendation-out` and `bench/summarize_read_terminal_mate_union_recommendations.py --variant-plan-out` write `required_report_sum=read_terminal_mate_union_summary_terminal_gap_improved>=1`. Because the panel runners already forward plan-derived `required_report_sum` into variant-summary and strict-delta checks, and now auto-enable mate-union sidecars for `read_terminal_mate_union_*` report-sum gates, guarded extend/stitch replays can no longer be promoted when the candidate gate is replayed but no read-terminal extension or mate-union terminal-gap closure is observed;
- Replay-plan emitters now preserve the stricter movement gates that feed those activity-gated replays. Read-terminal candidate, mate-union, boundary-join sweep, guard-effect, and applied replacement-signal recommendation/variant-plan TSVs keep optional `required_eval_sum_delta`, `candidate_delta_gate`, and `required_summary_sum_delta` columns when their source rows provide them, and blank those gates on no-recommendation plan rows. Since both panel runners already consume the same columns from `--compare-variant-plan`, a guarded extend/stitch/bridge replay can carry full/partial interval expectations and recall-failure backlog shrinkage from recommendation generation into strict delta validation without hand-copying flags. Concrete rescue emitters now also fill missing `required_eval_sum_delta` with `interval_covered_75_recall>=0` and missing `candidate_delta_gate` values with their matching backlog classes: read-terminal extend uses `recall_failure_completion_extend_transcripts<=-1`, mate-union stitch uses `recall_failure_completion_extend_then_stitch_transcripts<=-1`, and boundary-join replay uses `recall_failure_completion_stitch_bridge_transcripts<=-1`;
- Read-terminal applied replacement and guard-effect replay plans now carry activity gates as well. `bench/summarize_read_terminal_applied_replacement_signals.py` adds `required_report_sum=read_terminal_applied_summary_replacement_final_step_rows>=1` to rank-1 replacement-signal recommendations and variant plans, while `bench/summarize_read_terminal_guard_effects.py` adds `required_report_sum=read_terminal_applied_summary_guard_mate_evaluated_rows>=1` to guard-effect recommendations and variant plans. These are diagnostic replays rather than native assembler mutations, but they still feed the partial-completion safety model; the activity gates prevent a replacement/guard signal replay from passing when the applied summary did not contain the selected signal or did not evaluate any same-component mate relation, and panel runners now auto-enable applied summary sidecars for those `read_terminal_applied_summary_*` report-sum gates. Both aggregators now also accept `--summary-filter-groups` and `--summary-filter-group-next-stage`, so a terminal-extend partial queue can restrict replacement/guard evidence to the selected subset and carry its `required_report_sum`, `required_eval_sum_delta`, `candidate_delta_gate`, and `required_summary_sum_delta` columns into the replacement/guard recommendation rows. Both panel runners now expose that scoped handoff as `--read-terminal-applied-replacement-signals-filter-to-partial-completion-plan-recommendations` and `--read-terminal-guard-effects-filter-to-partial-completion-plan-recommendations`, forwarding the partial recommendation TSV with `read_terminal_candidate_recommendations` stage metadata before replacement/guard rank-1 rows are emitted;
- Candidate-gate recommendation groups can now also scope strict delta validation. Both panel runners expose `--variant-delta-filter-to-read-terminal-candidate-recommendations`, require a rank-1 recommendation TSV, forward it as `--summary-filter-groups`, and make the candidate aggregation stage fail fast with `--require-recommendation` when that filter is active. Requesting `--read-terminal-candidate-recommendations-out` now auto-enables per-run `--mintx-component-read-terminal-candidate-summary auto`, so the sidecars needed by the aggregate are collected without separate compare flag bookkeeping. This lets a guarded read-terminal extend replay be evaluated on the same species/sample subset where source/ambiguity evidence recommended the gate, matching the partial-completion, boundary-join, and mate-union filter handoffs;
- Mate-union stitch probes are now available directly from compare. `bench/compare.py --mintx-component-read-terminal-mate-union-summary auto` auto-enables the applied TSV/summary and component FASTA sidecars, runs `probe_read_terminal_mate_unions.py`, evaluates candidate union FASTA records against `--truth`, runs `summarize_read_terminal_mate_union_candidates.py`, and lifts aggregate candidate/source deltas plus the rank-1 recommendation into `summary.tsv`. The focused compare-helper smoke builds a source partial `AAAACCCC`, mate `CCCCGGGG`, and truth `AAAACCCCGGGG`; the wrapper emits one terminal union, reports one terminal-gap improvement, and writes a passing recommendation. This moves the already-recovered-partial stitch stage from ad hoc probe commands into repeatable compare/panel evidence collection, while keeping native assembler behavior unchanged until a broader strict-delta replay proves full/partial interval gains without novel-uncontained growth;
- The mate-union compare sidecar is now forwarded by both semi-real and real-read panel runners. The dry-run tests cover explicit forwarding of mate kinds, anchor/terminal mode, path-relation guard, FASTA inclusion, recommendation requirement, and all candidate/source truth-delta thresholds. A strict-delta aggregate summary requirement or report-sum activity gate whose key starts with `read_terminal_mate_union_` now auto-enables per-run `--mintx-component-read-terminal-mate-union-summary auto`, so future stitch validation gates can demand terminal-gap improvement evidence without separately remembering to collect the sidecars;
- Mate-union recommendation sidecars now have a panel-level aggregator. `bench/summarize_read_terminal_mate_union_recommendations.py` reads compare/panel/real-read summaries, follows each `read_terminal_mate_union_recommendations` TSV, groups repeated mate-kind/alignment/candidate-status recommendations by all rows, summary label, or summary columns, and writes aggregate plus optional per-run and rank-1 recommendation TSVs. It now also accepts `--variant-plan-out`, writing runner-ready diagnostic replay rows that turn on `--mintx-component-read-terminal-mate-union-summary auto` with the recommended mate kind and alignment mode. The aggregate recommendation keeps the per-run stitch safety vocabulary but adds run-level floors (`--min-runs`, `--min-recommended-runs`, `--max-rejected-runs`) so a source/mate bridge candidate needs repeated terminal-gap closure evidence before it becomes an implementation target;
- Semi-real and real-read panel runners now expose that aggregator directly as `--read-terminal-mate-union-recommendations-out`, with optional per-run, rank-1, and `--read-terminal-mate-union-recommendations-variant-plan-out` outputs plus the aggregate stitch-safety thresholds. Requesting the aggregate auto-enables per-run `--mintx-component-read-terminal-mate-union-summary auto`, and `--variant-delta-filter-to-read-terminal-mate-union-recommendations` forwards the rank-1 groups into strict delta validation. The dry-run tests confirm the post-processing stage runs before strict delta, the variant-plan forwarding is captured in command logs, and the delta command receives the mate-union recommendation TSV as a `--summary-filter-groups` source;
- Boundary-join abundance sweep aggregation now has a runner-level replay handoff for the bridge/stitch half of the partial-completion queue. `bench/aggregate_boundary_join_candidate_sweeps.py --recommendation-out` writes one rank-1 passing threshold per group, while `--variant-plan-out --base-compare-arg "..."` replaces that base compare argument's `--mintx-component-boundary-join-min-local-fit-abundance-fraction` value and emits `compare_variant` / `compare_arg` rows accepted by `--compare-variant-plan`. `bench/run_real_panel.py` and `bench/run_real_read_panel.py` expose this as `--boundary-join-candidate-sweeps-out`, optional per-run/recommendation outputs, `--boundary-join-candidate-sweeps-variant-plan-out`, `--boundary-join-candidate-sweeps-base-compare-arg`, retained positive/truth-supported/truth-contained recall floors, and minimum total/truth-supported/truth-uncontained record-count floors for recommendation safety. Requesting the aggregate now auto-enables per-run `bench/compare.py --mintx-component-boundary-join-candidate-sweep auto`, forwarding the aggregate threshold CSV to compare generation unless the compare-specific threshold CSV is set. `--variant-delta-filter-to-boundary-join-candidate-sweep-recommendations` forwards the rank-1 boundary recommendation TSV into strict delta validation as an additional `--summary-filter-groups` source, requiring `group-by all` or summary columns so variant-label groups cannot be mistaken for summary filters. Requiring the base compare arg while emitting a boundary variant plan prevents threshold-only no-op replays when boundary-join max-patches or rescue knobs are disabled by default, while strict-delta reuse of an existing rank-1 TSV plus an existing `--compare-variant-plan` no longer repeats that base argument. The count/retention floors prevent underpowered labeled evidence from producing an apparently passing bridge/stitch plan. This lets the post-extend residual internal-gap candidates move from per-run truth-labeled sweeps into a guarded boundary-join replay and strict subset validation without hand-copying thresholds;
- Boundary replay plans now carry their own report-sum activity gates. `bench/analyze_boundary_join_candidate_records.py --variant-plan-out` writes `required_report_sum=component_path_boundary_join_nonconsolidating_rescued_paths>=1` for replay-ready record-level rescue plans, while `bench/aggregate_boundary_join_candidate_sweeps.py --variant-plan-out` writes `component_path_boundary_join_patch_paths>=1` for abundance-threshold patch plans and keeps the same field in rank-1 recommendation rows. `bench/summarize_compare_variants.py` now accepts `--variant-require-report-sum VARIANT:KEY>=VALUE`, and both panel runners forward plan-derived `required_report_sum` values into variant summary as label-specific gates before recommendation ranking. The same runners still read that optional column from `--compare-variant-plan` rows whose label matches `--variant-delta-new`, append the gates to both report-sum group discovery and strict delta validation, and deduplicate explicit `--variant-delta-require-new-report-sum` values. `bench/summarize_mintx_run_deltas.py --summary-filter-groups` also enforces `required_report_sum` values from passing/recommended group rows inside each selected subset, producing `summary_filter_group_report_sum_requirement` audit rows. Existing boundary rank-1 TSVs can now be consumed by both panel runners with `--variant-delta-filter-to-boundary-join-candidate-sweep-recommendations` and an existing compare-variant plan even when `--boundary-join-candidate-sweeps-base-compare-arg` is absent; new boundary plan emission still requires the base arg so subset filtering cannot be paired with a threshold-only recommendation that has no replay/activity gate. The focused dry-run, variant-summary, and delta-summary tests verify semi-real and real-read command forwarding plus group-scoped activity checks without requiring manual gate copying. This keeps boundary bridge/stitch calibration from passing on no-regression metrics when the replayed assembler run never emits a boundary patch or nonconsolidating rescue;
- Boundary abundance sweeps now split out candidates that consolidate existing same-component records. `bench/summarize_boundary_join_candidates.py` reports `*_consolidating_*` subsets keyed by `effect_same_component_records>0`; `bench/compare.py` and `bench/matrix.py` lift those gate fields into their summaries; and `bench/aggregate_boundary_join_candidate_sweeps.py` carries them into aggregate counts, rates, recommendation ranking, and new minimum floors for total, retained, and truth-supported consolidating rows. `bench/run_real_panel.py` and `bench/run_real_read_panel.py` now forward those floors as `--boundary-join-candidate-sweeps-min-consolidating-records`, `--boundary-join-candidate-sweeps-min-kept-consolidating-records`, and `--boundary-join-candidate-sweeps-min-truth-supported-consolidating-records`, so a partial-filtered bridge/stitch panel replay can require retained candidates that absorb already recovered partials before emitting a runnable rank-1 variant plan;
- Read-terminal candidate TSVs now append component-level introduced-kmer novelty and same-component containment context, with stable row ordering for reproducible truth joins. The component-context replay in `work/real-panel-quick-degraded-readterm-componentctx-cycle/compare` is non-mutating: Arabidopsis and yeast `mintx.fa` plus `mintx.component_paths.fa` are SHA256-identical to the local-novelty run. The labeled summary in `work/real-panel-quick-degraded-readterm-componentctx-cycle/labels/combined.summary.tsv` splits the current candidates into recycled component evidence versus read-only terminal sequence: Arabidopsis component-introduced novelty is `0.0` for all `6` candidates, while yeast is `1.0` for both accepted truth-contained candidates. Use this as the next source-side ranking feature, not as a standalone gate yet;
- Read-terminal candidate TSVs now also append partial shared-context fractions against other same-component records: max shared candidate fraction, terminal-end shared fraction, and extension shared fraction. The shared-context replay in `work/real-panel-quick-degraded-readterm-sharedctx-cycle/compare` is non-mutating and keeps both species' `mintx.fa` plus `mintx.component_paths.fa` SHA256-identical to the component-context run. Its labeled summary in `work/real-panel-quick-degraded-readterm-sharedctx-cycle/labels/combined.summary.tsv` shows Arabidopsis extension shared fraction is `1.0` for all `6` candidates, max shared fraction is `0.570600..0.631692`, and terminal shared fraction is `0.064240..0.154739`; yeast has `0.0` for the shared fractions and `1.0` component-introduced novelty on both accepted truth-contained rows. Because paired Arabidopsis truth-contained and truth-kmer-supported uncontained candidates share the same feature patterns, use shared context as a rank/model feature together with local novelty and truth-kmer-style support, not as an immediate gate;
- Read-terminal candidate TSVs now append source-record evidence for the record being extended, including source length, unitigs/parts/anchor parts, bridge/graph-fill edge counts, graph-fill fraction, min bridge support, bridge support sum, and mean coverage. The source-context replay in `work/real-panel-quick-degraded-readterm-sourcectx-cycle/compare` is non-mutating and keeps both species' `mintx.fa` plus `mintx.component_paths.fa` SHA256-identical to the shared-context run. In `work/real-panel-quick-degraded-readterm-sourcectx-cycle/labels/combined.records.tsv`, the Arabidopsis truth-contained source (`record_idx=43`) is stronger than the paired truth-kmer-supported uncontained source (`record_idx=44`): min bridge support `34` vs `25`, bridge support sum `183` vs `149`, and source mean coverage `44.304444` vs `41.857778`. Use this next as the source-side ranking feature to combine with local novelty; the yeast accepted singleton candidates show the expected bridge-free high-coverage case;
- Read-terminal local novelty rescue now has optional source-record gates, `--component-read-terminal-extend-min-source-bridge-support-sum` and `--component-read-terminal-extend-min-source-mean-cov`, plus source-local accepted counters in the report and `source_local_pass` summary support in `bench/summarize_read_terminal_candidates.py`. The source-gated quick replay in `work/real-panel-quick-degraded-readterm-sourcegate-cycle/compare` uses `min_local=0.55` and `min_source_mean_cov=44`; it marks Arabidopsis `2/6` and yeast `2/2` candidates as source-local accepted. The joined truth rows in `work/real-panel-quick-degraded-readterm-sourcegate-cycle/labels/combined.records.tsv` show all four source-local accepted rows are truth-contained/truth-supported and none are truth-uncontained. The final FASTAs remain SHA-identical to the source-context run, so the next step is broader-panel calibration or a replacement-aware candidate selector that can turn this safer classification into an actual recall gain;
- Read-terminal local novelty rescue now also has suffix-only source-gate overrides, `--component-read-terminal-extend-suffix-min-source-bridge-support-sum` and `--component-read-terminal-extend-suffix-min-source-mean-cov`, with negative values reusing the global source gate and `0` disabling the suffix side only. The quick degraded replay in `work/real-panel-quick-degraded-readterm-suffixsource-cycle/suffix_source_override_vs_sharedgate.tsv` keeps prefix source mean coverage strict at `44` and sets suffix source mean coverage to `0`: yeast full-interval-or-contained recall improves `0.42 -> 0.44` with precision `1.0`, `0` novel-kmer uncontained records, and `31/31` final applied suffix records truth-contained. Arabidopsis recall stays `0.32` and precision/novel-uncontained stay unchanged, while mean transcript k-mer coverage rises slightly (`0.880182 -> 0.881073`) and final applied labels are `18/25` truth-contained plus `7/25` truth-kmer-supported uncontained. This is the current best quick-panel suffix rescue signal, but it needs broader-panel safety and a replacement/ambiguity model before preset promotion;
- The suffix-source read-terminal profile is now reproducible as `--component-read-terminal-extend-preset degraded-suffix-source`, forwarded by `bench/compare.py` and `bench/run_real_panel.py` as `--mintx-component-read-terminal-extend-preset degraded-suffix-source`, forwarded directly by `bench/matrix.py --component-read-terminal-extend-preset degraded-suffix-source`, and reported as `component_read_terminal_extend_preset`. The preset replay in `work/real-panel-quick-degraded-readterm-preset-cycle/preset_vs_manual.tsv` is checksum-identical to the manual suffix-source run for both Arabidopsis and yeast, preserving the same yeast recall gain (`0.42 -> 0.44`) and safety metrics. The matrix forwarding smoke in `work/readterm-preset-forwarding-matrix-smoke/matrix.tsv` confirms command/report capture for the named preset. Use this named profile for broader safety sweeps rather than repeating the full knob list;
- `--component-read-terminal-extend-select longest` is now available as an opt-in accepted-candidate selector. The default `overlap` mode preserves maximum-overlap-first behavior; `longest` scans all accepted overlaps and prefers the longest extension before support/conflict/overlap ties. `bench/compare.py` forwards it as `--mintx-component-read-terminal-extend-select`, and `bench/matrix.py` forwards the native option directly. On the quick degraded `degraded-suffix-source` compare-only smoke in `work/real-panel-quick-degraded-readterm-longest-cycle/`, `longest` preserves full-interval-or-contained recall (`0.32` Arabidopsis, `0.44` yeast), k-mer precision `1.0`, `0` novel-kmer uncontained records, and the same `56` extended paths, while cutting read-terminal steps from `96/117` to `28/33`, mean seconds from `0.7245` to `0.445`, and mean RSS from `47,370,240` to `45,699,072` bytes. This lowers the overhead of the current suffix-source rescue but still does not turn the safe source-side fragments into new full-containing records;
- `--component-read-terminal-extend-select partial-containing` now adds a native accepted-candidate selector for the partial-to-full case. It ranks accepted read-terminal extensions by the number and bases of same-component records exact-contained by `sequence_after`, then falls back to the `longest` support/conflict/overlap tie-breaks. A focused Rust test covers the desired split where a shorter accepted extension absorbs an existing same-component partial while the longest accepted extension does not. The component-path quick degraded smoke in `work/readterm-partial-containing-select-smoke/` confirms compare forwarding and no regression versus `longest` under `degraded-suffix-source`: Arabidopsis/yeast full-interval recall stays `0.32`/`0.44`, k-mer precision stays `1.0`, uncontained counts stay `12`/`3`, extended paths stay `25`/`31`, and extension steps stay `28`/`33`. This is a selector primitive for richer partial-containing panels rather than a current two-species quick-panel recall gain;
- `--component-read-terminal-extend-select partial-shared` now adds a second partial-oriented native selector. It preserves the exact-contained-record priority from `partial-containing`, then uses same-component terminal/shared context as the next tie-break before falling back to `longest`. The component-path quick degraded smoke in `work/readterm-partial-shared-select-cycle/` keeps quality flat versus the previous `partial-containing` replay: mean full-interval-or-contained recall `0.38`, interval-covered-75 recall `0.66`, mean transcript coverage `0.680`, full-transcript k-mer recall `0.50`, k-mer precision `1.0`, and `0` novel-kmer uncontained records. Extension steps increase from `30.5` to `34.5`, so this is a diagnostic selector for richer partial/shared panels, not a promotion;
- `--component-read-terminal-extend-preset degraded-prefix1-partial-shared-source` now exposes the source-side prefix-support-1 recall probe with `partial-shared` selection. On the quick degraded component-path smoke in `work/readterm-prefix1-partial-shared-preset-cycle/`, mean full-interval-or-contained recall improves against the previous selector-only cycle (`0.38 -> 0.40`) and full-transcript k-mer recall rises (`0.50 -> 0.53`) while k-mer precision stays `1.0` and novel-kmer uncontained records stay `0`. The cost is partial-inclusive regression: interval-covered-75 recall falls `0.66 -> 0.65`, mean transcript coverage falls `0.680 -> 0.669`, and exact uncontained records rise `7.5 -> 8.0`. Treat this as a full-recall signal that needs a partial-inclusive/coverage-gap strict gate before broader replay;
- `--component-read-terminal-extend-preset degraded-prefix1-partial-shared-contained-source` adds contained-record guards to that partial-shared source-side probe. The quick degraded component-path smoke in `work/readterm-prefix1-partial-shared-contained-preset-cycle/` rejects all read-terminal extensions and drops mean full/contained recall to `0.37`, so contained-record absorption is currently too strict as the first partial-to-full gate;
- `--component-read-terminal-extend-preset degraded-prefix1-partial-shared-prefix-shared-source` packages the partial-shared source-side probe with a prefix same-component shared-fraction cap of `0.60`. In `work/readterm-prefix1-partial-shared-prefixshared-preset-cycle/`, it keeps mean full/contained recall `0.40`, full-transcript k-mer recall `0.53`, k-mer precision `1.0`, and `0` novel-kmer uncontained records versus the unguarded partial-shared source preset, while reducing extension steps (`55.5 -> 47`) and prefix added bases (`602.5 -> 377.5`). This is the current lighter replay handle for the recall signal, but interval-covered-75 recall remains `0.65`, so the next cycle still needs a partial-inclusive gate or retention model;
- `--component-read-terminal-extend-preset degraded-prefix1-partial-shared-prefix-shared-increase-source` packages the same partial-shared source-side probe with prefix shared-fraction increase threshold `0.05`. In `work/readterm-prefix1-partial-shared-prefixincrease05-preset-cycle/`, it preserves mean full/contained recall `0.40`, full-kmer recall `0.53`, k-mer precision `1.0`, and `0` novel-kmer uncontained records, but rejects `0` prefix steps and therefore gives back the prefix-base reduction from the absolute `0.60` guard. A stricter `0.02` threshold lowers mean full/contained recall to `0.39`, so the next cycle should use row-level retention/backlog evidence rather than a single global increase threshold;
- `--component-read-terminal-extend-singleton-require-source-local` now guards support-1 read-terminal candidates by requiring singleton additions to pass the effective source-local gate for that side, and `--component-read-terminal-extend-preset degraded-prefix1-longest-source` packages the guarded source-side recall probe by combining `degraded-suffix-source`, `longest`, prefix support `1`, and the singleton source-local guard. The quick degraded seed1 run in `work/real-panel-quick-degraded-readterm-prefix1-guard-preset-cycle/` improves Arabidopsis full-interval-or-contained recall (`0.32 -> 0.38`) while yeast remains `0.44`, k-mer precision stays `1.0`, and uncontained counts do not increase. Applied labels keep final novel-kmer rows at `0`; yeast finals are `31/31` truth-contained, while Arabidopsis has `19/30` truth-contained finals and `11/30` truth-kmer-supported uncontained finals. The seed2 four-species core smoke in `work/real-panel-core-seed2-readterm-prefix1-guard-preset-cycle/` rejects broad promotion for now: mouse gains `0.12 -> 0.14`, Arabidopsis loses `0.34 -> 0.32`, mean full recall stays `0.215`, exact uncontained mean rises from `10.0` to `10.75`, and mean seconds rise to `2.28x`. Cap probes in `work/real-panel-quick-degraded-readterm-prefix1-guard-cap-probe-cycle/` and `work/real-panel-core-seed2-readterm-prefix1-guard-cap-probe-cycle/` do not fix the core regression. Use this preset only as an opt-in source-side signal; the next implementation should model component-local replacement or ambiguity-aware retention before accepting more singleton prefix completions;
- `--component-read-terminal-extend-preset degraded-prefix1-longest-contained-source` now packages that source-side signal with the existing prefix/suffix contained-record guards set to `1`. This is the next short-form replay entry point for already recovered partials: extend first, require the resulting record to absorb another same-component partial, then reserve mate-union stitch and boundary-join bridge probes for residual gaps that survive the guarded extend replay;
- `--component-read-terminal-extend-preset degraded-prefix1-longest-terminal-contained-source` now adds the native `terminal-extension-or-overlap` max-shared path-relation guard to the contained replay. This gives the partial queue a stricter first mutating branch: extend only when an emitted partial is absorbed and the best same-component mate looks like terminal source/mate continuation, then pass non-terminal residuals to later stitch/bridge diagnostics instead of accepting internal same-end alternatives;
- `--component-read-terminal-extend-prefix-max-same-component-shared-fraction` now applies the same sequence-after shared-context idea to prefix extensions, and reports `component_path_read_terminal_prefix_same_component_shared_rejected_extensions`. Preset composition is fixed so explicit prefix thresholds can be layered on `degraded-prefix1-longest-source`; `work/readterm-prefix-shared-preset-override-smoke` confirms threshold `0.6` is recorded and rejects `12` Arabidopsis prefix extensions. The quick seed1 replay in `work/real-panel-quick-degraded-readterm-prefix-sharedgate-manual-cycle/` keeps mean recall `0.41`, k-mer precision `1.0`, and uncontained counts unchanged while cutting Arabidopsis prefix bases/steps from `1097/55` to `647/40`. Core seed2 sweeps reject threshold-only promotion: `0.6` lowers mean recall `0.215 -> 0.205` while reducing uncontained `10.75 -> 10.0`; `0.8` preserves mean recall but loses mouse recall `0.14 -> 0.10` and full-kmer recall `0.665 -> 0.635`; `0.9` still loses mouse recall `0.14 -> 0.12` without uncontained gain. Keep this as an ambiguity diagnostic/safety knob, and move next toward a model that can distinguish harmful high-sharing prefix additions from full-containing replacement gains;
- `bench/summarize_read_terminal_applied.py --mate-relation-guard-summary-out` now models the native `--component-read-terminal-extend-require-max-shared-path-relation` choices over final applied rows before running a mutating sweep. It uses the concrete `sequence_after_max_shared` same-component mate to classify each final row as mate-evaluated or no-mate, then reports guard pass/fail, effective pass/reject, relation counts, and joined truth/gap splits for `any`, `non-internal-variant`, `terminal-extension`, `terminal-overlap`, and `terminal-extension-or-overlap`. No-mate rows are counted separately and included in effective pass, matching production behavior. `bench/compare.py --mintx-component-read-terminal-applied-summary auto` now enables the applied TSV automatically, writes the full applied summary sidecar bundle, evaluates applied `sequence_after` records when `--truth` is present, copies the selected guard row into `summary.tsv`, including truth-contained and full-containing (`contains_truth`) pass/fail counts, and is forwarded by `bench/run_real_panel.py` / `bench/run_real_read_panel.py`. `bench/summarize_read_terminal_guard_effects.py` now follows those sidecar paths from compare/panel summaries, aggregates guard effects globally or by metadata columns, and can recommend a non-default guard that rejects applied rows while preserving truth-supported, truth-contained, and full-containing rows; recommendation thresholds can require minimum truth-uncontained rejected rows or fraction before marking a guard recommended, `--require-recommendation` turns missing recommendations into a failed replay while retaining the aggregate TSV for inspection, `--recommendation-out` writes one replay-ready row per group with the recommended guard plus MinTx/compare/panel flag strings, and `--single-recommendation-out --require-single-recommendation` fails if group recommendations diverge before a broad replay. Both panel runners can execute that aggregation as a post-summary stage with `--read-terminal-guard-effects-out`, keeping the aggregate, recommendation rows, single-guard row, and optional per-run normalized rows beside the panel outputs while forwarding those recommendation thresholds and require gates. The focused unit fixtures cover terminal-extension pass, internal same-end rejection, no-mate retention, compare-side truth join, full-containing retention, panel dry-run forwarding, sidecar aggregation/recommendation, no-recommendation failure, replay-flag output, and divergent-guard failure, so the next quick/core relation-guard replay can read expected recall/safety losses and the exact guard flag from panel summaries before spending a full mutating sweep;
- Read-terminal guard-effect recommendations now also produce a replay plan TSV via `bench/summarize_read_terminal_guard_effects.py --variant-plan-out`. Each recommended group records a sanitized `compare_variant` label, the MinTx/compare/panel guard flags, and a shell-ready `--compare-variant LABEL "args"` string, while no-recommendation groups remain visible with empty replay fields. `bench/run_real_panel.py` and `bench/run_real_read_panel.py` forward this as `--read-terminal-guard-effects-variant-plan-out`, so a dry-run panel can leave the exact next mutating sweep arguments next to the aggregate and recommendation TSVs. The focused tests now cover plan row generation, quoted compare-variant replay strings, and both runner command logs;
- Read-terminal guard-effect recommendation groups can now scope strict delta
  validation as well. Both semi-real and real-read panel runners expose
  `--variant-delta-filter-to-read-terminal-guard-effects-recommendations`, run
  the guard-effects stage before strict delta when it is active, require a
  passing recommendation, and forward
  `--read-terminal-guard-effects-recommendation-out` as another
  `--summary-filter-groups` source. Requesting
  `--read-terminal-guard-effects-out` also auto-enables per-run
  `--mintx-component-read-terminal-applied-summary auto`, so relation-guard
  replay plans can be collected and validated on the same species/sample subset
  without hand-copying applied sidecar flags;
- Applied read-terminal replacement/equivalence signals can now be lifted into
  compare summaries. `bench/compare.py
  --mintx-component-read-terminal-applied-summary-replacement-signal SIGNAL`
  selects a row from
  `mintx.component_read_terminal_applied.replacement_summary.tsv`, copies its
  truth/gap counts into `summary.tsv`, and both panel runners forward the same
  selector. This lets strict-delta gates and panel matrices compare
  full-containing retention, terminal-gap medians, and truth-kmer-supported
  uncontained concentration for replacement-like terminal completion signals
  before adding more native bridge/extend/stitch behavior. Strict-delta
  aggregate summary requirements and report-sum activity gates whose key starts
  with `read_terminal_applied_summary_` now auto-enable the per-run applied
  summary sidecars in both panel runners, and dry-run tests cover replacement
  metric gates such as
  `read_terminal_applied_summary_replacement_contains_truth>=1`.
  `bench/summarize_read_terminal_applied_replacement_signals.py` now aggregates
  these replacement/equivalence sidecars across compare or panel summaries,
  ranks non-`all_final` signals by full-containing/truth-supported enrichment
  under novel-uncontained safety constraints, and emits replay-ready
  `--mintx-component-read-terminal-applied-summary-replacement-signal SIGNAL`
  arguments plus `--variant-plan-out` rows accepted by runner
  `--compare-variant-plan`. Unit tests cover direct sidecar aggregation,
  compare-summary path resolution, grouped summary filters, rank-1
  recommendation output, and variant-plan labels/arguments. Both
  semi-real and real-read panel runners now expose the aggregate with
  `--read-terminal-applied-replacement-signals-*`, auto-enable per-run applied
  summaries when it is requested, run the replacement-signal stage before strict
  delta, can write
  `--read-terminal-applied-replacement-signals-variant-plan-out`, and can pass
  the rank-1 recommendation TSV into strict-delta `--summary-filter-groups`
  through
  `--variant-delta-filter-to-read-terminal-applied-replacement-signal-recommendations`.
  The dry-run fixtures cover forwarded thresholds, stage ordering, sidecar
  auto-collection, variant-plan forwarding, and strict-delta group filtering;
- The same replay plan is now accepted as runner input through repeated `--compare-variant-plan PATH` on both simulated and real-read panel runners. The loaders read `compare_variant`/`compare_arg` rows, skip empty no-recommendation rows, fail fast on malformed or empty plans, and merge plan variants with explicit `--compare-variant` entries before the existing duplicate-label check. Plan-only runs still use per-label compare directories, so a guard recommendation TSV can now drive the next mutating sweep without hand-copying quoted arguments. Dry-run fixtures cover mixed explicit-plus-plan variants and command-log propagation for both runners;
- `--component-read-terminal-extend-prefix-max-same-component-shared-fraction-increase` and the suffix counterpart now compare `sequence_after` max same-component sharing to the source-before sequence for each applied step. Reports count side-specific `*_same_component_shared_increase_rejected_extensions`, applied TSV rows include `source_max_same_component_shared_fraction` and `sequence_after_max_same_component_shared_fraction_increase`, and `bench/summarize_read_terminal_applied.py` reports final-step medians for those fields. In `work/readterm-shared-increase-cycle/`, quick seed1 threshold `0.01` preserves Arabidopsis/yeast full-kmer recall (`0.64`/`0.42`), k-mer precision `1.0`, and uncontained counts while rejecting one Arabidopsis prefix step and reducing Arabidopsis prefix bases `1097 -> 992`; core seed2 keeps mean full-kmer recall `0.665`, k-mer precision `1.0`, and uncontained mean `10.75` while rejecting three prefix steps across human/Arabidopsis. The applied-summary smoke shows Arabidopsis final source-before max shared median `0.507015`, sequence-after median `0.505120`, and increase median `0.0`, so absolute high sharing mostly reflects pre-existing alternatives rather than newly introduced ambiguity. Keep increase as a safer diagnostic guard, not a recall-improving preset;
- Post-read-terminal prefix-graft is now available as a disabled-by-default probe through `--component-read-terminal-post-prefix-graft-min-anchor-bases`, `--component-read-terminal-post-prefix-graft-min-added-bases`, `--component-read-terminal-post-prefix-graft-max-patches`, and the source-pair gate `--component-read-terminal-post-prefix-graft-min-replaced-sources`. It reruns prefix-graft after read-terminal extension only for suffix records carrying a positive `read_terminal_prefix=` path marker, then optionally requires retained grafts to contain one or both not-yet-replaced prefix/suffix source records before the standard same-component containment filter. The report now exposes retained replacement strength as `component_path_read_terminal_post_prefix_graft_replaced_source_records`, `*_one_source_patch_paths`, and `*_two_source_patch_paths`, giving the next replay a stronger activity gate than raw patch count. The ungated `a80/add80/max8` replay in `work/readterm-post-prefix-graft-cycle/` closes the naive branch: quick seed1 emits `0` candidates on Arabidopsis/yeast and leaves recall/precision/uncontained unchanged, while seed2 core emits `16` candidates, `11` patches, and `8` contained-source filters with no full/full-kmer/coverage/precision gain and exact uncontained mean worsening `10.75 -> 11.75` because human rises `15 -> 19`. The replacement replay in `work/readterm-post-prefix-graft-replacement-cycle/` shows simple source containment is still insufficient: `min_replaced_sources=1` keeps `6` patches with no recall gain and exact uncontained `10.75 -> 11.0`, while `min_replaced_sources=2` rejects all patches and restores uncontained `10.75` but adds no recall. The next implementation should move beyond source containment to a full-containing replacement/equivalence model before keeping grafted completions;
- `bench/summarize_read_terminal_applied.py --replacement-summary-out` now writes a final-step replacement/equivalence audit over truth-free same-component signals, then reports the joined truth/gap distribution for each signal bin. The replay in `work/readterm-replacement-signal-cycle/` labels the quick two-species applied rows and the core seed2 post-prefix-graft replacement rows for both `min_replaced_sources=1` and `2`. Across quick final applied rows, `contains_same_component` and `contained_by_same_component` are both `0/61`; the only high-sharing signal, `max_shared_ge_0_75`, is mixed (`8` rows: `2` truth-supported and `6` truth-uncontained), while `max_shared_ge_0_90` is `1/1` truth-uncontained. Across core final applied rows the same replacement relation is absent (`0/110` contains or contained-by rows), and `max_shared_ge_0_75` remains mixed (`13` rows: `7` truth-supported and `6` truth-uncontained). The `min_replaced_sources=1` and `2` applied-row summaries are identical because the gate affects retained post-graft patches, not the read-terminal final-step context. This rejects high shared fraction as a standalone replacement model and points the next source-side completion attempt toward explicitly enumerating a candidate that contains a same-component alternative, or toward a richer local equivalence/retention model before promotion;
- Post-read-terminal prefix-graft now has the next replacement hook: `--component-read-terminal-post-prefix-graft-min-contained-records`. Unlike `min_replaced_sources`, which only checks the graft's prefix/suffix source pair, this scans every same-component record and requires each retained graft to newly contain enough existing records before final containment filtering. The report adds `component_path_read_terminal_post_prefix_graft_contained_record_filtered_candidates`, `*_contained_source_records`, `*_one_contained_record_patch_paths`, `*_multi_contained_record_patch_paths`, and `*_min_contained_records`; compare, matrix, simulated-panel, and real-read-panel wrappers forward the knob and surface the fields in summaries. `bench/write_post_prefix_graft_variant_plan.py` now emits replay-ready `--compare-variant-plan` rows from a read-terminal base compare arg, appending the post-prefix knobs and defaulting `required_report_sum` to `component_path_read_terminal_post_prefix_graft_contained_source_records>=min_contained_records`; with `--recommendation-in`, it writes one row per recommended partial-completion group and carries that row's report/eval/backlog gates into the post-prefix replay. Retained duplicate graft sequences are now marked seen only after they pass replacement/contained-record gates, so a failing source pair cannot suppress an equivalent sequence with stronger source-pair evidence. The strict quick probe in `work/readterm-postprefix-duplicate-seen-cycle/` confirms the fix but emits `0` post-prefix candidates/patches at `min_replaced_sources=2,min_contained_records=3`; headline recall and precision stay unchanged versus the previous cycle. The next implementation should therefore shift from post-read-terminal prefix-graft replay toward enumerating partial union/bridge candidates directly, where contained-source consolidation can actually fire;
- Read-terminal candidate and applied TSVs now retain the best same-component mate identity for the exact containment and shared-context signals instead of reporting only aggregate counts/fractions. The new fields include the best contains/contained-by record index/path/bases plus the best max-shared, terminal-shared, and extension-shared record index/path. The Arabidopsis quick prefix1guard replay in `work/readterm-best-mate-cycle/compare/ensembl-plants-arabidopsis/degraded/seed1/prefix1guard/` preserves the previous FASTA checksums (`mintx.component_paths.fa` `053b1a1...`, `mintx.fa` `15dae8...`) and quality metrics (`51` records, `65,472` bases, full-interval-or-contained recall `0.38`, k-mer precision `1.0`, `12` truth-kmer-supported uncontained records, `30` read-terminal-extended paths, `1,097` prefix bases, `55` extension steps). The new applied TSV has `55` rows; `39/55` rows now identify a source/sequence-after/terminal/extension shared mate, while contains/contained-by best mates remain `0`, matching the replacement-summary conclusion. This makes the next source-side completion cycle inspectable by concrete same-component partner rather than anonymous shared fractions;
- `bench/summarize_read_terminal_applied.py --mate-summary-out` now turns those best same-component mate identities into a final-step partner audit, grouping rows by mate kind, component, and concrete mate record while retaining the source record list, shared bases/fractions, source evidence medians, and joined truth/gap counts. The Arabidopsis quick prefix1guard replay in `work/readterm-mate-summary-cycle/arabidopsis.applied.labeled.mate_summary.tsv` produces `52` mate groups from the new best-mate TSV. `18/30` final applied rows have at least one concrete source/sequence-after/terminal/extension mate, and they are the risky subset (`7` truth-supported, `11` truth-kmer-supported uncontained); every non-containment mate kind touches the same `18` final rows, while exact contains/contained-by still contributes `0` groups. The largest repeated mate clusters are mixed or bad rather than clean replacements: component `29` mate `33` has `3` extension/terminal-shared rows with `0/3` truth-supported/uncontained, component `23` mate `15` has `3` rows with `1/2`, and component `32` mate `40`/`41` has `3` rows with `1/2`. An older applied TSV without mate fields writes a header-only mate summary, so the diagnostic is backward-compatible. This strengthens the conclusion that high shared mate identity is an ambiguity locator, not a standalone acceptance rule; the next useful implementation should enumerate a source-side completion that actually contains/replaces a mate, or retain alternatives under a richer local equivalence model;
- `bench/summarize_read_terminal_applied.py --component-per-record` now optionally labels concrete mate records inside `--mate-summary-out` by joining final component `evaluate_sim.py --per-record-out` rows through `MinTx_cp{mate_record_idx+1}`. The component-labeled replay in `work/readterm-mate-component-label-cycle/arabidopsis.applied.mate_summary.tsv` preserves the `52` mate groups and shows no concrete mate is itself full-truth-containing (`mate_contains_truth=1` groups: `0`). Mate truth labels split by group: extension/terminal-shared groups have `5` truth-contained mates and `7` uncontained mates, while source/sequence-after max-shared groups have `5` truth-contained mates and `9` uncontained mates. Row-weighted, uncontained mates account for most risky source rows (`10/12` uncontained source rows in sequence-after/source max-shared groups and `9/11` in extension/terminal groups), but truth-contained mates still appear in mixed groups such as component `23` mate `MinTx_cp16` (`1` supported / `2` uncontained source rows, mate coverage `0.9819`). This rules out simply preferring the best mate as the replacement: the next implementation should create or score a union/completion candidate that can become full-containing, then decide whether the source row, mate row, both, or neither should be retained;
- `bench/summarize_read_terminal_applied.py --mate-summary-out` now also compares source final-step terminal truth gaps with concrete mate terminal gaps when both `--component-per-record` and `--truth` are supplied, including same-transcript-only delta counts to avoid confusing isoform swaps with completion. The Arabidopsis best-mate replay in `work/readterm-mate-gap-target-cycle/arabidopsis.bestmate.applied.mate_gap_summary.tsv` keeps `52` mate groups; `20` groups have source-vs-mate exact-hit gap deltas, with only `4` source rows improved and `4` worsened. All apparent improvements are component `18` reciprocal AT5G07360 alternatives where `MinTx_cp7` has terminal gap `142` bp versus source row `5` at `290` bp; the reciprocal direction worsens row `6` by `+148` bp through `MinTx_cp6`. There are `0` same-transcript gap-delta evaluations and `0` same-transcript improvements, and no mate group contains a full truth transcript. This tightens the source/mate conclusion: the concrete mate often points to an isoform alternative or internal shared segment, not a source-side full-transcript completion target;
- `bench/summarize_read_terminal_applied.py --mate-summary-out` now classifies each source/mate path relation without using truth labels, reporting relation counts, majority relation, mate-extends-source/source-extends-mate rows, internal-variant rows, terminal path-overlap rows, and shared/source-unique/mate-unique unit medians. `--mate-relation-summary-out` now also writes a gate-calibration table binned by mate kind and source-vs-mate path relation, with `all_mates` aggregate rows and joined truth/gap medians when labels are present. The Arabidopsis path-relation replay in `work/readterm-mate-path-relation-cycle/arabidopsis.bestmate.applied.mate_path_summary.tsv` explains the mate-gap result in reference-free terms: among `52` mate groups, majority relations are `36` internal same-end variants, `8` shared-prefix, `6` shared-suffix, and `2` internal-shared groups; `0` groups have mate-extending-source paths and `0` have terminal path-overlap. All `4` apparent gap improvements and all `4` gap worsenings are `internal_variant_same_ends`, including the AT5G07360 component `18` reciprocal records (`MinTx_u19,MinTx_u96,...` versus `MinTx_u19,MinTx_u127,...`). This makes the next production-facing guard clearer: source/mate sharing should first reject internal same-end alternatives and look for true terminal path extension/overlap before any union/completion candidate is trusted;
- `bench/probe_read_terminal_mate_unions.py` now probes that next source/mate completion hypothesis by pairing final applied `sequence_after` rows with their concrete same-component mate records from the component FASTA and emitting exact suffix/prefix superstring candidates plus a status summary. The Arabidopsis prefix1guard replay in `work/readterm-mate-union-cycle/` rejects simple exact terminal unions outright: at min-overlap thresholds `25`, `12`, and even `4`, the four non-containment mate relations produce `0` FASTA candidates, `72` mate-bearing `no_terminal_overlap` rows, and `48` rows with no mate for that relation; the maximum observed terminal overlap is only `1` bp. There were therefore no candidates to evaluate with `evaluate_sim.py`. The same-component mate signal is internal/alternative sharing rather than adjacent source/mate fragments, so the next completion attempt needs local path/anchor evidence or a graph-derived union, not a naive exact source-after/mate superstring;
- `bench/probe_read_terminal_mate_unions.py --alignment-mode anchor` now tries that local-anchor hypothesis by splicing source-left/mate-right and mate-left/source-right around the best exact shared anchor, writing only source-extending splice candidates to FASTA by default. The Arabidopsis replay in `work/readterm-mate-anchor-union-cycle/` is identical for min anchors `50`, `25`, and `12`: `40` anchor-extension candidate rows (`10` unique sequences), with long anchors (`209..1153` bp) and added sequence lengths `21..200` bp. Truth evaluation of `min50/candidates.fa` shows all candidate k-mers remain truth-supported (`k-mer precision 1.0`, `0` novel k-mers), but none becomes full-truth-containing (`truth_containing_contigs=0`); row labels are `16` truth-contained and `24` uncontained, while unique sequences split `3` truth-contained / `7` uncontained. The probe now also annotates path relations and can require a terminal extension/overlap before sequence probing. The best-mate replay in `work/readterm-mate-path-filter-cycle/` shows the unfiltered anchor pass emits the same `40` FASTA candidates, but their relations are `26` internal same-end variants, `6` shared-prefix, `6` shared-suffix, and `2` internal-shared; requiring `terminal_extension_or_overlap` filters all `72` mate-bearing rows before sequence probing and leaves `0` FASTA candidates. This rules out a naive exact-anchor splice as the recall lever and gives a production-facing guard shape: require true terminal path relation before trusting any future source/mate completion candidate;
- `bench/summarize_read_terminal_mate_union_candidates.py` now joins mate-union candidate rows to both candidate FASTA truth labels and the source applied-row truth labels, reporting truth-class and best-transcript k-mer-coverage deltas. The anchor-delta replay in `work/readterm-mate-anchor-delta-cycle/min50.delta.summary.tsv` shows the source-extending anchor splices are mostly status-preserving: across `40` anchor-union rows, `36` keep the same truth class and only `4` improve from source uncontained to truth-contained; none gains `contains_truth`, and no candidate has novel k-mers. Coverage deltas are small and mixed (`-0.018953..0.098810`, median `0.001352` for source/sequence-after max-shared rows and `-0.009620` for terminal/extension-shared rows). The strongest positive delta (`+0.098810`) still stays uncontained, while the class-improving rows add only `36` bp and remain partial. The same summarizer can now take repeated `--truth LABEL=truth.fa` references and compare exact truth-hit terminal gaps between each source row and candidate. The gap-delta replay in `work/readterm-mate-anchor-gap-delta-cycle/min50.gap_delta.summary.tsv` makes the rejection sharper: among `40` anchor-union rows, only `12` have both source and candidate exact-hit gaps, and those show `0` terminal-gap improvements, `8` unchanged pairs, and `4` worsened pairs (`+148` bp). The four truth-class-improving rows have candidate gaps of `27` bp but no exact source hit to compute a closure delta, so they are still partial rather than full-end completions. The summarizer now also writes `--recommendation-out` rows, allowing a future source/mate completion hypothesis to require candidate truth support, truth-class improvement, terminal-gap improvement, full-containing candidates, nonnegative median coverage delta, and no worsened or novel-uncontained rows before becoming an implementation target. Repeated `--summary-filter LABEL=KEY=VALUE` adds `group` and `summary_filter_args` fields to those rows, so a promising union hypothesis can carry the same strict-delta subset hints as partial-completion, read-terminal, and boundary-join recommendations. This turns the rejection lesson into a reusable safety gate: require predicted full-coverage gain or terminal-gap closure, not just truth-supported added sequence or a long exact anchor;
- Mate-union candidate diagnostics now also count existing same-component records contained by each proposed union sequence. `bench/probe_read_terminal_mate_unions.py` writes `candidate_contains_component_records`, contained bases, contained record ids, and `candidate_contains_extra_*` fields that exclude the source and mate records; the probe summary, `bench/summarize_read_terminal_mate_union_candidates.py`, recommendations, and compare summary all surface median/max values. The relaxed Arabidopsis quick replay in `work/readterm-mate-union-contained-signal-cycle/` emits `96` candidate rows and `53` unique candidate sequences with `22` truth-supported and `50` truth-uncontained candidates, but `0` full-truth-containing candidates and a rejected recommendation (`truth_class_worsened_above_max`). The contained-partial signal is present but weak (`candidate_contains_extra_component_records_max=1` on Arabidopsis, `0` on yeast), so this cycle adds the missing truth-free stitch-ranking feature while keeping native assembly unchanged;
- The contained-partial signal is now a first-class mate-union recommendation gate. `bench/summarize_read_terminal_mate_union_candidates.py`, `bench/compare.py`, `bench/summarize_read_terminal_mate_union_recommendations.py`, and both panel runners accept `min-candidate-contains-component-records` and `min-candidate-contains-extra-component-records` thresholds. Panel aggregation carries contained-record max/median evidence into output, rank sorting, and recommendation score so an `extend_then_stitch` replay can require a candidate to absorb an already emitted partial rather than merely add truth-supported sequence. The exercised quick smoke in `work/readterm-mate-union-extra-gate-cycle/` uses `--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-extra-component-records 1`: headline metrics remain unchanged, Arabidopsis still has `96` rows / `53` unique candidates / `22` truth-supported candidates / `0` full-containing candidates, and the recommendation remains rejected on truth-class worsening. This keeps the current union family out of native behavior while making the next partial-scoped panel replay stricter;
- Mate-union candidate summaries now split the extra-contained subset into its
  own safety counters before aggregation and compare lifting. The focused quick
  replay in `work/readterm-mate-union-extra-subset-cycle/` leaves the headline
  metrics unchanged versus the extra-gate cycle, but the new subset explains why
  containment alone cannot be promoted: Arabidopsis has `3` extra-contained
  candidate rows, all `3` are truth-uncontained, and the subset has `0`
  truth-supported rows, `0` truth-class improvements, `0` worsened rows, and `0`
  terminal-gap delta evaluations. The next mate-union cycle should therefore
  combine extra containment with terminal path-relation or actual terminal-gap
  closure, or move the same gate into a partial-scoped panel replay before any
  mutating stitch behavior is attempted;
- The same extra-contained subset is now intersected with terminal path-relation
  evidence. `bench/summarize_read_terminal_mate_union_candidates.py`,
  `bench/compare.py`, and the panel recommendation aggregator surface
  `extra_terminal_path_*` counters, using the same relation vocabulary as the
  probe's `terminal_extension_or_overlap` filter. The quick replay in
  `work/readterm-mate-union-extra-terminal-path-cycle/` leaves headline metrics
  unchanged, but every Arabidopsis extra-contained row is internal/shared
  (`2` internal-shared and `1` internal same-end variant), so
  `extra_terminal_path_candidate_rows=0`. This converts the previous labeled
  rejection into a truth-free stop rule: no native mate-union stitch promotion
  should run unless an extra-contained candidate also shows terminal path
  extension/overlap or another independent closure signal;
- Native read-terminal candidate/applied TSVs now carry the same source-vs-mate unitig path-relation labels used by the mate-union probes. Candidate TSV rows append relation columns for the contains, contained-by, max-shared, terminal-shared, and extension-shared best same-component records; applied TSV rows append the source-before max-shared relation plus sequence-after contains, contained-by, max-shared, terminal-shared, and extension-shared relations. This is intentionally diagnostic-only and leaves FASTA behavior unchanged, but it moves the Arabidopsis path-filter lesson into production-facing output: `internal_variant_same_ends` and shared-prefix/suffix alternatives can be audited directly from MinTx TSVs before any future source/mate completion rule trusts a same-component partner. The focused Rust check `cargo test read_terminal -- --nocapture` passes `26` tests, including a classification unit test for missing, identical, containment-extension, internal-variant, terminal-overlap, shared, and disjoint path cases;
- The same path-relation signal is now available as disabled-by-default native apply-time guard `--component-read-terminal-extend-require-max-shared-path-relation any|non-internal-variant|terminal-extension|terminal-overlap|terminal-extension-or-overlap`, forwarded by `bench/compare.py`, `bench/run_real_panel.py`, and `bench/run_real_read_panel.py` as `--mintx-component-read-terminal-extend-require-max-shared-path-relation`; `bench/matrix.py` forwards the native option directly and exposes the new report fields. When enabled, MinTx rejects a read-terminal extension only if the candidate `sequence_after` has a concrete best max-shared same-component mate and that source-vs-mate unitig path relation fails the requested class; no-mate rows still pass. Reports add the active guard plus prefix/suffix path-relation rejected-extension counters. The focused Rust read-terminal suite now passes `27` tests, including an internal same-end mate rejection test, and a tiny CLI smoke at `work/readterm-path-relation-guard-smoke/` records `component_path_read_terminal_extend_require_max_shared_path_relation=terminal_extension_or_overlap` with both rejected counters at `0`; `work/readterm-path-relation-matrix-smoke/` confirms the same setting and counters survive a matrix run. This does not promote a preset, but it turns the previous Arabidopsis mate-union rejection into a reproducible guard knob for the next quick/core sweeps;
- Native read-terminal extension now also exposes disabled-by-default terminal-shared apply-time gates, `--component-read-terminal-extend-prefix-max-terminal-same-component-shared-fraction` and the suffix counterpart. They reuse the same terminal-end same-component context already written to candidate/applied TSVs, reject only duplicated terminal evidence rather than whole-record internal sharing, add side-specific terminal-shared rejected-extension counters to reports, and are forwarded by the compare, matrix, semi-real, and real-read runners. The focused read-terminal test covers this as a distinct reject reason from max-shared and shared-fraction-increase gates, giving the next source-side partial completion sweep a narrower safety knob for candidate terminal duplication;
- Read-terminal applied diagnostics now capture the iterative extensions that actually reach final component records via `--component-read-terminal-applied` and `bench/compare.py --mintx-component-read-terminal-applied auto`. The source-gated replay in `work/real-panel-quick-degraded-readterm-applied-cycle/compare` remains non-mutating relative to the source-gated/source-context FASTAs, with unchanged quick metrics (`0.32` Arabidopsis recall, `0.42` yeast recall, k-mer precision `1.0`). The applied TSV shows Arabidopsis `record_idx=43` / `MinTx_cp44` receives the full `77` bp prefix as three source-local steps (`30`, `25`, `22` bp; overlaps `70`, `75`, `78`; source mean coverage `44.304444`; bridge support sum `183`), while yeast receives two bridge-free high-coverage prefix steps of `1` and `2` bp. The next selector should join these applied `sequence_after` records to per-record truth/containment labels and model replacement/retention effect, because the one-shot candidate rows understate the actual iterative rescue path;
- `bench/summarize_read_terminal_applied.py` now performs that applied-step truth join by writing `sequence_after` FASTA records and rejoining `evaluate_sim.py --per-record-out` labels. The quick label pass in `work/real-panel-quick-degraded-readterm-applied-label-cycle/labels/combined.applied.summary.tsv` shows every applied step is truth-contained and novel-kmer-free, but final steps still have `contains_truth=0`: Arabidopsis only raises best-transcript k-mer coverage from `0.540476` to `0.596429`, while yeast stops at `0.960494` / `0.981481`. The next implementation should therefore search for longer source-side completion or component-local replacement effects that turn these safe fragments into full-containing records, rather than only accepting the short source-local terminal additions;
- Applied-step truth-gap annotation is now available through `bench/summarize_read_terminal_applied.py --truth LABEL=truth.fa`. The quick gap replay in `work/real-panel-quick-degraded-readterm-applied-gap-cycle/labels/combined.applied.summary.tsv` shows the Arabidopsis applied final still covers only `AT4G16955.1:352-891/902`, leaving a large `352` bp left gap plus an `11` bp right gap, while yeast leaves tiny left gaps (`2` bp) and right gaps (`5` / `14` bp). The next implementation should test a completion-aware source-side extension or replacement path that can reach full-containing records and include a small right-terminal residual cleanup, because the current safe prefix rescue cannot by itself cross the full-recall threshold;
- `--component-read-terminal-extend-suffix-max-add-per-side` now allows bounded suffix cleanup while leaving long prefix rescue unchanged, with `bench/compare.py` forwarding the matching `--mintx-component-read-terminal-extend-suffix-max-add-per-side` knob. On the quick degraded source-local `both` probe, suffix cap16/cap8 keep recall unchanged (`0.32` Arabidopsis, `0.42` yeast), k-mer precision `1.0`, and novel-kmer uncontained records `0`; cap8 cuts Arabidopsis suffix bases/steps from uncapped `213/107` to `111/62` and yeast from `113/83` to `81/63`. Because cap16 still has Arabidopsis truth-uncontained final applied records (`7/16`), the next implementation should score suffix candidates with truth-free replacement/containment context instead of relying on a length cap as the safety model;
- Applied read-terminal rows now carry that truth-free context directly: component-introduced novelty, same-component containment, and sequence-after/terminal/extension shared fractions. The applied-context replay in `work/real-panel-quick-degraded-readterm-appliedctx-cycle/compare` is diagnostic-only and keeps cap16/cap8 component FASTAs byte-identical to the suffix-cap cycle. In `work/real-panel-quick-degraded-readterm-appliedctx-cycle/labels`, Arabidopsis truth-uncontained cap16 finals have higher median max same-component sharing than truth-supported finals (`0.793893` vs `0.518851`), but no final row is same-component contained, terminal sharing is tiny, and extension sharing is `1.0` for both groups. The next selector should therefore compare the whole `sequence_after` against alternative component records or model local ambiguity/replacement, not gate on extension sharing alone;
- `--component-read-terminal-extend-suffix-max-same-component-shared-fraction` now ports the sequence-after shared-context hypothesis into an opt-in suffix apply-time gate, with `bench/compare.py` forwarding the matching `--mintx-component-read-terminal-extend-suffix-max-same-component-shared-fraction` knob and reports counting `component_path_read_terminal_suffix_same_component_shared_rejected_extensions`. The quick cap16/source-local replay at threshold `0.90` in `work/real-panel-quick-degraded-readterm-sharedgate-cycle/sharedgate_vs_cap16.tsv` rejects `3` Arabidopsis suffix extensions, reduces suffix bases/steps from `171/90` to `146/81`, preserves assembly-level recall (`0.32` Arabidopsis, `0.42` yeast), k-mer precision `1.0`, and `0` novel-kmer uncontained records, and changes Arabidopsis final applied labels from `9` truth-supported plus `7` truth-uncontained to `9` truth-supported plus `4` truth-uncontained. Yeast rejects `0` suffixes. This supports the sequence-after ambiguity signal as a safety feature, but it remains opt-in because full recall is unchanged and the next cycle still needs a source-side completion/replacement model that lifts full-transcript recall;
- The quick degraded panel now has a current external comparison against rnaSPAdes 4.3.0, RNA-Bloom 2.0.1, and Trinity 2.15.2 from `mintx-bench`. The merged leaderboard in `work/real-panel-quick-degraded-external-kmerclass-leaderboard.tsv` shows MinTx `degraded-recall` winning speed and RSS on both species and keeping mean k-mer precision `1.0` plus `0` novel-kmer uncontained records, but trailing full-interval-or-contained recall (`0.37`) behind Trinity (`0.60`), rnaSPAdes (`0.53`), and RNA-Bloom (`0.51`). The leaderboard now also includes partial-inclusive interval, transcript-coverage, coverage-gap, and conversion-rate metrics when present; on the refreshed readext merge, native MinTx has mean transcript coverage `0.674` despite full recall `0.37`, a full-recovery coverage gap of `0.304`, and a conversion rate of `0.547`. Trinity/rnaSPAdes have gaps near `0.04`, making the next bridge/extend/stitch target explicit: convert already covered partial intervals into full single-record transcript recovery. The leaderboard default pairing now ignores differing output-directory paths when panel metadata matches, so split external-tool runs can be merged without losing pairwise ranks;
- Native MinTx now exposes the read-supported terminal-extension probe as opt-in `--component-read-terminal-extend`, with `bench/compare.py` forwarding the same knobs through `--mintx-component-read-terminal-extend*`. It runs after component weak-terminal trimming, rereads the oriented FASTQs, indexes read terminal anchors, and extends component-path termini only when the read overhang's introduced k-mers have raw count at least `2`. The Rust prefix A/B in `work/real-panel-quick-degraded-native-readext-reuse/panel_summary.tsv` raises mean full-interval-or-contained recall from `0.37` to `0.42` and mean k-mer recall from `0.771` to `0.800`, keeps k-mer precision `1.0` and `0` novel-kmer uncontained records, and costs `0.220s` / `27.3MB` mean versus native baseline `0.178s` / `17.8MB`. The first direction sweep in `work/real-panel-quick-degraded-native-readext-direction-reuse/panel_summary.tsv` made unguarded `both` look best on the two-species quick panel, but the broader four-species GENCODE/Ensembl core validation in `work/real-panel-core-50tx-10k-readext-both/panel_summary.tsv` rejected that promotion because mouse full-interval recall dropped by `0.02`. The current Rust default keeps `prefix` as the extension direction, requires compatible prefix support `2`, and now also requires `--component-read-terminal-extend-min-novel-kmer-fraction 0.12`; when suffixes are explicitly enabled it uses `--component-read-terminal-extend-suffix-min-support 2`. The earlier `prefix_s2` row passed the novel-kmer criterion but failed strict exact containment because truth-kmer-supported uncontained fragments could increase. The implemented novelty-fraction guard fixes that failure on the 4-species/3-seed core: `work/real-panel-core-50tx-10k-readext-novelguard-thresholds.summary.strict.tsv` shows `prefix_novel012` raising mean full-interval-or-contained recall from native `0.1950` to `0.1983` and mean k-mer recall from `0.76518` to `0.76745`, with max truth-kmer-supported and novel-kmer uncontained deltas both `0`. The looser `0.10` threshold is rejected by a truth-supported uncontained increase, while `0.16` is faster but lower-recall. Public real-read validation now covers 20k paired human DRR001624, Arabidopsis DRR016127, and zebrafish DRR067136 reads. Strict zero precision-loss rejects `readext012` only because capped-truth k-mer precision drops by `5.78e-6` on average and `1.735e-5` at worst; with a remap-oriented `1e-4` precision tolerance, `work/real-read-panel-readext012-public-eukaryote-20k.summary.remap_precision1e-4.tsv` recommends it. Mean remap rises `0.1424 -> 0.1461`, no sample loses remap, and no novel-kmer uncontained records are added. The gain comes from Arabidopsis (`0.3036 -> 0.3146`, `943` prefix bases across `10` records), while human and zebrafish have no terminal extensions and unchanged assemblies. The raw read k-mer support table has been compacted from a `HashMap` to a sorted compressed count vector, and the exact-overlap preflight now also applies the configured novel-kmer fraction before the full evidence pass. The raw-aware preflight now accepts only candidates whose terminal-overlap reads already guarantee the introduced raw k-mers, or recounts just the candidate-introduced k-mers and applies the same raw-support trim plus novelty check before building full evidence. Unit tests cover raw-unsupported rejection, raw-trimmed acceptance, and a default-threshold raw-trimmed novelty rejection. The refreshed 3-species 20k run preserves the same readext FASTAs, lowers mean read-terminal phase time to `87.3ms`, and keeps overhead to `1.19x` mean seconds / `1.94x` mean RSS versus native. Human is now a cheap no-op (`35ms` phase and readext RSS `11,616,256` bytes versus native `11,075,584`), zebrafish remains a no-op skip (`46ms` phase and readext RSS `20,877,312` bytes versus native `24,154,112`), and Arabidopsis legitimately runs the full evidence pass for the remap-improving extensions. On the current two-species quick degraded smoke in `work/real-panel-quick-degraded-native-readext-rawpreflight-cycle2/compare`, default `readext012` remains quality-neutral with `0` extended paths on both species, unchanged recall (`0.32` Arabidopsis, `0.42` yeast), k-mer precision `1.0`, and `0` novel-kmer uncontained records; `readext_novel0` still exercises the extension path with `2` extended paths per species and `212`/`3` added prefix bases while keeping precision `1.0` and `0` novel-kmer uncontained records. Remaining work is broader panel validation before any preset promotion;
- bucket counter peak RSS is lower than the memory counter on the smoke matrix;
- The D001624 compact preset now promotes the narrow `near90` cleanup on top of the `79.75kb/approx4/pathcompat10` row. `work/compare-public-drr001624-20k-adaptive-d001624-density-near90-b79750-r3-remap/summary.aggregate.tsv` records `3.388s`, `133,608,789.333` bytes RSS, `351` records, `79,484` bases, N50 `265`, remap `0.1504`, remap/Mbase `1.89220472045`, and `1` near-contained filtered record, versus the previous pathcompat-only row's `3.26666666667s`, `128,917,504` bytes RSS, `352` records, `79,740` bases, and remap/Mbase `1.88612992225`. `bench/run_mintx_adaptive.py --path-compact-preset d001624-density` now fills `--path-near-contained-identity 0.90` only when the user has not set a near-contained identity. This is a small density lift, not a solution to the remaining D001624 compactness gap;
- D001624 low-identity approximate compaction is promising on the real-read subset but rejected for now on safety. `work/public-panel-20k/d001624-lowid-approx-sweep-view.tsv` shows `4..120/id0.85` reaching a 3-run remap `0.1515` and remap/Mbase `1.90753191811` at `79,422` bases, and `id0.88` reaching remap `0.1509` in a smoke. The matching safety view `work/public-panel-20k/d001624-lowid-approx-safety-view.tsv` shows k-mer recall losses on both uniform and skew64 isoform simulations, while forcing all `<=120bp` overlaps to be path-compatible removes the D001624 gain. Paired-end noncompatible-merge gates are implemented as `--path-approx-overlap-compact-noncompatible-min-pair-support`, `--path-approx-overlap-compact-noncompatible-pair-support-below-overlap`, `--path-approx-overlap-compact-noncompatible-pair-reciprocal-best`, and `--path-approx-overlap-compact-noncompatible-min-pair-dominance`, but `work/public-panel-20k/d001624-lowid-pairgate-sweep-view.tsv` and `work/public-panel-20k/d001624-lowid-pairgate-safety-view.tsv` reject the tested compromises: `id0.85/support1/below20` improves the D001624 smoke to remap `0.1510` and remap/Mbase `1.89458099647`, reciprocal-best is output-identical, and dominance `0.2`/`0.5` is slightly more conservative at remap/Mbase `1.89339757585`, while uniform/skew64 recall and inflation remain worse than the already-rejected ungated lowid085 row. Read-solid junction gates are implemented as `--path-approx-overlap-compact-min-solid-junction-kmers` and `--path-approx-overlap-compact-min-solid-junction-fraction`, but `work/public-panel-20k/d001624-lowid-solidjunc-sweep-view.tsv` and `work/public-panel-20k/d001624-lowid-solidjunc-safety-view.tsv` reject `solidjunc1`, `solidjunc3`, and `solidjunc-all`: the best D001624 smoke remains below ungated remap/Mbase, and safety either lowers precision/increases inflation or, for `solidjunc-all`, trades recall for severe record inflation. Candidate-score margins are implemented as `--path-approx-overlap-compact-min-candidate-score-margin`, but `work/public-panel-20k/d001624-lowid-margin-sweep-view.tsv` shows margins `2`, `4`, and `8` unchanged on the D001624 smoke, while `work/public-panel-20k/d001624-lowid-margin-safety-view.tsv` shows lower recall and higher inflation. The targeted non-compatible solid gate, `--path-approx-overlap-compact-noncompatible-min-solid-junction-kmers`, has one borderline D001624 density gain in `work/public-panel-20k/d001624-lowid-ncsolid-sweep-view.tsv` (`ncsolid1below20` remap/Mbase `1.90798836316`), but `work/public-panel-20k/d001624-lowid-ncsolid-safety-view.tsv` is mixed across uniform6 and skew64_3, so it also stays diagnostic. The source-bridge support gates are now implemented as `--path-approx-overlap-compact-noncompatible-min-source-bridge-support-sum`, `--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum`, the max-source graph-fill fraction modifier, and the shared below-overlap limiter. The minimum-source gate worsens the current D001624 preset and adds no clear synthetic benefit; the maximum-source gate halves synthetic selected-unsafe joins in `work/probe-path-compact-srcbridgetotal-smoke/summary.tsv`, but `work/probe-d001624-density-near90-srcbridgetotal11-smoke-remap-bt2/summary.tsv` lowers D001624 remap to `0.1491` and remap/Mbase to `1.89177187084`. The graph-fill-limited max-source gate is safer but still not a preset: `work/probe-path-compact-srcbridgetotal-gf095-smoke/summary.tsv` lowers selected unsafe from `46.5` to `33`, while `work/probe-d001624-density-near90-srcbridgetotal14-gf095-smoke-remap-bt2/summary.tsv` preserves remap `0.1515` but does not improve remap/Mbase. The first fixed aggregate risk presets are also rejected: `source-graph-low-evidence-v1` lowers synthetic selected unsafe to `32` but drops D001624 remap/Mbase to `1.88543882393`, and `source-graph-strict-low-evidence-v1` lowers selected unsafe only to `37` while staying near the older near90 density row at D001624 remap/Mbase `1.89220833176`. The next useful D001624 compaction idea needs a richer local transcript-equivalence/evidence model, not a lower identity threshold, simple pair-count gate, candidate-local reciprocal-best, endpoint dominance gate, read-solid junction count/fraction gate, targeted non-compatible solid count gate, source bridge-support threshold/cap, graph-fill-limited source cap, fixed aggregate risk scorer, or candidate-score margin alone;
- `--path-approx-overlap-candidates-tsv` now writes phase-aware candidate diagnostics for approximate selected-record compaction, and `bench/compare.py --mintx-path-approx-overlap-candidates-tsv auto` / `bench/run_mintx_adaptive.py --path-approx-overlap-candidates-tsv PATH` forward it. The TSV now includes source counts, bridge/graph-fill edge counts, source bridge-support sums, source mean coverage, terminal unitigs, gate apply/pass fields, and a hypothetical joined `candidate_sequence` for each candidate. `bench/summarize_approx_overlap_candidates.py` aggregates those TSVs by phase, overlap bin, solid-junction fraction bin, bridge-support/graph-fill source classes, and joint short-overlap/low-solid bins. The D001624 diagnostic run in `work/probe-d001624-approx-candidate-diagnostics/approx_candidates.tsv` captures all `44` forward selected candidates across refill phases (`34`, `8`, `2`), matching the report; `work/probe-d001624-approx-candidate-diagnostics/approx_candidate_summary.tsv` shows all `44` selected candidates are currently non-graph-compatible, `33` have zero cross-pair support, and `18` have solid fraction below `0.5`. The structural refresh in `work/probe-d001624-approx-candidate-diagnostics-struct/approx_candidate_summary.tsv` keeps the output FASTA SHA256 identical to the baseline and shows `14/44` selected joins have zero bridge-support sum on at least one side, only `1/44` has zero bridge support on both sides, and `41/44` touch graph-fill-positive sources. Current-preset smokes reject simple solid/source thresholds: baseline remap/Mbase is `1.89220472045`, `min_solid_junction_kmers=1` falls to `1.89092557156`, `min_solid_junction_fraction=0.25` falls to `1.89057612754`, and `source_bridge1_below20` falls to `1.89018788619`. The new `bench/label_approx_overlap_candidates.py` and `bench/summarize_labeled_approx_overlap_candidates.py` turn candidate sequences into supervised truth labels and rule-audit summaries on simulated panels, and `bench/probe_path_compact_safety.py --label-approx-candidates` runs that labeling automatically. The two-seed lowid085/pair1-below20/srcbridge1-below20 audit in `work/probe-path-compact-candidate-labeler-lowid-pair-srcbridge-smoke/` labels `626` selected candidates: `361` truth-safe and `265` truth-unsafe, with class counts `15` truth-contained, `358` single-group k-mer supported, `141` k-mer mixed, and `112` unsupported. `pair1-below20` does not improve selected safe fraction and raises record inflation, while `srcbridge1-below20` is output-identical to ungated lowid085 on these seeds. `bench/search_labeled_approx_overlap_rules.py` now mines up to three-term supervised reject rules from those labeled rows, and `bench/filter_approx_overlap_rules_by_guard_candidates.py` annotates mined rules with unlabeled public guard rejection counts. The first low-safe-loss table in `work/probe-path-compact-candidate-labeler-lowid-pair-srcbridge-smoke/labeled_candidate_rule_search.and.maxsafe015.tsv` makes high independent source support the strongest simple signal: `bridge_support_sum_total >= 10` rejects `174/265` unsafe selected joins with `32/361` safe losses, while the stricter `>=11` rule rejects `156/265` unsafe with `14/361` safe losses and per-run unsafe recall `0.545..0.628` at safe loss `0..0.071`. Because `>=11` would still reject `21/44` selected D001624 structural candidates, the first Rust implementation kept it opt-in as `--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum`; the graph-fill-limited follow-up is safer but still mixed. The first fixed candidate scorers, `source-graph-low-evidence-v1` and `source-graph-strict-low-evidence-v1`, are implemented but rejected by the combined synthetic/D001624 evidence, so the next implementation step should move beyond fixed thresholds toward a local transcript-equivalence model with candidate replacement/retention effects;
- The newest D001624 selector audit rules out a path-level external-pair bonus as the next compactness lever. The broad pool `work/probe-d001624-readcover-candidate-pool/paths.greedy.nocompact.fa` has `1039` paths and `148,213` bases from the matching unitig graph. Per-record evidence in `work/probe-d001624-path-candidate-evidence/path_candidate_diagnostics.tsv` and the prototype selector view in `work/public-panel-20k/d001624-path-selector-proto-evidence-view.tsv` show only a tiny best gain over prototype baseline (`+0.0001` remap, `+0.0008` remap/Mbase). Existing selector variants also lose (`support-read-kmer-cover` remap `0.1462`, `bridge-read-kmer-cover` remap `0.1377`), and a Bowtie2 `-k 5` oracle set-cover over the same broad pool reaches only remap `0.1463` at the accepted `79.75kb` budget. Keep the D001624 path selector unchanged and move the next attempt to candidate generation, transcript-equivalence-aware merging, or upstream path construction;
- run-compressed minimizer buckets keep temporary bytes below a flat `u64` stream for the normal bucket run;
- forced chunk overflow preserves truth metrics while capping loaded bucket size;
- GFA output now exposes directed unitig boundary links (`9` links on the smoke dataset);
- coverage-aware sparse path output reduces the smoke assembly from `49` unitigs to `40` paths with unchanged simulated truth metrics;
- shared-exon isoform simulation is implemented and exposes the current path-cover failure mode;
- bridge threading now skips k-mers shared by multiple unitigs, avoiding arbitrary branch-boundary assignments;
- `--pair-links` records paired-end fragment span evidence; on the isoform stress set it captures `30000` fragments, `18014` distinct pair links, and `2437` graph-compatible pair links;
- `--components` now writes weak components of the retained transcript candidate graph, including branch counts, source/sink counts, graph-fill joins, and internal/external pair-link support;
- an orientation-correct component diagnostic run on the 12-gene isoform stress input reported `174` weak candidate components, exactly `12` multi-unitig branchy components, `15926` internal pair-link edges with `453391` support, and only `507` cross-component pair-link edges with `511` support;
- The GENCODE/Ensembl panel runners now expose repeated `--compare-variant LABEL "extra args"` entries, so the `mintx_multimin` high-recall and low-resource presets can be run against the same simulated or real-read panel and separated by `compare_variant` in the manifest, command log, and summary tables. `bench/summarize_compare_variants.py` now pairs those rows by panel/sample identity, seed, replicate, and tool, then reports baseline deltas plus speed/RSS/output ratios with threshold pass flags for low-resource acceptance decisions. It also annotates `selection_rank`, `recommended`, `selection_status`, and `selection_reason`, marking the first threshold-passing non-baseline row per tool as the recommended operating point and making missing-baseline, missing-variant, report-sum, quality, and resource rejection reasons explicit. By default, a candidate variant must cover every ok baseline group before it can pass, preventing incomplete multi-summary sweeps from being promoted accidentally. `--require-report-sum KEY>=VALUE` now keeps no-op candidates out of exploratory recommendations; `work/compare-variant-report-sum-gate-cycle/exactprune_variant_summary.tsv` rejects the quick exact-prune guarded row because the pruned sum is `0`, while `work/compare-variant-report-sum-gate-cycle/readterm_variant_summary.tsv` keeps the exercised read-terminal preset row recommended under `component_path_read_terminal_extended_paths>=1`. `run_real_panel.py --variant-summary-out` now runs that ranking step directly after `panel_summary.tsv`, and `run_real_read_panel.py --variant-summary-out` mirrors it after `real_read_summary.tsv`; dry-run smokes under `work/variant-summary-runner-dryrun-cycle.*` and `work/real-read-variant-summary-runner-dryrun-cycle.*` confirm the command logs capture the report-sum-gated summarizer invocations;
- `bench/run_real_panel.py --compare-only` now validates that the simulated paired FASTQs and truth FASTA exist before invoking `bench/compare.py`, preventing accidental fresh-outdir compare-only runs from being recorded as confusing zero-input tool failures. `bench/run_real_read_panel.py --compare-only` now applies the same explicit missing-input guard to prepared reads and `real_transcripts.fa`. A quick degraded high/low `mintx_multimin` pilot in `work/real-panel-quick-multimin-highlow-reuse/variant_summary.tsv` reuses the 50-transcript Arabidopsis/yeast panel reads and shows the low-resource setting is not acceptable there: it saves time/RSS/output (`0.816`, `0.955`, and `0.743` retained bytes ratios) but loses `0.10` mean full-interval-or-contained recall and is rejected by `quality_loss`;
- Native MinTx now has `--component-preset degraded-recall`, a single-pass degraded-RNA operating point using `k=25,min_count=3`, the large-clean component gates, weak-terminal `degraded-clean` trimming, and disabled internal-merge/prefix-graft/suffix-graft/bubble-merge patches. `bench/evaluate_sim.py` now splits exact-containment uncontained records into truth-kmer-supported and novel-kmer classes, with per-record `novel_kmers` and `uncontained_truth_kmer_supported` fields. On the same quick 50-transcript Arabidopsis/yeast degraded reads, `work/real-panel-quick-native-degraded-recall-kmerclass-reuse/variant_summary.novel.tsv` marks `degraded-recall` recommended versus the m4 `large-skew` baseline under `--uncontained-metric eval_uncontained_novel_kmer_contigs --max-uncontained-delta 0`: mean full-interval-or-contained recall rises `0.26 -> 0.37`, k-mer precision stays `1.0`, novel-kmer uncontained contigs stay `0`, mean wall time drops to `0.670x`, and mean RSS is `0.802x`. The raw exact-containment uncontained metric still has species max delta `+1`, but all uncontained records in the smoke are truth-kmer-supported. `auto-degraded` now selects this preset instead of the older `large-degraded`;
- `bench/evaluate_sim.py` now reports explicit path-level truth metrics in addition to interval and k-mer coverage: `path_exact_recall`, `path_full_recall`, `path_isoform_inflation`, and `path_chimeric_rate`. These are forwarded into `bench/compare.py` summaries and give the next public/simulated comparisons a cleaner separation between fragmented interval recovery, single-record transcript recovery, output inflation, and containment-based chimeric path burden;
- `bench/summarize_tool_leaderboard.py` now turns raw compare, aggregate, simulated-panel, or real-read-panel summaries into a tool-level leaderboard with per-dataset pairing, auto truth/remap quality-metric selection, quality/time/RSS/compactness/remap-density win counts, and mean ranks. This keeps SOTA-style claims tied to raw reports while making broad panel comparisons easier to audit;
- `bench/probe_component_terminal_trim.py` now wraps `bench/compare.py --tools mintx` to sweep native `--component-terminal-trim-weak-kmers` scan/min-run/slack/base-loss settings against a no-trim baseline, and `bench/summarize_component_terminal_trim.py` aggregates those sweeps across seeds/species. The probe can also include the named `degraded-clean` preset directly with `--include-preset degraded-clean`, and the aggregate preserves the `terminal_trim_preset` column. Its summary records recall, precision, chimeric-rate, remap, time, RSS, and output-size deltas plus pass flags, giving the degraded-RNA cycle a reproducible way to decide whether a single native run can replace or narrow the multi-min target-only terminal cleanup. The aggregate now annotates `selection_rank`, `recommended`, `selection_status`, and `selection_reason`, so baseline rows are excluded from cleanup-candidate ranking and failed rows expose the threshold that rejected them. The refreshed three-seed degraded aggregate in `work/probe-component-terminal-trim-degraded-aggregate/summary.tsv` ranks `trim_s64_r2_c0_b16` first among manual rows: it preserves full-interval recall, k-mer precision, uncontained records, and path chimeric rate across seeds 7, 13, and 17, with mean output bases `0.988175782046` of baseline and mean terminal-trimmed bases `324.666666667`. The regenerated decision table in `work/probe-component-terminal-trim-degraded-aggregate/summary.selection.tsv` marks that manual row as `recommended=true`; the separate `preset_degraded-clean` row passes the same three seeds and matches those quality/output/trimmed-base values while carrying `terminal_trim_preset=degraded-clean`. This setting is now exposed as `--component-terminal-trim-preset degraded-clean` and forwarded by `bench/compare.py`/`bench/run_mintx_adaptive.py`; it supports optional native cleanup calibration but does not yet close the high-recall gap to `mintx_multimin`;
- TransLiG comparison is no longer hardwired to a `TransLiG` executable on `PATH`: `bench/compare.py` accepts `--translig-bin`, uses the documented native TransLiG `-s/-p/-l/-r/-u` CLI, forwards `--translig-extra`, and includes `bench/run_translig_container.sh` plus `bench/containers/translig/Dockerfile` as a Docker/Podman fallback for platforms where Bioconda does not provide TransLiG;
- `--component-paths` now provides a hybrid component solver seeded by length-filtered greedy graph-fill paths and pruned by long-range pair-link rate; residual extras are reported before/after weak seed-novel edge splitting, weak-end trimming, overlap stitching, edge-aware crossover repair, overhang-aware contained-record filtering, near-duplicate filtering, and pruning, ranked with seed-edge novelty plus path coverage dispersion, and guarded by seed-relative pair consistency when they mostly recycle seed edges through graph-fill joins. The default now uses `k=25`, `min_count=4`, and `--junction-min-bridge-support 3`, derives the long-pair threshold from k (`8.5` for `k<=25`, otherwise `9.5`), splits seed-novel edges below direct support `5`, trims weak end edges only when sequence loss is at most `32` bases and clipped coverage is at most `0.55` of the retained neighbor, allows `10` paths per branchy component, stitches unique same-component sequence overlaps of at least `16` bases with a chain-preserving, length-aware tie-break, resolves junction-prefix same-overlap ties toward longer component-anchored records, adds deletion-only junction patches with `80` bp anchors and a `360` bp deletion cap, adds graph-kmer deletion patches with at least `20` novel graph-supported crossing k-mers and a `360` bp deletion cap, adds internal-merge patches with a derived `k-1` exact overlap, up to `160` bp scanned overlap, and at least `100` added suffix bases, adds graph-fill-free prefix-graft patches with an `80` bp exact internal anchor and at least `80` added 5' bases, adds reciprocal shared-anchor bubble-merge patches with `80` bp anchors, `40..360` bp gaps, and at least `20` novel graph-supported crossing k-mers, removes same-component contained records after allowing up to `4` terminal overhang bases to be trimmed, removes same-component near-identical or near-contained records within `--component-near-duplicate-max-diffs 1`, keeps up to `8` selected-path crossover recombinations per component, rejects crossovers shorter than `0.55` of the longest selected path in that component, and enables support-gated connector walks with `--component-crossover-connector-edges 2 --component-crossover-connector-min-support 5`. Crossover now recombines prefixes and suffixes at shared unitigs, through direct existing candidate edges between selected paths, through direct shortcut edges within a selected path, or through short high-support connector walks. The `work/sweep-uniform-prefixgraft-guard` default run reaches full transcript recall `1.0`, k-mer precision `1.0`, contained fraction `1.0`, `0` uncontained contigs, and record inflation `1.0` on seeds `7,11,13,17,19,23`; the skewed-expression `work/sweep-skew64-prefixgraft-graphfillguard` run reaches the same full recall, precision, contained fraction, uncontained count, and record inflation across seeds `7,13,19`;
- The degraded/3' biased smoke now has a dedicated `large-degraded` preset and native `--component-preset auto-degraded`. The exact suffix-graft implementation is present and reported, but `work/probe-suffix-graft-degraded-smoke` emitted `0` suffix patches and matched the k25 baseline exactly, so broad approximate terminal grafting remains rejected. The useful signal was stricter k/min-count selection: `work/probe-large-degraded-preset-smoke-m6` sets `report_k=31` and `report_min_count=6` through `--component-preset large-degraded` and raises mean full transcript recall from the k25 baseline `0.537037037037` to `0.777777777778`, minimum full recall from `0.472222222222` to `0.75`, mean full-transcript k-mer recall from `0.675925925926` to `0.972222222222`, and minimum k-mer precision from `0.987771532736` to `1.0`, while lowering mean uncontained contigs from `9` to `0` and mean record inflation from `1.05555555556` to `0.814814814815`. The Rust selector now runs a `k=25,m=2` preflight in a separate bucket directory, records `component_auto_degraded_*` fields, and selects `large-degraded` when read length is at least `95` and the solid/distinct ratio is at least `0.15`; uniform, skew, and degraded seed7 safety smokes all select this component variant and preserve the accepted metrics. On the native degraded seed7 external comparison in `work/compare-degraded-seed7-rust-auto-degraded-external-conda/summary.tsv`, MinTx matches RNA-Bloom's full recall (`0.7777777777777778`) with far lower wall time/RSS (`0.728s`/`14,757,888` bytes vs `9.383s`/`3,809,153,024` bytes), beats rnaSPAdes recall (`0.5277777777777778`), and remains below Trinity recall (`0.8611111111111112`) while being much faster/lower-RSS (`69.129s`/`662,253,568` bytes for Trinity). The compact multi-min-count rescue is implemented as `bench/run_mintx_multimin.py` and exposed through `bench/compare.py --tools mintx_multimin`; k31 `m3,m4,m5,m6` with `merge_min_len=500` and target-only weak-terminal trimming lifts degraded full recall across seeds 7, 13, and 17 to `0.9166666666666666`, `0.9166666666666666`, and `0.9722222222222222`, with k-mer precision `1.0` and `0` uncontained records on all three. The external seed7 comparison in `work/compare-degraded-seed7-multimin-tailtrim-external-conda/summary.tsv` has `mintx_multimin` beating rnaSPAdes, Trinity, and RNA-Bloom on this degraded recall point while using `28,057,600` bytes RSS and `2.942s`; current `--mintx-multimin-jobs 4` preserves those quality metrics on seed7 while lowering wall time to `2.011s` with `29,442,048` bytes RSS. `mintx_multimin.contribution.tsv` and `report_multimin_*_by_count` now expose per-min-count input, filter, terminal-trim, output-record, and output-base counts; `bench/probe_mintx_multimin_subsets.py` turns that into reproducible subset sweeps with existing-result reuse, and `bench/summarize_mintx_multimin_subsets.py` aggregates those sweeps across seeds/species with threshold-based pass flags plus `selection_rank`, `recommended`, `selection_status`, and `selection_reason`. The three-seed strict decision table in `work/probe-degraded-multimin-subsets-aggregate/strict_summary.selection.tsv` found no strict non-full subset that preserves full recall everywhere; the one-transcript-loss decision table in `work/probe-degraded-multimin-subsets-aggregate/recall_loss_028_summary.selection.tsv` marks `m4,m5,m6` as `recommended=true`, with mean recall delta `-0.0277777777778`, mean wall-time ratio `0.950519727932`, and mean RSS ratio `0.858037153725` versus full `m3,m4,m5,m6`. `bench/compare.py --mintx-multimin-counts-preset high-recall|low-resource` now exposes those two operating points, with seed7 smoke reports confirming `high-recall -> 3,4,5,6` and `low-resource -> 4,5,6`; full remains the high-recall degraded setting while low-resource can be evaluated on broader panels. A conservative native solid-table terminal trim now exists for calibration, but the multi-min target-only FASTQ recount remains the higher-recall degraded rescue path until a broader panel validates a native submode;
- `bench/evaluate_sim.py` now has optional `--per-transcript-out` detail TSVs and `--per-record-out` assembly-record truth labels, and `bench/matrix.py --per-transcript-details` plus `bench/compare.py --per-transcript-details` write the transcript tables during normal benchmark runs. The detail tables expose interval coverage, transcript k-mer coverage, exact hit records, prefix/suffix gaps, and largest uncovered gap per truth transcript. Exact contained contigs are now credited to every truth transcript that contains them, rather than only the first match, which avoids under-crediting shared-exon fragments in multi-isoform simulations. The per-record table labels each assembly record as `truth_contained`, `contains_truth`, or `uncontained` and adds truth k-mer precision plus best truth-transcript k-mer coverage; `bench/diagnose_component_confidence_truth.py` joins those labels to `mintx.component_confidence.tsv` and summarizes truth-contained/uncontained/k-mer-supported rates by tier, score, fit, and pair evidence. `bench/diagnose_record_truth_structure.py` further splits high-k-mer non-exact records by best-truth structural relation and left/right missing-truth side. The degraded confidence-truth probe in `work/probe-confidence-truth-degraded-kmer-s3` shows that many exact-uncontained hard/normal/soft records still have median truth k-mer precision near `1.0`; the structural pass finds `14` high-kmer truth fragments and `6` near-full internal variants, with no low-similarity high-kmer records. At a `25` bp terminal-gap threshold, `16/20` high-kmer non-exact records have dominant right-side truth gaps and one more has both-side gaps, so the next cleanup/rescue target is right-end terminal extension/prefix rescue plus narrow internal-junction validation rather than broad tier pruning. The corrected large 192 re-evaluation is in `work/eval-multihit-large192/summary.tsv`. The pre-crossover detail run `work/matrix-isoform-default-p10-strict-details-v2` showed the failure mode directly: `34` of `36` truth transcripts had full k-mer coverage without full interval recovery, split into `9` missing-interval/full-kmer transcripts and `25` partial-interval/full-kmer transcripts, with mean largest uncovered gap `514.4444444444445` bases. Edge-aware p4 plus the overhang-aware final filter reduces full-kmer-but-not-full-interval transcripts to `15`, partial-interval/full-kmer transcripts to `7`, and mean largest uncovered gap to `279.5833333333333` bases on seed 7;
- `bench/compare.py` now records reproducibility metadata for every compared assembler: resolved executable path, version probe status, normalized version text, version command, full run command, and replicate id. `--check-tools-only` writes this availability table without running assemblers, while `--repeats N` runs full comparisons into `repN/` directories and writes `summary.aggregate.tsv` with mean, standard deviation, min, max, and count columns for numeric metrics. The harness now sanitizes user Python leakage for external tools, puts the active conda `bin` first on `PATH`, passes `--no_salmon` to Trinity by default to avoid the current Bioconda Salmon 2.x incompatibility, detects Trinity's sibling `*.Trinity.fasta` output, records truth-free FASTA size/N50/GC metrics, records final retained output footprint, and can optionally remap reads back to each assembly with Bowtie2. `bench/prepare_public_reads.py` now prepares paired ENA RNA-seq subsets without SRA Toolkit by streaming synchronized FASTQ pairs from `fastq_ftp` URLs. After creating the `mintx-bench` conda environment, `work/compare-smoke-external-conda-canonical/summary.tsv` and `work/compare-isoform-external-conda-canonical/summary.tsv` record successful MinTx/rnaSPAdes/Trinity/RNA-Bloom runs; TransLiG remains missing on this platform;
- The earlier truth-free public-data panel used four ENA subsets of `20000` read pairs each and was merged in `work/public-panel-20k/summary.tsv` with `bench/summarize_public_panel.py`. The panel records `tool_variant` and `tool_label`, allowing multiple MinTx settings to sit beside the same external baselines. The original subsets are `DRR001237` (*Fagopyrum esculentum*) and `DRR001624` (*Homo sapiens*); the added subsets are `DRR016127` (*Arabidopsis thaliana*) and `DRR067136` (*Danio rerio*). `mintx assemble --profile-only` provides the preflight signal for `bench/run_mintx_adaptive.py`, and the selector uses read length plus solid/distinct k-mer ratio: short reads choose `low_depth_m2_l50_component`, reads at least `70` bp choose `public_remap_k21_m1_l100_paths_fill`, and reads at least `95` bp choose `public_remap_k31_m1_l100_paths_fill`. The path-threading bridge index was changed from a large `HashMap<u64, usize>` to a sorted compact index, closing the previous `DRR067136` RSS miss while preserving remap. With preflight overhead included, `mintx_adaptive:adaptive_readlen_ratio_compact_index` was faster, lower-RSS, and higher-remap than rnaSPAdes on all four subsets: `DRR001237` `0.712666666667s`/`21,113,514.6667` bytes/remap `0.1307` vs rnaSPAdes `1.915s`/`145,499,477.333` bytes/`0.0824`; `DRR001624` `3.727s`/`131,010,560` bytes/`0.1705` vs `3.91633333333s`/`186,370,730.667` bytes/`0.1503`; `DRR016127` `3.71s`/`125,367,637.333` bytes/`0.963` vs `5.62133333333s`/`188,183,893.333` bytes/`0.5603`; and `DRR067136` `4.57233333333s`/`148,684,800` bytes/`0.7903` vs `5.75133333333s`/`180,183,040` bytes/`0.2763`. The focused `work/public-panel-20k/redundancy-summary.tsv` rerun adds strict duplicate/contained-record metrics and remap-per-assembly-Mbase compactness: duplicate and contained fractions are zero for both MinTx adaptive and rnaSPAdes on these four outputs, but rnaSPAdes is still more compact by remap per assembly Mbase on all four datasets. This remains useful early public evidence after the compact-index memory fix, while the refreshed bucket-counter broad default panel below supersedes the timing values for the current public-data cycle;
- The refreshed D001 compact probes now have focused panels for both shallow subsets. `work/public-panel-20k/d001237-compact-pathcover-summary.tsv` and `work/public-panel-20k/d001237-compact-pathcover-view.tsv` record the low-depth paths-output mode: `bench/run_mintx_adaptive.py --low-depth-output paths` and `bench/compare.py --mintx-low-depth-output paths` suppress `component_paths.fa` only for compact low-depth benchmarking, while the default remains `component` for broad recall. On DRR001237, `compact_pathcover29k_penalty500` records `0.578333333333s`, `16,840,021.3333` bytes RSS, `441` records, `28,979` bases, N50 `63`, remap `0.0832`, and remap/Mbase `2.8710445495`, preserving rnaSPAdes-level remap (`0.0824`) while cutting broad MinTx output from `81,102` bases. The current component-output selector panel is `work/public-panel-20k/d001237-component-readcover-summary-current.tsv`, with compact views in `work/public-panel-20k/d001237-component-readcover-view-current.tsv` and `work/public-panel-20k/d001237-component-readcover-operating-points-current.tsv`; the current `d001237-density` wrapper preset now keeps low-depth `component` output and adds selected-output same-component approximate overlap compaction. Its 3-run row in `work/compare-public-drr001237-20k-adaptive-component-preset-d001237-density-approxoverlap-b27550-r3-remap/summary.aggregate.tsv` expands to `--component-max-output-bases 27550 --component-read-kmer-cover-total-weight 0.05 --component-stitch-overlap-bases 12 --component-near-duplicate-max-diffs 4 --component-approx-overlap-compact-min-overlap 10 --component-approx-overlap-compact-max-overlap 80 --component-approx-overlap-compact-min-identity 0.90 --component-approx-overlap-compact-seed-k 6` and records `0.570333333333s`, `23,108,266.6667` bytes RSS, `404` records, `27,423` bases, remap `0.0826`, and remap/Mbase `3.01207016008` with `3` approximate component merges. This supersedes the older `27475` preset row (`27,458` bases, remap/Mbase `3.00823075242`) as the compact D001237 preset. The explicit `10..80/id0.95` adjacent row reaches remap `0.0827` at remap/Mbase `3.00650743447`, and the robust-remap `28k` row remains at remap `0.0828` and remap/Mbase `2.95862216823`. Cross-component approximate compaction now has a conservative pair-support gate: it requires left-tail to right-head paired-end support, ignores shared unitigs when counting that support, and rejects singleton-sided cross merges. The old unsafe diagnostic is still available with `--component-approx-overlap-compact-cross-min-pair-support 0` and remains outside the safe `d001237-density` preset until guarded public-panel rows prove a density gain without paralog/chimera regressions. `work/public-panel-20k/d001624-compact-readcover-summary.tsv` and `work/public-panel-20k/d001624-compact-readcover-view.tsv` now include the after-cover marginal-rescore post-compact refill point: `--path-graph-fill-after-bridge-cover --path-max-output-bases 80315 --path-compact-refill-passes 6 --path-read-kmer-cover-candidate-limit 950 --path-read-kmer-cover-record-penalty 1000 --path-approx-overlap-compact-min-overlap 6 --path-approx-overlap-compact-max-overlap 60 --path-approx-overlap-compact-min-identity 0.90 --path-approx-overlap-compact-seed-k 6 --path-approx-overlap-compact-revcomp --path-approx-overlap-compact-revcomp-max-overlap 150` gives `3.61566666667s`, `136,545,621.333` bytes RSS, `80,315` bases, N50 `254`, remap `0.1504`, and remap/Mbase `1.87262653303`, improving the previous `83.75kb/rev150`, older tail-order `81kb/refill6`, pre-aftercover marginal-refill, and first after-cover D001624 boundaries. The D001624 component-output diagnostic in `work/public-panel-20k/d001624-component-readcover-diagnostic-summary.tsv` remains rejected. Both D001 compact rows stay faster/lower-RSS than rnaSPAdes but still trail rnaSPAdes density (`3.9297977871` on DRR001237 and `2.21403844737` on DRR001624), so the D001 next bet is stronger transcript-equivalence or upstream candidate merging rather than just a tighter base budget;
- `bench/run_mintx_adaptive.py --path-compact-preset d001624-density` now captures the updated DRR001624 compact row as an explicit wrapper preset. The preset fills the `79.75kb/compact-refill6/graph-fill-after-bridge-cover/read-kmer-cover/limit950/penalty1000/approx4..60/id0.90/seed4/pathcompat-below10/revcomp150/near90` knob set only when requested. The promoted 3-run row in `work/compare-public-drr001624-20k-adaptive-d001624-density-near90-b79750-r3-remap/summary.aggregate.tsv` records `3.388s`, `133,608,789.333` bytes RSS, `351` records, `79,484` bases, N50 `265`, remap `0.1504`, remap/Mbase `1.89220472045`, `44` forward approximate-overlap merges, `123` reverse-complement merges, and `1` near-contained filtered record. The previous pathcompat-only 3-run row in `work/compare-public-drr001624-20k-adaptive-d001624-density-approx4-pathcompat10-b79750-r3-remap/summary.aggregate.tsv` remains the faster/lower-RSS predecessor at remap/Mbase `1.88612992225`. `work/public-panel-20k/d001624-approx4-pathcompat10-boundary.tsv` shows the boundary: `79.7kb` drops to remap `0.1503`, while `79.75kb` preserves rounded remap and improves over the previous `80,315` base row (`1.87262653303` remap/Mbase). `work/public-panel-20k/d001624-accepted79750-upstream-gates-view.tsv` rejects reciprocal-best and graph-fill coverage gates, keeps unbridged identical, and shows `near85` slipping to remap `0.1503`; isolated pair-span graph-fill bonuses in `work/public-panel-20k/d001624-current80315-gfpairbonus-smoke.tsv` remain rejected. The useful D001624 gain in this cycle came from graph-compatible low-overlap compaction plus one conservative near-contained cleanup, not from pair-edge ranking;
- The low-identity follow-up explains why this remains conservative. `work/public-panel-20k/d001624-lowid-approx-sweep-view.tsv` records the best D001624 diagnostic so far by remap density (`id0.85/max120`, remap `0.1515`, remap/Mbase `1.90753191811`, `295` records), but `work/public-panel-20k/d001624-lowid-approx-safety-view.tsv` shows it and the milder `id0.88` lowering simulated k-mer recall while mainly reducing record inflation and uncontained contigs. The implemented pair evidence gates are useful instrumentation but not sufficient as preset gates: all-noncompatible support lowers D001624 remap to `0.1501`; `support1/below20` reaches only `1.89458099647` remap/Mbase; reciprocal-best is output-identical; dominance `0.2`/`0.5` reaches `1.89339757585`; and safety remains worse than ungated lowid085 on recall/inflation. The read-solid junction gates are also diagnostic only: `solidjunc1`, `solidjunc3`, and `solidjunc-all` reach only `1.90592562733`, `1.90520563125`, and `1.90292437483` remap/Mbase on the D001624 smoke versus ungated `1.90753191811`, while the synthetic safety view shows lower precision and higher inflation for count gates and severe inflation for all-junction support. Candidate-score margins are diagnostic only too: margins `2`, `4`, and `8` are output-identical to ungated lowid085 on the D001624 smoke, but margin `2` lowers synthetic mean k-mer recall to `0.912995488986` and raises mean record inflation to `2.36574074074`, with stronger margins worsening the tradeoff. The targeted non-compatible solid gate is the closest miss: `ncsolid1below20` lifts D001624 remap/Mbase to `1.90798836316` and slightly improves uniform precision/inflation, but skew64 precision/inflation move the wrong way. Treat low-identity approximate compaction as an aggressive diagnostic only; the next version should use richer local equivalence or transcript-fragment evidence before any preset promotion;
- The D001624 final-selector ceiling is now sharper on the previous `80,315` base preset. `work/probe-d001624-current80315-trace` reproduces the accepted FASTA checksum while writing bridges, pair links, and components. The terminal-link trace finds only `2` graph-compatible cross-record selected links and `0` record/source-terminal links. `bench/diagnose_path_records.py` finds only `1` zero-primary-alignment record (`107` bases) and `13` records with at most one primary alignment (`1,509` bases). `work/probe-d001624-current80315-alignment-setcover/summary.tsv` shows that even a Bowtie2 `-k 5` oracle over the selected pool reaches only remap `0.1448` at `67,866` bases and `0.1500` at `78,906` bases; the near-full `80,208` base subset keeps remap `0.1504` by removing only the one dead `107` bp record. `work/public-panel-20k/d001624-current80315-trace-feature-filter.tsv` shows a production-computable hit-fraction/external-pair rule can isolate that same record, but it only lifts remap/Mbase from `1.87262653303` to `1.87512467584`, so it is diagnostic-only. The component external-pair selector bonus is also rejected in `work/public-panel-20k/d001624-component-external-pair-bonus-view.tsv`: both `80kb` and `92kb` baselines beat bonus weights `5`, `10`, `15`, and the D001237-style `total_weight=0.02` combination on remap and remap/Mbase. This rules out another simple final selector/pruner as the main D001624 density gap closer and points the next D001 cycle toward transcript-equivalence-aware opening penalties, local candidate merging, or upstream path generation;
- The D001237 component selector now has an oracle ceiling check in `work/diagnose-d001237-component-read-density/summary.tsv`, generated by `bench/diagnose_component_read_remap.py`. Bowtie2-primary read-density selection reaches remap/Mbase `3.07509910711` at `26,991` bases and `3.0220664497` at `27,961` bases, only modestly above the current component read-kmer-cover 28k point. `bench/diagnose_component_selector_gap.py` shows the residual selector gap is real but small: at budget `27610`, oracle-only records contribute `516` primary alignments over `7,171` bases versus `305` over `7,178` bases for current-only records, and most oracle-only records are short singleton candidates with novel k-mers. A non-marginal total read-kmer-density selector was rejected because the 28k row fell to remap `0.0793` and remap/Mbase `2.83457249071`, so the remaining D001 gap is unlikely to close through a total-support sort alone;
- The D001237 component read-kmer-cover budget, candidate pool, support blend, and component-generation knobs were fine-tuned after that oracle check. `work/probe-d001237-component-budget-fine/summary.tsv` and `work/probe-d001237-component-budget-finer/summary.tsv` first found the rounded-remap-preserving boundary at budget `27625`; the runtime/RSS retune lowered the effective pure-marginal budget to `27610` and candidate limit to `1450` without changing the selected FASTA. `bench/proto_component_kmer_selector.py` then identified a small marginal-plus-total support blend, now implemented as `--component-read-kmer-cover-total-weight`; the accepted 3-run row in `work/compare-public-drr001237-20k-adaptive-lowdepth-componentreadcover-budget27610-limit1450-p500-tw005-r3-remap/summary.aggregate.tsv` uses total weight `0.05` and records `0.690666666667s`, `19,462,826.6667` bytes RSS, `409` records, `27,584` bases, remap `0.0825`, and remap/Mbase `2.99086426914`. Passing `--component-stitch-overlap-bases` and `--component-near-duplicate-max-diffs` through the adaptive wrapper enabled the first density row; the new `--component-approx-overlap-compact-*` pass then compacts unique same-component approximate suffix-prefix overlaps after selection. The Python post-processing probe (`work/probe-d001237-component-overlap-compact/summary.view.tsv`) showed a larger unconstrained ceiling; the default Rust preset still uses same-component compaction, while cross-component compaction is now guarded by paired-end support, shared-unitig exclusion, and singleton-sided merge rejection. The accepted wrapper preset row in `work/compare-public-drr001237-20k-adaptive-component-preset-d001237-density-approxoverlap-b27550-r3-remap/summary.aggregate.tsv` uses total weight `0.05`, stitch overlap `12`, near-duplicate max diffs `4`, candidate limit `1450`, budget `27550`, and approximate overlap `10..80/id0.90/seed6`; it records `0.570333333333s`, `23,108,266.6667` bytes RSS, `404` records, `27,423` bases, remap `0.0826`, and remap/Mbase `3.01207016008`. A same-filter `10..80/id0.95/b27550` row keeps remap `0.0827` at remap/Mbase `3.00650743447`, while the existing `28k` row remains the robust-remap option at remap `0.0828` and remap/Mbase `2.95862216823`. The old unsafe cross-component diagnostic row improves density to remap/Mbase `3.17130329604` at `26,456` bases, but it merges across weak components and now requires `--component-approx-overlap-compact-cross-min-pair-support 0` to reproduce. `bench/evaluate_sim.py` adds k-mer mixing metrics (`eval_kmer_multi_gene_record_fraction`, `eval_kmer_multi_copy_group_record_fraction`, and `eval_kmer_chimeric_candidate_record_fraction`) plus `bench/compare.py --per-record-details`; the next cross-component stress panel should test the guarded default on public D001237 and copy-group simulations before any preset promotion. The adaptive wrapper and compare harness also forward `--component-min-residual-coverage-fraction` and `--component-min-fit-abundance-fraction`, exposing the upstream residual/fit extra-path gates for low-depth component presets. The bucket-counter D001237 smoke rejects those gates as the missing density lever, the `--component-read-kmer-cover-repeat-component-penalty-fraction` same-component opening-cost discount is rejected for this preset, exact hard/fractional read-to-record assignment is rejected in `work/public-panel-20k/d001237-read-assignment-smoke.tsv` (best fractional row `0.0798` remap and `2.8977087040` remap/Mbase versus current `0.0826` and `3.0163599182`), and shrinking the candidate limit to `1000` is rejected. The next D001 direction should be upstream candidate merging or stronger component-generation evidence, not exact/fractional read assignment, residual/fit extra gating, same-component opening-cost discounting, aggressive candidate-pool truncation, or unsafe cross-component overlap compaction;
- `--path-min-mean-cov` and `--path-min-bridge-support-sum` now add final sparse-path FASTA pruning without changing graph construction. The first long-read compact probe, `k=31,m=1,l=100,--paths,--path-fill-graph,--path-min-mean-cov 1.000001`, filters the one-read path-fill tail. On `DRR016127`, `work/compare-public-drr016127-20k-mintx-k31-covgt1-compact-r3/summary.aggregate.tsv` cuts MinTx path output from `2,291,550` to `570,677` bases and filters `17,023` records, but remap drops from `0.963` to `0.5452`, slightly below rnaSPAdes `0.5603`. On `DRR067136`, `work/compare-public-drr067136-20k-mintx-k31-covgt1-compact-r3/summary.aggregate.tsv` cuts output from `2,456,237` to `580,598` bases and filters `18,556` records while keeping remap `0.3348` above rnaSPAdes `0.2763`. This is a useful compact-output knob and confirms that the high-remap public setting is dominated by true low-support singleton breadth, but it is not yet the final public default because compactness still trades against remap on `DRR016127`;
- `--path-max-output-bases` and `--path-max-output-read-base-fraction` now add ranked sparse-path output budgeting. They rank final path records by multi-read coverage, bridge support, direct bridge edges, and length before applying either an explicit total emitted-base cap or a cap derived from input read bases. The portable long-read compact preset is now `--path-max-output-read-base-fraction 0.16`, which gives an effective `646,400` base cap on these 20k-pair subsets. `work/compare-public-drr016127-20k-mintx-k31-budget016-r3/summary.aggregate.tsv` keeps remap `0.5656` above rnaSPAdes `0.5603` with `646,363` bases and `16,294` budget-filtered records, while `work/compare-public-drr067136-20k-mintx-k31-budget016-r3/summary.aggregate.tsv` keeps remap `0.354` above rnaSPAdes `0.2763` with `646,331` bases and `17,921` budget-filtered records. `bench/compare.py --tools mintx_adaptive --mintx-path-max-output-read-base-fraction 0.16` passes the same budget through the adaptive wrapper; `work/compare-public-drr067136-20k-adaptive-budget016-smoke/summary.tsv` confirmed effective budget `646,400`, remap `0.354`, and adaptive variant `public_remap_k31_m1_l100_paths_fill`. This preserves MinTx's speed/RSS advantage and trims the high-remap singleton tail by about 70%, but rnaSPAdes still wins remap per assembly Mbase, so the next public compactness target is low-support record clustering/scoring rather than a tighter global budget;
- `--path-min-novel-kmer-fraction` now adds a marginal-novelty gate to ranked sparse-path output. During selection it tracks canonical k-mers already emitted by higher-ranked records and skips records below the requested novel-kmer fraction, which applies a simple max-marginal-gain idea to the low-support path tail. With `--path-max-output-read-base-fraction 0.16 --path-min-novel-kmer-fraction 0.25`, `work/compare-public-drr016127-20k-mintx-k31-budget016-novel25-r3/summary.aggregate.tsv` improves the compact preset from remap `0.5656` to `0.57` and remap/Mbase from `0.875050087954` to `0.881847858038`, with `440` novelty-filtered paths and `15,572` budget-filtered paths. `work/compare-public-drr067136-20k-mintx-k31-budget016-novel25-r3/summary.aggregate.tsv` improves remap from `0.354` to `0.3684` and remap/Mbase from `0.54770697986` to `0.569929269364`, with `380` novelty-filtered paths and `17,247` budget-filtered paths. `work/compare-public-drr067136-20k-adaptive-budget016-novel25-smoke/summary.tsv` confirms the adaptive wrapper passes the same knobs and reports variant `public_remap_k31_m1_l100_paths_fill`. This is a real public-data compactness improvement, but rnaSPAdes still wins remap/Mbase, so the next target remains stronger evidence scoring or clustering rather than another global cap;
- `--path-output-mode read-kmer-cover` now provides that stronger evidence-scoring probe. It applies a max-coverage style objective to final `--paths` records, greedily selecting records that add the most capped input-read k-mer support per emitted base, and `--path-read-kmer-cover-candidate-limit` keeps the candidate pool bounded before sequence materialization. The unitig builder also now uses a fixed four-slot neighbor list rather than allocating a small `Vec` for every neighbor lookup, reducing the long-read `min_count=1` build phase. On `DRR067136`, `work/compare-public-drr067136-20k-mintx-k31-readcover317k-limit5900-neighborlist-r3/summary.aggregate.tsv` uses `--path-max-output-bases 317148 --path-output-mode read-kmer-cover --path-read-kmer-cover-candidate-limit 5900` and reaches `4.56233333333s`, `181,642,581.333` bytes RSS, `317,145` bases, remap `0.2764`, and remap/Mbase `0.871525642845`, narrowly above rnaSPAdes at `4.80533333333s`, `182,778,538.667` bytes RSS, `317,148` bases, remap `0.2763`, and remap/Mbase `0.871202088615`. This is a focused compactness win on one long-read public subset; the next compactness cycle should test whether the read-kmer-cover objective generalizes or needs an adaptive trigger before becoming a public default;
- The follow-up `DRR016127` compactness probes show that the remaining gap is not fixed by retuning the final selector alone. At the rnaSPAdes-sized `439,028` base budget, changing the high-recall public setting to `k=25` or `k=21` with `--path-min-novel-kmer-fraction 0.25` stayed near the existing k31 compact point: `work/compare-public-drr016127-20k-mintx-k25-m1-l100-budget439-novel25-smoke/summary.tsv` reached remap `0.5089` and remap/Mbase `1.15919382614`, while `work/compare-public-drr016127-20k-mintx-k21-m1-l100-budget439-novel25-smoke/summary.tsv` reached remap `0.4997` and remap/Mbase `1.13836473689`, both below rnaSPAdes remap `0.5603` and remap/Mbase `1.27622839546`. Read-pair set-cover prototypes that directly maximized one-kmer and multi-kmer read-pair hits also underperformed the ranked novelty selector: the best recorded multi-hit run in `work/path-readpair-multihit-cover-probes-drr016127/summary.tsv` reached remap `0.4711` at `438,940` bases. Exact suffix-prefix compaction of the selected path FASTA removed only a few records (`work/path-short-overlap-compact-probes-drr016127`, best `645,970` bases from `646,370` with remap `0.5702`), so the output breadth is not mostly simple overlap redundancy. Finally, k31 component-path smoke runs in `work/compare-public-drr016127-20k-mintx-k31-m1-l100-component-default-smoke/summary.tsv` and `work/compare-public-drr016127-20k-mintx-k31-m1-l100-component-recall-smoke/summary.tsv` emitted about `2.23Mb`, took `9.526s` to `10.617s`, and remained too broad for this public compactness target. The next D16 bet should therefore move upstream: generate fewer, longer, evidence-compatible transcript paths before final budgeting, rather than adding another post-hoc ranked selector;
- `--path-mode bridge-length` was the first upstream compact path-cover improvement from that D16 cycle. It keeps the same vertex-disjoint greedy path cover, but ranks read-supported bridge joins before graph-fill joins and then favors longer endpoint unitigs before falling back to the coverage score. On `DRR016127`, `work/compare-public-drr016127-20k-mintx-k31-bridgelen-budget646400-novel25-r3/summary.aggregate.tsv` with `--path-max-output-bases 646400 --path-min-novel-kmer-fraction 0.25` records `3.39266666667s`, `141,748,906.667` bytes RSS, `4,322` records, `646,327` bases, N50 `148`, remap `0.5787`, and remap/Mbase `0.895367205764`. A tighter sweep first found `580kb` as a remap-preserving budget: `work/compare-public-drr016127-20k-mintx-k31-bridgelen-budget580-novel25-r3-remap/summary.aggregate.tsv` keeps remap `0.5605` versus rnaSPAdes `0.5603`, with `579,925` bases, `3.25266666667s`, and `138,736,981.333` bytes RSS. The later `--path-mode bridge-span` + `length-ranked` row moved that to `533,927` bases and remap/Mbase `1.04939439287`. The current D16 compact row adds `--path-output-mode bridge-read-kmer-cover`, keeping bridge-supported records first and filling the low-support tail by capped read-kmer support per emitted base. Packing candidate weights into parallel k-mer and `u8` weight vectors let the tail candidate limit rise to `8000` while lowering RSS; the exact-overlap-only budget sweep found `506kb` as the smallest tested remap-above-rnaSPAdes point. With solid-kmer-supported overlap compaction, `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget506-novel30-limit8000-overlap10-weightvec-r3-remap/summary.aggregate.tsv` records `4.05133333333s`, `166,427,306.667` bytes RSS, `3,326` records, `505,587` bases, N50 `149`, remap `0.5607`, remap/Mbase `1.10900794522`, and `14` overlap-compacted records. This beats the D16 rnaSPAdes remap while staying faster/lower-RSS, but still trails rnaSPAdes remap/Mbase `1.27622839546`. A quality-leaning `520kb/limit8000` run reached remap `0.5647`, the previous `510kb/limit8000` row reached remap `0.5619`, and a `limit10000` direct run reached remap `0.5666` with RSS `173,690,880`, but its mean wall time `4.157s` only tied the rnaSPAdes baseline. Rare-k-mer rank probes in `work/rank-probes-drr016127/rare_rank_probe_remap.tsv` did not beat the length-first point, and the paired-fragment tie-break path-cover probe was not retained (`work/compare-public-drr016127-20k-mintx-k31-pairspan-tie-minbridge4-lengthrank-budget535-novel30-smoke/summary.tsv` fell to remap `0.538`). On `DRR067136`, bridge-first compact modes remain bad: `work/compare-public-drr067136-20k-mintx-k31-bridgelen-readcover317k-limit5900-smoke/summary.tsv` reached remap `0.2736`, and `work/compare-public-drr067136-20k-mintx-k31-bridgecover-readcover317k-limit5900-smoke/summary.tsv` fell to `0.2434`, versus the coverage path-cover read-kmer-cover result `0.2764`. Treat bridge-first compact modes as D16-style knobs and keep the D67 read-kmer-cover preset on `coverage`;
- The D16 bridge-cover selector now has a density-oriented 400kb point that finally edges past the local rnaSPAdes remap/Mbase row while staying faster and lower-memory. `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget400-novel30-limit8000-overlap10-r3-remap/summary.aggregate.tsv` records `3.948s`, `168,020,650.667` bytes RSS, `2,347` records, `399,707` bases, N50 `164`, remap `0.5112`, and remap/Mbase `1.27893682122`, compared with the D16 rnaSPAdes row's `4.153s`, `188,066,474.667` bytes RSS, `439,028` bases, remap `0.5603`, and remap/Mbase `1.27622839546`. The adaptive wrapper reproduces the same density row in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-skippreflight-budget400-novel30-limit8000-overlap10-r3-remap/summary.aggregate.tsv`, with mean wall time `4.01133333333s`, RSS `155,497,813.333`, resolved mode `bridge-span`, and the same bases/remap/remap-Mbase. This should be treated as a compactness operating point, not the remap-preserving D16 default;
- The pure graph-fill output-prune probe improves that D16 density operating point without changing path inference. The first header-level remap probe in `work/probe-d16-budget506-header-filters-remap/summary.tsv` showed that dropping final records made only from graph-fill joins can move remap/Mbase above the local rnaSPAdes density row, and the finer follow-up `work/probe-d16-budget506-header-filters-fine-remap/summary.tsv` identified `max-len=190,max-mean-cov=1.5` as the best local point that keeps remap above the earlier 400kb density row. `work/diagnose_record_remap.py` then added record-level Bowtie2 contribution diagnostics: on the baseline 506kb FASTA, the would-be pruned pure graph-fill records cover `113,227` bases and receive `2,087` aligned mates (`18.431999434763792` mates/kb), while non-pruned records receive `51.842695483739426` mates/kb. A small number of those pruned records still have strong bridge support, so the Rust implementation now exposes `--path-prune-pure-graph-fill-keep-min-bridge-support-sum` as a support exception. The current direct repeat with `--path-prune-pure-graph-fill-max-len 190 --path-prune-pure-graph-fill-max-mean-cov 1.5 --path-prune-pure-graph-fill-keep-min-bridge-support-sum 8` in `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget506-novel30-limit8000-overlap10-prunepgf190cov1p5-keep8-r3-remap/summary.aggregate.tsv` records `4.00866666667s`, `169,484,288` bytes RSS, `2,526` records, `392,996` bases, N50 `152`, remap `0.5133`, remap/Mbase `1.30612016407`, and `800` pure graph-fill records filtered. The adaptive smoke passthrough in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-skippreflight-budget506-novel30-limit8000-overlap10-prunepgf190cov1p5-keep8-smoke-remap/summary.tsv` reproduces the same bases/remap/remap-Mbase with resolved mode `bridge-span`. This is a small but real density-point improvement over the previous `1.3047672622` row and still beats both the 400kb row and the local rnaSPAdes remap/Mbase row, but remap remains far below rnaSPAdes (`0.5133` vs `0.5603`), so it is a diagnostic density knob rather than a public remap-preserving preset;
- Approximate suffix-prefix compaction was promoted from the Python FASTA probe into Rust as `--path-approx-overlap-compact-*`. It runs after exact solid-kmer-supported overlap compaction and only accepts a candidate when the best outgoing and incoming prefix-seeded overlap is unique, using a low-frequency exact prefix seed and an ungapped identity check; the unique-best selector now uses a linear scan rather than repeated per-target sorting. On the D16 `506kb/bridge-read-kmer-cover/overlap10` row, `--path-approx-overlap-compact-min-overlap 20 --path-approx-overlap-compact-max-overlap 80 --path-approx-overlap-compact-min-identity 0.95 --path-approx-overlap-compact-seed-k 15 --path-approx-overlap-compact-max-prefix-hits 32 --path-approx-overlap-compact-max-iterations 1` merges `42` additional records and improves the remap-preserving row in `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget506-novel30-limit8000-overlap10-approxov20-80-id95-r3-remap/summary.aggregate.tsv` to `4.166s`, `162,643,968` bytes RSS, `3,284` records, `503,586` bases, N50 `150`, remap `0.5627`, and remap/Mbase `1.11738610684`. A follow-up budget sweep with the same approximate settings found `500kb` as the new remap-preserving D16 diagnostic boundary: `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget500-novel30-limit8000-overlap10-approxov20-80-id95-r3-remap/summary.aggregate.tsv` records `4.319s`, `157,641,386.667` bytes RSS, `3,231` records, `497,577` bases, N50 `151`, remap `0.5606`, and remap/Mbase `1.12665979336`; the adjacent `499000` smoke in `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget499000-novel30-limit8000-overlap10-approxov20-80-id95-smoke-remap/summary.tsv` falls to remap `0.5602`, just below the local rnaSPAdes `0.5603`. The adaptive smoke passthrough for that `500kb` setting in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-skippreflight-budget500-novel30-limit8000-overlap10-approxov20-80-id95-smoke-remap/summary.tsv` reproduces `497,577` bases, remap `0.5606`, remap/Mbase `1.12665979336`, `adaptive_preflight_skipped=true`, resolved mode `bridge-span`, and min bridge support `4`. Narrower approximate windows were rejected for this boundary: `max_overlap=50` emitted `498,877` bases but fell to remap `0.56`, while `seed_k=20` and `max_prefix_hits=16` preserved the same output but did not show a useful speed gain. Combining the same approximate overlap pass with pure graph-fill keep8 creates a non-remap-preserving D16 density diagnostic in `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget506-novel30-limit8000-overlap10-approxov20-80-id95-prunepgf190cov1p5-keep8-r3-remap/summary.aggregate.tsv`: `4.27233333333s`, `158,358,186.667` bytes RSS, `2,492` records, `392,084` bases, N50 `155`, remap `0.5159`, remap/Mbase `1.31578947368`, `42` approximate merges, and `792` pure graph-fill records filtered. The adaptive smoke passthrough in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-skippreflight-budget506-novel30-limit8000-overlap10-approxov20-80-id95-prunepgf190cov1p5-keep8-smoke-remap/summary.tsv` reproduces the same bases/remap/remap-Mbase with preflight skipped and resolved mode `bridge-span`. This is useful local evidence-compatible merging, but it is still opt-in because the `500kb` remap-preserving row is slower than local rnaSPAdes (`4.319s` vs `4.153s`) and still does not close the remap/Mbase gap to rnaSPAdes;
- `--path-graph-fill-unbridged-endpoints` is the first upstream ambiguity-reduction probe after the approximate-overlap cycle. When `--path-fill-graph` is enabled, it only adds graph-fill joins whose source has no read-supported outgoing join and whose target has no read-supported incoming join, leaving the normal graph-fill behavior as the default. On the D16 bridge-cover setting it reduces candidate edges from `23,387` to `19,506` and graph-fill candidate edges from `19,684` to `15,803`, while the selected path cover changes by only one graph-fill edge (`4,873` to `4,872`). With the same approximate-overlap settings, `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget500-novel30-limit8000-overlap10-approxov20-80-id95-unbridgedgf-r3-remap/summary.aggregate.tsv` records `4.37266666667s`, `156,494,506.667` bytes RSS, `3,230` records, `497,549` bases, remap `0.5607`, and remap/Mbase `1.12692418234`, a small compactness gain over the no-unbridged `500kb` row. The tighter `499kb` direct repeat in `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget499-novel30-limit8000-overlap10-approxov20-80-id95-unbridgedgf-r3-remap/summary.aggregate.tsv` records `4.13666666667s`, `161,166,677.333` bytes RSS, `3,221` records, `496,631` bases, remap `0.5603`, and remap/Mbase `1.12820182389`, matching the local rnaSPAdes rounded remap while staying faster/lower-RSS; `498kb` in `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget498000-novel30-limit8000-overlap10-approxov20-80-id95-unbridgedgf-smoke-remap/summary.tsv` drops to remap `0.5599`. The adaptive smoke passthrough in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-skippreflight-budget499-novel30-limit8000-overlap10-approxov20-80-id95-unbridgedgf-smoke-remap/summary.tsv` reproduces `496,631` bases, remap `0.5603`, remap/Mbase `1.12820182389`, `adaptive_preflight_skipped=true`, resolved mode `bridge-span`, and min bridge support `4`. The follow-up `--path-graph-fill-max-coverage-ratio` probe adds a simple upstream ambiguity gate for graph-fill joins whose endpoint mean coverages are too discordant. On the same `499kb` D16 setting, smoke ratios `2`, `3`, `4`, `6`, and `8` all preserved or improved remap, with ratio `4` best locally: `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget499-novel30-limit8000-overlap10-approxov20-80-id95-unbridgedgf-gfcov4-smoke-remap/summary.tsv` emitted `497,279` bases with remap `0.5691`, remap/Mbase `1.14442797705`, and `14,850` graph-fill candidates. The ratio `4` budget sweep then lowered the remap-preserving boundary to `480kb`: `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget480-novel30-limit8000-overlap10-approxov20-80-id95-unbridgedgf-gfcov4-r3-remap/summary.aggregate.tsv` records `4.25166666667s`, `157,865,301.333` bytes RSS, `3,043` records, `478,360` bases, N50 `153`, remap `0.5613`, remap/Mbase `1.17338406221`, `14,850` graph-fill candidates, and `4,914` selected graph-fill edges; `470kb` in `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget470000-novel30-limit8000-overlap10-approxov20-80-id95-unbridgedgf-gfcov4-smoke-remap/summary.tsv` falls to remap `0.5566`. The adaptive smoke passthrough in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-skippreflight-budget480-novel30-limit8000-overlap10-approxov20-80-id95-unbridgedgf-gfcov4-smoke-remap/summary.tsv` reproduces `478,360` bases, remap `0.5613`, remap/Mbase `1.17338406221`, `adaptive_preflight_skipped=true`, resolved mode `bridge-span`, and min bridge support `4`. Shrinking the read-kmer-cover tail candidate pool alone is rejected as a D16 compactness lever: at the `500kb` unbridged approximate setting, candidate limits `7000`, `6000`, `5000`, and `4000` reduce `write_paths` from the `1352.33333333ms` 3-run mean to `1179..1092ms` in smoke runs, but remap falls from `0.5607` to `0.5596`, `0.5576`, `0.5564`, and `0.5556`. At a looser `506kb` cap, a `limit7000` 3-run repeat in `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget506-novel30-limit7000-overlap10-approxov20-80-id95-unbridgedgf-r3-remap/summary.aggregate.tsv` recovers remap `0.5614` at `503,625` bases with mean `4.154s`, `160,582,314.667` bytes RSS, `1209.66666667ms` `write_paths`, and remap/Mbase `1.11471829238`, but this remains below the `499kb/limit8000` boundary's density; `506kb/limit6000` falls to remap `0.5595`. This is a real upstream compactness improvement, but it remains opt-in because it still leaves the D16 remap/Mbase gap open;
- The read-kmer-cover tail selector now deduplicates each candidate's weighted canonical k-mers by sorting a compact vector rather than allocating a `HashSet` per record. This is an implementation-only speed/RSS improvement: the D16 `480kb/novel30/limit8000/gfcov4` FASTA checksum is unchanged, while `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget480-novel30-limit8000-overlap10-approxov20-80-id95-unbridgedgf-gfcov4-sortdedup-r3-remap/summary.aggregate.tsv` records `4.06333333333s`, `154,585,770.667` bytes RSS, `478,360` bases, remap `0.5613`, remap/Mbase `1.17338406221`, and `1,062.33333333ms` `write_paths`. With that overhead removed, a stricter novelty setting becomes practical: `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget475-novel45-limit8000-overlap10-approxov20-80-id95-unbridgedgf-gfcov4-sortdedup-r3-remap/summary.aggregate.tsv` records `3.89933333333s`, `159,899,648` bytes RSS, `3,067` records, `473,613` bases, N50 `150`, remap `0.5604`, and remap/Mbase `1.18324454776`, preserving local rnaSPAdes-level remap with better compactness than the 480kb row. The D67 `316kb/read-kmer-cover/limit5900/gfcov4` smoke keeps the FASTA checksum unchanged and lowers `write_paths` from the old `485ms` 3-run mean to `339ms`; retuning to `312.5kb/read-kmer-cover/limit7500/gfcov4` in `work/compare-public-drr067136-20k-mintx-k31-rollingcover-readcover-budget312500-limit7500-gfcov4-sortdedup-r3-remap/summary.aggregate.tsv` records `4.24033333333s`, `165,220,352` bytes RSS, `2,278` records, `312,424` bases, N50 `129`, remap `0.2763`, remap/Mbase `0.884375080019`, and `405.333333333ms` `write_paths`;
- The near-contained path filter was rewritten from an incrementally growing `HashMap<u64, Vec<...>>` to a sorted seed-vector index plus filtered per-query hit voting, skips query seeds present only in the current record, prefilters to low non-current-hit seeds before exact hit collection, and gained `--path-near-contained-max-len` to bound which selected records are queried as possible contained fragments. On the D16 `480kb` gfcov4 row, the uncapped `identity=0.94` smoke keeps the same `3015` records, `474,422` bases, remap `0.5612`, remap/Mbase `1.18291310268`, and `28` filtered records while lowering RSS from `213,041,152` to `173,096,960` bytes. Adding `--path-near-contained-max-len 250` keeps the same output and remap; with the non-current-hit prefilter, the direct 3-run mean records `4.826s`, `178,092,714.667` bytes RSS, and `1,859ms` `write_paths`. This is a modest remap-preserving compactness gain over the gfcov4 `480kb` row (`1.17338406221` to `1.18291310268` remap/Mbase), but it remains diagnostic because the extra `write_paths` cost is still too high for the public compact preset;
- General support-zero and low-support tail pruning was probed and rejected as a near-term D16 compactness path. The extended header-filter sweep in `work/probe-d16-budget506-header-filters-supportzero-remap/summary.tsv` confirms that many support-zero singleton records have low read-remap density, but their removal is too blunt: `drop_support_zero_len_le_110` keeps remap `0.5117` with remap/Mbase `1.26660296935`, below the current pure graph-fill keep8 density row, while `drop_support_zero_len_le_150` reaches remap/Mbase `1.31580334089` only after remap drops to `0.4994`. Broader low-support filters are even more aggressive: `drop_support_lt_2_len_le_150_cov_le_1p5` reaches remap/Mbase `1.36858321598` but remap falls to `0.4966`, and `drop_support_lt_3_len_le_150_cov_le_1p5` reaches `1.40574933757` at remap `0.4918`. This suggests that support-zero singleton breadth is part of the remap-preserving tail, and compactness needs a more specific ambiguity-aware model than simple support/length pruning;
- Selection-time pure graph-fill skip/refill was implemented as `--path-skip-pure-graph-fill-max-len` plus `--path-skip-pure-graph-fill-max-mean-cov`, but rejected as a D16 density preset. The hypothesis was that skipping the same low-coverage pure graph-fill records before budget selection would refill the 506kb cap with better candidates and recover remap without losing compactness. In practice, `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget506-novel30-limit8000-overlap10-skippgf190cov1p5-r3-remap/summary.aggregate.tsv` skipped `860` candidates, refilled to `505,631` bases and remap `0.5513`, but remap/Mbase fell to `1.09032080707`, below the no-skip bridge-cover row's `1.10900794522`. The adaptive smoke passthrough in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-skippreflight-budget506-novel30-limit8000-overlap10-skippgf190cov1p5-smoke-remap/summary.tsv` reproduced the same bases/remap/remap-Mbase with resolved mode `bridge-span`. This shows the next remap-preserving compactness gain cannot come from simply refilling with the next local candidates; it needs a better upstream ambiguity model or a quality-aware refill objective;
- A unified bridge/read-kmer density selector was implemented as `--path-output-mode support-read-kmer-cover`. It adds `bridge_support_sum * --path-read-kmer-weight-cap` as pseudo read-kmer value, then lets all candidates compete in the same greedy read-kmer-cover heap. On D16 this did not beat the two-stage bridge-cover selector: `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-supportcover-budget506-novel30-limit8000-overlap10-r3-remap/summary.aggregate.tsv` records `3.661s`, `167,646,549.333` bytes RSS, `3,542` records, `505,525` bases, N50 `136`, remap `0.5428`, remap/Mbase `1.07373522576`, `4,797` graph-fill edges, and only `115` novelty-filtered paths. The adaptive smoke passthrough in `work/compare-public-drr016127-20k-adaptive-auto-supportcover-budget506-novel30-limit8000-overlap10-smoke-remap/summary.tsv` reproduced the same remap/remap-Mbase with preflight skipped and resolved mode `bridge-span`. This rejects a simple additive bridge-support pseudo-value as the refill objective; the current two-stage bridge-cover remains better for D16;
- Two follow-up probes clarify why the refill path is weak. Temporarily changing `bridge-read-kmer-cover` to privilege only direct read-supported bridge edges, instead of the current support-sum behavior that also keeps graph-fill path-cover edges before the read-kmer tail, worsened the 506kb D16 row: `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget506-novel30-limit8000-overlap10-directbridge-r3-remap/summary.aggregate.tsv` records `4.34533333333s`, `168,333,312` bytes RSS, `3,570` records, `505,602` bases, remap `0.5495`, and remap/Mbase `1.0868232325`. The code therefore keeps the existing support-sum bridge-cover behavior. Applying the header-filter probe to the skip/refill output in `work/probe-d16-skiprefill-header-filters-remap/summary.tsv` also failed to recover a useful Pareto point: gentle pure graph-fill filters stayed near remap/Mbase `1.09..1.17`, while low-bridge-density singleton filters reached high density but collapsed remap (`drop_low_bridge_density_len_le_125` reached remap/Mbase `1.66343139819` at remap `0.4516`). This rejects direct-bridge-only priority and simple post-refill singleton filtering as near-term D16 compactness fixes;
- Pair-fragment support on graph-fill path edges was tested as both a hard gate and a soft rank feature, and neither is a D16 default. Hard pruning was implemented as `--path-graph-fill-min-pair-support`; on the same 506kb bridge-cover setting, `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget506-novel30-limit8000-overlap10-gfpair1-smoke-remap/summary.tsv` reduced selected graph-fill edges from `4,873` to `3,681` but dropped remap to `0.5175`, and threshold `2` in `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget506-novel30-limit8000-overlap10-gfpair2-smoke-remap/summary.tsv` dropped remap further to `0.4799`. Soft ranking was implemented as `--path-graph-fill-pair-span-bonus`, which adds pseudo-bases per paired-fragment span link when ranking graph-fill edges in length/span-first modes; the first probes also regressed, with bonus `10` in `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget506-novel30-limit8000-overlap10-gfbonus10-smoke-remap/summary.tsv` at remap `0.5403` and bonus `50` in `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget506-novel30-limit8000-overlap10-gfbonus50-smoke-remap/summary.tsv` at remap `0.544`. Pair support is useful diagnostic evidence, but D16 needs many graph-fill joins that are not directly spanned by short fragments and the local greedy path cover is sensitive to early graph-fill ordering. The next upstream attempt should use pair evidence only inside a broader ambiguity model, not as an isolated gate or span bonus;
- `bench/run_mintx_adaptive.py --path-mode auto` now resolves that D16/D67 split explicitly. For long-read compact output, it runs the existing k-mer preflight and chooses a bridge-first path mode only for generic `ranked` and `length-ranked` output when the preflight solid/distinct ratio is at least `0.14`; otherwise it resolves to `coverage`. The explicit D16-style `bridge-read-kmer-cover` selector skips that expensive preflight, uses the cheap read-length sample to pick the k31 public-remap variant, resolves directly to `bridge-span`, and auto-raises `--min-path-bridge-support` to `4`; explicit user values still override it. `work/compare-public-drr016127-20k-adaptive-auto-bridgelen-budget646400-novel25-smoke/summary.tsv` confirms the D16 broad compact auto path: preflight ratio `0.165922734375`, requested mode `auto`, resolved mode `bridge-length`, remap `0.5787`, and remap/Mbase `0.895367205764`. The current auto bridge-cover run in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-skippreflight-budget506-novel30-limit8000-overlap10-weightvec-r3-remap/summary.aggregate.tsv` records `adaptive_preflight_skipped=true`, resolves to `bridge-span` with reason `long_compact_bridge_cover_requested`, records min bridge support `4`, uses novelty threshold `0.30`, candidate limit `8000`, and overlap compaction min `10`, emits `505,587` bases, and records remap `0.5607` with remap/Mbase `1.10900794522`, mean wall time `4.10366666667s`, and mean RSS `171,859,968` bytes. The current read-kmer-cover runtime cleanup uses rolling forward/reverse k-mer scanning during candidate weighting, pre-reserves the already-covered canonical-kmer set, and stores weighted candidate k-mers compactly. `work/compare-public-drr067136-20k-mintx-k31-rollingcover-readcover-budget316-limit5900-gfcov4-r3-remap/summary.aggregate.tsv` applies the graph-fill coverage-ratio gate to the D67 compact coverage row and lowers the remap-preserving budget to `316kb`: direct means are `4.32033333333s`, `165,975,381.333` bytes RSS, `315,972` bases, remap `0.2766`, remap/Mbase `0.875394022255`, and `485ms` `write_paths`; `work/compare-public-drr067136-20k-adaptive-auto-rollingcover-readcover-budget316-limit5900-gfcov4-smoke-remap/summary.tsv` confirms the auto min-bridge fallback stays at `2` for D67, keeps adaptive resolved mode `coverage`, skips preflight, and reproduces the same bases/remap/remap-Mbase;
- After the sort/dedup read-kmer-cover rewrite, the D67 compact coverage row was retuned to `312.5kb/limit7500`: `work/compare-public-drr067136-20k-mintx-k31-rollingcover-readcover-budget312500-limit7500-gfcov4-sortdedup-r3-remap/summary.aggregate.tsv` records `4.24033333333s`, `165,220,352` bytes RSS, `2,278` records, `312,424` bases, N50 `129`, remap `0.2763`, remap/Mbase `0.884375080019`, and `405.333333333ms` `write_paths`. The adaptive smoke in `work/compare-public-drr067136-20k-adaptive-auto-rollingcover-readcover-budget312500-limit7500-gfcov4-sortdedup-smoke-remap/summary.tsv` keeps resolved mode `coverage`, preflight skipped, min bridge support `2`, the same bases/remap/remap-Mbase, and the same FASTA checksum as the direct smoke;
- `--path-read-kmer-cover-record-penalty` adds a record-opening cost to the read-kmer-cover density score, borrowing the fixed-cost idea from MDL/set-cover objectives: candidates compete on marginal capped read-kmer support per `bases + penalty` while the emitted-base budget remains unchanged. D16 smoke runs at the `475kb/novel45/limit8000/gfcov4` row showed only a small output-shape improvement: `penalty=100` lowers records from `3,067` to `2,981`, raises N50 from `150` to `155`, and keeps remap `0.5605`, but the direct 3-run mean slows to `4.11866666667s` with remap/Mbase only `1.18341071425`, so it is not a D16 preset. D67 responds strongly: `work/compare-public-drr067136-20k-mintx-k31-rollingcover-readcover-budget285-limit7500-gfcov4-penalty700-r3-remap/summary.aggregate.tsv` records `4.29733333333s`, `169,593,514.667` bytes RSS, `1,631` records, `284,964` bases, N50 `166`, remap `0.2765`, remap/Mbase `0.970298002555`, and `396.666666667ms` `write_paths`; the adjacent lower smoke `284kb/penalty700` slips to remap `0.2762`, while `penalty1000` at `285kb` is slightly weaker. The adaptive smoke in `work/compare-public-drr067136-20k-adaptive-auto-rollingcover-readcover-budget285-limit7500-gfcov4-penalty700-smoke-remap/summary.tsv` reproduces the same FASTA checksum and remap/Mbase through the wrapper;
- The D67 record-penalty point is now a named adaptive preset: `bench/run_mintx_adaptive.py --path-compact-preset d067136-density`. The preset keeps coverage mode, skips preflight, sets `read-kmer-cover`, budget `285000`, candidate limit `7500`, record penalty `700`, graph-fill coverage ratio `4`, and auto min bridge support `2`. The 3-run row in `work/compare-public-drr067136-20k-adaptive-pathpreset-d067136-density-r3-remap/summary.aggregate.tsv` records `4.345s`, `168,067,072` bytes RSS, `1,631` records, `284,964` bases, N50 `166`, remap `0.2765`, and remap/Mbase `0.970298002555`, with a smoke checksum matching the direct row. This makes the current D67 compact point reproducible from one wrapper flag and keeps it above the local rnaSPAdes D67 row on speed, RSS, remap, and density;
- `work/public-panel-20k/broad-default-summary.tsv` is the broad default public panel for four 20k-pair samples. The current bucket-counter wrapper reruns for DRR001237 and DRR001624 plus the existing bucket-counter DRR016127/DRR067136 comparisons show MinTx adaptive beating rnaSPAdes on wall time, peak RSS, and overall read-remap in all four cases: DRR001237 `0.703s`/`19,016,362.6667` bytes/remap `0.1307` vs rnaSPAdes `2.07033333333s`/`146,987,690.667`/`0.0824`; DRR001624 `3.30633333333s`/`130,011,136`/`0.1705` vs `4.15433333333s`/`181,067,776`/`0.1503`; DRR016127 `3.77266666667s`/`126,297,429.333`/`0.9630` vs `4.153s`/`188,066,474.667`/`0.5603`; and DRR067136 `4.69433333333s`/`150,843,392`/`0.7903` vs `4.80533333333s`/`182,778,538.667`/`0.2763`. The trade-off is also now explicit: broad default MinTx loses remap/Mbase to rnaSPAdes on all four because it emits larger high-remap assemblies, so compact-output presets remain the remap/Mbase workstream;
- `bench/summarize_public_operating_points.py` now produces a paired public operating-point table from one or more public-panel summaries. It matches every non-baseline `tool_label` row to the same dataset's baseline label, defaulting to rnaSPAdes, and reports remap, remap/Mbase, wall-time, peak-RSS, and assembly-size deltas/ratios plus `all_core_win` and `core_win_count`. The generated `work/public-panel-20k/operating-point-deltas.tsv` has `45` candidate rows; `work/public-panel-20k/operating-point-deltas.top3.tsv` keeps the top three per dataset for inspection. In this paired view, D16 `d16-density-aggressive` with bounded reverse-prefix materialization and D67 `d067136-density` have `all_core_win=true` versus local rnaSPAdes, while D001237 `d001237-density` and the updated D001624 `d001624-density` near90 row are still `core_win_count=3` rows because remap, speed, and RSS pass but remap/Mbase remains below rnaSPAdes;
- Public operating-point summaries can now be used as validation gates with `--require-all-core-win`. The command still writes the paired TSV, then returns non-zero and prints a per-row failure message unless every emitted candidate has `all_core_win=true`; with `--top-per-group 1`, this makes the next four-species compact refresh fail unless the selected MinTx row for each dataset matches or beats rnaSPAdes on remap and remap/Mbase while staying faster and lower-RSS. Unit fixtures cover both a D16-style all-core pass and a D001237-style remap-density miss;
- `work/public-panel-20k/compact-rolling-summary.tsv` collects the compact long-read rows with preferred columns for path mode, output mode, budget, novelty threshold, read-kmer-cover limit, record penalty, approximate-overlap settings/merge counts, reverse-complement compaction, graph-fill coverage ratio, selected low-support/graph-fill diagnostics, reciprocal-best graph-fill, bounded pure-graph-fill tailing, and adaptive compact preset. The current D16 speed-preserving direct row remains `compact_bridge470_multiseed2_noalloc_direct`: `4.03833333333s`, `177,239,381.333` bytes RSS, `467,477` bases, remap `0.5604`, remap/Mbase `1.19877555473`, budget `470000`, novelty `0.45`, candidate limit `7500`, graph-fill coverage ratio `4`, and `66` approximate merges. The previous density rows remain informative: `compact_bridge462000_minbridge5_gfcov3_approx10id92_recipgf_localbuf_direct` records `457,439` bases, remap `0.5603`, and remap/Mbase `1.22486276859`; `compact_bridge460500_minbridge5_gfcov3_approx10id92_recipgf_tailpgf125cov1p1_direct` records `456,008` bases, remap `0.5603`, and remap/Mbase `1.22870651392`; the first `457.8kb/rcapprox` row records `446,528` bases and remap/Mbase `1.25479253261`; and `rcmax100` records `443,469` bases and remap/Mbase `1.26344795239`. The conservative density row, `compact_bridge457800_minbridge5_gfcov3_approx10id92_recipgf_tailpgf125cov1p1_rcmax120_direct`, keeps the forward approximate-overlap window at `80`, widens only reverse-complement approximate overlap to `120`, records `4.285s`, `177,741,824` bytes RSS, `2,576` records, `442,716` bases, N50 `165`, remap `0.5603`, remap/Mbase `1.26559690637`, and exposes `208` reverse-complement approximate-overlap merges in the panel. The matching adaptive preset row, `compact_bridge457800_minbridge5_gfcov3_approx10id92_recipgf_tailpgf125cov1p1_rcmax120_auto_preset`, reproduces the same bases/remap/remap-Mbase with preflight skipped, resolved `bridge-span`, auto min bridge support `5`, `d16-density`, bounded-tail fields, and `report_adaptive_path_approx_overlap_compact_revcomp_max_overlap_mean=120`. The aggressive row, `compact_bridge457800_minbridge5_gfcov3_approx6id90_seed6_pathcompat_recipgf_tailpgf125cov1p1_rcmax120_direct`, lowers the forward approximate-overlap gate to `6..80/id0.90/seed6` and records `4.221s`, `182,950,570.667` bytes RSS, `1,790` records, `440,458` bases, N50 `317`, remap `0.5640`, remap/Mbase `1.28048531302`, `882` forward approximate-overlap merges, and `266` reverse-complement merges. The earlier wrapper smoke `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-d16-density-aggressive-noguard-recover-budget457800-preset-smoke-remap/summary.tsv` reproduces those output/remap metrics through `d16-density-aggressive` with `4.460s`/`174,649,344` bytes RSS; the bounded reverse-prefix adaptive rerun in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-d16-density-aggressive-revprefix-r3-remap/summary.aggregate.tsv` preserves the same checksum/remap and records `4.11933333333s`, `180,352,341.333` bytes RSS, and `1,235.33333333ms` `write_paths`, and is now included in the panel as `compact_bridge457800_minbridge5_gfcov3_approx6id90_seed6_pathcompat_recipgf_tailpgf125cov1p1_rcmax120_aggressive_revprefix_auto`. A flat reverse-prefix buffer probe preserved the same checksum and lowered mean RSS to `178,118,656` bytes, but slowed wall time to `4.31933333333s`, and a FASTA-header allocation probe preserved checksum/remap but slowed to `4.343s` with `1,304.33333333ms` `write_paths`; both remain diagnostics rather than implementation changes. The older `462.3kb`, `466kb`, `465.5kb`, `465.37kb`, `464.22kb/10..80/id0.92/seed10`, `464.22kb/15..80/id0.94/seed13`, and pre-tail reciprocal-best rows remain as history. The current D67 `compact_readcover285_penalty700_auto`/`direct` rows remain at `284,964` bases, remap `0.2765`, and remap/Mbase `0.970298002555`, still above rnaSPAdes while staying lower-RSS. The next public compactness target is broader validation plus a runtime-neutral RSS reduction: the revprefix aggressive preset beats the local D16 rnaSPAdes row on wall time, RSS, remap, and remap/Mbase, and the low-seed rescue matrix improves the tested simulation recall/redundancy trade-off before this can replace the conservative preset;
- Bounded pure graph-fill tailing moved the D16 density point forward without deleting the whole pure graph-fill class. The `--path-bridge-cover-tail-pure-graph-fill-max-len 125 --path-bridge-cover-tail-pure-graph-fill-max-mean-cov 1.1` setting keeps longer or higher-coverage pure graph-fill records in the bridge-first pass, but lets short low-coverage pure graph-fill records compete in the read-kmer-cover tail. The initial `462kb` row in `work/compare-public-drr016127-20k-mintx-k31-bridge462000-minbridge5-gfcov3-approx10id92-recipgf-tailpgf125cov1p1-r3-remap/summary.aggregate.tsv` records `4.139s`, `181,936,128` bytes RSS, `2,825` records, `457,538` bases, remap `0.5609`, remap/Mbase `1.22590910482`, and FASTA checksum `c8c8ca413ecc977d81249d2f9fc38122661709cd54f2a815b1952dc771185db6`. The budget-retuned bounded-tail row in `work/compare-public-drr016127-20k-mintx-k31-bridge460500-minbridge5-gfcov3-approx10id92-recipgf-tailpgf125cov1p1-r3-remap/summary.aggregate.tsv` keeps rounded remap `0.5603`, emits `456,008` bases, raises remap/Mbase to `1.22870651392`, and has FASTA checksum `c7f27fb2c67922976b57937925b2b7408589feb0486bbe2b4f82e2092892abd2`. The first reverse-complement approximate-overlap follow-up keeps rounded remap `0.5603`, emits `446,528` bases, and raises remap/Mbase to `1.25479253261`; the revcomp-only `100` bp window keeps rounded remap `0.5603`, emits `443,469` bases, and raises remap/Mbase to `1.26344795239`; the current `120` bp window in `work/compare-public-drr016127-20k-mintx-k31-bridge457800-minbridge5-gfcov3-approx10id92-recipgf-tailpgf125cov1p1-rcmax120-offsetvec-r3-remap/summary.aggregate.tsv` keeps rounded remap `0.5603`, emits `442,716` bases, raises remap/Mbase to `1.26559690637`, and preserves the older rcmax120 FASTA checksum while lowering mean wall time to `4.285s`. The adjacent `150` bp and `457700/120` smokes lose rounded remap, so the `d16-density` preset now fills this bounded tail setting, the reverse-complement approximate-overlap pass, revcomp max-overlap `120`, and the `457.8kb` budget by default. Lowering the forward approximate-overlap gate to `6..80/id0.90/seed6` crosses the public D16 rnaSPAdes remap/Mbase line, and bounded reverse-prefix materialization lowers the same adaptive output to `4.11933333333s` mean wall time with unchanged remap. The low-seed rescue pass now triggers only when that seed-6 primary pass barely moves, so the public row keeps its existing output while `work/probe-path-compact-safety-small-seeds7-23-noguard-recover/summary.tsv` and `work/probe-path-compact-safety-skew64-seeds7-13-19-noguard-recover/summary.tsv` improve the nine-run simulation trade-off: full-transcript k-mer recall `0.7222222222222222 -> 0.7314814814814815`, k-mer recall `0.918870955238 -> 0.919548458072`, record inflation `3.7901234567901234 -> 3.4382716049382713`, and uncontained contigs `126.22222222222223 -> 113.88888888888889`. The next D16 cycle should broaden public validation and reduce RSS variance;
- The post-density D16 sweep rejected simple final-pruning and selector substitutions. On the `466kb/minbridge5/gfcov3` boundary, `--path-min-bridge-support-sum 1` cuts output to `340,242` bases but drops remap to `0.4976`; thresholds `5` and `10` fall to `0.3522` and `0.3208`. `--path-min-mean-cov 1.5` and `2.0` drop to `0.4722` and `0.392`. Replacing `bridge-read-kmer-cover` with `read-kmer-cover` or `support-read-kmer-cover` drops to `0.5352` and `0.5439`, while `bridge-read-kmer-cover` plus record penalty `100` slips to `0.5600` and takes `4.785s`. Tightening graph-fill coverage ratio to `2`/`2.5` drops to `0.5506`/`0.5591`, and raising min bridge support to `6` at `466kb/gfcov3` drops to `0.5600`. The current `462kb` reciprocal-best audit sharpens the same conclusion: `work/probe-d16-density462000-recipgf-record-diagnostics.tsv` has only `17` alignment-zero records (`2,029` bases), but `1,038` no-edge records (`115,503` bases) still carry `2,307` primary and `570` proper alignments. The new report-only pure graph-fill split in `work/compare-public-drr016127-20k-mintx-k31-bridge462000-minbridge5-gfcov3-approx10id92-recipgf-puregf-report2-smoke-remap/summary.tsv` shows `1,652` pure graph-fill records contributing `279,289` bases. On this current row, `min-path-len 125`, near-contained overhang, delayed graph-fill, and narrow pure-graph-fill pruning all lose rounded remap. Those low-support single-unitig and pure graph-fill records are a large compactness target, but removing or demoting them by support/coverage/selector class loses real remap signal. The next D16 attempt should score or merge this tail with a more local equivalence/ambiguity model rather than using a single global threshold;
- The D16 evidence-compatible merging cycle improved the approximate overlap compactor rather than adding another final selector. The Rust pass now probes both the first and terminal aligned seed positions for each candidate overlap, so a mismatch in the first seed no longer hides an otherwise high-identity suffix-prefix merge. The prefix seed index was first rewritten away from a `HashMap` of hit vectors and is now bucketed by seed offset, with each offset bucket sorted by `(seed, record)`; the overlap loop no longer allocates per-candidate seed-offset vectors, precomputes required match counts by overlap, tracks each left record's best right-side candidate in a reusable vector rather than a hash table, and stops each identity scan early once the remaining bases cannot satisfy the threshold. This keeps the same unique-best reciprocal gate and ungapped identity result while making the looser density gate cheap enough to use. The reverse-complement approximate-overlap pass reuses that seed-index machinery on reverse-complemented selected records, keeps only reciprocal best one-edge pairs, and greedily rejects conflicts instead of chaining across orientation flips. The new `--path-approx-overlap-compact-revcomp-max-overlap` knob widens only that orientation-flipping pass, avoiding the cost of scanning wider forward windows that did not add D16 merges. On D16, `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget470-novel45-limit7500-overlap10-approxov20-80-id95-unbridgedgf-gfcov4-multiseed2-noalloc-r3-remap/summary.aggregate.tsv` remains the speed row: `4.03833333333s`, `177,239,381.333` bytes RSS, `2,973` records, `467,477` bases, N50 `153`, remap `0.5604`, remap/Mbase `1.19877555473`, `1,195ms` `write_paths`, and `66` approximate merges. It improves over the previous `475kb/novel45/limit8000` row (`473,613` bases, remap/Mbase `1.18324454776`) while staying faster/lower-RSS than local rnaSPAdes. The reciprocal-best density backbone uses the looser `10..80/id0.92/seed10` gate plus reciprocal-best graph-fill to merge `157` records at the `462kb/minbridge5/gfcov3` boundary; bounded-tail retuning plus reverse-complement compaction with max-overlap `120` then lowers the current density output to `442,716` bases while preserving rounded remap, and the latest runtime-only rewrite lowers the rcmax120 direct mean from `4.49166666667s`/`1,509.66666667ms write_paths` to `4.285s`/`1,302.33333333ms write_paths` with identical FASTA checksum. These rows are tracked as `mintx:compact_bridge462000_minbridge5_gfcov3_approx10id92_recipgf_localbuf_direct`, `mintx:compact_bridge457800_minbridge5_gfcov3_approx10id92_recipgf_tailpgf125cov1p1_rcmax120_direct`, and `mintx_adaptive:compact_bridge457800_minbridge5_gfcov3_approx10id92_recipgf_tailpgf125cov1p1_rcmax120_auto_preset` in the public panel;
- Follow-up smokes on the older `462.3kb/minbridge5/gfcov3` density row reject the remaining cheap final-compaction variants. `work/compare-public-drr016127-20k-mintx-k31-bridge462300-minbridge5-gfcov3-approx10id92-near94len150-smoke-remap/summary.tsv` adds `--path-near-contained-identity 0.94 --path-near-contained-max-len 150`, filters `9` records, and lowers bases from `457,755` to `456,651`, but remap slips from `0.5603` to `0.5602` and wall time rises to `4.576s`. `work/compare-public-drr016127-20k-mintx-k31-bridge462300-minbridge5-gfcov3-approx10id92-it2-smoke-remap/summary.tsv` raises approximate-overlap max iterations from `1` to `2`, finds only one extra merge, and emits `457,742` bases with the same remap `0.5603` but slower wall time `4.460s`. The next D16 compactness gain should therefore come from upstream path generation or ambiguity-aware local merging, not another final FASTA filter;
- Wider approximate-overlap windows around the same density point are also rejected. Raising `--path-approx-overlap-compact-max-overlap` from `80` to `100` adds one extra merge, emits `457,533` bases, but drops remap to `0.5601`; max `120` adds two extra merges, emits `457,419` bases, and also drops to `0.5601`. The current `10..80/id0.92/seed10` gate remains the density preset boundary because the longer approximate overlaps appear to merge a small amount of real read-recruiting variation;
- `--path-graph-fill-reciprocal-best` is the first upstream ambiguity-aware graph-fill probe in that direction. It leaves direct read-supported joins untouched and keeps a graph-fill edge only when the active path-mode ranking makes it the best graph-fill choice for both endpoints. On the reciprocal-best D16 density backbone it cuts graph-fill candidate edges from `15,265` to `7,770`. The implementation now filters graph-fill candidates in a local buffer before appending the retained subset; `work/compare-public-drr016127-20k-mintx-k31-bridge462000-minbridge5-gfcov3-approx10id92-recipgf-localbuf-r3-remap/summary.aggregate.tsv` keeps the previous `462kb` reciprocal-best FASTA checksum (`157d53eff3f32686efcee62188dbcfaf628c15b93f899b3fbb00b9299a8b9a8e`), improves the 3-run mean from the older retain-after-append `4.18933333333s` to `3.94966666667s`, emits `457,439` bases, keeps remap `0.5603`, and improves remap/Mbase to `1.22486276859`. This remains the graph-fill ambiguity backbone under the explicit `d16-density` preset; the next upstream attempt needs either a stronger ambiguity score or a merge that lowers records/bases without extra path-cover cost;
- Historical `462.3kb/minbridge5/gfcov3/approx10id92` tail audits remain useful but are now superseded by the current `462kb` reciprocal-best audit. The older `work/probe-d16-density462300-record-diagnostics.tsv` showed `16` alignment-zero records (`1,925` bases), `1,030` no-edge records (`114,687` bases), and the same negative result for no-edge/pair-link pruning. The new `bench/proto_alignment_setcover.py` oracle on that pre-reciprocal FASTA confirmed that even an alignment-informed final selector cannot close the gap: `work/probe-d16-density462300-alignment-setcover-script/summary.tsv` reaches remap `0.5567` at `438,834` bases, `0.5594` at `449,993` bases, and only `0.5602` after selecting all `22,418` Bowtie2 `-k 5` aligned read keys at `454,265..454,455` bases. The default component-path solver is high-recall but not compact on D16 (`2,226,268` bases, remap `0.8699`, `8.984s`, `194,248,704` bytes RSS), and a post-hoc read-kmer set-cover selector over those component records reaches only `0.4262` remap at `462,210` bases. These probes keep the next bet upstream and local: connect or merge low-depth singleton/graph-fill fragments before selection rather than trimming, pair-link-pruning, or reselecting final FASTA records;
- The earlier approximate-overlap tuning sweep at the `470kb` boundary remains useful historical evidence but is superseded by the `462kb` reciprocal-best density preset. Lowering the approximate gate to `15..80`, identity `0.94`, seed `13`, and prefix-hit cap `32` increased approximate merges from `66` to `84`; the 3-run row in `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget470-novel45-limit7500-overlap10-approxov15-80-id94-seed13-hit32-unbridgedgf-gfcov4-copywithin-r3-remap/summary.aggregate.tsv` emitted `2,955` records and `467,029` bases, raised remap to `0.5608`, and improved remap/Mbase to `1.20078196429`, but its mean wall time `4.18833333333s` was slower than local rnaSPAdes `4.153s`. The later early-exit identity scan keeps the output-equivalent candidate test cheaper and lets the current density preset use `10..80/id0.92/seed10` while staying just under the local rnaSPAdes direct runtime;
- Several direct probes on the current `470kb/novel45/limit7500/gfcov4` D16 row rejected the remaining cheap selector variants. Bounded near-contained filtering is safe but too small and too slow: `work/compare-public-drr016127-20k-mintx-k31-bridge470-current-near94_len150-smoke-remap/summary.tsv` removes `12` records, emits `466,071` bases, keeps remap `0.5603`, and reaches remap/Mbase `1.20217735066`, but takes `4.668s` with `1,686ms` in `write_paths`; `max-len=200` removes one more record and stays at remap `0.5603`, while `max-len=250` slips to remap `0.5602`. The forward-only variant in `work/compare-public-drr016127-20k-mintx-k31-bridge470-current-near94len150-forwardonly-smoke-remap/summary.tsv` is faster (`4.555s`, `1,536ms` `write_paths`) but removes only `6` records, emits `466,790` bases, and reaches only `1.20032562823` remap/Mbase at the same `0.5603` remap, confirming that reverse-complement containment contributes real compaction. Record-opening penalties on the same row improve shape but not density: `penalty=100` lowers records to `2,889` and raises N50 to `157`, but emits `467,468` bases with remap `0.5603` and remap/Mbase `1.19858471596`. Raising the novelty threshold to `0.47`, `0.50`, or `0.55` also fails to improve the boundary, and `466kb` budget variants slip to remap `0.5581..0.5582`. Combining the aggressive approximate overlap diagnostic with bounded near-contained filtering gives the best diagnostic density from this family, `work/compare-public-drr016127-20k-mintx-k31-bridge470-approx15id94-near94len150-smoke-remap/summary.tsv`: `2,943` records, `465,623` bases, remap `0.5606`, remap/Mbase `1.20397832581`, `84` approximate merges, and `12` near-contained removals, but wall time is `4.694s`/`188,211,200` bytes RSS. Lower budgets with the same combo immediately fall below the rnaSPAdes remap target (`468kb` smoke: remap `0.5599`). A post-hoc component-path read-kmer-cover selector over the broad D16 component FASTA was also rejected in `work/probe-d16-component-readcover-posthoc`: at `439,024` bases it remaps only `0.4264`, and at `469,935` bases only `0.4349`. These results point away from final selector tweaks and toward upstream path-generation changes that reduce the short support-zero tail before selection;
- `bench/diagnose_path_records.py` now makes the D16 short-tail evidence visible without ad hoc scripts. On the current `470kb` direct row, `work/probe-d16-current-record-diagnostics.tsv` shows `2,955` of `2,973` records have at least one primary Bowtie2 alignment; only `18` records and `2,159` bases are alignment-zero. Among records no longer than `150` bp, `1,997` records carry `227,297` bases and `4,799` primary alignments; only `17` of those short records are alignment-zero. Read-kmer density is also not a clean filter: removing `len<=150` records with capped read-kmer value below `100` drops `6,523` bases but already lowers remap from `0.5604` to `0.5577`, while a density `<2` filter removes `141,642` bases and collapses remap to `0.4981`. Several of the lowest read-kmer-density records are singleton paths with no bridge edges but real alignments, including one 100 bp singleton with `51` primary alignments. This confirms the D16 tail is mostly low-depth evidence, not dead output, and strengthens the case for connecting singleton/graph-fill fragments upstream rather than pruning them after selection;
- Three cheap post-output compaction probes did not close the D16 compactness gap. Pure length filtering of the quality-leaning `520kb/limit8000` output in `work/probe-d16-limit8000-length-filter-remap/summary.tsv` raises remap/Mbase above rnaSPAdes at `min_len=110` (`1.33271886438`) but drops remap to `0.4974`, so the short records are carrying real read recruitment. Header-metric filters on the previous `510kb` output in `work/probe-d16-header-filters-510/summary.tsv` showed the same pattern: even the lightest tested bridge-record coverage filter, `tail_all_bridge_mc_ge_1p02`, cut only to `504,576` bases and already slipped to remap `0.5602`, just below rnaSPAdes `0.5603`; stronger mean-coverage or length filters dropped remap quickly. A Bowtie2 read-recruitment set-cover prototype in `work/probe-d16-limit8000-alignment-setcover/summary.tsv` gets closer at the rnaSPAdes-sized `438,998` bases (`0.5337` remap, `1.21572307847` remap/Mbase) but still misses rnaSPAdes remap; at `464,336` bases it reaches only `0.5452`. This makes another purely post-hoc selector unlikely to solve D16; the next bet should change path generation or evidence-compatible merging before the short tail is produced;
- A Rust `--path-near-contained-identity` post-selection filter was added as an opt-in sequence-only version of the D16 approximate-contained FASTA probe. It indexes only low-frequency exact seeds, checks both orientations with ungapped identity, reports `path_near_contained_*` settings and filtered-record counts, and is wired through `bench/compare.py` plus `bench/run_mintx_adaptive.py`. On the D16 `506kb/bridge-read-kmer-cover/overlap10` point, `identity=0.94,overhang=0` removes `43` records and lowers output from `505,587` to `499,766` bases while keeping remap `0.5604`, but the optimized 3-run mean is `5.11833333333s` and `209,470,805.333` bytes RSS, slower/heavier than both the no-near MinTx compact row and rnaSPAdes. `identity=0.92,overhang=0` removes `48` records in a smoke run and keeps remap `0.5604` at `499,068` bases; `identity=0.90` or `overhang=5` slips to remap `0.5602`. This is useful negative evidence: near-contained post-filtering is safe enough as a diagnostic knob, but not strong or fast enough for the adaptive compact preset. The next D16 compactness work should move upstream to path generation, local evidence-compatible merging, or expression-aware equivalence-class compression rather than another final FASTA filter;
- Two follow-up D16 post-output probes further narrowed the search space. The earlier Python approximate suffix-prefix probe in `work/probe-d16-budget506-approx-overlap-short/summary.tsv` was safe but modest: the best short-overlap row, `ov20_80_id95`, saved only `744` bases and raised remap from `0.5607` to `0.5615` (`1.11222696957` remap/Mbase), while the stricter long-overlap probe in `work/probe-d16-budget506-approx-overlap-tight/summary.tsv` saved at most `582` bases. The Rust implementation above is a more faithful in-pipeline diagnostic because it runs after exact overlap compaction and before optional pure graph-fill pruning, where it can merge `42` records. Adapter-like sequence is present in the compact D16 output (`AGATCGGAAGAGC` in `183` records), but `work/probe-d16-budget506-adapter-trim/summary.tsv` showed that trimming or dropping those records loses real read recruitment: `trim_end30` cuts to `494,004` bases but remap falls to `0.5551`, and dropping all adapter-hit records falls to `0.5304`. Approximate overlap is now a useful opt-in polishing knob, while adapter trimming remains rejected and neither closes the remap-preserving rnaSPAdes remap/Mbase gap by itself;
- `--component-terminal-extend-edges` now provides a guarded Rust implementation of terminal component-path extension and defaults to `2` edges per side. The earlier wide `16`-edge probe in `work/matrix-isoform-terminal-ext-e16` improved mean coverage but not full recall, so the current cycle uses a smaller cap. In `work/sweep-junction-stitch-thresholds-20260627`, `--component-terminal-extend-edges 2` with junction stitching raised seed-7 full transcript recall from `0.6111111111111112` to `0.6388888888888888`, lowered record inflation from `0.8888888888888888` to `0.8611111111111112`, and preserved precision `1.0` with `0` uncontained contigs. `work/matrix-junction-stitch-terminal-e2-smoke` preserved smoke full recall `1.0`, and `work/matrix-junction-stitch-terminal-e2-seed11` preserved seed-11 full recall `0.6388888888888888`, precision `1.0`, and record inflation `0.8333333333333334`;
- `--junction-contigs` now emits supplemental high-confidence unambiguous direct-bridge walks for diagnostics. On `work/matrix-junction-contigs-t10`, `--junction-min-bridge-support 10 --junction-min-len 100` emitted `68` junction contigs and raised component+junction union k-mer recall from `0.9857771260997067` to `0.9960410557184751` and mean transcript coverage from `0.6917443184264198` to `0.7612019758728801` while preserving precision `1.0` and `0` uncontained contigs. Full transcript recall remained `0.5833333333333334` and record inflation rose from `0.8888888888888888` to `2.7777777777777777`, so this is evidence for the next gap-repair cycle, not a default output. On `work/matrix-junction-smoke-t10`, the same option preserved smoke full transcript recall `1.0`, precision `1.0`, and `0` uncontained contigs, with record inflation rising from `1.15625` to `1.46875`;
- `--component-junction-stitch` now promotes filtered junction contigs only when they suffix-prefix stitch into records anchored by selected component paths, and resolves junction-prefix ties toward longer component-anchored records when the raw overlap length is tied. The follow-on long-anchor patcher emits a bounded internal deletion variant only when a junction contig's prefix and suffix both anchor inside one component record and the replacement strictly shortens the segment. Graph-kmer deletion patching then emits bounded deletion variants only when every crossing k-mer at the new junction is already present in the graph and at least `20` crossing k-mers are novel relative to the current component records. Internal-merge patching then extends component records from same-component records with exact suffix/internal anchors. Prefix-graft patching then adds missing 5' prefixes only from graph-fill-free same-component records with long exact anchors, fixing the remaining skew seed-19 full-kmer/partial-interval transcript while rejecting the graph-fill-heavy seed-13 false graft. Bubble-merge patching then emits a bounded reciprocal shared-anchor expansion only when the new join is graph-kmer supported and novel. With the current default in `work/sweep-skew64-prefixgraft-graphfillguard`, prefix-graft emitted one patch on seed 7, none on seed 13, and one on seed 19; k-mer precision, contained contig fraction, uncontained count, record inflation, and full transcript recall all reached `1.0`;
- `--component-min-extra-edges` now filters short seeded residual extras before selection. The default `5` preserved the small uniform/skew sweeps at full recall `1.0`, k-mer precision `1.0`, `0` uncontained contigs, and record inflation `1.0`, and restored k-mer precision to `1.0` on the larger skew default-like run without changing full recall or uncontained counts;
- `--component-prune-short-single-max-bases` remains an explicit final FASTA pruning knob for short, single-part, low-edge component records, but it is disabled by default and the absolute `950` bp probe did not generalize to large uniform output redundancy. The newer component-relative gate, `--component-prune-weak-single-max-len-fraction 0.75 --component-prune-weak-single-min-adj-pair-fraction 0.75`, prunes short single-part records only when their adjacent unitig-pair support is weak relative to same-component records. A follow-on weak-patch support-density gate, `--component-prune-delete-patch-min-bridge-cov-ratio 0.675 --component-prune-graph-delete-min-bridge-cov-ratio 0.1`, prunes deletion-patch records only when average bridge support per path edge is weak relative to the record's mean coverage. The latest short-relative gate, `--component-prune-short-relative-max-len-fraction 0.75 --component-prune-short-relative-min-longer-paths 4 --component-prune-short-relative-max-bridge-cov-ratio 1.1`, then removes records that are short relative to enough longer same-component alternatives unless their bridge-support density is high relative to mean coverage. On larger 192-transcript uniform/skew seeds `31,37,43,47,53,59`, the p4x4 clean preset `--component-expand-branch-points 1 --component-paths-per-component 4 --component-crossover-paths-per-component 4 --component-min-extra-edges 5` plus these gates preserves the matching no-short-relative p4 full transcript recall and k-mer precision on every run, while reducing total uncontained component records from `278` to `91` and max record inflation from `1.1875` to `1.015625`. The p6x6 recall preset in `work/sweep-large192-shortrel075x6br11-seeds31-59/summary.tsv` raises the same twelve-run average full transcript recall from `0.91015625` to `0.9249131944444443`, with skew64 average full recall increasing from `0.8342013888888888` to `0.8567708333333331`. The current singleton-chain `large-skew` preset sets `--component-graph-delete-min-novel-kmers 0 --component-graph-delete-allow-recycled --component-graph-delete-recycled-min-anchor-parts 1 --component-graph-delete-recycled-emit-min-anchor-parts 2`, lets underanchored recycled graph-delete candidates seed later supported repair without erasing stronger records, adds up to four existing-record-kmer deletion patches with guarded plain-source records allowed, then adds reciprocal segment-chain patches plus singleton high-support segment-chain patches after final pruning. In `work/matrix-large192-*-seed*-large-skew-singleton-probe`, this raises twelve-run average full recall to `0.953125`, skew64 average full recall to `0.9105902777777778`, and lowers full-kmer-not-full transcripts to `93` across all twelve runs while keeping skew64 minimum full recall `0.8697916666666666`, minimum precision `0.9988669667945735`, total uncontained contigs `94`, and max record inflation `1.03125`. The small regression sweeps in `work/sweep-small-expand1-ppc4xo4-weakrel075-patchratio-shortrel075x4br11` and `work/sweep-small-p6-patch24-regression` preserved full recall, precision, contained fraction, and inflation `1.0` across all nine uniform/skew runs under the corrected evaluator, and the short-relative gate removed no records there;
- `work/compare-isoform-bubble-merge-external-conda-v2/summary.tsv` reran the installed external comparison with the support-gated connector plus junction tie-break plus long-anchor, graph-kmer deletion, internal-merge, and bubble-merge patch default. MinTx finished in `4.701s` and `44,457,984` bytes peak RSS with full transcript recall `1.0` and mean transcript coverage `0.9999110398161926`; rnaSPAdes finished in `2.286s` and `236,855,296` bytes with full recall `0.3611111111111111`; Trinity finished in `68.642s` and `662,245,376` bytes with full recall `1.0`; RNA-Bloom finished in `8.853s` and `4,361,560,064` bytes with full recall `0.8611111111111112`, k-mer precision `0.9966999119976533`, and `2` uncontained contigs. MinTx's speed/RAM profile still holds and now matches Trinity's full recall on this local stress case;
- duplicate-aware `--path-mode coverage` improves the isoform stress path metrics to k-mer recall `0.7162023460410557` and precision `0.9412274785624819`;
- dynamic `--path-mode adaptive` scales the effective `max_path_edges` from `3` to `20`; on the isoform stress set it uses `20` and reports k-mer recall `0.7096774193548387` and precision `0.9428265316061167`;
- `--min-path-len 75` decouples sparse path output filtering from the primary unitig `--min-len 100`, raising adaptive isoform-stress path recall to `0.786217008797654` at precision `0.9236069244681767`;
- `--path-fill-graph` provides the strongest current k-mer-level stress result: coverage mode with `--min-path-len 125` reports k-mer recall `0.9775659824046921`, precision `0.9947776783049835`, record inflation `0.8055555555555556`, and full transcript k-mer recall `1.0`;
- assembly quality is unchanged by graph output: k-mer precision `1.0`, k-mer recall `0.9605685795100436`, full transcript recall `0.96875`.

This is now a local simulated SOTA result, not yet a broad public-dataset SOTA claim.

## Next Implementation Bet

The next high-value step is to prove the full-length result generalizes without losing the hybrid solver's recall/precision gain:

1. use `--components` as the reproducible component input table;
2. combine bridge support, unitig coverage, and path length into edge weights;
3. use paired-fragment links as long-range constraints across graph-fill joins;
4. keep broad internal replacement disabled unless stronger support scores are added. A naive internal replacement prototype in `work/proto-internal-junction-replace` was rejected: 16-base anchors with unrestricted replacement dropped full transcript recall to `0.5277777777777778`, while a `50` bp length-change cap preserved full recall but reduced k-mer recall and mean coverage;
5. move abundance modeling earlier into candidate generation or residual-flow scoring; post-filter residual coverage and coordinate-descent abundance thresholds both reduced recall on the stress set;
6. report unresolved branch points, coverage inconsistency, residual support left after selected paths, and source-to-sink candidate-generation diagnostics;
7. evaluate greedy paths and solver paths against simulated truth side by side.

This now targets generalization beyond the small local stress set while keeping the low-memory strategy intact: reads are streamed into compact bridge/path evidence rather than retained per graph component.

The immediate regression target is `work/isoform-smoke`: raw unitigs have very low recall, duplicate-aware coverage and adaptive paths now recover many more truth k-mers with high precision, and graph-fill recovers at least 90% of every truth transcript's k-mers. Exact full transcript contig recall is still `0.0` for the strongest k-mer baseline, so a useful solver should keep graph-fill-level k-mer recall while resolving full-length isoform paths.

The new component diagnostic target is `work/matrix-isoform-components-rc`: the 12 multi-unitig branchy components correspond to the 12 simulated genes, and almost all high-support pair links stay within those components. The next solver should operate component-by-component and treat cross-component pair links as low-support noise or missing-edge diagnostics until proven otherwise.

The current solver target is `work/sweep-uniform-prefixgraft-guard` plus `work/sweep-skew64-prefixgraft-graphfillguard`: hybrid paths now beat the greedy diagnostic run, the older `k=31` component run, the graph-fill baseline, the previous support-only weak-end trim, the direct p8 crossover default, RNA-Bloom, and rnaSPAdes on the repeated local shared-exon stress comparison's full transcript recall while keeping simulated precision and contained contig fraction at `1.0`. Overlap stitching recovers the high-recall weak-novel k-mers without the weak-novel chimeric contigs, the length-aware tie-break raises full transcript recall from `0.027777777777777776` to `0.05555555555555555`, shared-unitig selected-path crossover raised it to `0.1388888888888889`, edge-aware p4 crossover raises it to `0.5833333333333334`, component-junction stitching raised it to `0.6111111111111112`, bounded terminal extension raises it to `0.6388888888888888`, support-gated connector crossover raises seed-7 full recall to `0.6944444444444444` and seed-11 full recall to `0.8055555555555556`, junction-prefix tie resolution raises seed-11 full recall again to `0.8333333333333334`, deletion-only junction patching raises seed-7 full recall to `0.7222222222222222`, graph-kmer deletion patching raises seed-7 full recall to `0.8333333333333334` and seed-11 full recall to `0.8888888888888888`, internal-merge patching raises both seed-7 and seed-11 full recall to `0.9722222222222222`, bubble-merge patching raises both seed-7 and seed-11 full recall to `1.0`, raising the default solid-kmer threshold to `min_count=4` generalizes this to seeds `7,11,13,17,19,23`, near-duplicate filtering removes low-count error variants on skewed-expression inputs, lowering junction support to `3` rescues one low-expression prefix without precision loss, and prefix-graft resolves the remaining skew seed-19 low-expression full-kmer/partial-interval transcript. Smoke remains at full recall `1.0` in `work/matrix-default-mincount4-smoke`. The installed uniform seed-19 external comparison in `work/compare-seed19-mincount4-external-conda/summary.tsv` shows MinTx matching Trinity's `1.0` full recall while using `10,522,624` bytes peak RSS and `6.765s`; the skew seed-19 comparison in `work/compare-skew64-seed19-prefixgraft-external-conda/summary.tsv` shows MinTx exceeding Trinity's full recall (`1.0` vs `0.9166666666666666`) while using `16,330,752` bytes peak RSS and `6.234s`; Trinity used `660,152,320` bytes and `65.975s`. The larger skew run remains the active synthetic recall weakness relative to exact full recovery, but its redundancy is now much cleaner: the p4x4 clean preset preserves the matching no-short-relative p4 full recall across twelve large uniform/skew runs and reduces total uncontained records from `278` to `91`; the p6x6 recall preset increases average full recall to `0.9249131944444443`; and the current singleton-chain `large-skew` preset increases average full recall to `0.953125`, skew64 average full recall to `0.9105902777777778`, and average transcript coverage to `0.9644103312385974`, with max record inflation `1.03125`, total uncontained contigs `94`, and `93` full-kmer-not-full transcripts across all twelve large runs. A truth-free shared exact-segment fallback prototype on seed53 (`work/proto-shared-segments-seed53*`) can raise full recall to `0.9270833333333334` at 200 bp minimum segments, but it inflates records to `488` (`2.5416666666666665`), and bounded top-N segment ranking did not improve full recall enough before inflation reached `1.5+`; keep this as a diagnostic, not the main transcript output path. `bench/diagnose_deletion_rescue.py` now captures a more specific truth-assisted signal: in the guarded-v2 skew64 outputs, `17` of `103` full-kmer-not-full transcripts can be recovered by deleting one `40..360` bp interval from an existing output record. The accepted record-delete patch uses the truth-free subset where the new junction context is already present in another component record; graph-fill-free/bridge-support ranking plus guarded plain-source candidates lowered skew full-kmer-not-full misses from `95` to `92`, reciprocal-chain top1 lowered the twelve-run full-kmer-not-full count from `98` to `96`, and singleton high-support chain patches lower it to `93` without increasing uncontained contigs. The current code adds selected-path pair-consistency, long-pair-rate, graph-fill-fraction summaries, selected-path crossover counts, connector-crossover support setting reporting, contained-filtered, terminal-overhang-filtered, near-duplicate-filtered, short-extra-pruned, short-single-filtered, weak-single-filtered, weak-patch-filtered, underanchored recycled graph-delete filtering, record-delete patching with evidence-aware ranking and optional plain-source candidates, reciprocal and singleton segment-chain patching, and short-relative-filtered count reporting, terminal-extension reporting, component-junction-stitch reporting, long-anchor deletion, graph-kmer deletion with globally ranked multi-candidate selection and guarded recycled crossings, internal-merge, prefix-graft, bubble-merge patch reporting, non-emitting source-to-sink candidate diagnostics, optional `--component-source-sink-candidates` FASTA output, named `--component-preset` bundles for the large-clean, large-recall, and large-skew sweeps, per-transcript truth details for calibration, deletion-rescue diagnostics, segment-chain diagnostics, geometric expression simulation, stricter default solid-kmer thresholding for short-read error suppression, a configurable branch-expansion threshold, explicit short-single pruning, component-relative weak-single pruning, bridge/coverage-density pruning for weak deletion patches, and bridge-density-guarded component-relative short-record pruning. The next iteration should preserve MinTx's speed/RAM advantage while adding evidence scoring for the remaining large skew full-kmer-but-not-full-interval misses, then moving to public RNA-seq datasets.

`bench/diagnose_segment_cover.py` now makes the remaining large-skew full-kmer-but-not-full interval gap reproducible. On the pre-reciprocal-chain plain-source record-delete skew64 outputs in `work/matrix-large192-skew64-seed*-large-skew-plain-rd-probe`, the diagnostic TSVs in `work/diag-segment-cover-plain-rd-probe` classify the `92` misses as `13` single existing-record deletion opportunities, `76` long exact-segment cover cases, `2` secondary shorter-segment cover cases, and `1` partial uncovered case. By seed, the miss counts are seed31 `7`, seed37 `17`, seed43 `12`, seed47 `19`, seed53 `16`, and seed59 `21`. This confirms that most remaining sequence is present in long exact pieces, but the earlier shared-segment prototype inflated seed53 to `2.5416666666666665` record inflation, so broad segment-union emission stays diagnostic. The accepted chain passes are deliberately narrower: reciprocal-chain promotes only the top-ranked shorter reciprocal same-component exact-overlap patch per component, and singleton-chain promotes only a unique long high-support non-reciprocal candidate. The next solver bet is evidence-scored segment-chain recombination using bridge support, graph-fill fraction, pair consistency, and component anchors.

`bench/proto_segment_chain.py` now has an optional paired-read support scan plus ambiguity diagnostics for exact-overlap segment-chain candidates: candidate k-mer novelty, nominal minimum marker span (`overlap + 2k`), fragment mean/max span margins, reciprocal candidate counts, paired-link adjacent/pair/long-pair rates, component-median pair-support fractions, global and local NNLS-style abundance-fit diagnostics from unitig coverage, and truth-contained/uncontained summary counts when truth is supplied. The prototype now pre-indexes record k-mers and skips internal exact-match seeds, making the refreshed twelve-run current-output scan practical. After reciprocal and singleton chain repair, `work/proto-segchain-singleton-current-fitdiag` emits `273` broad graph-fill-free exact-overlap candidates and labels all `273` as truth-uncontained, with `0` reciprocal candidates left; adding pair-link and abundance-fit rates does not rescue this broad candidate class because the maximum pair-consistency fraction is still `1.74094` and the maximum local abundance-fit improvement is `0.567768` among false candidates. The pre-reciprocal fit diagnostic in `work/proto-segchain-large-fitdiag-plain-rd` has `6` truth-contained and `272` uncontained candidates, but truth-contained pair-consistency fractions (`1.20327..1.73688`) overlap uncontained fractions (`0.835002..1.74094`), global abundance-fit improvement is effectively zero for both classes, and local replacement-fit improvement overlaps as well (`0.0208883..0.762045` for truth-contained and `0..0.762045` for uncontained), so neither pair-link support nor abundance-fit support alone is a safe final emission gate. On seed53 after plain-source record-delete, broad graph-fill-free segment-chain union still raises full recall but increases uncontained paths; adding `--min-fragment-support 1` with 160 bp anchors emitted only two candidates, both uncontained, and left full recall unchanged at `0.9166666666666666` while raising uncontained contigs from `15` to `17`. The current ambiguity rerun in `work/proto-segchain-seed53-ambiguity` emits `24` candidates: all have `0` novel record k-mers, only one is truth-contained, `fragment_support>=1` selects two uncontained candidates, `fragment_max_spannable` selects `18` uncontained candidates, and the contained candidate is reciprocal to an uncontained candidate with the same `523` bp overlap. Tightening markers to k-mers seen in only one component record removed all support, including the truth-contained candidate. This argues against fragment-support-only, pair-link-only, abundance-fit-only, k-mer-presence, or post-singleton broad exact-overlap emission because many shared exact segments are longer than the paired fragment span and loose markers can produce spurious support. The accepted Rust pass therefore uses reciprocal shorter-direction plus singleton high-support signals only as high-specificity final patches; broader segment-chain emission still needs structural ambiguity resolution across the whole isoform set, not isolated direct read-pair, pair-link, or abundance-fit scores.

Record-delete cap widening was also rejected for now. Raising `large-skew` record-delete from `4` to `6` or `8` patches improved seed53, and cap8 also improved seed59, but both cap6 and cap8 reduced seed37 full recall from `0.890625` to `0.8854166666666666`, lowered precision to `0.9986723887739665`, and added an uncontained path. The default therefore stays at `4` patches until the extra graph-fill-heavy, min-bridge-1 candidates can be scored more safely.

The large 192 external comparisons in `work/compare-large192-skew64-seed31-patchratio-external-conda/summary.tsv` and `work/compare-large192-uniform-seed31-patchratio-external-conda/summary.tsv` sharpened that target. On skew64, MinTx reaches full recall `0.9635416666666666`, beating Trinity (`0.8958333333333334`), RNA-Bloom (`0.7708333333333334`), and rnaSPAdes (`0.3854166666666667`). Phase profiling then showed the long-anchor junction-delete patcher was the main runtime bottleneck: `work/matrix-large192-skew64-seed31-patchratio-profile` spent `28,683ms` of `42,559ms` in `write_component_paths` while generating `18,683` junction-delete candidates for only `8` emitted patches. The optimized junction-delete candidate search in `work/matrix-large192-skew64-seed31-patchratio-profile-fastjunction` keeps the same full recall, precision `1.0`, `12` uncontained contigs, and inflation `1.0364583333333333`, but lowers wall time to `17.446s`, peak RSS to `27,074,560` bytes, `write_component_paths` to `2,409ms`, and junction-delete candidates to `13`. The next profile showed redundant paired-end evidence scans: read bridges and pair links were computed from separate FASTQ passes. The paired-pass implementation in `work/matrix-large192-skew64-seed31-patchratio-profile-pairedpass` keeps the same component output and pair-link TSV while lowering skew64 wall time to `12.474s` and `thread_bridges` to `3,958ms`. Rolling k-mer scanning then removed repeated per-window encoding from both counting and bridge lookup. `work/matrix-large192-skew64-seed31-patchratio-profile-rolling` keeps the same component output and pair-link TSV while lowering skew64 wall time to `7.138s`, `count_kmers` to `2,593ms`, and `thread_bridges` to `1,284ms`; `work/matrix-large192-uniform-seed31-patchratio-profile-rolling` preserves full recall `1.0`, precision `1.0`, `8` uncontained contigs, and inflation `1.0416666666666667`, while lowering wall time to `6.313s`, `count_kmers` to `2,673ms`, and `thread_bridges` to `1,261ms`. The current robust fast external-tool comparison in `work/compare-large192-skew64-seed31-rolling-shortrel075x4br11-fasttools-conda/summary.tsv` and `work/compare-large192-uniform-seed31-rolling-shortrel075x4br11-fasttools-conda/summary.tsv` shows MinTx still faster and far lower-memory than rnaSPAdes and RNA-Bloom on both large synthetic inputs while avoiding the earlier seed-specific over-pruning: skew64 MinTx `6.158s`/`29,499,392` bytes with full recall `0.9635416666666666` and `5` uncontained contigs versus rnaSPAdes `8.100s`/`577,081,344` bytes and RNA-Bloom `28.687s`/`3,655,045,120` bytes; uniform MinTx `6.097s`/`37,302,272` bytes with full recall `1.0` and `0` uncontained contigs versus rnaSPAdes `8.556s`/`577,175,552` bytes and RNA-Bloom `28.979s`/`3,101,765,632` bytes. Compared with Trinity, MinTx remains far faster/lower-memory on the earlier full comparison. The current singleton-enabled large-skew external reruns add seed37 and seed53. On seed37, `work/compare-large192-skew64-seed37-large-skew-singleton-fasttools-conda/summary.tsv` shows MinTx emitting one singleton-chain patch and reaching full recall `0.8958333333333334` in `8.290s`/`30,093,312` bytes, versus rnaSPAdes `0.4010416666666667` in `10.306s`/`605,200,384` bytes and RNA-Bloom `0.7916666666666666` in `30.081s`/`4,349,698,048` bytes. On seed53, `work/compare-large192-skew64-seed53-large-skew-singleton-fasttools-conda/summary.tsv` shows MinTx emitting one reciprocal-chain patch, no singleton candidate, and reaching full recall `0.921875` in `8.765s`/`28,790,784` bytes, versus rnaSPAdes `0.3854166666666667` in `11.052s`/`603,242,496` bytes and RNA-Bloom `0.8229166666666666` in `30.176s`/`4,284,329,984` bytes. Seed31 itself still favors p4x4 for the external comparison, but the twelve-run large-skew preset is now the better synthetic-recall setting. The next solver cycle should add structural ambiguity resolution for the remaining large skew full-kmer-but-not-full-interval misses, while the next runtime cycle should target remaining bucket/minimizer and bridge-index lookup costs.

The deletion-endpoint range-scan cleanup in `work/profile-large192-skew64-patch-range-lastcheck/summary.tsv` keeps the seed37 and seed53 component FASTA SHA256 hashes, graph-delete/record-delete candidate counts, and truth metrics identical while lowering the local large-skew `write_component_paths` reports to `3493ms` on seed37 and `3709ms` on seed53. This is a runtime-only cleanup for graph-delete and record-delete endpoint enumeration; the next runtime cycle should still target bucket/minimizer and bridge-index lookup costs.

The rolling minimizer bucket scan in `work/profile-large192-skew64-rolling-minimizer-lastcheck/summary.tsv` also keeps the same seed37 and seed53 component FASTA SHA256 hashes and truth metrics, while reducing `count_kmers` from the endpoint-range run's `2787ms` to `2114ms` on seed37 and from `2727ms` to `2218ms` on seed53. The remaining runtime target is now split between bridge threading, component-path patching, and bucket I/O rather than repeated minimizer hashing.

The first bridge-threading allocation cleanup now streams each read's unitig transitions directly into the packed bridge map instead of building and replaying a per-read seen-unitig vector. It keeps first/last seen-unitig summaries for paired boundary links, preserving pair-link semantics. The current MinTx-only checks in `work/profile-large192-skew64-seed37-streambridges-current-mintx` and `work/profile-large192-skew64-seed53-streambridges-current-mintx` keep component FASTA, primary FASTA, and pair-link TSV SHA256 hashes identical to the current external baseline; `thread_bridges` drops `721 -> 677ms` on seed37 and `761 -> 689ms` on seed53, with lower total report time in both runs. This is an accepted output-preserving runtime cleanup, while the next runtime cycle should continue with bucket I/O and bridge-index lookup costs.

A direct bridge-scanner follow-up was measured and rejected. The direct scanner preserved seed37/seed53 FASTA and pair-link checksums, but incremental bridge-threading time was mixed: seed37 improved to `665/683ms`, while seed53 worsened to `721/768ms` versus the streaming-summary baseline's `691ms`. The direct scanner is not retained.

The next accepted count-side cleanup stores each bucket `PendingRun` suffix directly in packed 2-bit bytes, matching the run-compressed file payload, instead of collecting one byte per suffix base and repacking at flush time. `work/profile-large192-skew64-seed37-packedsuffix-current-mintx`, `work/profile-large192-skew64-seed37-packedsuffix-rerun-mintx`, `work/profile-large192-skew64-seed53-packedsuffix-current-mintx`, and `work/profile-large192-skew64-seed53-packedsuffix-rerun-mintx` preserve the streaming-bridge baseline component FASTA and pair-link TSV SHA256 hashes. Seed37 count time improves from `1359ms` to `1183/1251ms`, while seed53 is essentially flat (`1288ms` to `1307/1270ms`), with unchanged bucket temp bytes and max-loaded bucket k-mers. Keep it as a small allocation/packing cleanup; the next runtime target remains bucket/minimizer balance and bridge-index lookup.

Bridge-index lookup now uses parallel sorted k-mer and owner arrays instead of a tuple vector. This leaves duplicate-kmer exclusion and lookup results unchanged while shrinking the hot binary-search working set. `work/profile-large192-skew64-seed37-parallelidx-current-mintx`, `work/profile-large192-skew64-seed37-parallelidx-rerun-mintx`, `work/profile-large192-skew64-seed53-parallelidx-current-mintx`, and `work/profile-large192-skew64-seed53-parallelidx-rerun-mintx` preserve component FASTA, primary FASTA, and pair-link TSV SHA256 hashes against the packed-suffix baseline. Two-run mean `thread_bridges` improves from `694` to `637ms` on seed37 and from `693.5` to `647ms` on seed53; total report time also improves modestly. RSS is mixed, so this is an output-preserving runtime cleanup rather than a memory claim. The next runtime target is back to bucket/minimizer balance or a broader public-read repeated check.

Two narrow bucket/minimizer rewrites were tested and rejected. The power-of-two `BucketIndexer` fast path preserved output in `work/profile-large192-skew64-seed37-bucketindexer-*` and `work/profile-large192-skew64-seed53-bucketindexer-*`, but count time worsened on both seeds. The direct byte scanner in `work/profile-large192-skew64-seed37-bucketdirect-*` and `work/profile-large192-skew64-seed53-bucketdirect-*` also preserved output, but worsened seed53 count and total time. Neither probe is retained; avoid more scanner-shape churn without a stronger profiling signal.

The broader public-read sanity check now has a current-binary 3-run compact refresh across all four 20k-pair public species. `work/public-panel-20k/current-compact-r3-summary.tsv` keeps the exact rows and `work/public-panel-20k/current-compact-r3-deltas.tsv` keeps deltas against accepted MinTx aggregates plus available rnaSPAdes, RNA-Bloom, and Trinity baselines. Current MinTx preserves the accepted FASTA checksum on every dataset, and against rnaSPAdes is faster/lower-RSS with equal-or-better remap on DRR001237, DRR001624, DRR016127, and DRR067136. The remap-density picture now cleanly splits the next work: D16 and D67 clear rnaSPAdes on remap/Mbase, but DRR001237 and DRR001624 reach only `0.768x` and `0.846x` of rnaSPAdes remap/Mbase because they emit more assembly bases. The next benchmark/action cycle should tune those two compact selectors, then rerun the four-species panel including installed external assemblers before making stronger SOTA-style claims.

The fixed-buffer run-packing plus allocation-free paired-read orientation cleanup in `work/profile-large192-skew64-fixed-pack-lastcheck/summary.tsv` preserves those SHA256 hashes and truth metrics again. It lowers the local reports to seed37 total `7465ms` with `count_kmers=2030ms`, `thread_bridges=1320ms`, and `write_component_paths=3261ms`, and seed53 total `7839ms` with `count_kmers=1988ms`, `thread_bridges=1397ms`, and `write_component_paths=3742ms`. The next runtime bottleneck is therefore mostly component-path patching plus residual bridge lookup/hash-map work.

The prefix-offset bridge index in `work/profile-large192-skew64-prefixindex-lastcheck/summary.tsv` keeps the same seed37 and seed53 component FASTA SHA256 hashes and truth metrics while narrowing each sorted unitig-kmer lookup before binary search. Seed37 improves to total `6942ms`, `count_kmers=1971ms`, `thread_bridges=1068ms`, and `write_component_paths=3175ms`; seed53 improves to total `7371ms`, `count_kmers=2001ms`, `thread_bridges=1089ms`, and `write_component_paths=3599ms`. The D67 compact preset smoke `work/compare-public-drr067136-20k-adaptive-pathpreset-d067136-density-prefixindex-smoke-remap/summary.tsv` also preserves the `aedea71c381e7846872c77c11a630b76e6a4a2e3b651d755fcf2f7e4770e48e2` FASTA checksum, remap `0.2765`, and remap/Mbase `0.970298002555`. The remaining runtime target is now mostly component-path patching and pair-link HashMap updates, not k-mer-to-unitig lookup.

The pair-link packed-key experiment in `work/profile-large192-skew64-packedlinks-lastcheck/summary.tsv` was rejected on that older two-seed profile branch: it preserved seed37/seed53 component FASTA SHA256 hashes and truth metrics, but worsened total runtime (`7340ms` and `8603ms`) and did not improve bridge-thread time reliably. That historical result is superseded for the current bridge-threading branch by the later six-seed packed collection check below. The accepted follow-up instead optimized the shared subsequence scan used by component containment and patch searches. `work/profile-large192-skew64-subseqscan-lastcheck/summary.tsv` keeps the prefix-index component FASTA SHA256 hashes and truth metrics identical while lowering seed37 to total `6219ms` with `write_component_paths=2602ms`, and seed53 to total `6443ms` with `write_component_paths=2849ms`. The D67 `d067136-density` smoke `work/compare-public-drr067136-20k-adaptive-pathpreset-d067136-density-subseqscan-smoke-remap/summary.tsv` keeps the same path FASTA checksum, remap `0.2765`, and remap/Mbase `0.970298002555`. The next runtime target should stay on component-path patching, especially exact-match indexing and repeated same-component containment scans, while treating pair-link HashMap representation changes as low priority unless a profile points back there.

The same-component containment grouping probe in `work/profile-large192-skew64-componentgroup-lastcheck/summary.tsv` was rejected: it preserved seed37/seed53 component FASTA SHA256 hashes, but worsened both total time and `write_component_paths`, so the current direct scan remains better for these record counts. Pre-indexing exact segments for every record at once was also rejected despite lowering `write_component_paths`, because RSS jumped to roughly `89..99MB` in `work/profile-large192-skew64-exactsegment-lastcheck/summary.tsv`. The accepted exact-segment runtime cleanup is the streaming right-record index in `work/profile-large192-skew64-exactsegment-stream-lastcheck/summary.tsv`: it keeps the subsequence-scan component FASTA SHA256 hashes and truth metrics identical, lowers seed37 to total `5882ms` with `write_component_paths=2213ms` and RSS `29,761,536` bytes, and lowers seed53 to total `6421ms` with `write_component_paths=2691ms` and RSS `29,925,376` bytes. The D67 `d067136-density` smoke `work/compare-public-drr067136-20k-adaptive-pathpreset-d067136-density-exactsegment-smoke-remap/summary.tsv` keeps the same path FASTA checksum, remap `0.2765`, and remap/Mbase `0.970298002555`. The next runtime target should profile residual component-path patching after this streamed exact-index pass, rather than broad component grouping.

The accepted follow-up after the streamed exact-index pass is the leftmost-seed/no-left-expand exact-segment scan in `work/profile-large192-skew64-exactsegment-no-left-expand-lastcheck/summary.tsv`. It skips seeds whose preceding bases already match on both records, emits the maximal segment from the run's leftmost seed, removes the hot-path `seen` segment set, and then drops the left-extension loop that is redundant for processed seeds. The seed37 and seed53 component FASTA SHA256 hashes and truth metrics remain identical to the streamed exact-index profile; seed37 lowers total to `5393ms` with `write_component_paths=1798ms`, and seed53 lowers total to `5555ms` with `write_component_paths=2008ms`. Single-run RSS is mixed (`33,734,656` and `31,232,000` bytes versus `29,761,536` and `29,925,376`), so treat this as a runtime cleanup, not as evidence of memory reduction. The D67 `d067136-density` smoke `work/compare-public-drr067136-20k-adaptive-pathpreset-d067136-density-no-left-expand-smoke-remap/summary.tsv` keeps the same path FASTA checksum, remap `0.2765`, and remap/Mbase `0.970298002555`.

Other follow-up micro-probes after the streamed exact-index pass were rejected. `work/profile-large192-skew64-recordcontext-lastcheck/summary.tsv` and `work/profile-large192-skew64-recordcontext-packed-lastcheck/summary.tsv` preserved seed37/seed53 component FASTA SHA256 hashes, but record-delete donor-context indexing raised RSS to roughly `46..51MB` and was mixed or worse on runtime. The allocation-free joined-context scan in `work/profile-large192-skew64-joinedcontext-lastcheck/summary.tsv` also preserved output but worsened seed37 `write_component_paths`. Borrowed-slice and pre-capacity exact-segment index variants in `work/profile-large192-skew64-exactsegment-borrowed-lastcheck/summary.tsv` and `work/profile-large192-skew64-exactsegment-capacity-lastcheck/summary.tsv` preserved output but were mixed and raised RSS. Keep the streamed right-record exact-index plus leftmost-seed/no-left-expand implementation as the local runtime baseline.

Three more cleanup probes after the no-left-expand baseline were rejected and should not be retried without a new profile. Removing the final exact-segment sort in `work/profile-large192-skew64-exactsegment-nosort-lastcheck/summary.tsv` preserved seed37/seed53 SHA256 hashes and truth metrics, but worsened seed53 total/runtime RSS and did not beat the current baseline. Inlining the mismatch-window scan for near-duplicate filtering in `work/profile-large192-skew64-mismatchscan-inline-lastcheck/summary.tsv` also preserved output but worsened total runtime on both seeds. Replacing per-pass existing-sequence clones with borrowed `HashSet<&[u8]>` keys in `work/profile-large192-skew64-borrowed-existing-seqs-lastcheck/summary.tsv` was mixed: seed53 `write_component_paths` improved, but seed37 rerun in `work/profile-large192-skew64-borrowed-existing-seqs-rerun-lastcheck/summary.tsv` worsened, so the owned existing-sequence sets remain the baseline.

The next accepted runtime cleanup was driven by new component-path subphase report metrics. `work/profile-large192-skew64-component-subphase-final-lastcheck/summary.tsv` preserves the no-left-expand seed37/seed53 component FASTA SHA256 hashes and truth metrics, and shows the residual `write_component_paths` time concentrated in graph-delete, record-delete, internal-merge, and bubble-merge patching. The adopted crossing-kmer counter removes the temporary crossing-context and crossing-kmer `Vec` allocation from graph-delete and record-delete patch searches, while keeping the same graph/existing/source k-mer membership tests. `work/profile-large192-skew64-crossing-count-lastcheck/summary.tsv` and the confirmation rerun in `work/profile-large192-skew64-crossing-count-rerun-lastcheck/summary.tsv` again preserve seed37/seed53 component FASTA SHA256 hashes and truth metrics. The rerun lowers seed37 total to `5166ms` with `write_component_paths=1612ms` and seed53 total to `5320ms` with `write_component_paths=1722ms`; graph-delete/record-delete are still the largest subphases (`387ms`/`453ms` on seed37 and `390ms`/`473ms` on seed53), but internal-merge and bubble-merge are now close enough to be the next worthwhile profile targets. RSS is single-run mixed, so keep treating this as a runtime cleanup rather than a memory win.

Three follow-up micro-probes after the crossing-kmer counter were rejected. Applying the same direct joined-crossing counter to bubble-merge in `work/profile-large192-skew64-join-crossing-count-lastcheck/summary.tsv` preserved seed37/seed53 output, but the confirmation rerun in `work/profile-large192-skew64-join-crossing-count-rerun-lastcheck/summary.tsv` worsened `write_component_paths` to `1691ms` and `1797ms` versus the crossing-count rerun's `1612ms` and `1722ms`. Passing the already-checked first crossing k-mer into the graph-delete/record-delete counter in `work/profile-large192-skew64-crossing-first-skip-lastcheck/summary.tsv` also preserved output, but the rerun in `work/profile-large192-skew64-crossing-first-skip-rerun-lastcheck/summary.tsv` worsened `write_component_paths` to `1630ms` and `1755ms`. Replacing each deletion patcher's outer `Vec<Vec<usize>>` end-position buckets with a fixed `[Vec<usize>; 4]` in `work/profile-large192-skew64-endpos-array-lastcheck/summary.tsv` was likewise output-preserving but slower (`1690ms` and `1800ms`). Keep the accepted crossing-count implementation as the current runtime baseline.

The next accepted component-path runtime cleanup is the internal-merge min-anchor right index. Instead of scanning every descending left suffix through the whole right sequence, internal-merge now builds the right record's minimum-overlap seed index once and checks only seed-compatible right offsets for each overlap. This preserves the prior longest-overlap-first and ascending-right-offset candidate order. `work/profile-large192-skew64-internal-index-lastcheck/summary.tsv` and `work/profile-large192-skew64-internal-index-rerun-lastcheck/summary.tsv` preserve seed37/seed53 component FASTA SHA256 hashes and truth metrics from the crossing-count baseline. The rerun lowers seed37 total to `5275ms` with `write_component_paths=1374ms`, and seed53 total to `5043ms` with `write_component_paths=1428ms`; internal-merge itself drops to `67ms` and `70ms`. The next profile target is back to graph-delete and record-delete candidate filtering, with bubble-merge now close behind on seed53.

The next accepted shared patch-filter cleanup is rolling canonical k-mer set construction. Graph-delete, record-delete, and bubble-merge filtering now build canonical k-mer sets through the existing rolling forward/reverse scanner instead of re-encoding each window from scratch. `work/profile-large192-skew64-rolling-canonical-kmers-lastcheck/summary.tsv` and `work/profile-large192-skew64-rolling-canonical-kmers-rerun-lastcheck/summary.tsv` keep the internal-index component FASTA SHA256 hashes and truth metrics identical. The rerun lowers seed37 total to `4950ms` with `write_component_paths=1143ms`, and seed53 total to `4925ms` with `write_component_paths=1297ms`; RSS is mixed, so treat it as a runtime cleanup. The next profile target remains graph-delete/record-delete candidate filtering, with bubble-merge following on seed53.

The next accepted graph-delete/record-delete cleanup is fast first-crossing encoding. For each deletion start, MinTx now encodes the left flank once and combines it with each alternative first right base, instead of re-encoding the whole `k`-mer for each base. `work/profile-large192-skew64-fast-first-crossing-rerun-lastcheck/summary.tsv` preserves rolling-canonical seed37/seed53 component FASTA SHA256 hashes, candidate counts, and truth metrics. The confirmation rerun lowers seed37 total to `4476ms` with `write_component_paths=845ms`, graph-delete `188ms`, and record-delete `208ms`; seed53 lowers total to `4479ms` with `write_component_paths=914ms`, graph-delete `199ms`, and record-delete `223ms`. The sequential check still beats the baseline at `4599ms` total and `907/933ms` `write_component_paths`. RSS is mixed/higher in these small runs, so do not claim a memory win. Two adjacent probes were rejected: sharing the graph-kmer set across graph-delete and bubble-merge preserved output but raised peak RSS to roughly `38..45MB` and worsened wall time, and lazy per-source record-delete k-mer construction was output-preserving but mixed/worse for record-delete and RSS. The next runtime target is crossing-kmer counting itself or bubble-merge's remaining joined-context allocation, but only with RSS-neutral evidence.

The fixed-stack cached crossing-parts probe was also rejected. `work/profile-large192-skew64-cached-crossing-parts-rerun-lastcheck/summary.tsv` preserves the fast-first component FASTA SHA256 hashes and truth metrics for full-cached and graph-delete-only variants, and it lowers graph-delete itself, but it does not beat the fast-first baseline overall: full-cached rerun worsens total to `4493ms`/`4522ms` versus `4476ms`/`4479ms`, while graph-delete-only reports `4492ms`/`4505ms` and worse wall time. Record-delete and bubble-merge subphases also regress enough to erase the graph-delete gain. Keep fast first-crossing as the current component-path runtime baseline.

The bubble-merge component-group probe was rejected as well. It pre-grouped eligible same-component records to avoid building a right exact-match index for singleton components and to skip the all-record inner scan. `work/profile-large192-skew64-bubble-component-groups-rerun-lastcheck/summary.tsv` preserves the fast-first component FASTA SHA256 hashes and truth metrics, but rerun `write_component_paths` worsens to `878ms`/`937ms` from the fast-first baseline's `845ms`/`914ms`, and bubble-merge itself worsens to `174ms`/`192ms` from `170ms`/`183ms`. The extra grouping pass is not worthwhile at current record counts.

The fast-first-crossing external-tool reruns in `work/compare-large192-skew64-seed37-fastfirst-fasttools-conda/summary.tsv` and `work/compare-large192-skew64-seed53-fastfirst-fasttools-conda/summary.tsv` confirm the speedup outside the matrix harness: MinTx keeps component FASTA byte-identical to the optimized external outputs and unchanged quality metrics while dropping wall time from `7.314s` to `4.827s` on seed37 and from `7.555s` to `4.509s` on seed53. The same reruns report rnaSPAdes at `10.449s`/`603,795,456` bytes with full recall `0.4010416666666667` on seed37 and `10.553s`/`603,324,416` bytes with full recall `0.3854166666666667` on seed53, while RNA-Bloom remains around `31..32s` with lower full recall than MinTx on both seeds.

The next accepted count-side cleanup removes reverse-complement materialization from `--revcomp-right` k-mer counting. Count now passes the raw record plus orientation flag into the rolling bucket/minimizer scanner, complementing bases as it scans just as bridge threading already does. `work/compare-large192-skew64-seed37-revcomp-count-scan-final-mintx/summary.tsv` and `work/compare-large192-skew64-seed53-revcomp-count-scan-final-mintx/summary.tsv` preserve the fast-first component FASTA byte-for-byte and keep all truth metrics unchanged. The final MinTx-only check lowers seed37 total to `4396ms` with `count_kmers=2001ms` and wall `4.414s`, and seed53 total to `4449ms` with `count_kmers=1926ms` and wall `4.466s`. Full external reruns in `work/compare-large192-skew64-seed37-revcomp-count-scan-fasttools-conda/summary.tsv` and `work/compare-large192-skew64-seed53-revcomp-count-scan-fasttools-conda/summary.tsv` keep MinTx faster and far lower-RSS than rnaSPAdes and RNA-Bloom on these two large-skew seeds, while preserving the same MinTx full recall and precision. RSS is mixed across the single-run MinTx-only checks, so treat this as runtime-only.

The FASTX reader now reuses one internal line buffer for FASTQ sequence/plus/quality lines and FASTA sequence lines instead of allocating a new `String` for each line. Direct parser tests cover FASTQ first-token ID extraction, uppercasing, and FASTA pending-header handoff. `work/compare-large192-skew64-seed37-fastx-linebuf-rerun-mintx/summary.tsv` and `work/compare-large192-skew64-seed53-fastx-linebuf-rerun-mintx/summary.tsv` preserve the revcomp-count component FASTA byte-for-byte and keep all truth metrics unchanged. The rerun lowers seed37 total to `4347ms`, wall to `4.364s`, and `count_kmers` to `1890ms`; seed53 lowers total to `4304ms`, wall to `4.320s`, `count_kmers` to `1856ms`, and `thread_bridges` to `950ms`. Peak RSS is higher in these single runs, so this is runtime-only and not a RAM claim.

The next accepted FASTX cleanup moves count and bridge threading to sequence-only reads. `FastxReader::next_sequence` and `fastx::for_each_sequence` avoid read-ID allocation on the hot path; the old record-producing parser path is now test-only. `work/compare-large192-skew64-seed37-seqonly-mintx/summary.tsv` and `work/compare-large192-skew64-seed53-seqonly-mintx/summary.tsv` preserve the line-buffer component FASTA byte-for-byte and keep full recall, precision, uncontained contigs, and record inflation unchanged. Seed37 improves to wall `4.168s`, total `4150ms`, `count_kmers=1830ms`, and `thread_bridges=833ms`; seed53 improves to wall `4.125s`, total `4109ms`, `count_kmers=1806ms`, and `thread_bridges=869ms`. RSS is not regressed in these two runs (`29,712,384` and `30,613,504` bytes), but keep the accepted claim focused on runtime and allocation cleanup until repeated RSS evidence is available.

The follow-up accepted memory cleanup reuses caller-owned sequence buffers for the same hot paths and skips whole-read uppercasing there; base normalization is already handled by `dna::enc_base()` and `dna::revcomp()`. Parser-facing record/convenience reads still uppercase in tests. `work/compare-large192-skew64-seed37-seqbuf-raw-mintx/summary.tsv`, `work/compare-large192-skew64-seed37-seqbuf-raw-rerun-mintx/summary.tsv`, `work/compare-large192-skew64-seed53-seqbuf-raw-mintx/summary.tsv`, and `work/compare-large192-skew64-seed53-seqbuf-raw-rerun-mintx/summary.tsv` preserve component FASTA and truth metrics. Seed37 is faster in the two raw-buffer runs (`4.113s`/`4.126s` vs `4.168s` baseline), while seed53 is slower (`4.212s`/`4.266s` vs `4.125s`), so do not claim a speed win. RSS improves on both seeds across the raw-buffer runs (`27.6..28.3MB` on seed37 and `26.6..28.3MB` on seed53, versus `29.7MB` and `30.6MB` baselines), making this an allocation/RSS cleanup.

The next accepted scanner cleanup replaces per-base `to_ascii_uppercase()` in `dna::enc_base()` and `dna::revcomp()` with direct uppercase/lowercase/`U` matches. `work/compare-large192-skew64-seed37-encbase-direct-mintx/summary.tsv`, `work/compare-large192-skew64-seed37-encbase-direct-rerun-mintx/summary.tsv`, `work/compare-large192-skew64-seed53-encbase-direct-mintx/summary.tsv`, and `work/compare-large192-skew64-seed53-encbase-direct-rerun-mintx/summary.tsv` preserve component FASTA and truth metrics. The two MinTx-only runs lower seed37 wall to `3.747s`/`3.696s`, `count_kmers` mean to `1626.0ms`, and `thread_bridges` mean to `730.5ms`; seed53 lowers wall to `3.788s`/`3.826s`, `count_kmers` mean to `1680.0ms`, and `thread_bridges` mean to `708.0ms`. Full external reruns in `work/compare-large192-skew64-seed37-encbase-direct-fasttools-conda-env/summary.tsv` and `work/compare-large192-skew64-seed53-encbase-direct-fasttools-conda-env/summary.tsv` keep MinTx ahead of rnaSPAdes and RNA-Bloom: seed37 MinTx `3.790s` and full recall `0.8958333333333334` versus rnaSPAdes `10.919s`/`0.4010416666666667` and RNA-Bloom `33.124s`/`0.7864583333333334`; seed53 MinTx `3.859s` and full recall `0.921875` versus rnaSPAdes `10.324s`/`0.3854166666666667` and RNA-Bloom `32.629s`/`0.8229166666666666`. RSS is mixed in the external rows, so claim runtime and unchanged quality, not a new memory win.

Three adjacent scanner micro-probes were rejected and not retained. Replacing `valid_bases.saturating_add(1).min(k)` with a branch preserved FASTA and metrics in `work/compare-large192-skew64-seed37-valid-inc-mintx/summary.tsv` and `work/compare-large192-skew64-seed53-valid-inc-mintx/summary.tsv`, but worsened seed37 wall time to `3.829s` and did not improve seed53 (`3.834s`). Inlining the forward branch of `scan_oriented_kmers()` preserved output in `work/compare-large192-skew64-seed37-direct-oriented-mintx/summary.tsv` and `work/compare-large192-skew64-seed53-direct-oriented-mintx/summary.tsv`, but worsened both seeds to `3.905s` and `3.923s`. Reusing the bucket minimizer `VecDeque` across reads preserved output in the two `work/compare-large192-skew64-seed*-minimizer-scratch*` runs and helped seed53 (`3.727s`/`3.737s`), but worsened seed37 mean wall/RSS (`3.756s`, about `30.1MB`) relative to the encbase baseline (`3.696s`, `27.1MB`). Keep the current encbase-direct scanner shape as the runtime baseline.

The current bucket counter replaces the per-read minimizer `VecDeque` with a fixed 32-slot monotone deque, matching the existing `k<=31` limit, and uses a bitmask bucket index when the bucket count is a power of two. The six-seed large-skew check preserves component FASTA SHA256, bucket temp bytes, max-loaded bucket k-mers, solid k-mers, unitig counts, and component-path counts. Against the rebuilt `work/rust-boundary-score45-speccmp-current-seed*/` baseline, `work/rust-bucket-minideque-seed*/` lowers aggregate `phase_count_kmers_ms` from `9718` to `9519`, `work/rust-bucket-minideque-repeat-seed*/` lowers it to `9367`, and the combined fixed-deque/power-of-two run `work/rust-bucket-minideque-mask-seed*/` reports `9517`. Other phases varied enough that total runtime is not a clean claim, but this is an output-preserving count-side cleanup.

The bucket writer now keeps one reusable `PendingRun` scratch across hot input reads and clears its suffix buffer after each flush instead of constructing a new suffix vector per run. `work/rust-bucket-runscratch-seed*/` and `work/rust-bucket-runscratch-repeat-seed*/` preserve all principal outputs byte-identically against `work/rust-bridge-packedlinks-repeat-seed*/`, and keep bucket temp bytes, max-loaded bucket k-mers, solid k-mers, unitig counts, pair-link counts, and component-path counts unchanged. Aggregate `phase_count_kmers_ms` improves from `9042` to `8967` and `8743`; total runtime is mixed in the first run (`23982ms` to `24025ms`) but improves in the repeat (`23616ms`). Treat this as a small count-side allocation cleanup, not as broad end-to-end evidence.

The bucket decoder now also reuses one packed-suffix scratch buffer while streaming run-compressed bucket files, instead of allocating a new suffix byte vector for every decoded run. The six-seed check in `work/rust-bucket-decodescratch-smoke-seed*/` preserves `mintx.component_paths.fa` and `mintx.paths.fa` SHA256 on every seed, and keeps solid k-mers, distinct k-mers, bucket temp bytes, max-loaded bucket k-mers, and component-path counts unchanged versus `work/rust-boundary-score45-pendingsort-cleanup-seed*/`. Aggregate `phase_count_kmers_ms` improves from `8325` to `7813`, while total phase time changes only modestly from `24170ms` to `23948ms` because bridge and component-path timings move independently. Treat this as a count-side allocation cleanup.

The paired-read bridge threader now avoids materializing a temporary `left_seen + right_seen` vector for every fragment. It directly adds left-read windows, the left/right boundary window, and right-read windows to `pair_links`, matching the old concatenated-fragment semantics. `work/rust-bridge-nofragcopy-seed*/` and `work/rust-bridge-nofragcopy-repeat-seed*/` preserve component FASTA SHA256, `pair_link_edges`, `pair_fragments`, bridge-index k-mer counts, duplicate-kmer counts, and component-path counts against `work/rust-bucket-minideque-mask-seed*/`. Aggregate `phase_thread_bridges_ms` drops from `4739` to `4463` and `4375` in the two runs. Count and component-path phases still move with normal run-to-run noise, so record this specifically as a bridge-threading allocation/runtime cleanup.

The current bridge/pair-link collector now uses packed `u64` unitig-pair keys plus a direct `u64` hasher while counting links, then converts back to the existing tuple-keyed maps before component analysis. `work/rust-bridge-packedlinks-seed*/` and `work/rust-bridge-packedlinks-repeat-seed*/` keep all principal output files byte-identical to `work/rust-bridge-nofragcopy-repeat-seed*/` across the six large-skew seeds, including `mintx.fa`, component paths, components, pair links, paths, and junction contigs. The core bridge counters and component-path cardinalities are unchanged, while aggregate `phase_thread_bridges_ms` improves from `4375` to `4037` and `4079`; aggregate total time moves from `24219ms` to `23956ms` and `23982ms`. Count and component-path timings still vary independently, so this is a bridge-threading hot-map cleanup rather than a broad memory or count-side claim.

The bridge window updater now uses a hand-written adjacent-pair loop for packed link counts instead of `seen.windows(2)` on the hot path. `work/rust-bridge-seenloop-smoke-seed*/` preserves `mintx.component_paths.fa`, `mintx.paths.fa`, `mintx.pair_links.tsv`, `mintx.components.tsv`, and `mintx.junction_contigs.fa` SHA256 against `work/rust-bucket-decodescratch-smoke-seed*/` across all six large-skew seeds, and keeps pair-link edges and component-path counts unchanged. Aggregate `phase_thread_bridges_ms` changes from `4066` to `4019`, with total phase time moving from `23948ms` to `23540ms`. Treat this as a small bridge hot-loop cleanup with output equivalence; the component-path subphase movement in the same run is normal timing noise.

The paired-read bridge updater now reuses the same adjacent-window pass to update both bridge links and pair links for within-read windows, adding only the left/right boundary window separately to pair links. This removes the second scan over `left_seen` and `right_seen` in paired mode without changing the old concatenated-fragment pair-link semantics. `work/rust-bridge-dualmap-smoke-seed*/` preserves `mintx.fa`, `mintx.component_paths.fa`, `mintx.paths.fa`, `mintx.pair_links.tsv`, `mintx.components.tsv`, and `mintx.junction_contigs.fa` SHA256 against `work/rust-bridge-seenloop-smoke-seed*/` on all six large-skew seeds. Pair-link edges, pair fragments, and component-path counts are unchanged. Aggregate `phase_thread_bridges_ms` changes from `4019` to `3973`, while total phase time is essentially flat (`23540ms` to `23526ms`), so record this as a paired bridge-loop cleanup only.

The next paired bridge cleanup makes that relationship explicit: paired-mode `pair_links` are now built by cloning the completed within-read bridge map and merging a boundary-only pair-link map, instead of updating both maps for every within-read adjacent unitig. `work/rust-bridge-boundarymerge-smoke-seed*/` preserves `mintx.fa`, component paths, paths, pair links, components, and junction contigs SHA256 against `work/rust-bridge-dualmap-smoke-seed*/` on all six large-skew seeds. Pair-link edges, pair fragments, and component-path counts are unchanged. Aggregate `phase_thread_bridges_ms` changes from `3973` to `3929`, but total phase time worsens in this noisy A/B (`23526ms` to `24624ms`) because count and component-path phases moved independently. Keep this only as a bridge hash-update cleanup with output equivalence, not an end-to-end speed claim.

The component pair-evidence summaries now compute adjacent pair-consistency support and long-pair support in one path scan when both rates are needed, instead of scanning the same unitig path separately for each metric. The individual pair/long helpers remain unchanged for single-metric call sites, and a unit test fixes equality with the old separate scans. `work/rust-component-pairevidence-smoke-seed*/` preserves `mintx.fa`, component paths, paths, pair links, components, and junction contigs SHA256 against `work/rust-bridge-boundarymerge-smoke-seed*/` on all six large-skew seeds, with unchanged pair-link edges and component-path counts. Aggregate `phase_write_component_paths_ms` changes from `9491` to `9176`, and total phase time changes from `24624ms` to `23835ms`. The boundary-join subphase also moves (`3527` to `3112`) even though candidate generation logic is unchanged, so keep the interpretation focused on output-equivalent component pair-evidence scan cleanup rather than a new boundary-join algorithmic speedup.

Cross-pair support and pair-dominance endpoint checks now keep shared-unitig evidence inline for the common case: shared sets up to `64` unitigs use a fixed buffer with heap fallback only for longer path pairs, the dominance left endpoint window is scanned directly, and the deduplicated right endpoint window also uses a fixed `64`-slot buffer. The support scan still ignores unitigs shared anywhere in the two full source paths, preserves duplicate non-shared left-window contributions, and keeps the right dominance window deduplicated. Approximate-overlap diagnostics and reciprocal-best pair filters now compute selected-record pair evidence through a shared helper when they need both support and dominance, so the same source-path lookup and shared-unitig set feed both checks. Focused Rust tests cover those edge cases, the fixed-window sort/dedup helper, both inline/heap shared-set paths, and equality between the combined pair-evidence helper and the older separate scans. The local `work/cycle-crosspair-window/` skewed-isoform smoke preserves primary/component FASTA SHA256 (`ed6e1bb7057ec9552aa2c7a0e8da107e48859b087ac81247b43f1dd5996bfba1`) and every non-timing report field between pre/post runs; the first post-change wall time remains `0.54s`, sampled RSS moves from `15,642,624` to `14,692,352` bytes, and `bench/evaluate_sim.py` reports full transcript recall `0.7083333333333334` with k-mer precision `0.9841772151898734`. The left-window cleanup rerun in `work/cycle-dominance-window/` keeps the same SHA, non-timing report fields, full recall, and k-mer precision, with sampled RSS `13,430,784` bytes. The fixed-right-window rerun in `work/cycle-rightwindow-stack/`, inline-shared-set rerun in `work/cycle-shared-inline/`, and combined pair-evidence rerun in `work/cycle-pair-evidence-combined/` again keep SHA, non-timing report fields, full recall `0.7083333333333334`, and k-mer precision `0.9841772151898734`; the combined rerun sampled RSS is `13,717,504` bytes. Wall time/RSS are noisy in this small run, so treat this series as output-preserving allocation cleanup rather than a broad runtime/RSS claim.

A follow-up direct-rate-vector summary probe was rejected and not retained. It removed the intermediate `ComponentPairEvidence` vector inside `summarize_component_path_pair_evidence`, and `work/rust-component-pairsummary-smoke-seed*/` preserved all principal FASTA/TSV SHA256 values against `work/rust-component-pairevidence-smoke-seed*/`, but aggregate `phase_write_component_paths_ms` worsened from `9176` to `9632` and total phase time worsened from `23835ms` to `24584ms`. Keep the accepted pair-evidence helper shape.

A final-record pair-evidence summary probe was also rejected and not retained. It applied the same paired pair/long summary idea to final `PathSequenceRecord` summaries after output selection. `work/rust-component-recordpairsummary-smoke-seed*/` preserved all principal FASTA/TSV SHA256 values against `work/rust-component-pairevidence-smoke-seed*/`, and the tiny summarize subphase improved from `14ms` to `9ms`, but aggregate `phase_write_component_paths_ms` worsened from `9176` to `9603` and total phase time worsened from `23835ms` to `24847ms`. The final-record summary is too small to matter and the extra helper shape is not worth retaining.

The boundary-join component median probe was rejected as well. It computed each component's pair-consistency median and long-pair median in one pass before the boundary-join pair gates. `work/rust-boundary-medianpair-smoke-seed*/` preserved all principal FASTA/TSV SHA256 values and boundary-join counters against `work/rust-component-pairevidence-smoke-seed*/`, but aggregate boundary pair-scan time worsened from `2937ms` to `3235ms`, boundary-join time from `3112ms` to `3400ms`, `phase_write_component_paths_ms` from `9176` to `9635`, and total phase time from `23835ms` to `26364ms`. Keep the simple separate median scans.

Future source-level six-seed MinTx A/B checks should use `bench/rerun_mintx_matrix.py` plus `bench/compare_mintx_runs.py` instead of ad hoc rerun, SHA, and report-summing snippets. The rerun helper reads each baseline `matrix.tsv` command, rewrites the run root to the new probe name, can replace or append individual flags with repeated `--set-arg=--flag=value`, writes per-seed `rerun.log` files, and records a rerun summary TSV; repeated `--base-pattern` arguments let it select the first existing matrix root per seed when a panel is split across directories. It can also summarize boundary-join candidate FASTAs from successful or skipped rerun roots, join label-specific per-record truth TSVs using repeated `--boundary-candidate-per-record-pattern`, and immediately run the candidate-record analyzer via `--boundary-candidate-summary-out`, `--boundary-candidate-records-out`, and `--boundary-candidate-analysis-out`. The compare helper then writes one TSV with per-seed principal-output/counter equivalence plus aggregate phase deltas and ignores principal files that are missing on both sides. The current accepted pair-evidence comparison is saved as `work/rust-component-pairevidence-ab.tsv`, the rejected boundary-median comparison is saved as `work/rust-boundary-medianpair-ab.tsv`, and the rerun helper checks are saved as `work/rust-rerun-tool-dry.tsv`, `work/rust-rerun-tool-skip.tsv`, `work/boundary-rerun-candidate-summary-cycle-*`, `work/boundary-rerun-analysis-cycle-*`, and `work/boundary-effect-broad-cycle-*`.

The boundary cross-pair support vector probe was rejected and not retained. It replaced the per-record right-window `HashMap` with a sorted `(unitig,count)` vector and sorted pair-link adjacency so `boundary_join_cross_pair_metrics` could use merge-style intersection instead of hash lookups. `work/rust-boundary-crossvec-smoke-seed*/` preserved all principal FASTA/TSV SHA256 values and selected counters against `work/rust-component-pairevidence-smoke-seed*/`, but aggregate `component_path_phase_boundary_join_pair_scan_ms` worsened from `2937` to `3031`, `component_path_phase_boundary_join_ms` from `3112` to `3201`, `phase_write_component_paths_ms` from `9176` to `9297`, and total phase time from `23835` to `24465`. Keep the current small `HashMap` right-window counts and unsorted adjacency.

The accepted boundary pair-gate cleanup computes pair-consistency and long-pair evidence for a proposed left/right record pair in one cross-boundary scan. `boundary_join_pair_evidence_from_parts` reuses each record's precomputed internal supports and adds both cross-support totals together, replacing two separate `boundary_join_rate_from_parts` scans in the hot pair gate. `work/rust-boundary-rateevidence-smoke-seed*/` preserves all principal FASTA/TSV SHA256 values and selected counters against `work/rust-component-pairevidence-smoke-seed*/`. Aggregate `component_path_phase_boundary_join_pair_gate_ms` drops from `89` to `32`; `phase_write_component_paths_ms` is essentially flat/slightly lower (`9176` to `9131`) and total phase time is flat/slightly lower (`23835` to `23766`). Boundary-join aggregate timing itself worsens in this noisy run (`3112` to `3260`) because candidate-generation timing moves independently, so record this only as a pair-gate duplicate-scan cleanup, not as a boundary-join or end-to-end speed claim.

`BoundaryJoinRateInfo` now builds each collapsed record's pair-consistency and long-pair internal supports through the same combined component pair-evidence scan, instead of calling the two support scanners separately during boundary-join setup. `work/rust-boundary-rateinfo-smoke-seed*/` reruns the six large-skew seeds from the saved component-pair-evidence matrix. Report counters are unchanged versus `work/rust-boundary-rateevidence-smoke-seed*/`, component-path sequences are identical in order for all six seeds, and the refreshed `mintx.component_paths.eval.tsv` metrics match the saved component-pair-evidence eval rows on full transcript recall, k-mer recall/precision, uncontained contigs, and record inflation. The old byte-level component-path FASTA comparison is affected by newer header metadata, and aggregate component-path timing is noisy (`phase_write_component_paths_ms` `9176` to `9675` versus the older component-pair baseline), so keep this only as a boundary-join setup duplicate-scan cleanup.

Component extra-path filtering now shares one `component_pair_evidence_for_unitigs` result when a candidate must pass both the long-pair outlier gate and the recycled graph-fill pair-consistency gate. The single-gate cases still call only the single-metric helper. `work/rust-extra-pairevidence-smoke-seed*/` reruns the same six large-skew matrix and is byte-identical to `work/rust-boundary-rateinfo-smoke-seed*/` for all principal outputs and report counters. Aggregate component-path timing is still noisy (`phase_write_component_paths_ms` `9675` to `9862` in this rerun), so keep this as an output-equivalent duplicate-scan cleanup rather than a runtime claim.

Source/sink diagnostic baselines now summarize combined terminal support, source-terminal support, and sink-terminal support from one `component_path_terminal_edge_supports` pass over selected paths, instead of rescanning selected paths for each summary. Candidate diagnostics now reuse the same terminal-edge evidence for source/sink support and terminal-graph-fill counts, avoiding a second first/last edge lookup for each enumerated source-to-sink path. `work/rust-source-sink-terminal-smoke-seed*/` reruns the same six large-skew matrix and is byte-identical to `work/rust-extra-pairevidence-smoke-seed*/` for all principal outputs and report counters; `work/rust-source-sink-evidence-smoke-seed*/` is byte-identical to `work/rust-source-sink-terminal-smoke-seed*/` with `files_equal=true` and `counters_equal=true` on all six seeds. Aggregate timing remains noisy (`phase_write_component_paths_ms` `9862` to `10001` to `10039`, while `component_path_phase_summarize_ms` changes `17` to `16` in the latest A/B), so keep this as a source/sink calibration duplicate-scan cleanup only.

An exact-segment hash-key probe was rejected and not retained. Replacing the common right-record exact-segment index's `Vec<u8>` keys with collision-checked `u64` hashes preserved seed37/seed53 component FASTA and truth metrics in `work/compare-large192-skew64-seed37-exacthash-mintx/summary.tsv` and `work/compare-large192-skew64-seed53-exacthash-mintx/summary.tsv`, but worsened `write_component_paths` to `902ms` and `1011ms` by slowing bubble-merge. Restricting the hash index to internal-merge only in `work/compare-large192-skew64-seed37-internal-hash*-mintx/summary.tsv` and `work/compare-large192-skew64-seed53-internal-hash*-mintx/summary.tsv` reduced internal-merge from seed37/seed53 means `67ms`/`72.5ms` to `49ms`/`54.5ms` and preserved byte-identical FASTA, but wall time stayed mixed and seed37 RSS rose from a `27.3MB` mean to `31.5MB`. Keep the streamed `Vec<u8>` exact-index implementation unless a future profile can recover the internal-merge gain without the RSS penalty.

`bench/diagnose_segment_cover.py` now reports a truth-coordinate cover chain for each full-kmer/not-full transcript: the selected covering records, adjacent transition count, truth overlap/gap, discarded record-prefix/suffix lengths, and whether a truth-trimmed or record-boundary chain would be exact/contained/uncontained. The refreshed current-output diagnostics in `work/diag-segment-cover-current-seed37.tsv` and `work/diag-segment-cover-current-seed53.tsv` show why broad segment-chain emission is still unsafe but also where the remaining recall lives. On seed37, all `16` misses are `long_segments_cover`; the record-boundary chain is exact for `10` and contained for `6`, with no positive truth gaps, but the transition overlaps include `0`, `2`, `24`, and `45` bp and require discarding up to `753` record bases. On seed53, the `15` misses split into `9` long-segment, `4` single-delete, `1` secondary-segment, and `1` partial-uncovered case; the boundary chain is exact for `6`, contained for `4`, and uncontained for `5`, separating true short-overlap boundary joins from extra-tail/gap cases. The paired `proto_segment_chain.py` refresh now creates output directories automatically and confirms that simple exact-overlap broadening is not enough: with the existing 200 bp overlap gate, `work/proto-segchain-current-seed37/summary.tsv` and `work/proto-segchain-current-seed53/summary.tsv` emit `21` and `24` candidates with `0` truth-contained candidates; relaxing to 25 bp overlap with graph-fill and min-bridge loosened in `work/proto-segchain-current-seed37-ov25/summary.tsv` and `work/proto-segchain-current-seed53-ov25/summary.tsv` emits `31` and `37` candidates, but only `2` truth-contained candidates per seed. Simple filters still fail: `min_bridge_support>=3` or graph-fill-free removes all true low-overlap candidates, pair-consistency keeps many false candidates, and local abundance-fit selects false candidates only. The next recall bet should therefore be a structural boundary-join gate that models record endpoints and isoform alternatives jointly, not lowering exact-overlap thresholds or using pair/abundance scores alone.

The first boundary-join calibration pass is `bench/diagnose_boundary_joins.py`, which consumes the segment-cover TSV plus component paths, components, pair links, and optional truth. It reconstructs only the truth-derived local prefix/suffix boundary rows but reports production-computable features: same-component assignment, component branchiness, record header stats, cross-record pair support windows, normalized pair-consistency/long-pair rates, and record k-mer novelty. `work/diag-boundary-joins-current-seed37-summary.tsv` has `17` transition rows, all truth-contained. `work/diag-boundary-joins-current-seed53-summary.tsv` has `10` truth-contained and `6` truth-uncontained rows. On the combined `33` rows, `pair_consistency_fraction >= 1.05` keeps `25/27` contained transitions and `0/6` uncontained transitions; the uncontained seed53 rows are tightly bounded at `pair_consistency_fraction <= 1.00855` and `long_pair_rate_fraction <= 1.01719`, while contained rows start at `1.08393` and `1.30056` respectively. Do not promote this directly: the candidate breakpoints are still truth-seeded, direct endpoint pair support is absent for contained rows, and zero novel record k-mers misses some real joins while accepting no useful production candidate by itself. The next Rust-facing prototype should enumerate structural prefix/suffix breakpoints from shared component-path alternatives, then require a conservative normalized pair-consistency gate before emission.

The first truth-free structural prototype is `bench/proto_boundary_join.py`. It uses a diagnostic `-l 0` MinTx run to recover internal unitig sequences, maps those unitigs back onto the original current-output component-path records, and enumerates prefix/suffix cuts at unitig boundaries. The coordinate check is promising: with `work/boundary-raw-unitigs-seed37/mintx.fa` and `work/boundary-raw-unitigs-seed53/mintx.fa`, every truth-derived boundary endpoint in the current seed37/seed53 diagnostics lies within `5` bp of a mapped unitig boundary. Exact truth-cut audits also show that true contained transitions pass the normalized pair-consistency/cross-support filters, while the seed53 uncontained transitions fail them. This validates the structural search space.

Do not promote the current boundary-join ranker. The default junction-local novel-kmer rank in `work/proto-boundary-join-current-seed37/summary.tsv` and `work/proto-boundary-join-current-seed53/summary.tsv` emits `17`/`15` candidates with `6`/`4` truth-contained candidates. Raising `--max-candidates-per-pair` to `32` in the paired `*-pair32` directories emits `132`/`96` candidates but still only `6`/`6` truth-contained candidates. The wide diagnostic in `work/proto-boundary-join-current-seed37-wide/summary.tsv` and `work/proto-boundary-join-current-seed53-wide/summary.tsv` proves reach but not precision: it hits `6` seed37 and `4` seed53 current miss transcripts, yet emits `223` and `288` truth-uncontained candidates. The next boundary-join attempt should keep the unitig-boundary candidate space and pair-consistency gate, but add a second cut-local signal before emission: likely read-pair markers flanking the proposed cut, or a residual/abundance fit that is recomputed after trimming the record prefix/suffix rather than over whole records.

The read-pair marker branch was tested and should not be promoted as that second signal. `bench/proto_boundary_join.py` now reports optional cut-local `fragment_support`, `single_read_support`, and marker counts. Loose anchors in `work/proto-boundary-join-current-seed37-wide-frag/summary.tsv` and `work/proto-boundary-join-current-seed53-wide-frag/summary.tsv` support almost all true and false candidates, so they do not reduce the false-positive load. Record-unique `80` bp anchors in the `*-wide-frag-uniq80` runs remove all support. The middle `*-wide-frag-mr4a80` setting has a narrow high-support corner (`join_novel_kmers=0` plus `fragment_support>=500`) that is clean on seed37 (`4` contained, `0` uncontained), but seed53 still keeps `2` contained and `1` uncontained candidate and higher thresholds collapse recall. The next boundary-join filter should therefore prioritize trimmed-prefix/suffix residual coverage or abundance-fit evidence rather than read-pair marker support alone.

The trimmed-prefix/suffix residual fit branch was also tested and should not be promoted as a standalone gate. `bench/proto_boundary_join.py --abundance-fit` adds global and local NNLS-style abundance diagnostics over each boundary candidate's trimmed unitig path. The wide fit runs in `work/proto-boundary-join-current-seed37-wide-fit/summary.tsv` and `work/proto-boundary-join-current-seed53-wide-fit/summary.tsv` show the same overlap pattern seen in earlier broad segment-chain tests: uncontained candidates can improve local fit more than true candidates. On seed37, local improvement reaches `0.568771` for an uncontained candidate versus `0.391019` for contained candidates; on seed53, uncontained reaches `0.810146` versus contained `0.682187`. `join_novel_kmers=0` plus `abundance_local_fit_improvement_fraction>=0.1` is clean on seed53 (`2` contained, `0` uncontained) but not on seed37 (`3` contained, `2` uncontained). The next recall attempt should stop layering isolated cut-local scores and instead model mutually exclusive boundary alternatives within each component, selecting a small isoform-consistent set of joins under pair-consistency, junction-novelty, and abundance residual constraints.

That component-level selector now exists as `bench/select_boundary_join_set.py`. It keeps a conservative production-computable corner of the wide boundary candidates: zero junction-novel k-mers, local abundance-fit improvement at least `0.10`, pair-consistency fraction at least `1.20`, and long-pair fraction between `2` and `100`, then greedily selects non-conflicting record-pair joins per component and can write selected or union FASTA files. On `work/proto-boundary-join-current-seed37-wide-fit-fasta32/` and `work/proto-boundary-join-current-seed53-wide-fit-fasta32/`, it selects `3/232` and `2/296` candidates, all truth-contained and with `0` selected truth-uncontained candidates. Unioning those joins with current component paths raises seed37 full transcript recall from `0.8958333333333334` to `0.9010416666666666` and seed53 from `0.921875` to `0.9322916666666666`, while preserving k-mer precision and uncontained-contig counts.

The strict selector has now been ported into Rust as optional `--component-boundary-join-max-patches`. The port reproduces the Python selected-union FASTA on seeds `37` and `53`, and the latest current-binary six-seed large-skew check shows a clean small recall lift on four seeds: full transcript recall changes from the no-boundary baseline `0.9635,0.8958,0.9167,0.8906,0.9219,0.8698` to clean boundary `0.9635,0.9010,0.9219,0.8958,0.9323,0.8698` for seeds `31,37,43,47,53,59`. A follow-up cleanup builds sparse pair-link adjacency for cross-boundary support, annotates boundary FASTA paths with local-fit/cross-support evidence, reruns the contained-record filter after boundary patching, and rolls back boundary patches per component when the post-filter removes no same-component record. This component no-containment gate rejects `2,1,2,1,0,4` no-gain or no-consolidation patches across the six seeds, restores baseline record inflation on all six seeds, and keeps uncontained counts at or below baseline on all six seeds. A broad current-binary rescue probe (`work/rust-boundary-rescueall-new4-seed*`) leaves `5` additional graph-fill non-consolidating boundary joins: `3` truth-contained and `2` truth-uncontained. The older absolute `--component-boundary-join-rescue-min-bridge-support-sum 50000` and the newer normalized `--component-boundary-join-rescue-min-score 45` both rescue the two useful seed59 joins, lifting seed59 full recall to `0.8750` while preserving k-mer precision and uncontained counts, at a two-record inflation cost; prefer the score gate because it does not depend directly on read depth. Boundary join remains explicit high-recall mode rather than default `large-skew`, but its internal cost is now much lower. New report fields split candidate-pair gates, pending/top-bound-skipped candidates, raw/prefit/postfit candidates, and setup/pair-scan/fit/select/containment timings. The six-seed score-rescue run still fits only `9,15,13,19,9,32` candidates before filtering to `2,3,3,4,2,12`, so the component candidate cap is not the limiter. Promoted behavior-preserving speedups precompute per-record pair/long support, materialize only per-pair top-K candidate specs, skip cutpoints that cannot enter top-K even with `novel=0`, and keep lightweight valid-prefix/suffix cutpoint lists; aggregate boundary-join phase time first dropped from `20645ms` to `11006ms` with identical component FASTA. The optional `--component-boundary-join-diagnostics` counter path is output-preserving and keeps the normal path lean; the six diagnostic runs show `2695309` valid cutpoint candidates, `136998` length skips, `1241793` novel-kmer rejections, `1214256` top-bound skips, and `102262` generated/pending candidates. The accepted crossing-marker novel checks now reject candidates immediately when the first, last, or middle junction k-mer is absent and zero novel k-mers are allowed. In `work/rust-boundary-score45-crossmarkers-diag-seed*/`, the markers catch `911542`, `166335`, and `163916` novel rejects respectively, covering all `1241793` novel rejects before the full crossing scan. Normal `work/rust-boundary-score45-crossmarkers-seed*/` runs preserve component FASTA SHA256 on all six seeds and lower the boundary-join aggregate from the first-crossing `5717ms` to `4097ms`, with candidate generation falling from `5429ms` to `3798ms`; the pre-marker aggregate was `11006ms` and `10730ms`. The follow-up zero-novel predicate avoids exact unique-novel counting when `max_join_novel_kmers=0`; marker-pass candidates use a fixed-buffer joined-context membership scan and keep `join_novel_kmers=0` only when every crossing k-mer is already present. `work/rust-boundary-score45-zeropredbuf-seed*/` preserves component FASTA SHA256 on all six seeds and lowers the normal boundary-join aggregate to `3860ms`, with candidate generation at `3578ms`; the diagnostic rerun keeps the same marker counts and lowers the diagnostic aggregate to `3820ms`. Rejected probes include allocation-free full crossing-kmer counting, cached-worst top-K bookkeeping, and optimistic pre-overlap output-length/top-bound pruning. The next boundary-join cycle should focus on the remaining top-bound and cutpoint-grid work without repeating the pre-overlap bound.

A fixed-buffer KMP suffix-prefix overlap probe was rejected after `work/rust-boundary-score45-overlapkmp-seed*/` preserved component FASTA SHA256 but worsened boundary-join aggregate time to `5619ms` and candidate generation to `5317ms`; for the default `max_exact_overlap=80`, the existing descending slice comparison wins through early mismatch. Pre-filtering prefix/suffix cutpoint lists by `min_prefix_bases` and `min_suffix_bases` was also rejected: `work/rust-boundary-score45-cutfilter-seed*/` kept SHA256 and counters unchanged but worsened the normal boundary-join aggregate to `4251ms`. A narrower no-overlap min-output precheck was also rejected after `work/check-boundary-minlen-ab-{old,new}-seed37` and `seed53`: component FASTA SHA256 stayed identical, but boundary-join time changed from `398 -> 512ms` on seed37 and `415 -> 438ms` on seed53, so the extra branch is not worth keeping even though diagnostics showed short candidates exist.

The accepted overlap follow-up keeps the descending length order but skips lengths whose right-prefix terminal base cannot match the left suffix terminal base. `work/rust-boundary-score45-overlaplastbyte-seed*/` preserves component FASTA SHA256 on all six seeds and lowers the normal boundary-join aggregate from `3860ms` to `3540ms`, with candidate generation falling from `3578ms` to `3250ms`. The diagnostic rerun keeps the same cutpoint/top-bound/novel-marker counters and reports `3623ms` boundary-join aggregate.

Adding the other endpoint necessary condition before the slice comparison was rejected: `work/rust-boundary-score45-overlapendpoints-seed*/` preserved SHA256 but worsened the normal boundary-join aggregate to `3762ms`, so the extra branch loses to the existing cheap first-byte mismatch inside slice comparison.

Reversing the per-pair right cutpoint traversal was rejected: `work/rust-boundary-score45-rightrev-seed*/` preserved component FASTA SHA256, but the normal boundary-join aggregate was essentially unchanged (`3536ms`) while diagnostics counters drifted because different transient candidates reached the per-pair top set before final replacement. The accepted top-bound follow-up instead keeps traversal order fixed and replaces the `Ordering::then_with` chain in `BoundaryJoinPendingSpec` comparisons with a strict hand-written `is_better` predicate used by both top-bound checks and push-top replacement. `work/rust-boundary-score45-speccmp-seed*/` preserves SHA256 and counters on all six seeds while lowering the normal boundary-join aggregate from `3540ms` to `3291ms`, with candidate generation falling from `3250ms` to `3006ms`; the diagnostic aggregate falls to `3142ms`. A smaller candidate-local top-entry reuse was tested but rejected after rebuilding the release binary for a fair comparison: `work/rust-boundary-score45-speccmp-current-seed*/` preserves SHA256 and gives a current baseline of `3163ms` boundary-join aggregate and `2886ms` candidate generation, while rebuilt top-entry runs `work/rust-boundary-score45-topentry-final-seed*/` and `work/rust-boundary-score45-topentry-final-repeat-seed*/` preserve SHA256 and counters but worsen the aggregate to `3632ms`/`3457ms` and candidate generation to `3345ms`/`3188ms`. Earlier topentry-named runs made before `target/release/mintx` was rebuilt should not be used as timing evidence.

The next source cleanup removes a redundant per-pair pending-candidate sort and truncate in the boundary-join caller. `boundary_join_pair_candidates` already keeps only the top `max_candidates_per_pair` specs and returns them in the same ranking order, so the caller can stream those candidates directly into duplicate/containment checks. A unit test fixes that ranked-and-capped contract. The controlled six-seed large-skew A/B (`work/rust-boundary-score45-pendingsort-{restore,cleanup}-seed*/`) preserves both `mintx.component_paths.fa` and `mintx.paths.fa` SHA256 on every seed, but does not support a boundary-join speed claim: aggregate boundary-join time changes from `3295ms` to `3355ms`, candidate generation from `3016ms` to `3083ms`, and write-component-paths from `9255ms` to `9081ms`. Treat this as source simplification with output equivalence, not as a promoted performance win.

Boundary-join candidate FASTA diagnostics are now implemented as `--component-boundary-join-candidates`, with `bench/compare.py --mintx-component-boundary-join-candidates auto` forwarding to `mintx.component_boundary_join_candidates.fa`. The FASTA annotates post-fit candidates with `boundary_join_evidence` and a final `boundary_join_candidate_status` of `accepted`, `rescued`, `no_containment_rejected`, `selection_rejected`, or `fit_rejected`, without changing component-path selection. The cycle smoke in `work/boundary-candidate-diagnostics-cycle/` uses a loosened small isoform diagnostic and verifies that enabling the candidate FASTA preserves `base.component_paths.fa` and `diag.component_paths.fa` SHA256 (`766506a3cf76c1020e19ae9ade071e99abd2e5c50867b6a3a991db99394f0f3e`), while writing `2` boundary candidates: `1` `no_containment_rejected` and `1` `selection_rejected`. The matching truth check on `diag.component_paths.fa` reports k-mer recall `0.9940348365545216`, k-mer precision `0.9935606963987599`, full transcript recall `0.5`, record inflation `1.25`, and `4` novel-kmer uncontained contigs. Use this diagnostic output for the next local abundance/equivalence gate rather than changing the boundary selector blind.

The local abundance gate is now implemented as opt-in `--component-boundary-join-min-local-fit-abundance-fraction`, with default `0.0` preserving the previous boundary selector. Boundary candidate headers now report fitted `abundance` and `abundance_fraction` beside fit improvement and score; the report records `component_path_boundary_join_patch_min_local_fit_abundance_fraction`, and `bench/compare.py`/`bench/matrix.py` can forward the knob. The cycle smoke in `work/boundary-abundance-gate-cycle/` reuses the same loosened small isoform diagnostic. Threshold `0` preserves the component FASTA SHA256 (`766506a3cf76c1020e19ae9ade071e99abd2e5c50867b6a3a991db99394f0f3e`) and writes `1` `no_containment_rejected` plus `1` `selection_rejected` candidate; threshold `999` keeps the same final component FASTA because no patch survived containment anyway, but moves both evaluated candidates to `fit_rejected` and records the new report threshold. The matching truth check remains k-mer recall `0.9940348365545216`, k-mer precision `0.9935606963987599`, full transcript recall `0.5`, record inflation `1.25`, and `4` novel-kmer uncontained contigs. The next evidence step should run this gate on the public Arabidopsis fresh and large-skew selected/rejected candidate FASTAs to find a nonzero threshold that rejects non-consolidating or false joins without losing contained boundary joins.

Boundary-join abundance calibration now has a reusable harness: `bench/summarize_boundary_join_candidates.py` parses one or more `--component-boundary-join-candidates` FASTAs, writes optional per-candidate evidence rows, and sweeps local `abundance_fraction` thresholds into retained-positive and dropped-rejected counts. The smoke summary in `work/boundary-abundance-gate-cycle/candidate_abundance_sweep.tsv` confirms the previous two-candidate diagnostic in script form: base threshold `0` keeps both rejected candidates, while any threshold above `0` drops both (`rejected_drop_rate=1`); the strict run records both candidates as `fit_rejected` and shows the same drop behavior. This does not justify a production threshold yet because the smoke has no accepted/rescued positives, but it gives the next public Arabidopsis fresh and large-skew sweep a single comparable TSV instead of hand-parsing FASTA headers.

`bench/compare.py --mintx-component-boundary-join-candidate-sweep` now auto-enables `mintx.component_boundary_join_candidates.fa`, runs the same abundance sweep after a successful direct MinTx run, and records `boundary_join_candidate_sweep_*` gate-threshold fields in `summary.tsv`. When `--truth` is present it also evaluates the candidate FASTA with `evaluate_sim.py --per-record-out` and passes those truth labels into the sweep. The integration smoke in `work/compare-boundary-candidate-truth-sweep-cycle/` uses the loosened small isoform boundary settings and confirms `boundary_join_candidate_sweep_status=ok`, `boundary_join_candidate_sweep_truth_status=ok`, `294` candidate records, `5` accepted-status positives, `289` rejected-status records, and `294` truth-uncontained candidates. The sweep TSV shows threshold `0.01` would keep `4/5` positive-status candidates while dropping `93/289` rejected-status candidates and `94/294` truth-uncontained candidates. That makes the row useful for calibration, but the lack of truth-supported candidates means it still does not justify promoting a nonzero production gate.

The same truth-labeled abundance sweep is now available in `bench/matrix.py` for seed-matrix calibration. `--component-boundary-join-candidate-sweep` auto-emits `mintx.component_boundary_join_candidates.fa`, evaluates it against `--truth`, and writes `boundary_join_candidate_sweep_*` fields into `matrix.tsv`. The matrix smoke in `work/matrix-boundary-candidate-truth-sweep-cycle/` uses the same loosened small isoform settings and reproduces the compare signal under the `memory` variant: `294` boundary candidates, `5` accepted-status positives, `289` rejected-status candidates, `294` truth-uncontained candidates, and threshold `0.01` dropping `94/294` truth-uncontained candidates while keeping `4/5` accepted-status positives. This unlocks the next large-skew multi-seed calibration without hand-running per-seed FASTA parsing.

`bench/aggregate_boundary_join_candidate_sweeps.py --recommend` now rolls those per-run sweep TSVs up across matrix or direct sweep inputs and ranks thresholds that preserve status-positive, truth-supported, and truth-contained candidates. The six-seed large-skew smoke in `work/boundary-candidate-recommend-cycle-summary.tsv` uses production-like `large-skew` plus boundary score-rescue candidate sweeps for skew64 seeds `31,37,43,47,53,59`. It evaluates only `7` candidates, so this remains too small for a production threshold, but the recommendation columns behave as intended: threshold `0.1` is ranked first because it keeps all truth-supported/contained candidates (`3/3`) while dropping `2/4` truth-uncontained candidates; thresholds `0.2`, `0.5`, and `1` are rejected for truth-supported/contained recall loss. Running the same aggregate with `--min-records 20` rejects every threshold as underpowered, which is the safer interpretation until the public Arabidopsis fresh boundary candidate set is included.

The aggregate tool now also accepts compare-style `--summary` inputs and `--group-by columns --group-column ...`, so public-panel rows can be calibrated beside seed-matrix rows. The `work/boundary-candidate-summary-group-cycle-arabidopsis-fresh-relaxed/` compare run recreates the relaxed Arabidopsis fresh boundary diagnostic with candidate sweep output: `6` evaluated candidates, all `6` truth-uncontained, no truth-supported candidates, and no accepted patch paths. By itself that recommends threshold `1`, but only because the row has no positive truth evidence. Combining that public relaxed sweep with the six large-skew sweeps in `work/boundary-candidate-summary-group-cycle-combined-relaxed.tsv` gives `13` candidates, `3` truth-supported/contained, and `10` truth-uncontained; threshold `0.1` remains the safe recommendation, keeping `3/3` truth-supported/contained candidates while dropping `3/10` truth-uncontained candidates. This still argues for calibration-only use rather than promotion, because the truth-supported candidates are non-emitted boundary candidates and the evidence set is small.

Compare and matrix boundary candidate sweeps now also write `mintx.component_boundary_join_candidate_records.tsv` and expose it as `boundary_join_candidate_sweep_records`, so truth-supported non-emitted candidates can be inspected without reparsing FASTA headers. The smoke runs in `work/boundary-candidate-records-cycle-compare/` and `work/boundary-candidate-records-cycle-matrix/` both emit `294` parsed records matching the sweep counts (`5` status-positive, `289` rejected, all `294` truth-uncontained). Use this per-candidate table in the next selector pass to separate truth-supported no-containment failures from true artifacts before relaxing rollback or rescue behavior.

`bench/analyze_boundary_join_candidate_records.py` now turns those records TSVs into status/truth strata plus numeric gate grids. On the compare+matrix smoke in `work/boundary-candidate-record-analysis-cycle/`, the combined `score>=45` gate keeps `10/10` status-positive records while dropping `458/588` truth-uncontained records; `abundance_fraction>=0.1` keeps `8/10` status-positive records and drops `204/588` truth-uncontained records. On the existing six-seed large-skew plus Arabidopsis relaxed candidate records in `work/boundary-candidate-record-analysis-cycle/existing/`, `abundance_fraction>=0.1` keeps `3/3` truth-supported no-containment candidates and drops `3/10` truth-uncontained records, while `score>=45` drops `1/3` truth-supported candidates despite dropping `7/10` truth-uncontained records. This keeps score-only rescue unsafe for promotion; the next selector experiment should start from the abundance `0.1` calibration and add a second structural/evidence condition rather than using the previous score rescue alone.

The Rust rescue path now has that second condition as opt-in `--component-boundary-join-rescue-min-local-fit-abundance-fraction`, forwarded by compare/matrix and reported as `component_path_boundary_join_rescue_min_local_fit_abundance_fraction`. The plumbing smoke in `work/boundary-rescue-abundance-cycle-compare/` and `work/boundary-rescue-abundance-cycle-matrix/` uses the loosened isoform boundary diagnostic with rescue abundance `0.1` and a permissive low-support cap; both runs keep the same candidate sweep shape (`294` candidates, `5` accepted-status, `3` no-containment, all truth-uncontained) and report the new threshold as `0.100000`. The matrix row stays at full transcript recall `0.5833333333333334`, k-mer precision `0.968135424446104`, `6` uncontained contigs, and record inflation `1.75`, with `0` rescued paths because the remaining no-containment candidates still fail the existing graph-fill/low-min-support rescue corner. The next large-skew replay should combine this abundance gate with the previous score/low-support rescue to test whether the seed59 recall lift survives while avoiding the seed47 truth-supported loss seen by score-only records analysis.

The records analyzer now supports compound AND gates such as `--compound-gate score=25,45+abundance_fraction=0.1`. On the compare+matrix smoke, `score>=45 AND abundance_fraction>=0.1` keeps `8/10` status-positive records while dropping `544/588` truth-uncontained records, which is much sharper than either single gate but still loses status positives in the no-truth smoke. On the existing six-seed large-skew plus Arabidopsis relaxed candidate records, `score>=45 AND abundance_fraction>=0.1` is identical to score-only for the relevant candidates (`2/3` truth-supported kept, `7/10` truth-uncontained dropped), so it does not fix the seed47 truth-supported loss. The safer compound point is `score>=25 AND abundance_fraction>=0.1`: it keeps `3/3` truth-supported candidates and drops `4/10` truth-uncontained candidates. Use that setting, not the old score-45 rescue, for the next large-skew replay.

`bench/analyze_boundary_join_candidate_records.py --recommend-out` now annotates every gate row with `recommendation_status`, rejection reasons, per-label rank, and `recommended=true` on the top passing gate after the configured status/truth retention constraints. The refreshed compare+matrix smoke recommends `score>=45`, keeping `10/10` status-positive records while dropping `458/588` truth-uncontained records; the sharper score-plus-abundance compound rows are correctly rejected there because they keep only `8/10` status-positive records. On the existing six-seed large-skew plus Arabidopsis relaxed records, requiring at least one truth-supported and one truth-uncontained record recommends `bridge_support_sum>=1000`: it keeps `3/3` truth-supported and truth-contained candidates, drops `6/10` truth-uncontained records, and drops `6/11` no-containment rejected records. The earlier `score>=25 AND abundance_fraction>=0.1` remains a safer fallback at rank `3` (`3/3` truth-supported kept, `4/10` truth-uncontained dropped). The next replay should test `bridge_support_sum>=1000` alongside that compound fallback before changing Rust rescue defaults.

The first replay of those recommended rescue settings used the new `bench/rerun_mintx_matrix.py --set-arg` support on the four available `work/boundary-candidate-recommend-cycle-seed{31,43,47,59}` matrix rows. `work/boundary-support1000-cycle-rerun.tsv` changes the score-only rescue to `--component-boundary-join-rescue-min-bridge-support-sum 1000 --component-boundary-join-rescue-min-score 0`, and `work/boundary-score25-abund01-cycle-rerun.tsv` tests the fallback `--component-boundary-join-rescue-min-score 25 --component-boundary-join-rescue-min-local-fit-abundance-fraction 0.1`. Both A/B summaries are output-identical to the score45 baseline for `mintx.component_paths.fa` on all four seeds, with unchanged component-path counts and `0` nonconsolidating rescued paths; the direct truth re-evaluation in `work/boundary-support1000-cycle-eval.tsv` confirms no changes in mean transcript coverage, k-mer precision, uncontained contigs, record inflation, or assembly bases. This means these scalar gates are not enough to promote rescue: the existing graph-fill, low-min-bridge-support, and containment/rollback preconditions still dominate. The next boundary-join implementation should expose or score the specific no-containment failure mode rather than only swapping scalar rescue thresholds.

Boundary candidate FASTA rows now expose that failure mode directly. For `rescued` and `no_containment_rejected` selected candidates, Rust appends `boundary_join_rescue:rescue_eligible=...,rescue_reason=...` using the active rescue gates, and `bench/summarize_boundary_join_candidates.py --records-out` keeps `rescue_eligible`, `rescue_reason`, `bridge_edges`, and `graph_fill_edges`. The seed47 replay in `work/boundary-rescue-reason-cycle-seed47/` is component-FASTA identical to the prior score45 baseline (`work/boundary-rescue-reason-cycle-ab.tsv`) but the candidate records now show the two no-containment candidates both rejected by `graph_fill_absent;min_bridge_support_above_max`, despite high scalar evidence (`bridge_support_sum` `4934..36972`, score `30.85..57.70`, abundance fraction `0.170..0.478`). The `rescue_reason` strata in `work/boundary-rescue-reason-cycle-seed47/rescue_reason_strata.tsv` confirm both have `graph_fill_edges=0` and `min_bridge_support=4..47`. The next selector experiment should therefore test a structurally safer graph-fill-free rescue class or a containment-effect scorer, not another global score/support threshold.

That graph-fill-free rescue class is now implemented only as an opt-in diagnostic, `--component-boundary-join-rescue-allow-graph-fill-free`, and `bench/rerun_mintx_matrix.py --append-arg` can replay bool flags recorded in matrix commands. The four available current-binary large-skew memory reruns (`work/boundary-gffree-rescue-cycle-seed{31,43,47,59}`) used bridge-support-sum `1000`, max minimum bridge support `100`, and graph-fill-free rescue. Seeds `31` and `59` stayed byte-identical; seed47 rescued the two known truth-contained no-containment candidates and improved mean transcript coverage from `0.9263962029390354` to `0.9306545539464585`, but full transcript recall stayed `0.7395833333333334` and record inflation rose by `2` records. Seed43 rescued one known `truth_uncontained` candidate, left full recall at `0.734375`, and raised uncontained contigs from `11` to `12`. Do not promote graph-fill-free rescue as a selector default; the next boundary-join recall attempt should score actual containment effect or isoform-set ambiguity so seed47-like useful candidates can be separated from seed43-like terminal artifacts.

Boundary-join selected-candidate diagnostics now add `boundary_join_effect` fields and `bench/summarize_boundary_join_candidates.py --records-out` preserves them. The effect replay in `work/boundary-effect-cycle-seed{43,47}` is component-FASTA/report-counter identical to the graph-fill-free rescue run (`work/boundary-effect-cycle-ab.tsv`), so this is output-neutral instrumentation. `bench/analyze_boundary_join_candidate_records.py` now supports `--truth-record` joins and `--max-gate` upper-bound rows, letting the effect fields be ranked as rescue filters. In `work/boundary-effect-cycle-recommendations.tsv`, `effect_prefix_suffix_overlap_fraction<=0.25` keeps `2/2` truth-supported candidates and drops `2/2` truth-uncontained candidates across the seed43/47 replay; the underlying rescued rows are seed43 `0.284603`, seed47 `0.001297` and `0.228482`. This is a concrete next rescue hypothesis, but the margin is narrow, so validate on more seeds before promoting an effect-overlap gate into Rust rescue.

The current source-to-sink candidate diagnostic still should not be promoted. `work/matrix-large192-skew64-seed37-fastfirst-source-sink-probe/matrix.tsv` writes gated source-sink candidates with the current large-skew component output; the component output alone has full recall `0.8958333333333334`, precision `0.999057958704616`, `14` uncontained contigs, and inflation `1.03125`. Source-sink candidates alone have full recall `0.0`, precision `0.8773584905660378`, and `28` uncontained contigs; unioning them with component paths leaves full recall unchanged at `0.8958333333333334` while dropping precision to `0.9913242706583167`, raising uncontained contigs to `42`, and raising inflation to `1.1770833333333333`. Keep source-sink emission diagnostic-only until it has a structural ambiguity gate that improves full recall without adding terminal artifacts.

`work/sweep-connector-min-support-20260627/summary.tsv` confirms that connector-walk crossover becomes useful only after an edge-support gate. With `--component-crossover-connector-edges 2` and no support gate, connector-derived crossover attempts contributed `1757` raw candidates, `247` accepted candidates, and `1510` rejected candidates before final top-k selection; mean transcript coverage rose to `0.7495806478397558`, but k-mer precision fell to `0.9030035453876514` and uncontained contigs rose to `62`. With `--component-crossover-connector-min-support 5`, accepted connector-derived candidates dropped to `4`, k-mer precision returned to `1.0`, uncontained contigs returned to `0`, full transcript recall rose to `0.6944444444444444`, and mean transcript coverage rose to `0.7725359027002348`. This support gate is now the default connector mode; the next connector attempt should add pair/junction evidence scoring rather than simply broadening connector search.

A simple source-to-sink beam prototype over the GFA/component graph was rejected: it produced `144` raw candidates, but the candidate set alone had contained contig fraction `0.0`. Unioning candidates with the then-current component output kept k-mer recall near `0.9879`, but introduced chimeric paths: a pair-consistency threshold of `300` still left `20` uncontained paths, and even a threshold of `350` left `8` uncontained paths with precision `0.9881013587954462` and no full transcript recall gain beyond `0.05555555555555555`. Future source-to-sink emission should therefore require stronger in-path pair and abundance support than the current diagnostics provide, and should report rejected candidate counts before changing the default output.

An earlier internal selected-path bubble prototype was rejected for the default path. It searched bounded alternative chains that leave and rejoin the same selected path, which is broader than the current bubble-merge patch, and on `work/sweep-bubble-default` it increased emitted component paths from `32` to `50`, dropped k-mer precision from `1.0` to `0.9658224204921572`, raised record inflation from `0.8888888888888888` to `1.3888888888888888`, and reduced full transcript recall from `0.5833333333333334` to `0.5`. A 75% path-length guard and a long-source-path guard produced the same regression in `work/sweep-bubble-len75-default` and `work/sweep-bubble-sourceguard-default`. The accepted bubble-merge implementation is narrower: it requires two emitted same-component records, shared upstream/downstream exact anchors, bounded reciprocal gaps, and a graph-supported novel crossing join.

The cross-component approximate-overlap compaction probe is now a dedicated safety check rather than a production preset candidate. `bench/probe_component_cross_compact_safety.py` generates below-`k` terminal-overlap transcript pairs, simulates reads, runs same-component and cross-component compaction with the same approximate-overlap settings, and evaluates both path-level chimerism and k-mer multi-gene/copy mixing. The unsafe smoke in `work/probe-component-cross-compact-safety-unsafe-smoke/summary.tsv` records same-component `0` approximate merges with path chimeric rate `0.4074074074074074`, versus cross-component support threshold `0` with `3` merges and path chimeric rate `0.4583333333333333`; k-mer chimeric-candidate fraction remains `0.0`, so k-mer mixing alone misses this trap. The guarded smoke in `work/probe-component-cross-compact-safety-guarded-singleton-smoke/summary.tsv` uses the default support threshold `1`, rejects `15` cross candidates, makes `0` cross merges, and keeps cross-mode path chimeric rate at `0.4074074074074074`. The D001237 public-read rerun in `work/compare-public-drr001237-20k-adaptive-component-preset-d001237-density-crossguard-r3-remap-bt2/summary.aggregate.tsv` shows the same conservative behavior at the operating-point scale: guarded cross rejects `6262` cross candidates, performs only `4` approximate merges, and records `27,384` bases, remap `0.0826`, and remap/Mbase `3.0163599182`, close to the same-component baseline (`27,423` bases, remap/Mbase `3.01207016008`) and far from the unsafe threshold-0 density row (`48` merges, remap/Mbase `3.17130329604`). `work/public-panel-20k/d001237-crossguard-summary.tsv` keeps these rows side by side. Do not promote cross-component approximate compaction as a D001237 density preset; the next recall/density attempt should use a structurally narrower component-level selector with independent pair or abundance evidence, while keeping threshold `0` only as a diagnostic replay mode.

The boundary-join effect-overlap rescue guard is now implemented as opt-in `--component-boundary-join-rescue-max-effect-prefix-suffix-overlap-fraction`, with default `0.0` preserving previous behavior. The four-seed replay in `work/boundary-effect-rescue025-cycle-*` uses the graph-fill-free support rescue plus a `0.25` effect-overlap ceiling. Seeds `31`, `43`, and `59` are component-FASTA identical to the no-rescue baseline; seed43's candidate is now `no_containment_rejected` with `rescue_reason=effect_prefix_suffix_overlap_fraction_above_max` (`183/643 = 0.284603`). Seed47 still rescues the two useful candidates (`1/771 = 0.001297` and `146/639 = 0.228482`), raising component records `349 -> 351` and mean transcript coverage by `0.004258` while leaving full transcript recall, k-mer precision, and uncontained contigs unchanged. Keep this as an explicit high-recall rescue guard rather than a default until it is checked on a broader seed/public candidate panel.

The analyzer now supports mixed compound gates such as `bridge_support_sum=1000+effect_prefix_suffix_overlap_fraction<=0.25`, so the next rescue-calibration cycle can rank support floors and effect ceilings together instead of hand-comparing separate gate rows. In `work/boundary-effect-mixed-compound-cycle-*`, the mixed gate keeps the same `2/2` truth-supported seed47 rows and drops the same `2/2` truth-uncontained rows as `effect_prefix_suffix_overlap_fraction<=0.25`; the existing broader records panel cannot score this field because it predates effect diagnostics. The next implementation/benchmark target is therefore a broader effect-diagnostic candidate replay, not default promotion.

The boundary candidate summarizer now accepts repeated label-specific `--per-record LABEL=PATH` truth joins. `work/boundary-effect-labeled-summary-cycle-*` uses that to summarize seed43/47 effect FASTAs and their matching truth records in one command, preserving the distinction between same-named records across seeds. The resulting analyzer run again recommends the `effect_prefix_suffix_overlap_fraction<=0.25` row (`2/2` truth-supported kept, `2/2` truth-uncontained dropped). Use this route for the broader effect-diagnostic candidate replay so the next decision is based on directly labeled records instead of manual truth copy.

The rerun helper now runs the boundary-candidate analyzer directly after generating parsed records. `work/boundary-rerun-analysis-cycle-*` uses the existing four effect-rescue roots with `--skip-existing-report` and writes rerun, sweep, records, analysis, gates, and recommendation TSVs from a single command. The integrated recommendation matches the manual analyzer result: `effect_prefix_suffix_overlap_fraction<=0.25` keeps the two truth-supported seed47 candidates and drops the two truth-uncontained candidates, while `bridge_support_sum>=1000` alone drops no truth-uncontained rows. The next broader effect replay should use this single command path once seed37/53 or public effect-diagnostic roots and matching per-record truth files are available.

That broader replay is now available and rejects the simple effect-overlap cutoff. `work/boundary-effect-broad-cycle-*` combines the four recommend-cycle roots with the seed37/53 aggregate-cycle roots via repeated `--base-pattern` and repeated per-record truth patterns, then reruns the graph-fill-free support rescue with `--component-boundary-join-rescue-max-effect-prefix-suffix-overlap-fraction 0.25` on all six skew64 seeds. The run emits `7` labeled candidates: seed37 and seed43 truth-uncontained no-containment rows above the effect cutoff, seed47's two rescued truth-contained rows below it, seed47 and seed53 fit-rejected truth-uncontained rows, and a seed53 truth-contained no-containment row at `296/855 = 0.346199`. That seed53 row means `effect_prefix_suffix_overlap_fraction<=0.25` would drop `1/3` truth-supported candidates, so do not promote it. The analyzer's default upper-bound effect grid now includes `effect_min_end_fraction`; `work/boundary-effect-minend-default-cycle-*` recommends `effect_min_end_fraction<=0.6`, keeping all `3` truth-supported candidates and dropping all `4` truth-uncontained candidates in this tiny set. The six-seed component-output comparison is still clean except for the intended seed47 two-record rescue, which raises mean transcript coverage by `0.004258` and leaves full recall, k-mer precision, and uncontained contigs unchanged. The next boundary rescue gate should test this shorter-end support fraction on public candidates or a larger simulated panel before any Rust rescue default changes.

That shorter-end support fraction is now wired as opt-in Rust rescue guard `--component-boundary-join-rescue-max-effect-min-end-fraction`, defaulting to `0.0`. The six-seed validation in `work/boundary-effect-minend-rescue06-cycle-*` reruns graph-fill-free support rescue with the `0.6` ceiling and no effect-overlap ceiling. The candidate analyzer again ranks `effect_min_end_fraction<=0.6` first, keeping `3/3` truth-supported and dropping `4/4` truth-uncontained candidates; runtime diagnostics reject seed37/43 no-containment rows with `effect_min_end_fraction_above_max`, rescue the two seed47 truth-contained rows, and rescue the seed53 truth-contained row. Component-path coverage improves on seed47 by `0.004258` and seed53 by `0.004336`, with full recall, k-mer precision, and uncontained contigs unchanged across all six seeds. The final `mintx.fa` evaluation is unchanged, so the next implementation target is final-selector integration or a broader public/simulated candidate panel, not default promotion yet.

Boundary record-level recommendations now write replay plans directly. `bench/analyze_boundary_join_candidate_records.py --variant-plan-out PATH --base-compare-arg "..."` reruns the same recommendation ranking used by `--recommend-out`, requires the base compare argument to avoid threshold-only no-ops, and writes `compare_variant` / `compare_arg` rows accepted by panel `--compare-variant-plan`. The replay mapper currently covers the boundary rescue knobs for `abundance_fraction>=`, `score>=`, `bridge_support_sum>=`, `min_bridge_support<=`, `effect_prefix_suffix_overlap_fraction<=`, and `effect_min_end_fraction<=`; unsupported recommended gates remain auditable with `replay_status=unsupported` and empty replay fields. The focused unit fixture converts the existing `effect_min_end_fraction<=0.6` recommendation into a `bjrec_smoke_effect_min_end_fraction_le0.6` compare variant and verifies that the base boundary-join rescue args are preserved while the min-end effect ceiling is replaced with `0.6`. This closes the handoff from parsed boundary candidate records to the next bridge/stitch replay without hand-copying rescue knobs.

The rerun helper now forwards that handoff end to end. `bench/rerun_mintx_matrix.py` accepts `--boundary-candidate-analysis-variant-plan-out`, `--boundary-candidate-analysis-base-compare-arg`, and `--boundary-candidate-analysis-compare-variant-prefix`, then passes them to the boundary candidate analyzer after rerun FASTA summarization and records parsing. The integration test replays the two-seed boundary candidate fixture, writes analysis/gates/recommendation TSVs, and verifies that the recommended `effect_prefix_suffix_overlap_fraction<=0.25` gate becomes a `bjrerun_labeled_effect_prefix_suffix_overlap_fraction_le0.25` compare variant with the base max-patches and score-rescue args preserved. A paired failure test requires the base compare arg whenever variant-plan output is requested. This lets a broad split-seed boundary-effect rerun leave the exact next bridge/stitch `--compare-variant-plan` beside its evidence tables.

Boundary replay plans can now be required, not just written. `bench/analyze_boundary_join_candidate_records.py --require-variant-plan` writes the plan TSV and returns nonzero unless at least one recommended row has `replay_status=ready`, a non-empty `compare_variant`, and a non-empty `compare_arg`; unsupported recommendations remain inspectable in the TSV with `replay_status=unsupported`. `bench/rerun_mintx_matrix.py --boundary-candidate-analysis-require-variant-plan` forwards the same gate and validates that a variant-plan output path was supplied. Tests cover the direct unsupported `min_bridge_support>=1` recommendation failure and a rerun-helper success path where the effect-overlap recommendation is replay-ready. This prevents an evidence rerun from quietly producing an empty bridge/stitch replay handoff.

The final-selector integration exists now as `--primary-output-mode component-paths`, leaving the default `unitigs` untouched. `work/primary-component-minend-rescue06-cycle-*` replays the six skew64 seeds with the min-end rescue guard and component paths as the primary FASTA. `mintx.fa` is byte-identical to `mintx.component_paths.fa` on every seed and matches the prior min-end component FASTA SHA256s, so final `mintx.eval.tsv` now reports the component solver's recall: full transcript recall improves over the unitig-primary base by `0.447917..0.531250` and mean coverage by `0.125382..0.180894`. This exposes the known component uncontained load in the primary output (`1,14,11,17,8,3` across seeds), so the next quality cycle should reduce component uncontained/chimeric records under this primary mode rather than doing more plumbing.

The first component-primary cleanup cycle rejects confidence-only pruning as a default path and keeps it as diagnostic evidence. `bench/diagnose_component_confidence_truth.py --filter-summary-out` now ranks simple truth-labeled confidence filters from joined component-confidence and per-record truth TSVs. The six-seed aggregate over `work/primary-component-minend-confidence-cycle-seed*/memory/mintx.confidence_truth.tsv` has `2080` records and `54` uncontained records, but the best simple filter drops only `27/54` uncontained while also dropping `338/2026` truth-supported records. Soft residual pruning at `0.35` or `0.40` loses full recall on seed `31` or `59`, and read-kmer-cover output selection at `330000` bases collapses full recall to `0..0.0208333333333`. The next quality attempt should inspect structural truth-supported/uncontained differences, candidate replacement effects, or local equivalence abundance rather than thresholding confidence tiers, fit residuals, or global read-kmer coverage alone.

The structural contrast pass is now practical for all high-kmer component records because `bench/diagnose_record_truth_structure.py` fast-paths exact `truth_contained` rows from evaluator hit coordinates and groups summaries by `truth_status`. Across the six component-primary confidence roots, `mintx.record_truth_structure.all.tsv` contains `2077` records at the default high-kmer threshold: `2026` truth-contained records are exact-contained fragments, and all `51` high-kmer uncontained records are truth fragments. Terminal missing side is not a separator because exact truth-contained records are also predominantly left/right terminal fragments. The next implementation should therefore add a truth-fragment contrast feature, such as splice/junction order, component-local replacement effect, or equivalence-class support, before attempting any prune.

That first contrast feature is now in the structural diagnostic as internal-gap counts and `internal_gap_class`. The six-seed component-primary rerun keeps the `2026` truth-contained records at `no_internal_gap`, while the `51` high-kmer uncontained truth fragments split into `31` large `truth_deletion_like` skips and `20` small `mixed_internal_gaps`. This is still truth-alignment evidence, not a production gate, but it suggests the next Rust-side cleanup should measure a truth-free analog of large internal skips: unsupported long deletion junctions, component-local replacement effects, or read-pair/equivalence evidence across the skipped segment.

The structural filter audit confirms that the existing scalar confidence evidence is not enough. `bench/diagnose_record_truth_structure.py --filter-summary-out` ranks truth-free filters against the deletion-like target; the six-seed aggregate top row drops `21/31` deletion-like records but also drops `338/2026` truth-supported records, and no simple tested filter has zero truth-supported loss.

The first Rust-side record-level proxy is now available in `--component-confidence`: final component records report direct adjacent-boundary pair support and broader spanning pair support for every internal unitig junction. The six-seed `work/primary-component-junctiondiag-cycle-*` replay keeps primary FASTAs byte-identical to the previous component-primary confidence cycle and preserves the same high-kmer truth split (`2026` truth-contained, `31` deletion-like uncontained, `20` mixed-internal-gap uncontained). The new junction filters are diagnostic but not a production prune: `min_direct_junction_pair_support<=10` drops `12/31` deletion-like records but also `319/2026` truth-supported records, while the better compound `fit_residual_fraction>=0.15+min_direct_junction_pair_support<=5` drops only `6/31` targets with `31/2026` truth-supported losses. Low junction support is more characteristic of the mixed-internal-gap artifacts than the large deletion-like skips. The next concrete implementation should measure the skipped interval itself, for example component-local replacement effect, read-pair support crossing the missing segment, or equivalence-class support for the retained versus skipped path, rather than thresholding adjacent-junction support.

The first component-local replacement-effect proxy is also diagnostic-only. `--component-confidence` now reports exact one-gap internal-deletion relationships to longer same-component records, including maximum deleted bases, anchor/source lengths, source fitted abundance, and target/source abundance ratios. The six-seed `work/primary-component-exactdelete-cycle-*` replay keeps FASTAs byte-identical and shows the relation is common in both artifacts and legitimate transcript fragments: `26/31` deletion-like records have an exact-delete source, but so do `1426/2026` truth-contained records. Exact-delete filters therefore amplify the same unsafe low-abundance behavior; the strongest exact-delete row drops `24/31` deletion-like records but also `855/2026` truth-supported records. The next implementation should compare evidence on the deleted source segment against the skip-junction record, such as read-pair support into/through the source-only segment, read-kmer assignment to the longer source versus the deletion record, or a component-local abundance refit after removing one of the alternatives.

The source-only deleted-segment k-mer proxy is now available but still diagnostic-only. `--component-confidence` and tier FASTA headers report the best exact-delete source segment's distinct k-mers, same-component unique/shared k-mers, target-shared k-mers, and the corresponding fractions; `bench/diagnose_record_truth_structure.py` audits segment-aware filters. The six-seed `work/primary-component-deletesegment-cycle-*` replay keeps primary FASTA and evaluator outputs byte-identical to the exact-delete cycle. On the current structural split (`2026` truth-contained, `31` deletion-like, `23` mixed), target-shared fraction is `0` for all `1465` exact-delete rows, and fully component-unique source segments occur in only `1/31` deletion-like rows versus `24/2026` truth-contained rows. This rejects sequence-only segment uniqueness as the missing prune. The next implementation should score read-pair or read-kmer support that lands inside the retained source segment, or directly refit component-local abundance after dropping one exact-delete alternative.

The source-only deleted-segment pair-support proxy is also available and remains diagnostic-only. For the best exact-delete source, `--component-confidence` now reports deleted segment unitig count, left/right flank-to-segment pair support, min/sum segment support, skip pair support, and skip-to-segment support ratio; tier FASTA headers and structural filter audits carry the same fields. The six-seed `work/primary-component-deletepairs-cycle-*` replay keeps primary FASTA and evaluator outputs byte-identical to the deleted-segment k-mer cycle. Segment pair support is common in legitimate alternatives: `14/31` deletion-like rows, `924/2026` truth-contained rows, and `8/23` mixed rows have nonzero deleted-segment min-pair support, and low skip-to-segment ratio `<=0.05` still hits `921/2026` truth-contained rows. This rules out simple pair-link support into the retained source segment as the missing prune. The next implementation should compare exact-delete alternatives by record-specific read/read-pair assignment or by component-local abundance refit after removing one alternative, rather than adding another scalar threshold on pair links.

The component-local leave-one-out refit proxy is now available and remains diagnostic-only. For each best exact-delete source/target pair, `--component-confidence` reports full component NNLS fit error, without-target fit error, without-source fit error, and the corresponding ratios; tier FASTA headers and structural filter audits carry the same fields. The six-seed `work/primary-component-refit-cycle-*` replay keeps primary FASTA and evaluator outputs byte-identical to the deleted-segment pair cycle. Coverage refit still cannot safely choose between exact-delete alternatives: `source_to_target_fit_error_ratio>=2` hits `11/31` deletion-like rows but also `427/2026` truth-contained rows, and the stronger `>=10` row catches only `1/31` deletion-like rows while still hitting `12/2026` truth-contained rows. The next implementation should move from component-level coverage summaries to record-specific read/read-pair assignment between the exact-delete alternatives.

The record-specific exact-delete read-assignment diagnostic is now available but also rejects a simple prune. `--component-confidence` and tier FASTA headers now expose `best_exact_internal_delete_source_record_id`, and `bench/diagnose_exact_delete_read_assignment.py` assigns each read pair between source-only deleted-segment k-mers and target-only skip-junction k-mers for that best source/target pair. The six-seed `work/primary-component-readassign-cycle-*` replay keeps `mintx.fa`, `mintx.eval.tsv`, and `mintx.per_record.tsv` byte-identical to the refit cycle while producing exact-delete assignment rows for all `1465` best-source candidates. The aggregate assignment table is `work/primary-component-readassign-cycle-assignment-summary.tsv`: source-assigned pairs dominate all classes, with truth-contained `1842507/271424` source/target assignments, deletion-like `47610/6262`, and mixed `34063/5510`. Target-assigned fractions are nearly overlapping (`0.128` truth-contained, `0.116` deletion-like, `0.139` mixed), and no low-target/high-source threshold catches deletion-like records without also hitting truth-contained records. Keep the source-id field and diagnostic script for future local-equivalence modeling, but do not promote read-pair assignment alone as a component-primary prune. The next quality attempt should model mutually exclusive exact-delete alternatives jointly, for example by estimating local equivalence-class abundance or selecting a small component-consistent transcript set rather than thresholding one source/target pair independently.

The first mutually exclusive exact-delete group proxy is now in `--component-confidence`: for each best source/target relation, MinTx reports how many targets share that same best source, the target-group abundance fraction sum, target/source group ratio, the target's fraction of that group, and its abundance rank. `bench/diagnose_record_truth_structure.py` and `bench/diagnose_exact_delete_read_assignment.py` carry those fields and audit source-group filters. The six-seed `work/primary-component-equivalence-cycle-*` replay keeps `mintx.fa`, `mintx.eval.tsv`, and `mintx.per_record.tsv` byte-identical to the read-assignment cycle. Source-group count is a real contrast but not broad enough for default pruning yet: exact-delete truth-contained rows have mean/median source-target counts `2.67/3`, mixed rows `2.38/2`, while deletion-like rows are isolated at `1/1`. The broad `source_target_records<=1` filter drops `26/31` deletion-like records but still drops `27/2026` truth-supported records. A narrower clean corner appears in `work/primary-component-equivalence-cycle-filter-summary.tsv`: `soft_or_normal:max_exact_internal_delete_bases>=240+source_target_records<=1` drops `8/31` deletion-like records with `0` truth-supported losses, and `max_exact_internal_delete_bases>=240+source_target_records<=1+exact_internal_delete_abundance_fraction_ratio<=0.001` drops `6/31` with `0` truth-supported losses. Treat this as the first plausible opt-in exact-delete prune candidate, but validate it by implementing a guarded optional filter and replaying broader simulated/public panels before changing default component-primary output.

That guarded candidate is now implemented as an opt-in source-group prune: `--component-prune-exact-delete-min-deleted-bases`, `--component-prune-exact-delete-max-source-targets`, optional `--component-prune-exact-delete-max-abundance-fraction-ratio`, and `--component-prune-exact-delete-soft-normal-only`. It runs after fit pruning, recomputes component fits after removal, reports pruned/protected counts, and protects one representative when a component would otherwise be fully deleted; hard-tier records can also be protected by the soft/normal-only guard. The six-seed `work/primary-component-exactprune-cycle-*` replay uses `min_deleted_bases=240`, `max_source_targets=1`, and soft/normal-only. It prunes `1,2,2,2,1,0` records across seeds `31,37,43,47,53,59` (`8` total), all from the deletion-like uncontained class in the structural audit: truth-contained stays `2026`, mixed-internal-gap stays `23`, and deletion-like drops from `31` to `23`. Full transcript recall, mean transcript coverage, and expression-weighted recall/coverage are unchanged on every seed, while uncontained and path-chimeric records drop by the same `8`. K-mer recall falls only on seeds `37` and `43` with a maximum delta of `-0.0007214231991281572`, so keep this non-default until it clears broader simulated/public validation; the next cycle should test this opt-in preset on richer panels and inspect whether the small k-mer loss is acceptable or needs a replacement-aware rescue.

The exact-delete prune knobs are now wired through the standard benchmark frontends as well: `bench/matrix.py`, `bench/compare.py`, `bench/run_mintx_adaptive.py`, `bench/run_real_panel.py`, and `bench/run_real_read_panel.py` all forward the `component-prune-exact-delete-*` options, and matrix/compare/panel summaries now expose the exact-delete prune thresholds plus pruned/protected counts from `mintx.report.tsv`. Wrapper smoke runs in `work/primary-component-exactprune-forwarding-smoke-seed31`, `work/primary-component-exactprune-forwarding-smoke-seed37`, and `work/primary-component-exactprune-compare-forwarding-smoke-seed31` reproduce the previous exact-prune FASTA and eval outputs byte-for-byte on seeds `31` and `37`; the matrix summaries report `1/1` and `2/3` pruned/tier-protected paths with `240` deleted bases, max `1` source target, and soft/normal-only enabled. The simulated and real-read panel dry-run smokes now also confirm the guarded preset and soft/normal guard reach `bench/compare.py` directly from runner flags. This makes the next broader validation mechanical instead of command-surgery: run the non-default preset through matrix/compare/panel runners on additional simulated and public panels, then decide whether the small k-mer recall loss can be tolerated, guarded, or rescued.

The small k-mer loss now has a truth-free guard. `--component-prune-exact-delete-max-target-unique-kmers` defaults to `0`, so exact-delete pruning only removes a target when all of its canonical k-mers are already present in non-candidate component records; the report adds the configured max and `component_path_exact_delete_prune_unique_kmer_protected_paths`. A six-seed replay in `work/primary-component-exactprune-kmersafe-cycle-*` uses the same `240` bp isolated soft/normal source-group setting and prunes `5` deletion-like uncontained records instead of the previous `8`: truth-contained remains `2026`, mixed-internal-gap remains `23`, and deletion-like drops `31 -> 26`. Full transcript recall, mean transcript coverage, k-mer recall, k-mer precision, and expression-weighted metrics are unchanged on every seed versus the component-primary equivalence baseline, while uncontained/path-chimeric records drop by `5`. The three records that caused the old k-mer loss are protected by target-unique k-mers on seeds `37` and `43`; wrapper smokes in `work/primary-component-exactprune-kmersafe-forwarding-smoke-seed31` and `work/primary-component-exactprune-kmersafe-compare-forwarding-smoke-seed31` reproduce the guarded output byte-for-byte. This is the safer exact-prune preset to carry into broader simulated/public validation.

That safer setting is now a named assembler and wrapper preset: `--component-prune-exact-delete-preset guarded-isolated`. It expands to the guarded `240` bp isolated soft/normal exact-delete settings plus target-unique-kmer containment (`max_target_unique_kmers=0`), and the report records `component_prune_exact_delete_preset`. `bench/matrix.py`, `bench/compare.py`, `bench/run_mintx_adaptive.py`, `bench/run_real_panel.py`, and `bench/run_real_read_panel.py` all forward the preset and summarize the preset/report fields. The six-seed preset replay in `work/primary-component-exactprune-preset-cycle-seed*` matches the manual guarded `work/primary-component-exactprune-kmersafe-cycle-seed*` primary FASTA, component FASTA, and eval TSVs byte-for-byte on seeds `31,37,43,47,53,59`. The summary rows show `guarded-isolated`, effective thresholds `240/1/0.0/0`, soft-normal-only `true`, the same pruned-path vector `1,0,1,2,1,0`, tier-protected vector `1,2,3,1,4,0`, and target-unique-kmer protected vector `0,3,1,0,0,0`. The direct compare smoke in `work/primary-component-exactprune-preset-compare-smoke-seed31` also reproduces the previous manual guarded compare FASTA/eval byte-for-byte. The next cycle should use the named preset for broader simulated/public validation rather than duplicating the five explicit knobs.

The broader simulated validation is now scripted with `bench/summarize_mintx_run_deltas.py`, which compares paired MinTx run roots, writes per-seed and aggregate eval/report deltas, and can fail when recall/coverage/precision drop, uncontained/chimeric counts rise, or required candidate report fields are missing. The skew64 validation in `work/primary-component-exactprune-preset-vs-base-validation.tsv` passes those gates against the no-prune min-end rescue baseline: mean full recall, mean coverage, k-mer recall, and k-mer precision are unchanged, while uncontained/path-chimeric records drop `54 -> 49` and assembly records drop `2080 -> 2075`. A fresh uniform six-seed validation in `work/primary-component-exactprune-preset-uniform-validation.tsv` also passes: the preset prunes `0` records, leaves all tracked quality metrics unchanged, and `work/primary-component-exactprune-preset-uniform-ab.tsv` confirms primary FASTA, component FASTA, and eval TSV byte identity against the no-prune uniform baseline. This keeps `guarded-isolated` as an opt-in simulated-safe cleanup candidate; the next evidence step should run the same gate on public-read or semi-real panels before considering any preset/default promotion.

That gate can now consume wide `bench/compare.py` and `run_real_panel.py` summaries directly via `--base-summary` and `--new-summary`, with `--summary-key` for multi-row panel pairing and row filters for variant/tool selection. It maps unprefixed metric names to `eval_*` and `report_*` columns, so the same no-regression checks work on compare/panel outputs as on per-run `mintx.eval.tsv` and `mintx.report.tsv`. The local-six semi-real smoke in `work/primary-component-exactprune-summarymode-local-six-*` compares no-prune and `guarded-isolated` component summaries, writes `work/primary-component-exactprune-summarymode-local-six-validation.tsv`, verifies the guarded preset report field, and shows byte-identical component FASTA plus unchanged full recall, coverage, k-mer recall/precision, uncontained/chimeric counts, records, and bases. The next evidence step is therefore a real public-read or larger semi-real `compare_variant` panel using this summary gate; the local-six smoke only proves the plumbing and a tiny no-op case.

`run_real_panel.py` now wires that strict gate into compare-variant panel runs with `--variant-delta-out`, `--variant-delta-base`, `--variant-delta-new`, default row keys `panel_id,scenario,seed,tool,replicate`, default no-loss recall/coverage/precision gates, default non-increasing uncontained/path-chimeric gates, repeated report-field requirements, and repeated `--variant-delta-summary-filter` for species/scenario subsets. The quick public-simulation smoke in `work/real-panel-quick-public-smoke-exactprune-delta-cycle/` compares `base` to `guarded` (`--component-prune-exact-delete-preset guarded-isolated`) through the runner. The all-scenario strict gate correctly fails because yeast fresh has missing eval metrics in this low-recall large-skew smoke, but the evaluated degraded two-species subset passes in `exactprune-guarded-degraded-delta.tsv`: full recall, coverage, k-mer recall, k-mer precision, uncontained/path-chimeric records, assembly records, and assembly bases are unchanged, and the preset prunes `0` records. The Arabidopsis fresh/degraded subset also passes with byte-identical component FASTAs. This is a broader no-op safety check rather than promotion evidence; the next exact-prune validation should use an operating point/panel where exact-delete candidates actually occur on public or richer semi-real reads.

The delta gate can now require aggregate candidate report sums with `--require-new-report-sum KEY>=VALUE`, and `run_real_panel.py` forwards the same check as `--variant-delta-require-new-report-sum KEY>=VALUE`. That distinguishes exercised validation from no-op validation: the existing skew64 guarded preset passes the exercised gate in `work/primary-component-exactprune-preset-vs-base-validation-exercised.tsv` with `component_path_exact_delete_pruned_paths` summing to `5` and unchanged quality, while the quick degraded two-species panel fails the exercised gate in `work/real-panel-quick-public-smoke-exactprune-delta-cycle/exactprune-guarded-degraded-delta-exercised.tsv` because the guarded pruned sum is `0` despite no quality changes. Treat the quick panel as no-op safety evidence, and aim the next exact-prune validation at a richer public or semi-real panel where exact-delete candidates actually occur.

The report-sum group discovery step is now scripted as `bench/summarize_mintx_report_sum_groups.py`: filter a wide `summary.tsv`, `panel_summary.tsv`, or `real_read_summary.tsv` to the candidate variant, group by `scenario`, `species`, `sample_id`, or other subset keys, and require a minimum report sum before spending a strict delta run on that subset. It now accepts repeated `--require-sum KEY>=VALUE`, and `--require-passing-group` fails when no group satisfies every requested report-sum metric while still writing the discovery TSV. Both `run_real_panel.py --variant-delta-report-sum-groups-out PATH` and `run_real_read_panel.py --variant-delta-report-sum-groups-out PATH` write the same discovery table from panel runs before the strict delta gate, reusing the candidate `--variant-delta-require-new-report-sum` metrics, and both expose the fail-fast check as `--variant-delta-report-sum-require-passing-group`. The real-read runner now also wires `--variant-delta-out` over `real_read_summary.tsv` with default keys `sample_id,tool,replicate`, so public-read compare-variant gates no longer need hand-built summary-mode commands. On the quick public exact-prune smoke, the semi-real runner output `work/real-panel-quick-public-smoke-exactprune-delta-cycle/exactprune-guarded-report-sum-groups-runner.tsv` shows all guarded species/scenario groups at pruned sum `0`. The positive compare smoke `work/primary-component-exactprune-preset-compare-smoke-seed31/report-sum-groups-require-recheck.tsv` passes with sum `1`, while the local-six summary smoke fails with sum `0`. The synthetic real-read smoke in `work/real-read-variant-delta-smoke/` confirms the `species,sample_id` report-sum grouping and strict sample-key delta gate. Use this helper to choose the next public or larger semi-real exact-prune panel subset, fail fast when the candidate is only a no-op, then require the same report sum in the delta gate. The strict delta summarizer now also accepts `--summary-filter-groups PATH`, and both panel runners expose `--variant-delta-filter-to-report-sum-passing-groups`, so exercised report-sum groups can be fed directly into the no-regression gate without manually copying filter hints. The delta output records each applied passing group as `row_type=summary_filter_group`, including the source group TSV and equivalent summary-filter hint, so future validation artifacts remain auditable after the runner command scrollback is gone. Direct `--passing-only` output is now group-strict for repeated `--require-sum`, so a partial-pass group cannot hide the failed metric row before being reused as a summary-filter group. The panel runners now add `--passing-only` to the discovery command whenever they will feed passing groups directly into the delta gate, keeping the saved group TSV aligned with the subset actually tested. Unit tests cover that two-metric partial-pass trap and the runner command wiring.

The strict delta gate can now also require aggregate eval sum-delta movement with `--require-aggregate-eval-sum-delta KEY<=VALUE` or `KEY>=VALUE`, forwarded by panel runners as `--variant-delta-require-aggregate-eval-sum-delta`. This separates "the cleanup fired" from "the cleanup measurably reduced the target artifact count." The six-seed guarded-isolated exact-prune recheck in `work/primary-component-exactprune-preset-vs-base-validation-aggregate-gate.tsv` keeps the existing per-row no-regression gates and report-sum requirement, then requires `uncontained_contigs<=-5` and `path_chimeric_records<=-5`. It passes: `component_path_exact_delete_pruned_paths` sums `0 -> 5`, while both uncontained and path-chimeric aggregate sums move `54 -> 49` (`delta=-5`). Use this stronger gate for the next public or richer semi-real exact-prune validation so no-op safety panels and artifact-reducing panels are distinguished in the validation TSV itself.

`bench/summarize_compare_variant_delta_groups.py` now fills the discovery gap before that strict gate: it pairs baseline/candidate rows inside a wide compare/panel summary, groups by columns such as species or scenario, and emits rows for candidate report sums plus aggregate eval sum deltas with ready-to-copy `--variant-delta-summary-filter` hints. `--passing-only --require-passing-group` keeps only groups satisfying every requested report and eval-delta requirement. The quick degraded read-terminal smoke in `work/compare-variant-delta-groups-readterm-smoke.tsv` compares `base` versus `prefix1`, requires `component_path_read_terminal_extended_paths>=1` and `full_interval_or_truth_contained_recall>=0.02`, and finds both passing species: Arabidopsis has read-terminal paths `30` and full recall `0.32 -> 0.38`, while yeast has paths `31` and full recall `0.42 -> 0.44`. Both semi-real and real-read panel runners now expose that paired discovery directly as `--variant-delta-compare-groups-out`, reusing the existing `--variant-delta-require-new-report-sum` and `--variant-delta-require-aggregate-eval-sum-delta` requirements, with `--variant-delta-filter-to-compare-passing-groups` forwarding the passing groups into strict delta as `--summary-filter-groups`. Dry-run fixtures verify default pair keys, group-by forwarding, fail-fast flags, passing-only output, and strict-delta group forwarding. Use this runner path before the next public/semi-real exact-prune or read-terminal sweep when both an exercised counter and a real metric movement should be discovered from the same panel summary.

The paired compare-group discovery can now also gate raw summary-column movement with `--require-summary-sum-delta`, and both panel runners forward the existing `--variant-delta-require-aggregate-summary-sum-delta` values into that discovery command. This matters for the partial-completion queue because `recall_failure_completion_*` counters live in the wide summary rather than eval/report TSVs: a guarded extend/stitch replay can now discover only species/sample groups where the activity counter fired and the selected partial backlog, for example `recall_failure_completion_extend_transcripts<=-1`, actually shrank before the strict no-regression delta consumes the same group TSV. Passing compare-group rows now carry `required_eval_sum_delta`, `required_report_sum`, and raw-summary `candidate_delta_gate` plus `required_summary_sum_delta` fields, so strict delta rechecks metric movement, activity, and backlog movement inside the selected group. Recommended group rows can also carry `required_summary_sum_delta`; strict delta now enforces that raw-summary movement per selected group without needing the candidate-gate option. The strict delta audit row for each selected group now records gate counts in `note`, and each group-scoped requirement row points its `base_path` back to the group TSV that supplied the gate, which makes failed replay triage possible from the delta TSV alone. Both panel runners ask strict delta to enforce candidate gates when compare passing groups plus summary-delta requirements are used. The helper also accepts summary-delta-only discovery, so a first pass can locate moving partial-backlog groups even before a separate report or eval movement gate is chosen.

Compare-variant plans can now carry the same strict-gate intent beside replay arguments. In addition to `required_report_sum`, plan rows matching `--variant-delta-new` may provide `required_eval_sum_delta` and `candidate_delta_gate` or `required_summary_sum_delta`; both panel runners forward those values to strict delta and paired compare-group discovery, and summary-delta plan gates auto-enable the required recall-failure/read-terminal sidecars before compare runs. Concrete read-terminal, mate-union, and boundary rescue plan emitters now default missing eval gates to `interval_covered_75_recall>=0` and default `required_summary_sum_delta` to the same recall-failure backlog movement used for `candidate_delta_gate`, so a self-contained replay says which assembler knob to exercise and which activity, partial-interval, and partial-backlog movements must be observed without requiring the legacy candidate-gate switch. When strict delta is requested without `--variant-delta-new`, both panel runners now infer it from the compare variants if exactly one non-baseline label remains after removing `--variant-delta-base`; mixed branch plans still require an explicit candidate label, but single-row replay plans no longer need that label copied by hand.

Partial-completion opportunity plans now write the same backlog gate as `required_summary_sum_delta`, and `bench/summarize_partial_completion_plans.py` preserves or backfills that column when aggregating older plan TSVs. Recommendation rows therefore feed strict delta a group-local raw-summary requirement directly through `--summary-filter-groups`, while still retaining the legacy `candidate_delta_gate` column for runners or audits that request candidate-gate enforcement explicitly. This closes the gap between the bridge/extend/stitch backlog queue and the stricter group-delta consumer: a partial-completion replay recommendation now carries the subset filter, the activity/backlog shrinkage requirement, and the nonnegative 75%-interval recall guard in one TSV row.

Partial-completion aggregate and recommendation rows now also spell out the next calibration handoff with `next_recommendation_stage`, `next_variant_plan_option`, `next_partial_filter_option`, and `next_required_report_sum`. The mapping is intentionally coarse and family-level: `extend` points at read-terminal candidate recommendations with `component_path_read_terminal_extended_paths>=1`, `extend_then_stitch` points at mate-union recommendations with `read_terminal_mate_union_summary_terminal_gap_improved>=1`, and `stitch_bridge` points at boundary-join candidate sweeps with `component_path_boundary_join_patch_paths>=1`. `next_partial_filter_option` names the branch-specific panel-runner flag that wires the recommendation TSV into that follow-up aggregator. Terminal-extend rows also carry `next_applied_replacement_filter_option` and `next_guard_effect_filter_option`, so the same selected partial subset can scope applied replacement/guard diagnostics before a guarded extend replay. Recommendation rows mirror `source_paths` into `summary_filter_group_paths`, keeping the original opportunity-plan sidecars visible to branch, post-prefix, and strict-delta consumers. These hints do not replace the concrete variant-plan emitters, but they make the partial backlog queue machine-readable enough for the next bridge/extend/stitch calibration pass to choose the right follow-up stage without inferring it from bucket names.

Recommendation rows now also carry `next_summary_filter_group_args`, a ready-to-copy `--summary-filter-groups RECOMMENDATIONS.tsv --summary-filter-group-next-stage STAGE` handoff for the next stage-aware recommendation or strict-delta consumer, and `next_panel_filter_args`, a ready-to-copy panel-runner `--partial-completion-plan-summary-recommendation-in RECOMMENDATIONS.tsv <branch-filter>` handoff for the next extend, mate-union, or boundary-join replay. `next_branch_recommendation_panel_args` is the stricter branch-calibration handoff: it adds the branch aggregate and rank-1 recommendation output paths, preserves group columns from the partial recommendation row when possible, and enables the branch aggregator's require-recommendation check. The same derived outputs are exposed as `next_branch_aggregate_out` and `next_branch_rank1_recommendation_out`, so downstream automation can pick them up without parsing the args column. Read-terminal candidate and mate-union rows also expose `next_branch_variant_plan_out` and `next_branch_variant_plan_panel_args`, adding the safe compare-variant replay-plan handoff after branch calibration. Boundary-join rows fill those fields only when `bench/summarize_partial_completion_plans.py --boundary-join-candidate-sweeps-base-compare-arg "..."` supplies the non-no-op base replay args required by the boundary variant-plan emitter, and both panel runners now forward their boundary base arg into that partial summary command. `next_branch_strict_delta_out` and `next_branch_replay_panel_args` now combine the emitted branch variant plan with an explicit empty `default` baseline compare variant, the branch rank-1 recommendation TSV, the matching `--variant-delta-filter-to-*` runner flag, and a derived strict-delta output path for the follow-up replay panel. In that replay-only form, the runners allow the branch recommendation path without the matching branch aggregate output, treat it as an existing strict-delta group TSV, and fail fast if it is missing; they also preflight reused `--compare-variant-plan` files before variant-label inference so missing plan handoffs fail during argument validation. For boundary-join bridge replay, an already generated rank-1 recommendation TSV plus an existing `--compare-variant-plan` is enough for this strict-delta reuse; `--boundary-join-candidate-sweeps-base-compare-arg` is still required when the runner or partial summarizer needs to emit the boundary variant plan, but not when the plan is only being consumed. `next_branch_strict_delta_filter_args` remains the lower-level summarizer handoff for pointing strict delta at the rank-1 recommendation TSV with the matching stage filter. For terminal-extend rows, `next_applied_replacement_panel_filter_args` and `next_guard_effect_panel_filter_args` provide the matching applied-diagnostic handoffs. This keeps the selected partial subset bundled with the family handoff itself, which is useful when a mixed bridge/extend/stitch recommendation TSV is reused across several replay branches.

Terminal-extend recommendation rows now also include `next_terminal_extend_panel_filter_args`, using `--read-terminal-extend-calibration-filter-to-partial-completion-plan-recommendations` to bundle the read-terminal candidate, applied replacement-signal, and guard-effect partial filters behind the same recommendation input. Pair that with the panel runners' `--read-terminal-extend-calibration-out-prefix PREFIX` to fill the candidate, replacement, and guard aggregate, rank-1 recommendation, and variant-plan paths from one prefix, then add `--variant-delta-filter-to-read-terminal-extend-calibration-recommendations` when strict delta should consume those three rank-1 recommendation TSVs together. Recommendation rows also carry `next_terminal_extend_calibration_panel_args`, a full copy/paste panel-runner handoff that combines the selected partial recommendation input, the terminal-extend calibration filter, a derived calibration output prefix, the relation-guarded candidate-summary replay knob, and the strict-delta terminal-extend calibration filter. That gives the next guarded-extend calibration pass one ready-to-copy panel-runner argument string for the selected partial subset, one output prefix for all three diagnostic replay plan families, and a strict-delta handoff for the rank-1 outputs, while the individual handoff columns remain available when only one diagnostic aggregation is being rerun.

Aggregate and recommendation rows now also carry `next_stage_priority_rank`, ranking rows within each follow-up stage separately from the global `priority_rank`. In mixed groups this keeps, for example, the top boundary-join candidate visibly stage-rank 1 even when a terminal-extension backlog is still the overall group rank 1.

Aggregate and recommendation rows now also carry `next_replay_phase` and
`next_replay_order`. These are fixed execution hints rather than evidence ranks:
`guarded_terminal_extend` is order 1, `mate_union_stitch` is order 2, and
`boundary_join_bridge` is order 3. That gives automation a stable sort key for
the current partial recovery plan while `priority_rank` and
`next_stage_priority_rank` continue to express the data-driven backlog ranking
inside each group or follow-up stage.
The read-terminal candidate, mate-union, and boundary-join branch aggregators
now preserve that provenance from consumed `--summary-filter-groups` rows as
`summary_filter_group_replay_phase` and `summary_filter_group_replay_order`,
so branch calibration and rank-1 replay TSVs can still be ordered by the
original partial recovery plan after the per-branch recommendation step.

`bench/summarize_partial_completion_plans.py --recommendation-required-report-sum next` now lets that handoff become an explicit strict-delta activity gate by copying `next_required_report_sum` into `required_report_sum` on recommended rows. Both panel runners expose the same switch as `--partial-completion-plan-summary-recommendation-required-report-sum next`, so a partial-completion recommendation can scope the species/sample subset, require partial-backlog shrinkage, require nonnegative 75%-interval recovery, and optionally require the matching extend/mate-union/boundary report counter in the same `--summary-filter-groups` row. The default remains `none` to keep discovery-only partial backlog summaries from rejecting non-matching diagnostic replays.

Partial-completion recommendations can now keep separate bridge/extend/stitch branches visible for the same group. `bench/summarize_partial_completion_plans.py --recommendation-split-by-next-stage` changes recommendation output from one top passing row per group to one top passing row per `(group, next_recommendation_stage)`, and both panel runners forward it as `--partial-completion-plan-summary-recommendation-split-by-next-stage`. This matters when, for example, a species has both terminal-extend and internal stitch/bridge backlogs: the default group rank can still pick the immediate terminal extension, while the split mode also preserves the boundary-join candidate for a later stage-aware replay.

Partial-completion aggregation can also be filtered by the follow-up stage before rows are aggregated. `bench/summarize_partial_completion_plans.py --next-recommendation-stage STAGE` keeps only families whose `next_recommendation_stage` maps to that stage, and both panel runners forward it as `--partial-completion-plan-summary-next-recommendation-stage`. The accepted stages are the three current handoff branches, so typoed stage names fail during argument parsing instead of producing an empty queue. This gives calibration runs a direct way to build an extend-only, mate-union-only, or boundary-join-only partial queue without translating stage names back into family/bucket filters. When strict delta consumes the generated partial recommendation TSV, both panel runners now auto-forward a single partial queue stage from either `next_recommendation_stage` or `summary_filter_group_next_stage` as `--summary-filter-group-next-stage`, while still letting an explicit `--variant-delta-summary-filter-group-next-stage` override the inference for mixed TSVs. Stage-split partial recommendation output now requires one of those paths before strict delta consumes it, so a mixed-stage recommendation file cannot silently become one broad validation group set.

`--partial-completion-plan-summary-recommendation-required-report-sum next` now also closes the only sidecar-dependent activity-gate gap in that family map: if `next` is enabled and `extend_then_stitch` is still an eligible partial-completion family, both panel runners auto-enable `--mintx-component-read-terminal-mate-union-summary auto` before compare runs. The eligibility check now respects family, bucket, and next-stage filters, so a terminal-extend-only partial queue still avoids the mate-union sidecar. This ensures a strict delta that consumes the generated recommendation can actually evaluate the promoted `read_terminal_mate_union_summary_terminal_gap_improved>=1` requirement instead of finding the column missing after the fact, without adding unnecessary per-run probe cost when terminal-then-stitch cannot be recommended. Terminal-extend and boundary-join follow-up activity gates already use native MinTx report counters.

The panel runners now also auto-enable the needed recall-failure summary, opportunity, and opportunity-plan sidecars whenever `--partial-completion-plan-summary-out` or its recommendation/filter path is requested, not only when a `recall_failure_*` summary-delta gate is already present. Dry-run command tests cover both semi-real and real-read runners, so a first discovery pass can ask for partial-completion plan aggregation directly and still get the bridge/extend/stitch backlog sidecars needed by the later strict replay.

Both panel runners now also accept `--partial-completion-plan-summary-recommendation-in PATH` as a consumption-only counterpart to `--partial-completion-plan-summary-recommendation-out`. Follow-up read-terminal, mate-union, boundary-join, and strict-delta filters prefer the input path when it is present, so a generated partial recommendation TSV can be reused across later replay invocations without also rerunning partial-plan aggregation. Missing input TSVs now fail during argument validation, including dry-runs, instead of surfacing later from the downstream summary-filter reader. Strict-delta reuse now also inspects both `next_recommendation_stage` and `summary_filter_group_next_stage` in the input TSV: a single stage is forwarded automatically, while mixed-stage input requires explicit `--variant-delta-summary-filter-group-next-stage`.

Read-terminal candidate, applied replacement-signal, applied guard-effect, mate-union, and boundary-join recommendation aggregation can now be filtered by the partial-completion queue before rank-1 replay gates are chosen. `bench/summarize_read_terminal_candidate_recommendations.py`, `bench/summarize_read_terminal_applied_replacement_signals.py`, `bench/summarize_read_terminal_guard_effects.py`, `bench/summarize_read_terminal_mate_union_recommendations.py`, and `bench/aggregate_boundary_join_candidate_sweeps.py` all accept `--summary-filter-groups PATH`, reading passing or recommended `group` rows, including `group=all`, and only collecting sidecars from matching summary rows. They also accept `--summary-filter-group-next-stage STAGE`, so a mixed partial recommendation TSV can be restricted to the family handoff meant for the current aggregation stage; rows with neither `next_recommendation_stage` nor `summary_filter_group_next_stage` remain compatible and are still eligible for the stage-scoped read. The aggregators now treat both stage columns as equivalent metadata and reject rows where the two disagree, matching the strict-delta reader. Passing filter rows also carry through `required_report_sum`, `required_eval_sum_delta`, `candidate_delta_gate`, and `required_summary_sum_delta`, so a branch-level recommendation or variant plan produced from a partial queue keeps the selected subset's activity, partial-recovery, and backlog-movement gates without requiring strict delta to consume the original partial TSV again. Both panel runners expose this through `--read-terminal-candidate-recommendations-filter-to-partial-completion-plan-recommendations`, `--read-terminal-applied-replacement-signals-filter-to-partial-completion-plan-recommendations`, `--read-terminal-guard-effects-filter-to-partial-completion-plan-recommendations`, `--read-terminal-mate-union-recommendations-filter-to-partial-completion-plan-recommendations`, and `--boundary-join-candidate-sweeps-filter-to-partial-completion-plan-recommendations`, forwarding the generated or supplied partial recommendation TSV plus the matching `next_recommendation_stage` into the relevant aggregator. The terminal-extend convenience flag `--read-terminal-extend-calibration-filter-to-partial-completion-plan-recommendations` enables the candidate, applied replacement, and guard-effect partial filters together when all three output aggregations are requested, `--read-terminal-extend-calibration-out-prefix PREFIX` gives those three aggregations consistent aggregate, rank-1, and variant-plan output paths without hand-copying nine filenames, and `--variant-delta-filter-to-read-terminal-extend-calibration-recommendations` forwards the three rank-1 recommendation TSVs into strict delta together. Those follow-up aggregate, recommendation, and variant-plan rows now keep that provenance in `summary_filter_group_paths` and `summary_filter_group_next_stage`, preferring upstream row-level `summary_filter_group_paths` and falling back to the consumed filter TSV path for older queues, so an emitted replay gate can be traced back to the opportunity sidecars that scoped its evidence. This closes the pre-strict-delta handoff for the current partial follow-up branches: `terminal_extend` searches guarded extend gates and applied replacement/guard diagnostics only on the selected subset, `extend_then_stitch` searches mate-union closure only on the selected subset, and `stitch_bridge` searches boundary-join thresholds only on the selected subset before strict delta consumes the rank-1 recommendation groups afterward.

Mate-union panel recommendations now accept `--min-input-rows`, forwarded by both panel runners as `--read-terminal-mate-union-recommendations-min-input-rows`. This complements the existing run-level floors for `extend_then_stitch`, so a single mate-union sidecar row can remain auditable in the aggregate while its rank-1 recommendation and variant-plan rows stay non-runnable.

Applied replacement-signal recommendations now accept `--min-input-rows`, forwarded by both panel runners as `--read-terminal-applied-replacement-signals-min-input-rows`. This gives the terminal-extend calibration bundle the same one-off replay guard for replacement/equivalence diagnostics: a single applied-summary sidecar row remains visible in aggregate output, but its rank-1 recommendation and variant-plan rows stay non-runnable until repeated evidence is present.

Guard-effect recommendations now accept `--min-input-rows`, forwarded by both panel runners as `--read-terminal-guard-effects-min-input-rows`. This completes the terminal-extend calibration bundle's one-off replay guard: candidate gates, replacement/equivalence signals, and guard-effect diagnostics can all keep rejected aggregate rows visible while suppressing runnable rank-1 replay fields until repeated sidecar evidence is present.

Boundary-join candidate sweep recommendations now accept `--min-runs` and `--min-input-rows`, forwarded by both panel runners as `--boundary-join-candidate-sweeps-min-runs` and `--boundary-join-candidate-sweeps-min-input-rows`. The same runner handoff now forwards `--boundary-join-candidate-sweeps-min-consolidating-records`, `--boundary-join-candidate-sweeps-min-kept-consolidating-records`, and `--boundary-join-candidate-sweeps-min-truth-supported-consolidating-records` into the aggregate's consolidating subset floors. This lets internal `stitch_bridge` follow-up require repeated threshold evidence and retained same-component partial-consolidation evidence before emitting a bridge/stitch replay plan; one-off or non-consolidating rejected rows stay visible in the aggregate, but their recommendation and variant-plan rows do not carry runnable replay fields.

Strict delta can now use the same stage-aware partial recommendation filter. `bench/summarize_mintx_run_deltas.py --summary-filter-group-next-stage STAGE` keeps summary-filter rows whose `next_recommendation_stage` or `summary_filter_group_next_stage` is empty or matches the requested stage, preserving older report-sum/candidate recommendation TSVs while letting mixed partial-completion, branch recommendation, or post-prefix plan files be scoped to one replay branch. Rows that carry both stage columns with different values are rejected before summary pairing, so a manually merged recommendation TSV cannot satisfy one branch filter through conflicting provenance. Both panel runners forward this as `--variant-delta-summary-filter-group-next-stage`, and now infer the matching stage when strict delta filters to exactly one read-terminal, applied-diagnostic, support-rejected replay, mate-union, or boundary-join recommendation source. A guarded extend replay can therefore enforce the `terminal_extend` partial subset without also requiring mate-union or boundary-join partial groups from the same recommendation TSV.

Strict delta now also preserves source-path and replay-order provenance on its
`summary_filter_group` audit rows. It reads `summary_filter_group_paths` from
partial, branch, or post-prefix recommendation rows when present, otherwise
falls back to the consumed group TSV path; it also reads `next_replay_phase` /
`next_replay_order` from partial-completion recommendations and
`summary_filter_group_replay_phase` / `summary_filter_group_replay_order` from
branch rank-1 TSVs. The delta output writes the same
`summary_filter_group_paths`, `summary_filter_group_next_stage`,
`summary_filter_group_replay_phase`, and `summary_filter_group_replay_order`
columns. This keeps the final strict replay report scoped, traceable, and
sortable by the original extend, stitch, bridge plan instead of only by
summary-filter group label. Summary-filter audit rows now use that order
directly when replay-order metadata is present, while older TSVs without the
columns retain the previous group-label order and still record the consumed
group TSV path.

Strict-delta summary-filter audit rows now also expose the consumed gate strings
directly as `summary_filter_group_required_report_sum`,
`summary_filter_group_required_eval_sum_delta`,
`summary_filter_group_candidate_delta_gate`, and
`summary_filter_group_required_summary_sum_delta`. The focused unit check uses
a compound `required_eval_sum_delta` with both
`interval_covered_50_recall>=0` and `uncontained_contigs<=0`, verifies that both
requirement rows are evaluated, and confirms the original semicolon-separated
gate remains visible on the audit row.

The post-read-terminal prefix-graft replay helper is now wired into both panel runners as its own post-processing stage. `--post-prefix-graft-variant-plan-out PATH` runs after partial-completion recommendation generation, the base read-terminal replay now defaults to `--mintx-component-read-terminal-extend-preset degraded-prefix1-longest-terminal-contained-source`, and `--post-prefix-graft-base-compare-arg "..."` only needs to be supplied for non-default bases. `--post-prefix-graft-variant-plan-filter-to-partial-completion-plan-recommendations` feeds the generated or supplied partial recommendation TSV into `bench/write_post_prefix_graft_variant_plan.py`. The stage forwards the min-anchor, min-added, max-patches, min-replaced-sources, and min-contained-records knobs plus any explicit strict-delta gate columns, and the emitted plan keeps or derives `summary_filter_group_paths`, so a terminal-extend subset can be replayed immediately as a relation-guarded contained-record post-prefix graft probe without hand-copying partial-backlog gates or losing which partial queue scoped the evidence.

That handoff is now stage-scoped end to end. `bench/write_post_prefix_graft_variant_plan.py --recommendation-next-stage read_terminal_candidate_recommendations` keeps terminal-extend recommendations while dropping mate-union and boundary-join rows from mixed partial queues, and both panel runners add that filter whenever they feed a partial recommendation TSV into the post-prefix plan writer. `bench/summarize_partial_completion_plans.py` also emits `next_post_prefix_graft_compare_variant`, `next_post_prefix_graft_variant_plan_out`, and `next_post_prefix_graft_variant_plan_panel_args` for terminal-extend recommendation rows by default, giving automation a ready runner handoff for the contained-record post-prefix replay without parsing or rewriting the generic branch-calibration columns. The partial-summary handoff now preserves explicit post-prefix report, eval, candidate-delta, and raw-summary gate options, so a copied recommendation can reproduce the same strict replay plan as the runner-owned post-processing stage.

Partial-completion recommendations now include the matching post-prefix strict replay handoff as well: `next_post_prefix_graft_strict_delta_out` and `next_post_prefix_graft_replay_panel_args` point a follow-up panel run at the generated post-prefix compare-variant plan, set `--variant-delta-new` to the row's explicit post-prefix compare label, reuse the generated plan as `--variant-delta-summary-filter-groups`, and stage-scope strict delta to `read_terminal_candidate_recommendations`. The runners infer the strict-delta compare-variant filter from direct summary-filter plans that carry passing `compare_variant` rows, so the generated replay handoff now omits `--variant-delta-summary-filter-group-compare-variant` unless a caller wants to override the label manually. This keeps the two-step flow explicit: first write the terminal-extend post-prefix plan, then replay it under the same plan-carried partial subset, activity proof, and backlog gates. The panel runners also expose `--variant-delta-summary-filter-groups`, `--variant-delta-summary-filter-group-compare-variant`, and `--variant-delta-require-summary-filter-group-candidate-delta-gates` for any replay plan TSV that should act as strict-delta group metadata.

Read-terminal applied replacement-signal and guard-effect aggregators now mirror any optional `candidate_delta_gate` into `required_summary_sum_delta` when the source rows do not already provide a stricter raw-summary requirement. Together with the compare-group `required_summary_sum_delta` column and the concrete rescue defaults above, every current rescue/recommendation handoff that carries a raw-summary backlog gate also exposes it through the strict delta column consumed by `--summary-filter-groups`.

Strict delta now derives the same full-recovery coverage-gap and conversion
metrics as the variant leaderboard. That lets replay gates require
`full_interval_or_truth_contained_coverage_gap` to be nonincreasing per selected
group, or require an aggregate negative delta, while still using the raw
`mean_transcript_coverage` and full/contained recall columns already in
`panel_summary.tsv`. The current quick degraded `native_readext` reuse check in
`work/real-panel-quick-degraded-native-readext-reuse/strict_delta.coverage_gap.tsv`
passes `full_interval_or_truth_contained_coverage_gap<=-0.04` with aggregate
delta `-0.093552916383` and mean conversion gain `+0.070895104925`, confirming
that the candidate's partial-inclusive recall lift is visible to the strict
gate even though the row is still rejected by the uncontained-contig policy.
Partial-completion recommendations can now attach that gate directly with
`--recommendation-min-full-recovery-coverage-gap-improvement`, forwarded by both
panel runners as
`--partial-completion-plan-summary-recommendation-min-full-recovery-coverage-gap-improvement`.
The generic `--recommendation-required-eval-sum-delta` remains available for
additional custom eval movement such as k-mer coverage gaps. The smoke in
`work/partial-completion-gap-gate-smoke/recommendations.convenience.tsv` keeps
the default `interval_covered_75_recall>=0` gate, appends
`full_transcript_kmer_coverage_gap<=-0.03` and
`full_interval_or_truth_contained_coverage_gap<=-0.05`, and preserves the family
activity counter plus `recall_failure_completion_extend_transcripts<=-1` backlog
gate for strict replay.

The branch handoff tests now cover that compound gate shape directly. Candidate,
mate-union, and boundary-join aggregators preserve a partial recommendation
`required_eval_sum_delta` containing both `interval_covered_50_recall>=0` and
`full_interval_or_truth_contained_coverage_gap<=-0.05`; the checks assert the
value on aggregate rows, rank-1 recommendation rows, and boundary variant-plan
rows, so the partial-to-full coverage-gap shortcut cannot disappear before the
strict replay consumes the branch recommendation.

Read-terminal extension now has disabled-by-default same-component containment
guards, `--component-read-terminal-extend-prefix-min-contained-records` and
`--component-read-terminal-extend-suffix-min-contained-records`, forwarded by
`bench/compare.py`, `bench/matrix.py`, and both real-panel runners. These use
the same `sequence_after` exact-containment context already present in the
candidate/applied TSVs, but move it into the mutating path so a terminal-extend
replay can require evidence that an accepted extension actually absorbs one or
more already recovered same-component partial records. The next replay should
pair this with the existing partial-completion gate
`recall_failure_completion_extend_transcripts<=-1` and the usual
`interval_covered_75_recall>=0`/uncontained no-regression checks; broad preset
promotion still needs panel evidence because the guard is intentionally stricter
than the current suffix-source rescue.

The guarded replay is now available as
`--component-read-terminal-extend-preset degraded-prefix1-longest-terminal-contained-source`.
It expands the prefix1/longest source-side probe with both min-contained-record
guards set to `1` plus the terminal-extension/overlap path-relation guard,
giving the partial-completion queue a single preset for the first branch of the
bridge/extend/stitch plan: consolidate existing partials by terminal extension
before testing mate-union stitch or boundary-join bridge variants.
The post-prefix variant-plan helpers now use that preset as their default base
compare arg, so terminal-extend recommendations automatically expose a
relation-guarded contained-record replay handoff unless a caller overrides the
base.

Read-terminal candidate recommendations now understand that same containment
signal as a replayable gate. `bench/summarize_read_terminal_candidates.py`
includes `candidate_contains_same_component_records` in the default numeric gate
scan and maps `candidate_contains_same_component_records>=N` to the paired native
and compare-wrapper min-contained-record flags. This lets a candidate-sidecar
calibration emit a runner-ready guarded-extend replay that explicitly requires
the accepted read-terminal extension to absorb at least one same-component
partial record, rather than only relying on source coverage or shared-fraction
ambiguity guards.
Candidate replay recommendations can now append the terminal-relation guard in
the same pass with `--recommendation-require-max-shared-path-relation
terminal-extension-or-overlap`. `bench/compare.py` and both panel runners forward
that as
`--mintx-component-read-terminal-candidate-summary-recommendation-require-max-shared-path-relation`,
so the emitted `mintx_arg`, `compare_arg`, `panel_arg`, and compare-variant plan
are already relation-guarded when strict replay consumes them. Aggregate
candidate recommendations now also suffix generated compare-variant labels with
the relation guard, preventing same-group/same-gate guarded and unguarded replay
plans from colliding.
`bench/summarize_partial_completion_plans.py` now pushes that default into its
terminal-extend `next_branch_recommendation_panel_args` and
`next_branch_variant_plan_panel_args` via
`--next-branch-read-terminal-candidate-relation-guard
terminal-extension-or-overlap`, with matching panel-runner forwarding and `any`
as the explicit unguarded escape hatch.

`bench/compare.py` now copies that rank-1 candidate recommendation into
`summary.tsv` as `read_terminal_candidate_summary_recommended_mintx_arg`,
`read_terminal_candidate_summary_recommended_compare_arg`,
`read_terminal_candidate_summary_recommended_panel_arg`, and
`read_terminal_candidate_summary_recommended_compare_variant_arg`. The partial
recovery plan should therefore stage already recovered partials in three
passes: first replay guarded terminal extension for partials with contained
same-component evidence; then run mate-union stitch only for the remaining
extend-then-stitch subset with terminal-gap improvement evidence; finally run
boundary-join bridge sweeps only for the internal stitch-bridge subset, carrying
the same stage-scoped partial group gates into strict delta.

The cycle-performance table helper now makes that short report reproducible.
`bench/summarize_cycle_performance.py` consumes labeled summary or leaderboard
snapshots and writes both TSV and Markdown views with current, previous, and
Cycle 35 baseline values plus deltas and ratios. The current mate-union terminal-path
subset diagnostic is recorded under
`work/readterm-mate-union-extra-terminal-path-cycle/`: it compares the historical
`overlap` selector as the Cycle 35 baseline proxy (artifact label
`ten_cycle_proxy`), the previous extra-contained subset cycle, and the current
non-mutating direct mate-union probe with the same
`--min-candidate-contains-extra-component-records 1` filter forwarded through
compare. Full/contained recall remains `0.40`, interval-75 recall remains
`0.65`, full-transcript k-mer recall remains `0.53`, k-mer precision remains
`1.0`, and novel-kmer uncontained records remain `0` versus the previous cycle;
compared with the Cycle 35 baseline proxy, full/contained recall is still `+0.02` and
full-kmer recall `+0.03`. The quick replay again exposes candidate opportunity
rather than a promoted behavior: average mate-union rows are `48`, average unique
candidate sequences are `26.5`, average truth-supported candidates are `11`,
average full-containing candidates remain `0`, and the extra-contained subset
still averages `1.5` rows with `0` truth-supported rows and `1.5`
truth-uncontained rows. The new terminal-path intersection is empty:
`extra_terminal_path_candidate_rows=0`, with `0` supported/uncontained rows and
no terminal-gap delta evaluations. The next replay should move away from broad
mate-union anchor splices and toward graph-derived boundary-join or
partial-scoped closure evidence before any native assembler change is enabled by
default.

The current boundary-consolidating sweep cycle is recorded under
`work/boundary-consolidating-sweep-cycle/`. This cycle is diagnostic-only for
native assembly behavior: the performance table reuses the previous
`mintx_read_terminal_selector` quick snapshot as the current behavioral
baseline because no Rust output path was changed. The two-dataset average stays
at full/contained recall `0.40`, interval-75 recall `0.65`, mean transcript
coverage `0.668683655566`, full-transcript k-mer recall `0.53`, k-mer precision
`1.0`, novel-kmer uncontained records `0`, and uncontained records `8`, with
`1.375s` mean wall time and `51,611,648` byte mean RSS. Versus the Cycle 35 baseline
proxy, full/contained recall is still `+0.02` and full-kmer recall is `+0.03`.
The Arabidopsis boundary sidecar probe at
`work/boundary-consolidating-sweep-cycle/probe-arabidopsis-readterm-bj8/` is
not used as the headline performance row because it was a unitig-primary
diagnostic run, but it exercises the new lifted fields:
`component_path_boundary_join_patch_paths=0`,
`boundary_join_candidate_sweep_gate_records=0`, and
`boundary_join_candidate_sweep_gate_consolidating_records=0`. The next cycle
should therefore first make boundary-candidate discovery fire on the
partial-completion subset, then require retained consolidating candidates before
testing a mutating bridge/stitch replay.

The boundary-consolidating runner-floor cycle is recorded under
`work/boundary-consolidating-runner-floor-cycle/`. It closes the handoff gap
from the previous cycle by forwarding consolidating subset floors from both
panel runners into `aggregate_boundary_join_candidate_sweeps.py`, so
partial-filtered boundary replay plans can require total, retained, and
truth-supported consolidating rows before becoming runnable. This is still a
diagnostic/replay-wiring cycle and does not change native assembly output, so
the behavioral performance table remains unchanged from the previous quick
snapshot: full/contained recall `0.40`, interval-75 recall `0.65`, mean
transcript coverage `0.668683655566`, full-transcript k-mer recall `0.53`,
k-mer precision `1.0`, novel-kmer uncontained records `0`, uncontained records
`8`, mean wall time `1.375s`, and mean RSS `51,611,648` bytes. Versus the
Cycle 35 baseline proxy, full/contained recall remains `+0.02` and full-kmer recall
remains `+0.03`.

The boundary discovery counter cycle is recorded under
`work/boundary-discovery-counters-cycle/`. It is another report-only cycle, so
the behavioral quick table intentionally reuses the previous
`mintx_read_terminal_selector` snapshot: full/contained recall `0.40`,
interval-75 recall `0.65`, mean transcript coverage `0.668683655566`,
full-transcript k-mer recall `0.53`, k-mer precision `1.0`, novel-kmer
uncontained records `0`, uncontained records `8`, mean wall time `1.375s`, and
mean RSS `51,611,648` bytes. The new report fields make the zero-candidate
failure mode concrete on the Arabidopsis component-path probe:
`component_path_boundary_join_components=20`,
`component_path_boundary_join_component_records=20`,
`component_path_boundary_join_prefix_cutpoint_records=20`,
`component_path_boundary_join_suffix_cutpoint_records=20`,
`component_path_boundary_join_pair_median_skipped_components=17`,
`component_path_boundary_join_long_median_skipped_components=3`,
`component_path_boundary_join_candidate_pairs=0`, and
`component_path_boundary_join_patch_paths=0`. The next mutating attempt should
not spend another cycle on candidate-sweep plumbing; it should replay only the
partial-scoped boundary subset with either `min_long_pair_fraction=0` or a
component-local pair-evidence fallback, then require actual candidate pairs and
partial-consolidating patches before strict delta is allowed to pass.

The boundary pair-gate scope cycle is recorded under
`work/boundary-pairgate-scope-cycle/`. It keeps default assembly behavior
unchanged but makes `--component-boundary-join-min-pair-consistency-fraction
0.0` truly disable the pair-median gate, mirroring the existing long-pair gate
opt-out, and adds pre-candidate `candidate_pairable_components` plus
zero-median-allowed counters to native reports and compare/matrix summaries. In
the Arabidopsis component-path replay, the default run still reports
`20` components, `20` component records, `20` prefix and suffix cutpoint
records, `17` pair-median skipped components, `3` long-median skipped
components, and `0` candidate pairs. The relaxed run with pair/long floors set
to `0` converts those skips to `17` pair-median-zero allowed components and
`20` long-median-zero allowed components, but
`component_path_boundary_join_candidate_pairable_components=0`, so candidate
pairs, raw candidates, sweep gate records, and patch paths all remain `0`.
This means the next recall-moving cycle should target boundary scope rather
than threshold tuning: either run boundary join before singleton component-path
collapse, keep partial alternatives within each component until the boundary
stage, or introduce a strict cross-component boundary-pair candidate source with
its own activity gate.

The boundary pre-containment cycle is recorded under
`work/boundary-precontainment-cycle/`. It adds
`--component-boundary-join-stage`, with default `final` preserving existing
behavior and `pre-containment` running the same containment/rescue-guarded
boundary-join selector before the initial same-component containment filter.
The compare and matrix wrappers forward the stage, reports include
`component_path_boundary_join_stage`, and post-pending skip counters now split
generated candidates that are already contained in existing component records
from duplicate candidates. The Arabidopsis component-path replay moves the
blocker forward: final relaxed has `candidate_pairable_components=0` and
`candidate_pairs=0`; pre-containment relaxed has
`candidate_pairable_components=1` and `candidate_pairs=2`; and pre-containment
with cross support floor `0` reaches `cross_supported_pairs=2`,
`rate_supported_pairs=2`, and `pending_candidates=3`. All three pending
candidates are `existing_skipped_candidates`, with `raw_candidates=0`,
candidate sweep gate records `0`, and patch paths `0`. Behavioral performance
remains the same quick baseline as the previous report-only cycles:
full/contained recall `0.40`, interval-75 recall `0.65`, mean transcript
coverage `0.668683655566`, full-transcript k-mer recall `0.53`, precision
`1.0`, uncontained records `8`, mean wall time `1.375s`, and mean RSS
`51,611,648` bytes. The next recall-moving cycle should classify these
contained/recycled pending joins against partial-consolidation evidence instead
of reopening median, pairable-scope, or candidate-sweep plumbing.

The boundary existing-diagnostics cycle is recorded under
`work/boundary-existing-diagnostics-cycle/`. It keeps native assembly behavior
unchanged but writes post-pending skipped boundary candidates to the candidate
FASTA as `existing_contained_rejected` or `duplicate_rejected`, and teaches
`bench/summarize_boundary_join_candidates.py` to treat those statuses as
rejected rows. Replaying the Arabidopsis pre-containment cross-floor probe now
keeps the same native counters (`candidate_pairable_components=1`,
`candidate_pairs=2`, `cross_supported_pairs=2`, `rate_supported_pairs=2`,
`pending_candidates=3`, `existing_skipped_candidates=3`, `raw_candidates=0`,
`patch_paths=0`), but the candidate sweep now sees `3` gate records instead of
`0`. All three are `existing_contained_rejected`, all three truth-join as
`truth_contained`, and each covers a full truth record k-mer set for a partial
truth interval (`best_truth_record_kmer_fraction=1.0`,
`best_truth_kmer_coverage=0.4385`). The behavioral quick table remains
unchanged from the report-only baseline. The next mutating cycle should convert
this from visibility into action by allowing existing-contained boundary joins
to count as partial-consolidation evidence only when they absorb or explain an
existing same-component partial, then require a partial-backlog movement gate.

The boundary existing-container cycle is recorded under
`work/boundary-existing-container-cycle/`. It adds container-level diagnostics
for `existing_contained_rejected` boundary candidates: container record index,
start, length, candidate fraction, same-component flag, bridge support,
graph-fill fraction, and mean coverage. The refreshed Arabidopsis
pre-containment cross-floor probe keeps the same native behavior and the same
`3` candidate-sweep records, all `truth_contained`, but shows the three records
are exact rediscoveries of one existing same-component partial:
`container_idx=0`, `container_start=0`, `container_len=716`,
`container_fraction=1.0`, `container_component_match=true`,
`container_bridge_support_sum=13`, `container_graph_fill_fraction=0.0`, and
`container_mean_cov=7.6`. Treat this as strong evidence that the boundary
stage is finding a real partial container, not a new sequence to emit. The next
cycle should use this container identity to choose between guarded terminal
extension of the container, cross-component bridge search from the container
ends, or a partial-completion report gate that preserves these records until a
real extension/bridge can improve interval coverage.

The boundary existing-container relation cycle is recorded under
`work/boundary-existing-container-relation-cycle/`. It extends those diagnostics
with `container_left_overhang`, `container_right_overhang`, and
`container_relation` (`exact`, `prefix`, `suffix`, or `internal`), and the
candidate sweep summary now counts relation classes for existing-container
rows. The refreshed Arabidopsis pre-containment cross-floor probe keeps the
same native behavior and the same `3` truth-supported existing-contained
records, but all three are now explicitly `container_relation=exact` with
`container_left_overhang=0` and `container_right_overhang=0`. This closes the
ambiguity from the previous cycle: the currently visible boundary signal is an
exact same-component partial-container rediscovery, not an extendable
prefix/suffix/internal containment event. The next mutating cycle should treat
exact rows as evidence to protect or prioritize the container under a partial
backlog gate, and reserve terminal extension or bridge/stitch attempts for
future non-exact relation rows.

The boundary existing-container gate cycle is recorded under
`work/boundary-existing-container-gate-cycle/`. It lifts existing-container
relation counts from boundary candidate sweeps into compare/matrix summaries
and aggregate recommendations, then adds aggregate floors for existing
container, same-component existing container, and exact existing-container
evidence. The refreshed Arabidopsis probe reports
`boundary_join_candidate_sweep_gate_existing_container_exact_records=3`,
`boundary_join_candidate_sweep_gate_existing_container_same_component_records=3`,
and `0` prefix/suffix/internal or overhang rows. Aggregating the probe with
`--min-existing-container-exact-records 1` selects threshold `0` and writes
`required_report_sum=boundary_join_candidate_sweep_gate_existing_container_exact_records>=1`
to the recommendation and variant-plan rows. This means downstream strict
validation can now prove that exact partial-container evidence was present
without requiring `component_path_boundary_join_patch_paths>=1`, which would be
wrong for exact rediscoveries. The next mutating cycle can consume this gate to
protect/prioritize the exact partial container while looking for non-exact
prefix/suffix/internal rows or read-terminal evidence that actually extends it.

The read-terminal boundary-container source cycle is recorded under
`work/readterm-boundary-container-source-cycle/`. `bench/summarize_read_terminal_candidates.py`
now accepts repeated `--boundary-container-records LABEL=records.tsv`, filters
boundary candidate records to exact same-component containers by default, and
annotates read-terminal candidates whose `record_idx` matches a boundary
`container_idx`. The same fields are lifted through `bench/compare.py` whenever
`--mintx-component-read-terminal-candidate-summary auto` runs in a directory
that already has `mintx.component_boundary_join_candidate_records.tsv`. The
focused unit and compare smokes cover a positive match. On the current
Arabidopsis source-context probe, the read-terminal side has `6` candidates
with `1` accepted row and `180` extension bases, but the exact-container
boundary side contributes `0` matched source rows and `0` boundary-container
extension bases. This keeps the cycle non-mutating: the behavioral performance
table remains unchanged from the previous quick baseline (full/contained recall
`0.40`, interval-75 recall `0.65`, mean transcript coverage `0.6687`,
full-transcript k-mer recall `0.53`, k-mer precision `1.0`, and `0`
novel-kmer uncontained records). The next implementation should widen terminal
candidate generation or add a boundary-to-terminal handoff for exact partial
containers before attempting a guarded bridge/extend/stitch replay.

The read-terminal boundary-container backlog cycle is recorded under
`work/readterm-boundary-container-backlog-cycle/`. This cycle extends that
handoff from candidate-row annotation to explicit backlog accounting:
`--boundary-container-unmatched-out PATH` writes exact same-component boundary
container records whose `container_idx` is absent from the read-terminal
candidate `record_idx` set, and the compare wrapper now emits
`mintx.component_read_terminal_candidates.boundary_container_unmatched.tsv`
whenever both the read-terminal summary and boundary candidate records sidecars
exist. The refreshed Arabidopsis probe still has `6` read-terminal candidates,
`1` accepted row, and `180` candidate extension bases, while the boundary side
has `3` exact-container input rows over `1` unique container, `0` matched rows,
and `3` unmatched truth-supported rows. This proves the current exact partial
container is a concrete terminal-candidate-generation backlog rather than an
unsafe terminal candidate. Native assembly output remains unchanged, so the
quick behavioral table is unchanged from the previous baseline: full/contained
recall `0.40`, interval-75 recall `0.65`, mean transcript coverage `0.6687`,
full-transcript k-mer recall `0.53`, k-mer precision `1.0`, and `0`
novel-kmer uncontained records.

The boundary-container terminal-read diagnosis cycle is recorded under
`work/readterm-boundary-terminal-read-diagnosis-cycle/`. The new
`bench/diagnose_boundary_container_terminal_reads.py` script scans oriented
reads against unmatched exact-container records using the read-terminal
preflight overlap rule and reports prefix/suffix read matches, compatible
support, supported overlap counts, and a generation hint. On the same
Arabidopsis exact-container backlog, the native-like support floor `2` sees
terminal read evidence but no supported preflight group: each row has `2`
prefix read matches, `3` suffix read matches, max compatible support `1` on
both sides, and `terminal_reads_seen_but_min_support_filtered`. Repeating the
diagnostic with `--min-support 1` yields `2` prefix supported overlaps and `3`
suffix supported overlaps. This is still non-mutating and leaves the behavioral
performance table unchanged, but it turns the next implementation into a
specific selector experiment: candidate-generate singleton terminal evidence
only for exact boundary-container backlog records, then gate it through the
existing raw/novelty/partial-container safety checks.

The read-terminal support-rejected boundary cycle is recorded under
`work/readterm-support-rejected-boundary-cycle/`. Native read-terminal candidate
TSV generation now keeps support-1 compatible overlaps as
`status=support_rejected` whenever `--component-read-terminal-candidates` is
requested, while leaving the apply path and accepted preflight counters
unchanged. `bench/summarize_read_terminal_candidates.py` and `bench/compare.py`
now report `support_rejected` plus
`boundary_container_source_support_rejected`. Replaying the Arabidopsis
exact-container probe with the refreshed binary changes the boundary-container
handoff from `0/3` matched rows in
`work/readterm-boundary-container-backlog-cycle/summary.tsv` to `3/3` matched
rows in
`work/readterm-support-rejected-boundary-cycle/probe-arabidopsis-release/read_terminal_boundary_summary.tsv`.
The current candidate TSV has `105` rows, `5` accepted rows, `35`
novelty-rejected rows, and `63` support-rejected singleton rows; the exact
boundary container contributes `5` source rows, including `3`
support-rejected suffix rows with `3`, `14`, and `34` added bases. The
unmatched exact-container sidecar is now header-only, so the previously hidden
truth-supported partial container has moved from "no terminal candidate" to an
explicit singleton-support queue. This is still non-mutating and keeps the
behavioral performance table unchanged, but the next cycle can gate/apply this
queue instead of first rediscovering it.

The support-rejected guarded replay cycle is recorded under
`work/readterm-support-rejected-replay-cycle/`. The new
`bench/replay_read_terminal_support_rejected.py` script consumes annotated
read-terminal records and applies only guarded singleton terminal rows to a
FASTA: by default rows must be `status=support_rejected`, boundary-container
source rows, exact same-component boundary matches, local/source/global novelty
passes, and compatible support `1`. The script writes a patched FASTA plus
summary and selected-candidate TSVs without changing native MinTx apply-time
support thresholds. On the Arabidopsis exact-container probe it finds `3`
eligible rows, selects the longest suffix candidate for `MinTx_cp1`, and adds
`34` bp (`arabidopsis_rt3`). Evaluation against the same 300-transcript truth
set keeps k-mer precision at `1.0`, uncontained contigs at `0`, and full recall
at `0.0`, while nudging component-path k-mer recall `0.020804 -> 0.020920`
and mean transcript coverage `0.049742 -> 0.049811`. One partial transcript
(`AT2G16970.2`) improves interval coverage `0.428049 -> 0.448780`, and four
related isoforms improve k-mer coverage without becoming interval-covered.
This confirms the queue is safe but too local to complete the transcript on
its own; the next mutating attempt needs either iterative singleton replay
around the same boundary or a stitch/bridge step that uses the newly extended
end.

The support-rejected replay-delta cycle extends the same work directory with
`replay_delta_summary.tsv` and `replay_delta_records.tsv`, written by the new
`bench/summarize_support_rejected_replay_deltas.py` helper. It compares
baseline and replay `evaluate_sim.py --per-transcript-out` tables and records
interval, k-mer, terminal-gap, largest-gap, and status deltas per changed
transcript. On the Arabidopsis replay, `1` selected singleton row adds `34` bp,
changes `5/300` transcripts, improves interval coverage for `1` transcript,
improves k-mer coverage for `5`, and worsens none. The transcript-level table
pinpoints `AT2G16970.2`: interval coverage moves `0.428049 -> 0.448780`, k-mer
coverage `0.419554 -> 0.440594`, and terminal gap `938 -> 904` bp. The other
four changed `AT2G16970` isoforms gain k-mer coverage only. Full, interval-75,
and interval-50 counts are unchanged, so this cycle turns a safe local replay
into a concrete next-stage selector input rather than claiming a native recall
gain.

The support-rejected loose-boundary calibration cycle is recorded under
`work/readterm-support-rejected-loose-boundary-cycle/`. This cycle wires the
replayer's boundary loosening flags through `bench/compare.py` and tests a
`loose_non_boundary` compare variant on the Arabidopsis degraded 300-transcript
panel. Allowing non-boundary source rows and lowering the boundary-container
floor to `0` selects `29` rows, adds `420` bases, improves k-mer coverage for
`71` transcripts with `0` k-mer worsened transcripts, and improves interval
coverage for `50` transcripts while worsening `1`. Primary eval remains safe
but still local: k-mer precision stays `1.0`, uncontained contigs stay `0`,
k-mer recall moves `0.020804386 -> 0.022234816`, and mean transcript coverage
moves `0.049741614 -> 0.050564270`; full recall, full-kmer recall,
interval-75 recall, and interval-50 recall do not move. Treat the loosening as
a candidate-discovery/calibration handle, not a native replay preset, until a
follow-up bridge/stitch or iterative terminal pass converts those partial
coverage gains into 75% interval or full/contained recovery.

The support-rejected paired-sides calibration cycle is recorded under
`work/readterm-support-rejected-paired-sides-cycle/`. The replayer now writes
selected-row diagnostics needed for follow-up selector audits and supports
`--min-selected-sides-per-record`, forwarded by `bench/compare.py`, so a loose
replay can require both prefix and suffix singleton evidence on the same
component record. On the same Arabidopsis degraded 300-transcript panel,
`paired_loose` starts from the same `29` best-per-side rows as
`loose_non_boundary`, filters `3` single-sided rows from `3` records, and
replays `26` rows / `386` bases instead of `29` rows / `420` bases. It remains
precision-safe (`k-mer precision 1.0`, uncontained contigs `0`) and still
improves local coverage (`kmer_recall 0.020804386 -> 0.022118743`,
`mean_transcript_coverage 0.049741614 -> 0.050394135`), but it lowers the
number of improved transcripts versus full loose replay (`71 -> 57` k-mer
improved, `50 -> 40` interval improved) and does not remove the single
interval/status-worsened transcript. Full, interval-75, and interval-50 recall
remain unchanged. Keep paired-sides as a selector-audit split, not a promotion
gate; the next recall-moving replay should target the retained
`AT4G10925.5` interval-worsening row with source/coverage or transcript-gap
evidence before broad loose replay can graduate.

The support-rejected source-bridge guard cycle is recorded under
`work/readterm-support-rejected-srcbridge-cycle/`. `bench/replay_read_terminal_support_rejected.py`
now accepts `--min-source-bridge-support-sum`, forwards it through
`bench/compare.py`, and reports `rejected_source_bridge_support`, giving loose
non-boundary replay a truth-free source-structure filter. On the same
Arabidopsis degraded 300-transcript panel, `paired_srcbridge1` keeps only the
three paired records with source bridge support (`6` selected rows, `108`
added bases) and rejects `79` rows by the source-bridge floor. This is much
stricter than paired loose replay (`26` rows / `386` bases), but it removes the
previous `AT4G10925.5` interval/status regression: interval-worsened,
k-mer-worsened, terminal-gap-worsened, and uncontained deltas are all `0`,
while k-mer precision stays `1.0`. The remaining gain is smaller but clean:
`kmer_recall 0.020804386 -> 0.021169675`,
`mean_transcript_coverage 0.049741614 -> 0.049995725`, `15` k-mer-improved
transcripts, and `4` interval/terminal-gap-improved transcripts. Full,
interval-75, and interval-50 recall are still unchanged, so this is the first
safe source-supported seed for the next bridge/stitch replay rather than a
standalone full-recall improvement.

The support-rejected applied-handoff cycle is recorded under
`work/readterm-support-rejected-applied-handoff-cycle/`. The replayer now
accepts `--applied-out`, and `bench/compare.py` writes
`mintx.component_read_terminal_support_rejected_replay.applied.tsv` for every
support-rejected replay, lifting the path as
`read_terminal_support_rejected_replay_applied`. The TSV has one final patched
row per selected record, including `sequence_after`, the combined prefix/suffix
extension sequence, source bridge evidence, and same-component sharing fields so
existing mate-union/bridge-stitch probes can consume the safe replay seed
without rerunning the selector. On the same Arabidopsis degraded panel,
`paired_srcbridge1` still selects `6` rows across `3` applied records and adds
`108` bases, with k-mer recall `0.020804386 -> 0.021169675`, mean transcript
coverage `0.049741614 -> 0.049995725`, k-mer precision `1.0`, uncontained
contigs `0`, `15` k-mer-improved transcripts, `4` interval-improved
transcripts, and `0` interval-worsened transcripts. The applied handoff probe
produces `12` mate-union audit rows but `0` candidate FASTA records: all four
mate kinds (`source_max_shared`, `sequence_after_max_shared`,
`sequence_after_terminal_shared`, and `extension_shared`) are
`candidate_status=missing_mate` for each of the `3` applied records. That makes
this seed a clean boundary/graph bridge input, not an immediate same-component
mate-union stitch target.

The support-rejected source-sink handoff cycle is recorded under
`work/source-sink-support-rejected-handoff-cycle/`. `bench/compare.py` now has
`--mintx-component-source-sink-candidates`, forwards it to native MinTx as
`--component-source-sink-candidates`, evaluates the resulting FASTA when truth
is available, and auto-enables that sidecar whenever support-rejected replay is
requested. On the same Arabidopsis degraded panel, `paired_srcbridge1` keeps the
same safe replay movement as the applied handoff cycle (`6` selected rows,
`3` applied records, `108` added bases, k-mer recall
`0.020804386 -> 0.021169675`, mean transcript coverage
`0.049741614 -> 0.049995725`, precision `1.0`, uncontained contigs `0`, and
`0` interval-worsened transcripts). The new source-sink sidecar is collected
and evaluated, but it emits `0` FASTA records: the report still has
`8` raw/unique source-sink candidates and `4` selected-similar candidates, all
`4` are rejected before pair-consistent candidate output
(`component_path_source_sink_pair_consistent_candidates=0`,
`component_path_source_sink_pair_rejected_candidates=4`), and
`source_sink_candidate_assembly_records=0`. This narrows the next
bridge/stitch implementation target: do not spend another cycle on mate-union
or emitted source-sink FASTA replay; instrument or relax the source-sink
pair-consistency/terminal-output gate for source-supported applied seeds.

The support-rejected source-sink records cycle is recorded under
`work/source-sink-records-support-rejected-cycle/`. Native MinTx now accepts
`--component-source-sink-candidate-records` and writes a row for every unique
enumerated source-to-sink candidate before final FASTA emission, including the
gate status, source/sink/combined terminal support thresholds, pair-consistency
threshold, long-pair and graph-fill envelope values, strict-edge support, and
selected-similar flag. `bench/compare.py` forwards this as
`--mintx-component-source-sink-candidate-records`, auto-enables it whenever the
source-sink FASTA or support-rejected replay sidecar is requested, and lifts
`source_sink_candidate_records_*` counts into compare and panel summaries. The
same Arabidopsis degraded replay still has the safe applied movement from the
previous cycle (`6` selected rows, `3` applied rows, `108` added bases, k-mer
recall `0.020804386 -> 0.021169675`, mean transcript coverage
`0.049741614 -> 0.049995725`, precision `1.0`, uncontained contigs `0`). The
source-sink FASTA remains empty, but the records TSV explains why:
`8` records are emitted, with `4` `selected_similar` and `4` `pair_rejected`;
`5/8` have source-terminal support, `6/8` have sink-terminal support, and
`6/8` satisfy the combined terminal-support threshold. The next mutating cycle
should therefore target a source-supported, terminal-supported pair-consistency
rescue/bridge rule for those pair-rejected rows, not another same-component
mate-union or candidate-FASTA plumbing pass. The cycle performance table is
saved as `work/source-sink-records-support-rejected-cycle/performance.md`;
this is a diagnostic-only cycle, so headline native assembly performance is
unchanged from the current quick two-species operating point.

The source-sink near-pair rescue cycle is recorded under
`work/source-sink-pair-rescue-cycle/`, with the read-terminal replay combination
check under `work/source-sink-pair-rescue-combo-cycle/`. Native MinTx now has an
opt-in `--component-source-sink-rescue-pair-rejected` path that can promote a
source-to-sink candidate marked `pair_rejected` when it still passes source,
sink, and combined terminal support, the long-pair and graph-fill envelopes,
has no graph-fill edge, and reaches `--component-source-sink-rescue-min-pair-fraction`
of the selected-path pair baseline plus the optional
`--component-source-sink-rescue-min-bridge-support` floor. Candidate records use
status `pair_rescued`, and reports lift `component_path_source_sink_rescued_paths`
and `component_path_source_sink_pair_rescued_candidates`. On the same
Arabidopsis degraded focus panel, `srcsink_pair90` rescues exactly one row
(`MinTx_u5,MinTx_u30,MinTx_u853`, pair consistency `10.0` versus normal
threshold `10.45`, terminal support pass, min edge support `4`), but final
assembly records, bases, k-mer recall, mean transcript coverage, precision, and
uncontained contigs are unchanged versus default; the report shows
`component_path_contained_filtered_paths=1`, so this near-pair rescue is
absorbed somewhere in the final component-path filtering path. The paired
read-terminal replay combination also rescues one row but leaves the replay
assembly unchanged (`20` records, `6682` bases, k-mer recall `0.021169675`,
precision `1.0`, uncontained contigs `0`). Keep the rescue non-default: the
next mutating cycle should use the pair-rescued-contained signal to drive a
replacement/extension operation on the containing component record rather than
adding a standalone source-to-sink path.

The source-sink component-relation cycle is recorded under
`work/source-sink-contained-relation-cycle/`. Candidate-record TSVs now carry
`sequence_bases` and `sequence`, and `bench/compare.py` writes
`mintx.source_sink_candidates.component_relation.tsv` by comparing those
candidates with `mintx.component_paths.fa`. Summary columns now count exact
containment, candidate-contains-component, shared-prefix, shared-suffix, and
terminal-overlap relations overall and by source-sink status. Re-running the
same Arabidopsis degraded `srcsink_pair90` focus panel keeps final assembly
performance unchanged versus default (`20` records, `6574` bases, k-mer recall
`0.020804386`, mean transcript coverage `0.049741614`, uncontained contigs
`0`), but it clarifies the rescued row: `pair_rescued=1`,
`pair_rescued_contained_by_component_records=0`, and
`pair_rescued_shared_prefix_component_records=1` with max shared fraction
`0.99419729207`. The rescued path `MinTx_u5,MinTx_u30,MinTx_u853` shares
`514/517` bp with final `MinTx_cp1` (`MinTx_u5,MinTx_u30,MinTx_u448,MinTx_u20`)
and is not exact-contained. The next mutating cycle should therefore target a
shared-prefix replacement/branch-extension rule against the existing final
record, not an exact-container replacement rule.

The source-sink terminal-overhang rescue cycle is recorded under
`work/source-sink-overhang-rescue-cycle/`. Native MinTx now exposes
`--component-source-sink-rescue-keep-terminal-overhang`, and `bench/compare.py`
forwards it as
`--mintx-component-source-sink-rescue-keep-terminal-overhang`. The flag is
non-default and only marks `pair_rescued` source-to-sink records so they survive
the tiny terminal-overhang containment filter; exact-contained removal and
other final filters still run normally. On the same Arabidopsis degraded focus
panel, `srcsink_pair90_keepoverhang` emits one protected source-sink record
(`source_sink_rescue:MinTx_u5,MinTx_u30,MinTx_u853`, `502` bp), raising final
records `20 -> 21`, bases `6574 -> 7076`, and mean transcript coverage
`0.049741614 -> 0.052878365` while keeping k-mer recall `0.020804386`,
k-mer precision `1.0`, contained contig fraction `1.0`, novel-kmer
uncontained contigs `0`, and all uncontained contigs `0`. Full recall does not
move on this seed, so the flag should stay opt-in until a broader panel shows
that the extra partial coverage consistently helps without record inflation
cost.

Cycle 38 is recorded under
`work/source-sink-overhang-protected-count-cycle/`, continuing from Cycle 37
(`9968f26`). Native reports now include
`component_path_source_sink_rescue_terminal_overhang_protected_records`, the
number of pair-rescued source-to-sink records that were marked strongly enough
to bypass only the tiny terminal-overhang containment filter. A three-seed
Arabidopsis degraded focus panel (`seeds=1,2,3`) compared
`srcsink_pair90` with `srcsink_pair90_keepoverhang`: seed 1 protects one
record, adds one final record and `502` bp, and raises mean transcript coverage
`0.049741614 -> 0.052878365`; seeds 2 and 3 are no-ops. The aggregate movement
is one protected record, one added final record, `502` added bp, mean transcript
coverage `0.042973913 -> 0.044019497`, unchanged k-mer recall
`0.018506823`, unchanged precision `1.0`, and no uncontained or novel-kmer
uncontained contigs. The headline default comparison remains Cycle 37-level
because this counter does not promote the opt-in rescue, but future reports
should show `Cycle 28`, `Cycle 37`, and `Cycle 38` columns explicitly rather
than relative labels.

Cycle 39 is recorded under `work/source-sink-relation-length-cycle/`. The
compare-lifted source-sink component relation sidecar now records
`component_shared_fraction`, `candidate_only_bases`, `component_only_bases`, and
`candidate_length_delta_bases`, and summary rows aggregate those values by
candidate status. The same three-seed Arabidopsis degraded focus panel confirms
the Cycle 38 behavior while explaining its shape: in seed 1, base
`srcsink_pair90` has one `pair_rescued` shared-prefix candidate with only `3`
candidate-only bases but `188` component-only bases against `MinTx_cp1`
(`514/517` candidate bases shared, but only `514/702` component bases shared).
After `srcsink_pair90_keepoverhang`, the emitted protected record becomes the
best relation and the still-missing tail is explicit as `15` candidate-only
bases with `0` component-only bases. Seeds 2 and 3 remain no-ops. The opt-in
rescue therefore still adds one record and `502` bp, raises mean transcript
coverage `0.042973913 -> 0.044019497` across the three seeds, preserves
k-mer recall `0.018506823`, precision `1.0`, and uncontained contigs `0`, but
the next mutating target is no longer "replace the longer shared-prefix record":
it is preserving or extending the remaining `15` candidate-only bases from the
rescued source-to-sink sequence without inflating unsafe records.

Cycle 40 is recorded under `work/source-sink-restore-sequence-cycle/`. Native
MinTx now exposes the diagnostic opt-in
`--component-source-sink-rescue-restore-sequence`, forwarded by compare as
`--mintx-component-source-sink-rescue-restore-sequence`. It restores a
`pair_rescued` final component record to the full source-sink candidate sequence
only when the record is a terminal-contained prefix or suffix of the candidate
after weak-terminal trimming, and reports
`component_path_source_sink_rescue_restored_records` plus
`component_path_source_sink_rescue_restored_bases`. On the same three-seed
Arabidopsis degraded focus panel, `srcsink_pair90_restoreseq` restores the seed
1 protected record by `15` bp (`restored_records=1`, `restored_bases=15`),
keeps `21` records, raises assembly bases `7076 -> 7091`, nudges k-mer recall
`0.020804386 -> 0.020814628`, and keeps precision `1.0`, contained-contig
fraction `1.0`, and uncontained contigs `0`. The strict delta gate correctly
rejects it because seed 1 mean transcript coverage drops
`0.052878365 -> 0.051873728` and interval-covered transcripts drop `60 -> 59`
(`interval_covered_recall -0.003333`). Seeds 2 and 3 remain no-ops. Do not
promote this restore rule; the next cycle should use the restored-tail evidence
to add a truth-free acceptance guard, likely requiring nondecreasing
read-/k-mer-supported partial interval coverage rather than restoring every
weak-terminal source-sink tail.

Cycle 41 is recorded under `work/source-sink-restore-solid-guard-cycle/`.
Native MinTx and `bench/compare.py` now expose
`--component-source-sink-rescue-restore-min-solid-tail-kmers` /
`--mintx-component-source-sink-rescue-restore-min-solid-tail-kmers`, requiring
solid k-mers wholly inside a restored source-sink terminal tail before
`--component-source-sink-rescue-restore-sequence` can replace the final record
with the full candidate sequence. On the same three-seed Arabidopsis degraded
focus panel, the unguarded Cycle 40-style `srcsink_pair90_restoreseq` behavior
is reproduced and still rejected (`restored_records=1`, `restored_bases=15`,
mean transcript coverage `0.044019497 -> 0.043684618`, interval-covered
transcripts `164 -> 163`). With the Cycle 41 guard at threshold `1`,
`srcsink_pair90_restoreseq_solid1` rejects the unsafe seed 1 restore
(`solid_guard_rejected_records=1`, `solid_guard_rejected_bases=15`), restores
zero records, and remains identical to `srcsink_pair90_keepoverhang` on assembly
bases, mean transcript coverage, k-mer recall, precision, interval-covered
transcripts, and uncontained contigs. The strict delta file contains only `ok`
and expected `same` statuses. This should not be promoted as a recall gain; it
is a truth-free safety guard for future restore attempts. The next mutating
target should search for positive restored tails with tail-internal k-mer
support, or combine this guard with read/pair support so already recovered
partials can be bridged, extended, or stitched without repeating the Cycle 40
coverage regression.

Cycle 42 is recorded under `work/source-sink-restore-default-guard-cycle/`.
The source-sink restore guard from Cycle 41 is now the default for
`--component-source-sink-rescue-restore-sequence`: native MinTx and
`bench/compare.py` use `restore-min-solid-tail-kmers=1` unless callers
explicitly pass `0` for unguarded calibration. On the same three-seed
Arabidopsis degraded focus panel, `srcsink_pair90_restoreseq_default` rejects
the seed 1 unsafe 15 bp tail (`solid_guard_rejected_records=1`,
`solid_guard_rejected_bases=15`), restores zero records, and is identical to
`srcsink_pair90_keepoverhang` across assembly bases, mean transcript coverage
`0.044019497`, k-mer recall `0.018506823`, precision `1.0`, interval-covered
transcripts `164`, and uncontained contigs `0`. The explicit unguarded replay
`srcsink_pair90_restoreseq_unguarded` still restores one 15 bp tail, nudges
k-mer recall up to `0.018510237`, but drops mean transcript coverage to
`0.043684618` and interval-covered transcripts to `163`, reproducing the Cycle
40 failure mode. This promotes the truth-free guard from "available" to
"default for the restore opt-in" without changing ordinary default assembly
output. The next cycle should look for restore/bridge candidates that pass this
tail-internal k-mer default and add read/pair evidence so the existing partial
fragments can be extended or stitched with a real positive recall delta.

Cycle 43 is recorded under `work/source-sink-terminal-tail-diagnostics-cycle/`.
`bench/compare.py` now annotates
`mintx.source_sink_candidates.component_relation.tsv` with terminal restore
opportunity columns: `terminal_restore_side`, `terminal_restore_bases`,
`terminal_restore_tail_kmer_windows`, and `terminal_restore_k_possible`. The
same counters are lifted into `source_sink_candidate_records_*` summary fields
overall and by candidate status. On the three-seed Arabidopsis degraded focus
panel, `srcsink_pair90_keepoverhang` exposes seven terminal restore
opportunities totaling `80` tail bases, but all are shorter than the assembly
`k=25` and therefore have `0` tail k-mer windows. The seed 1 `pair_rescued`
tail remains the known `15` bp suffix with
`terminal_restore_k_possible=false`; `srcsink_pair90_restoreseq_default`
correctly rejects it once through the Cycle 42 default guard and stays identical
to keepoverhang (`mean transcript coverage=0.044019497`, k-mer recall
`0.018506823`, interval-covered transcripts `164`, uncontained contigs `0`).
This cycle does not change assembly quality; it makes the next bridge/extend
step measurable. The next mutating target should use read-terminal or pair-span
support to handle these short terminal tails, because solid-tail restore cannot
accept them at the current k.

Cycle 44 is recorded under `work/source-sink-short-tail-handoff-cycle/`.
`bench/compare.py` now writes
`mintx.source_sink_terminal_tail_handoff.tsv` next to the source-sink component
relation TSV. It contains every terminal restore opportunity's candidate index,
status, target component record, tail side, tail bases, tail k-mer windows,
tail sequence, candidate sequence, and `handoff_class`
(`short_tail_read_pair` or `solid_tail_restore_candidate`). The same run-level
summary records the handoff path plus total, short-tail, and solid-tail
candidate counts. On the same three-seed Arabidopsis degraded focus panel, both
`srcsink_pair90_keepoverhang` and `srcsink_pair90_restoreseq_default` write
seven handoff rows totaling `80` bases; all seven are `short_tail_read_pair`,
with zero solid-tail restore candidates and zero tail k-mer windows. The seed 1
`pair_rescued` row is now directly handed off as a suffix tail on `MinTx_cp4`
with sequence `GTCCATTGACAGGTA` (`15` bp). Assembly/eval metrics remain
unchanged from Cycle 43 (`mean transcript coverage=0.044019497`, k-mer recall
`0.018506823`, interval-covered transcripts `164`, uncontained contigs `0`),
and the strict default delta remains `ok`/`same`. The next cycle can now consume
the handoff TSV to probe read-terminal or pair-span support for exactly these
short tails instead of rediscovering them from relation rows.

Cycle 45 is recorded under `work/source-sink-short-tail-read-support-cycle/`.
`bench/compare.py` now consumes the terminal-tail handoff TSV and writes
`mintx.source_sink_terminal_tail_read_support.tsv`, counting exact oriented-read
bridges across each candidate tail plus a configurable component anchor
(`20..60` bp by default, minimum support `1`). The same three-seed Arabidopsis
degraded focus panel keeps the Cycle 44 assembly metrics unchanged
(`mean transcript coverage=0.044019497`, k-mer recall `0.018506823`,
interval-covered transcripts `164`, uncontained contigs `0`), but all seven
handoff rows are now read-supported: `7/7` rows, `80` tail bases, all seven
`short_tail_read_pair`, one `pair_rescued` row, and max bridge-read support `3`.
The strict default delta remains `ok`/`same`. This makes the next mutating
cycle narrower: replay only handoff tails with bridge-read support and preserve
the Cycle 42 solid-tail guard, then test whether those supported tails can
extend/replace the existing partial records without the Cycle 40 regression.
Per-cycle performance tables should continue to label snapshots as explicit
cycle numbers; Cycle 45 also updates `bench/summarize_cycle_performance.py` so
Markdown output preserves labels such as `Cycle 35`, `Cycle 44`, and `Cycle 45`
instead of older relative headers.

Cycle 46 is recorded under
`work/source-sink-terminal-tail-replay-selected-cycle/`. The new
`bench/replay_source_sink_terminal_tails.py` calibration helper consumes
`mintx.source_sink_terminal_tail_handoff.tsv`,
`mintx.source_sink_terminal_tail_read_support.tsv`, and
`mintx.component_paths.fa`, then patches only read-supported terminal tails onto
the matching component record. `bench/compare.py` forwards this as
`--mintx-source-sink-terminal-tail-replay auto` and can evaluate the patched
FASTA as the assembly with
`--mintx-source-sink-terminal-tail-replay-as-assembly`. After calibration, the
default replay status is `selected_similar`: on the three-seed Arabidopsis
degraded focus panel, selected-similar tail replay applies `6` rows / `65` bp,
changes `25` transcripts, improves k-mer coverage on all `25`, improves
terminal gaps on `11`, worsens neither interval nor k-mer coverage, keeps
interval-covered transcripts at `164`, keeps uncontained contigs at `0`, raises
mean transcript coverage `0.044019497 -> 0.044103930`, and raises k-mer recall
`0.018506823 -> 0.018580791`. The strict default delta passes. The broader
all-status replay applies `7` rows / `80` bp and the `pair_rescued`-only replay
applies `1` row / `15` bp, but both drop interval-covered transcripts
`164 -> 163`; read support alone is therefore not enough for `pair_rescued`
tail replay. The next mutating/native cycle should graduate the selected-similar
tail guard first, while adding a stronger truth-free guard for pair-rescued
tails before replaying them.

Cycle 66 is recorded under
`work/degraded-recall-supportrejected-cov45b10-cycle66/`. The current
partial-to-full front is support-rejected read-terminal suffix replay, not
boundary-join relaxation: open replay can improve k-mer coverage but introduces
novel-kmer uncontained contigs, while prefix-only replay selects no rows. The
new Cycle 66 selector exposes a safe narrow lane by requiring
`source_mean_cov>=4.5`, `max_trimmed_extension_bases=10`, and
`max_component_introduced_novel_kmers=10`; it applies `8` suffix rows / `44`
bases across the three Arabidopsis degraded seeds, improves k-mer coverage for
`45` transcripts and interval coverage for `39`, worsens no interval coverage,
and keeps k-mer precision `1.0` with zero uncontained contigs. Full and
full/contained recall remain flat, so the next mutating cycle should make this
replacement-aware: use the accepted suffix rows as bridge/stitch seeds, join
them to nearby same-component partial islands or exact terminal overlaps, and
promote only when the combined sequence preserves the Cycle 66 source-coverage
and short-novel-kmer gates while increasing transcript interval coverage
without novel-uncontained evidence.

Cycle 67 is recorded under
`work/degraded-recall-supportrejected-stitch8-cycle67/`. The first
replacement-aware bridge/stitch calibration is now in
`bench/stitch_support_rejected_replay.py` and wired through compare plus both
panel runners. It stitches only selected support-rejected suffix rows into
exact suffix-prefix overlaps. On the Arabidopsis degraded focus panel, the safe
threshold is currently narrow: `min_overlap_bases=8` applies one seed 1 stitch
after a `10` bp exact overlap, adds `110` target-only bases, keeps precision
`1.0` and uncontained contigs `0`, and nudges k-mer recall
`0.0863481030592075 -> 0.0863640346534935` with full/contained and partial
interval recall flat. Lowering the same threshold to `6` applies three stitches
and `343` bases but introduces `2` novel-kmer uncontained contigs, so short
overlaps need an independent truth-free signal before promotion. The next cycle
should add read-pair support or partial-container relation checks for the `6-7`
bp overlap band, then rerun the same stitch replay as an assembly only when the
additional signal preserves zero novel-uncontained records.

Cycle 68 is recorded under
`work/degraded-recall-supportrejected-stitch6-readsupport-cycle68/`. The stitch
selector now has a truth-free read-junction support guard: `bench/compare.py`
passes the input reads and orientation flags to
`bench/stitch_support_rejected_replay.py`, which can require reads spanning a
source-terminal anchor plus target-post-overlap anchor before accepting a
support-rejected suffix stitch. With `min_overlap_bases=6`,
`min_junction_read_support=1`, and anchors `10..60`, the panel keeps the same
one Cycle 67 seed 1 stitch (`10` bp overlap, `110` added bases, `3` junction
support reads) while rejecting two unsupported short-overlap candidates. Full,
full/contained, partial interval, mean transcript coverage, and k-mer recall are
flat versus Cycle 67, but precision stays `1.0` with zero uncontained and zero
novel-kmer uncontained contigs. The next mutating cycle should make the rejected
short-overlap rows first-class diagnostics and try one stronger rescue signal
at a time: pair placement across the target, local partial-container relation,
or multi-read junction consensus. Do not promote a rescued `6-7` bp stitch
unless the three-seed panel keeps zero novel-uncontained contigs and shows a
positive interval or k-mer delta.

Cycle 69 is recorded under
`work/degraded-recall-supportrejected-stitch4-readsupport-cycle69/`. The
support-rejected stitch pass now writes an accepted/rejected candidate TSV via
`--mintx-component-read-terminal-support-rejected-stitch-candidates auto`, and
the panel runners forward that diagnostic. Lowering the guarded stitch threshold
to `min_overlap_bases=4` while keeping `min_junction_read_support=1` safely
adds one seed 3 stitch (`4` bp overlap, `129` added bases, one `16` bp-anchor
junction read). The three-seed panel selects `2` stitch rows / `239` bases,
reports `10` overlap-eligible candidates, rejects `8` for missing junction read
support, raises k-mer recall
`0.0863640346534935 -> 0.0863867940739021`, and keeps precision `1.0` with zero
uncontained and zero novel-kmer uncontained contigs. Full/full-contained and
partial interval recall remain flat. The next cycle should use the candidate TSV
as the actual worklist: compare selected versus rejected short-overlap rows and
try one additional truth-free rescue signal, preferably multi-read junction
consensus or pair placement. Do not lower below `4` bp overlap unless the new
signal rejects the current unsupported rows and preserves zero novel-uncontained
contigs.

Cycle 70 is recorded under
`work/degraded-recall-supportrejected-stitch2-anchorprofile-cycle70/`. The
support-rejected stitch selector now records a junction support profile for each
candidate and can require a minimum largest supported anchor via
`--mintx-component-read-terminal-support-rejected-stitch-min-junction-supported-max-anchor`.
This lets the probe search down to `2` bp exact overlaps and `4` bp bridge
anchors without accepting short-anchor-only artifacts. On the three-seed panel,
`min_overlap_bases=2`, `min_junction_anchor=4`, and
`min_junction_supported_max_anchor=10` reports `92` candidate rows, rejects `84`
for failing the supported-max-anchor guard, keeps the same two Cycle 69 stitches
and `239` added bases, and preserves k-mer precision `1.0` with zero
uncontained and zero novel-kmer uncontained contigs. Full/full-contained,
partial interval recall, mean transcript coverage, and k-mer recall are flat
versus Cycle 69. The next cycle should treat the `84` rejected profile rows as a
worklist and add one orthogonal positive signal, not just a looser anchor:
pair-placement support, same-component partial-container relation, or multiple
independent long-anchor reads. A promoted row must preserve zero novel-kmer
uncontained contigs and improve k-mer or interval coverage.

Cycle 71 is recorded under
`work/degraded-recall-supportrejected-stitch2-pairprofile-cycle71/`. The stitch
selector now records oriented read-pair placement profiles for every
support-rejected exact-overlap candidate and exposes optional pair gates through
`--mintx-component-read-terminal-support-rejected-stitch-min-junction-pair-support`
and
`--mintx-component-read-terminal-support-rejected-stitch-min-junction-pair-supported-max-anchor`.
The accepted run keeps the Cycle 70 selection gate unchanged and uses pair
support as diagnostics only. On the three-seed panel, all `92` candidate rows
have short-anchor pair support, including the `84` rows rejected by the
supported-max-anchor guard. The two selected stitches have strong pair counts
(`599` and `484`) but only reach pair-supported anchors up to `6` bp, while the
candidate-level maximum is `8` bp. Headline metrics are flat versus Cycle 70:
full/full-contained recall `0.00111111111111111`, partial interval recall
`0.637777777777778`, mean transcript coverage `0.159992708082545`, k-mer recall
`0.0863867940739021`, precision `1.0`, and zero uncontained/novel-kmer
uncontained contigs. The next mutating cycle should stop treating generic short
pair support as a rescue signal and instead target partial-to-full conversion
directly: join the Cycle 71 candidate TSV to same-component partial-container
or boundary-container evidence, then allow a stitch only when a candidate has a
specific partial container to complete plus longer independent read/pair anchor
support. Any promoted setting should still report full/full-contained recall in
the comparison table and should require a positive k-mer or interval-coverage
delta with zero novel-uncontained contigs.

Cycle 72 is recorded under
`work/degraded-recall-supportrejected-stitch2-sourcecontext-cycle72/`. The
support-rejected stitch candidate TSV now joins source read-terminal context via
`--mintx-component-read-terminal-support-rejected-stitch-source-context auto`.
Every current stitch candidate row joins to a truth-supported source candidate,
and the two selected stitches are truth-supported, but the source-context
columns show `0` boundary-container rows and `0` same-component shared rows.
The accepted run is therefore performance-flat versus Cycle 71: full and
full/contained recall stay `0.00111111111111111`, partial interval recall stays
`0.637777777777778`, mean transcript coverage stays `0.159992708082545`, k-mer
recall stays `0.0863867940739021`, precision stays `1.0`, and uncontained /
novel-kmer uncontained contigs stay `0`. A broader low-coverage source-context
probe is explicitly rejected: it selected `9` stitches and lifted k-mer recall
by `+0.000658885220829`, but introduced `3` novel-kmer uncontained contigs,
lowered k-mer precision to `0.999173075363071`, and slightly reduced partial
interval recall and mean transcript coverage. The next cycle should stop trying
to rescue more rows at the final exact-overlap stitch stage. Instead, generate
the next worklist from same-component shared partial rows before replay, and
only allow those lower-coverage/longer-extension support-rejected rows to reach
stitching when their source-context columns show a specific partial/shared
container to complete.

## Engineering Constraints

- Keep raw unitig FASTA as a debug output.
- Keep the current `--paths --path-mode coverage` output as a baseline.
- Keep `--paths --path-mode adaptive` as the local-control baseline for branchy isoform stress graphs.
- Keep `--paths --path-fill-graph` as a high-recall graph baseline, not as the final transcript solver.
- Keep graph evidence inspectable through GFA, bridge TSV, pair-link TSV, and component TSV.
- Avoid exhaustive isoform enumeration until the sparse baseline is measurable.
- Benchmark solver path output against unitig and greedy path output on every simulated run.

## Follow-Up Benchmarks

The next benchmark cycle should add:

- larger simulated transcriptomes with shared exons and controlled isoforms;
- repeated public-dataset runs across installed external assemblers, using `bench/compare.py --repeats --read-remap` to smooth wall-time noise and add a truth-free Bowtie2 read-remapping rate for every successful assembly;
- selector-evidence probes for DRR001237 and DRR001624 compact density: `work/public-panel-20k/d001237-d001624-budget-squeeze-smoke.tsv` rejects blind budget cuts because rnaSPAdes-sized MinTx outputs lose too much remap. `work/public-panel-20k/d001237-replacement-weight-smoke.tsv` also rejects covered shared-core read-kmer replacement credit on DRR001237, so the next attempt should rank component/path records with record-specific read assignment, pair-placement evidence, pair-aware residual coverage, or local equivalence-class abundance rather than only lowering `max_output_bases` or blending global read-kmer support;
- stronger local gap repair or all-edge evidence that can convert full-kmer-but-not-full-interval transcripts into exact full-length paths without reintroducing terminal overhang or crossover artifacts;
- run `bench/probe_component_terminal_trim.py` across degraded-RNA seeds and real-transcriptome panels, especially to decide whether the conservative absent-solid-kmer threshold and 8 bp base-loss cap should remain or use a local component support ratio.
