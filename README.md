# MinTx

**MinTx** is pronounced **min-tex**. It is an experimental de novo short-read transcriptome assembler focused on low memory use, fast iteration, and measurable progress toward sparse transcript reconstruction.

The current codebase is an MVP for benchmarking the core data path:

1. count k-mers from FASTA/FASTQ input;
2. retain solid k-mers;
3. store solid k-mers as a compact sorted vector;
4. build directed de Bruijn unitigs without retaining reads in memory;
5. optionally stream reads back over unitigs using a compact sorted k-mer-to-unitig index to collect bridge support;
6. optionally emit a sparse bridge-supported transcript path cover;
7. optionally emit high-confidence junction contigs for diagnostic union experiments.

This is not yet a SOTA assembler. The project is structured so the implementation can be improved and benchmarked against Trinity, rnaSPAdes, RNA-Bloom, and TransLiG. The comparison harness supports native TransLiG binaries through `--translig-bin` and a Docker/Podman wrapper in `bench/run_translig_container.sh`.

## Build

```bash
cargo build --release
```

## Smoke Test

```bash
target/release/mintx simulate -o work/sim --transcripts 32 --fragments 10000 --read-len 100
target/release/mintx assemble -1 work/sim_1.fq -2 work/sim_2.fq --revcomp-right -k 25 -m 4 -l 150 \
  --counter bucket --buckets 256 --minimizer-len 12 \
  -o work/mintx.fa --report work/mintx.report.tsv \
  --gfa work/mintx.gfa --bridges work/mintx.bridges.tsv \
  --paths work/mintx.paths.fa --path-mode coverage
```

## Swiss-Prot Evidence

Swiss-Prot support is currently opt-in and diagnostic. `--swissprot-guide
annotate` prepares a Swiss-Prot FASTA in the shared MinTx DB cache, builds a
DIAMOND database, and writes BLASTX outfmt6 evidence for the primary `--output`
FASTA without changing assembly selection.

```bash
target/release/mintx db ensure swissprot

target/release/mintx assemble -1 reads_1.fq -2 reads_2.fq --revcomp-right \
  -o work/mintx.fa --report work/mintx.report.tsv \
  --swissprot-guide annotate \
  --swissprot-evidence-out work/mintx.swissprot.tsv \
  --swissprot-candidate-fasta terminal_bridges=work/terminal_bridge_candidates.fa \
  --swissprot-candidate-summary work/mintx.swissprot.candidates.tsv

target/release/mintx swissprot annotate \
  --query work/mintx.fa \
  --candidate-fasta read_terminal=work/mintx.component_read_terminal_candidates.fa \
  --candidate-summary work/mintx.read_terminal.swissprot.candidates.tsv
```

The default DB location is `MINTX_DB_DIR` when set, otherwise the XDG cache or
`~/.cache/mintx/db`. If `uniprot_sprot.fasta.gz` is missing and Swiss-Prot
guidance is enabled, MinTx downloads it with a shared lock so concurrent
processes do not corrupt the cache. Stale locks from dead same-host processes
are recovered, lock symlinks are rejected, and simultaneous stale-lock cleanup
is treated as a benign race so multiple jobs can converge on the same cached
file. Use `--no-auto-download-db` for offline runs, `--db-dir` for a
project-local cache, or `--swissprot-fasta` to point at an existing FASTA. When
`--component-boundary-join-candidates` or
`--component-source-sink-candidates` writes a non-empty FASTA, annotate mode
also writes a `.swissprot.tsv` sidecar for that candidate FASTA. Repeated
`--swissprot-candidate-fasta LABEL=PATH` arguments can annotate additional
bench-materialized candidate FASTAs with the same DB and DIAMOND run. When
candidate annotations are present, MinTx also writes a compact candidate
summary sidecar by default, or to `--swissprot-candidate-summary`. That TSV
groups BLASTX HSPs by candidate record and UniProt accession, reporting top-hit
ambiguity, bitscore margin, query/protein span, frame consistency, monotonic
protein coordinates, and a `protein_guidance_class` for later rank/rescue
calibration. `--swissprot-top-hit-min-bitscore-margin` controls the ambiguity
margin.

Terminal pair-window diagnostics preserve the originating terminal target state
as `target_status`; mate-sequence and mate-chain candidate TSV/FASTA outputs
carry the joined `target_statuses` lineage. This lets protein-guided
calibration focus on candidates derived from residual full-status terminal gaps
without mixing them with ordinary partial targets.
When summarizing Swiss-Prot candidate hits, pass
`--mate-chain-records LABEL=PATH` to
`bench/summarize_swissprot_candidate_summary.py` to join mate-chain status,
source-candidate count, overlap, chain length, compaction, and
`target_statuses` into the calibration records. Joined fields use the
`mate_chain_` prefix, including `mate_chain_full_status` for full-status
terminal-gap candidates.
`bench/probe_partial_terminal_mate_chain_bridges.py` can then consume those
records with `--swissprot-candidate-records LABEL=PATH`. It annotates bridge
candidate source/target endpoints with `source_swissprot_*` and
`target_swissprot_*` fields and reports protein-supported full-status
no-local-walk counters. Use `--swissprot-protein-class` and
`--swissprot-min-top-query-cover-fraction` to define the diagnostic
protein-supported set before enabling any rescue policy.

Use `bench/summarize_swissprot_candidate_summary.py` to join those candidate
summary rows with `bench/evaluate_sim.py --per-record-out` labels, write
truth-annotated record/strata summaries, audit numeric gates such as
`top_query_cover_fraction>=...`, and emit a rank-1 recommendation that retains
truth-supported candidates while dropping truth-uncontained candidates. This is
the calibration step before any protein-guided candidate can affect assembly
selection. The summarizer can also join read-terminal diagnostic records with
`--read-terminal-records LABEL=PATH`; joined fields are exposed with a
`read_terminal_` prefix, and gate fields may use either the default `>=`
direction or an explicit `FIELD:<=` / `FIELD<=` direction for deployable
non-truth proxies such as terminal extension length ceilings. It also emits
side-specific helpers such as `read_terminal_prefix_trimmed_extension_bases`
and `read_terminal_suffix_trimmed_extension_bases`, using `0` for the opposite
side so a single upper-bound gate can cap suffix evidence without dropping
prefix candidates.

`bench/compare.py` can run the same calibration in normal MinTx comparisons.
Pass `--mintx-swissprot-candidate-summary-calibration auto` plus the usual
Swiss-Prot inputs such as `--mintx-swissprot-fasta`,
`--mintx-db-dir`, and repeated `--mintx-swissprot-candidate-fasta LABEL=PATH`;
compare forwards the MinTx annotate options, evaluates reported candidate
FASTAs against `--truth`, writes the calibration sidecar bundle, and lifts the
status plus recommendation fields into `summary.tsv`. When compare generated a
read-terminal candidate records TSV, Swiss-Prot candidate calibration also sees
those per-record diagnostics so `read_terminal_*` fields can be used as
candidate replay gate fields.
If no explicit `--mintx-swissprot-candidate-fasta` is supplied, compare also
auto-enables MinTx source-sink and boundary-join candidate FASTA outputs so
native fullization surfaces can flow into the same Swiss-Prot summary and
replay path. It also auto-enables the read-terminal candidate TSV, summarizes it
to FASTA, and runs `mintx swissprot annotate` post-hoc so read-terminal
extension candidates can join the same protein calibration. Supplying manual
candidate FASTAs preserves the previous behavior;
request `--mintx-component-source-sink-candidates auto` or
`--mintx-component-boundary-join-candidates auto` explicitly when you want both
manual and native surfaces in the same run.
Add `--mintx-swissprot-candidate-replay auto` to materialize the recommended
protein-gated candidates as a replay FASTA appended to the base assembly, and
`--mintx-swissprot-candidate-replay-as-assembly` to evaluate that replay as the
MinTx assembly. The replay remains opt-in and requires a positive calibration
recommendation by default. For replacement-style experiments, add
`--mintx-swissprot-candidate-replay-dedupe-selected-contained` to keep only the
longest non-contained selected candidates and
`--mintx-swissprot-candidate-replay-drop-base-contained-by-selected` to remove
base assembly records that are fully contained in retained protein-gated
candidates. `--mintx-swissprot-candidate-replay-stitch-contained-base-flanks`
adds an experimental partial-to-full materialization pass: when separate
protein-gated candidates exact-contain the same base record with compatible
left and right flanks, compare stitches those flanks around the base and emits
one longer replay candidate.
`--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-right-policy shortest`
uses a conservative right-flank selector that keeps the shortest positive right
flank and consumes longer right-flank outliers before contained-candidate
deduplication. `shortest-if-window` applies that conservative choice only when
the group's shortest and longest right flanks fit the configured
`--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-right-window-min-bases`
and `--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-right-window-max-bases`
thresholds. `shortest-if-terminal-window` applies the same length window but
also requires every right-flank candidate to carry read-terminal `suffix`
evidence whose trimmed suffix extension length matches the observed right
flank, giving the shortest-right rule a deployable non-truth proxy. Replay
summaries report how many stitch groups used the effective `longest` versus
`shortest` right-flank policy and how many consumed right-side outlier records
and record bases were dropped by the conservative shortest policy;
`bench/compare.py` lifts those counters into `summary.tsv` so panel runs can
audit stitch decisions alongside recall metrics. The replay helper can also
write `--stitch-contained-base-flanks-audit-out`, a per-base TSV with the chosen
right policy, candidate flank lengths, replaced record IDs, and consumed
right-outlier IDs; compare writes this as
`mintx.swissprot_candidate_replay.stitch_audit.tsv` when replay stitching is
enabled. `bench/summarize_swissprot_stitch_audit.py` joins that audit TSV back
to Swiss-Prot candidate calibration records, writes a single-row stitch summary,
and annotates each stitch group with chosen/right-outlier truth status plus
read-terminal proxy fields. This makes shortest-right policy cases auditable
before any non-truth rule is promoted.
`--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-same-top-accession`
adds a protein-consistency guard: contained-base flank stitching is allowed only
when all selected flank candidates around the base share one non-empty
Swiss-Prot `top_accession`. The gate is included in generated Swiss-Prot replay
compare recommendations and remains opt-in for manual replay runs.
`--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-compatible-protein-coordinates`
adds the next guard: selected flanks must share that accession and their
Swiss-Prot protein coordinate spans must overlap or fall within the configured
amino-acid gap. Generated Swiss-Prot replay compare recommendations include
this coordinate guard with a preset-specific allowance: `default` and
`full-chase` keep the conservative 1-aa gap, while `full-chase-noisy` allows a
3-aa gap for opt-in partial-to-full search. Distant same-protein hits are still
blocked before they can create a stitched transcript. Manual replay defaults to
a strict 0-aa gap unless
`--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-protein-coordinate-max-gap-aa`
is supplied.
`--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-guard-scope`
controls which flanks must satisfy those guards. `all-flanks` preserves the
historical group-wide check, while generated recommendations now use
`required-flanks` so a flank later dropped by a shortest/window stitch policy
does not veto an otherwise coordinate-compatible partial-to-full stitch.
`--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-protein-coordinate-flank-order`
adds an order guard on top of coordinate compatibility: guarded left-flank
interval ends must not sit downstream of guarded right-flank interval ends on
the same Swiss-Prot hit. Generated replay recommendations include this guard so
a wider or noisy protein-coordinate gap cannot turn an overlapping but
reversed-domain pair into a stitched transcript, while still allowing nested
overlap evidence. `full-chase-noisy` generated recommendations additionally
allow 1 aa of flank-order endpoint slack to absorb small BLASTX HSP boundary
jitter; default and `full-chase` recommendations, plus manual replay defaults,
keep zero slack unless
`--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-protein-coordinate-flank-order-slack-aa`
is supplied.
When `bench/summarize_swissprot_replay_recommendations.py` aggregates replay
recommendations across panel runs, ties on supported recovery evidence prefer
`full-chase-noisy`, then `full-chase`, then default replay. The choice is
reported as `replay_rank_profile`/`replay_rank_priority` so noisy
partial-to-full candidates move into the next replay worklist only after their
truth-supported and uncontained-drop evidence matches the safer profiles.
`bench/run_real_panel.py --swissprot-replay-recommendations-next-replay-audit-out`
also preserves those fields after applying a selected next-replay row, and
`panel_commands.tsv` annotates planned stages with the selected next-replay
profile/priority during dry-run or execution.
Generated next-replay worklists also include the profile/priority as explicit
runner arguments, so a `full-chase-noisy` handoff can be replayed directly from
`next_replay_runner_args` without losing the rank filter.
`bench/run_real_panel.py` can also consume that worklist directly with
`--swissprot-replay-recommendations-next-replay-worklist-in`, expanding the
row's args-in, group, rank filters, strict-delta path, and audit path before
planning the replay. For direct worklist consumption, `next_replay_args_in` is
the selection payload, so the worklist does not need to duplicate the long
`next_replay_panel_args` field. The summarizer can emit that compact producer
format with `--next-replay-worklist-omit-panel-args`; `run_real_panel.py`
forwards the same choice from
`--swissprot-replay-recommendations-next-replay-worklist-omit-panel-args` when
it generates replay recommendations after a panel run. Worklist-driven replays
also preserve the
selected worklist source path, line, group, compare variant, and rank metadata
in the next-replay audit and `panel_commands.tsv`.
When a next-replay TSV contains multiple recommended rows for the same group,
`--swissprot-replay-recommendations-next-replay-rank-profile` and
`--swissprot-replay-recommendations-next-replay-max-rank-priority` can select
the `full-chase-noisy` handoff explicitly.
`--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-consistent-protein-frames`
adds a per-candidate frame guard: guarded flanks must have a parseable non-zero
Swiss-Prot `top_frame` and `top_frame_consistent=true`. Generated replay
recommendations include this guard so discordant BLASTX HSP frame evidence is
blocked before a protein-guided stitch is materialized.
`bench/summarize_swissprot_replay_partial_targets.py` then joins replay
`selected.tsv` records back to `summarize_recall_failures.py --opportunity-out`
partial targets, showing which stitched replay records still need terminal
extension, terminal-then-stitch, or internal bridge work. With
`--terminal-targets-out`, the same join emits a
`bench/probe_partial_terminal_extensions.py`-compatible queue keyed by the
left/right terminal record, observed truth interval, and gap size, so a replay
partial target can be carried directly into read-backed terminal extension
materialization. The join also understands materializer `selected.tsv` rows
keyed by `output_record_name`/`applied_id`, preserving terminal source,
source-chain depth, extension length, residual gap, and read-kmer safety status
for recursive partial-terminal replay audits. The terminal-extension probe
summary reports positive support-margin and recursive positive-margin candidate
counts, plus exact gap-closure counts, so later recursive hops can be gated
before materialization and fullization candidates can be spotted. It also
counts positive-margin candidates whose overlap is no wider than the configured
minimum anchor, which flags terminal hops that need stricter overlap review.
For benchmark
calibration runs,
`--mintx-swissprot-candidate-replay-open-read-terminal-flanks` widens the
candidate-only read-terminal scan to both sides with support-1 and no novelty
floor so the stitcher can see complementary terminal flanks; it does not loosen
native read-terminal application when `--mintx-component-read-terminal-extend`
is enabled.

Isoform stress data with shared exons:

```bash
target/release/mintx simulate -o work/isoform/iso --model isoform \
  --genes 12 --isoforms-per-gene 3 --exons-per-gene 5 \
  --fragments 30000 --read-len 100 --frag-mean 260
```

Skewed-expression isoform stress data:

```bash
target/release/mintx simulate -o work/isoform-skew/iso --model isoform \
  --genes 12 --isoforms-per-gene 3 --exons-per-gene 5 \
  --fragments 30000 --read-len 100 --frag-mean 260 \
  --expression-model geometric --expression-dynamic-range 64
```

Semi-real transcriptome simulation from a transcript FASTA:

```bash
target/release/mintx simulate -o work/real/real \
  --transcript-fasta real_transcripts.fa \
  --gene-map transcript_gene_map.tsv \
  --expression-tsv transcript_or_gene_expression.tsv \
  --fragments 100000 --read-len 100 --frag-mean 260 \
  --positional-bias exponential-3prime --degradation-strength 3
```

`--gene-map` is optional and uses `transcript_id<TAB>gene_id[<TAB>copy_group]`.
`--expression-tsv` is optional and uses `transcript_id_or_gene_id<TAB>weight`;
transcript-level weights override gene-level weights. `--positional-bias
linear-3prime` and `exponential-3prime` enrich fragment starts toward the
transcript 3' end to model degraded RNA with 5' dropout. The emitted
`*.transcripts.fa` records retain `gene_id`, `copy_group`,
`expression_weight`, `expression_fraction`, `fragment_count`, and
`fragment_fraction` metadata for copy-aware and observed-coverage-aware
evaluation.

Public GENCODE/Ensembl transcript references can be prepared directly:

```bash
python3 bench/prepare_real_transcriptome.py \
  --provider gencode --species human \
  --outdir work/ref/gencode-human

python3 bench/prepare_real_transcriptome.py \
  --provider ensembl --division plants --species arabidopsis_thaliana \
  --outdir work/ref/ensembl-plants-arabidopsis
```

Each output directory contains `real_transcripts.fa`, `gene_map.tsv`,
`expression.tsv`, and `metadata.json`. GENCODE supports the human/mouse
`latest_release` transcript FASTA. Ensembl supports vertebrate species from
`current_fasta`, while Ensembl Genomes divisions such as `plants`, `fungi`,
`protists`, and `metazoa` are useful for multi-species eukaryote evaluation.
Pass `--expression-tsv` or `--expression-gct --expression-tissue <column>` to
project public TPM matrices onto the transcript IDs used by the simulator; gene
expression is split across isoforms by default.

To run a reproducible multi-species semi-real panel end to end:

```bash
python3 bench/run_real_panel.py \
  --panel eukaryote-core \
  --outdir work/real-panel-core \
  --tools mintx,mintx_readext,mintx_adaptive,rnaspades,trinity,rnabloom \
  --seeds 1,7,11 \
  --fragments 50000 \
  --per-transcript-details
```

The panel runner prepares references, simulates both fresh and degraded RNA
scenarios by default, calls `bench/compare.py`, and writes
`panel_summary.tsv` with runtime/RSS, truth metrics, partial interval recovery
counts, fragment-weighted recall, gene-level recall, copy-specific k-mer recall,
redundancy metrics, and optional read-remap metrics. The built-in panels are
`quick`, `eukaryote-core`, and
`eukaryote-extended`; custom panels can be supplied with `--reference-tsv`.
Use repeated `--compare-variant LABEL "extra args"` options to run multiple
MinTx operating points against the same prepared references and reads. For
example, `--tools mintx_multimin --compare-variant high
"--mintx-multimin-counts-preset high-recall" --compare-variant low
"--mintx-multimin-counts-preset low-resource"` writes separate compare
directories and labels the rows with `compare_variant`; `--compare-variant-plan PATH`
can also replay a TSV with `compare_variant` and `compare_arg` columns,
including guard or read-terminal candidate recommendation plans written by the
panel post-processing step. When a plan row also carries `required_report_sum`,
the semi-real and real-read panel runners add that activity proof to
the variant summary as a variant-specific `--variant-require-report-sum`
gate and to `--variant-delta-require-new-report-sum` for the matching
`--variant-delta-new` label. Plan rows may also carry
`required_eval_sum_delta` and `candidate_delta_gate` (or
`required_summary_sum_delta`) to forward expected eval movement and raw-summary
backlog movement into strict delta and paired compare-group discovery for the
matching replay. When `--variant-delta-out` is requested and
`--variant-delta-new` is omitted, both panel runners infer the candidate label
when the explicit/plan compare variants contain exactly one non-baseline label
after removing `--variant-delta-base`; multi-candidate plans still require an
explicit `--variant-delta-new`.
After the panel run,
`bench/summarize_compare_variants.py --baseline-variant high` aggregates the
quality deltas and speed/RSS ratios for each variant against the high-recall
baseline, and annotates the best threshold-passing non-baseline row per tool
with `recommended=true`; by default, a candidate must cover every ok baseline
group, reported as `expected_baseline_groups` and `missing_variant_groups`,
before it can pass. Add `--require-report-sum KEY>=VALUE` when a recommended
candidate must prove that a numeric MinTx report counter fired, for example
`component_path_read_terminal_extended_paths>=1` for read-terminal rescue or
`component_path_exact_delete_pruned_paths>=1` for exact-delete cleanup. The
variant summarizer also accepts
`--variant-require-report-sum VARIANT:KEY>=VALUE` when bridge, extend, and
stitch candidates need different activity counters in the same comparison
table. The
panel runner can invoke the same summary step directly with
`--variant-summary-out PATH`, plus `--variant-summary-require-report-sum` for
global exercised-candidate checks or
`--variant-summary-variant-require-report-sum` for manual variant-specific
checks. Add `--selection-metric
interval_covered_75_recall` when passing rescue variants should be ranked by
partial-coverage gain before wall time. When full-recall and mean-coverage
columns are present, derived metrics such as
`full_interval_or_truth_contained_coverage_gap` and
`full_interval_or_truth_contained_conversion_rate` can also be selected, so a
bridge/extend/stitch probe can be ranked by how much covered partial sequence
it converts into full single-record recovery. Add `--min-selection-delta` (or
runner-side `--variant-summary-min-selection-delta`) when an opt-in rescue must
clear a minimum selected-metric improvement before it can be recommended. For
strict no-regression acceptance gates, pass
`run_real_panel.py --variant-delta-out PATH --variant-delta-base BASE
--variant-delta-new CANDIDATE`; this filters `panel_summary.tsv` by
`compare_variant` and calls `bench/summarize_mintx_run_deltas.py`, with optional
`--variant-delta-summary-filter KEY=VALUE` and repeated
`--variant-delta-require-new-report KEY=VALUE`; add repeated
`--variant-delta-require-new-report-sum KEY>=VALUE` when the gate must prove
that a non-default report counter actually fired rather than only matching a
configuration field. The delta TSV reports the partial interval recovery metrics
when present, so stricter bridge/extend/stitch checks can explicitly add
`--variant-delta-require-eval-nonnegative interval_covered_75_recall` without
breaking older summaries that lack that column. It also derives the same
full-recovery coverage-gap and conversion-rate metrics used by variant
selection when recall and mean-coverage columns are available; for example,
`--variant-delta-require-aggregate-eval-sum-delta
full_interval_or_truth_contained_coverage_gap<=-0.05` requires the covered
partial sequence to move closer to full/contained recovery in aggregate. Use
`bench/summarize_mintx_report_sum_groups.py` on a wide
`summary.tsv` or `panel_summary.tsv` first to find species/scenario filter groups
whose candidate report counters are nonzero, or let the panel runner write the
same discovery TSV with `--variant-delta-report-sum-groups-out PATH`; add
`--variant-delta-report-sum-require-passing-group` to fail immediately when no
group satisfies every requested report-sum requirement, and
`--variant-delta-filter-to-report-sum-passing-groups` to restrict the strict
delta gate to those exercised groups automatically. Direct
`bench/summarize_mintx_report_sum_groups.py --passing-only` output is also
group-strict for repeated `--require-sum`, so partial report-sum passes cannot
hide a failed metric before the delta gate consumes the TSV. The panel runners
add that `--passing-only` filter automatically when
`--variant-delta-filter-to-report-sum-passing-groups` is set; the delta TSV
records each applied passing group as `row_type=summary_filter_group`. Passing
or recommended `--summary-filter-groups` rows may also carry
`required_report_sum`, `required_eval_sum_delta`, or
`required_summary_sum_delta`; the delta summarizer enforces those report, eval,
and raw-summary gates inside the selected group, so recommendation TSVs can
prove the replay actually emitted the expected diagnostic counter and moved the
target metric without adding a global requirement by hand. The group audit row
records the source group TSV and gate counts in `note`, and group-scoped
requirement rows keep that source TSV in `base_path` for later failure triage.
Add
`--variant-delta-require-aggregate-eval-sum-delta KEY<=VALUE` (or `KEY>=VALUE`)
when the strict gate should prove an aggregate eval-count change, such as
`uncontained_contigs<=-1`, in addition to per-row no-regression checks.
For raw `summary.tsv` columns such as the recall-failure backlog sidecars, add
`--variant-delta-require-aggregate-summary-sum-delta KEY<=VALUE`; for example
`recall_failure_completion_extend_transcripts<=-1` requires an aggregate
terminal-extension backlog drop from a bridge/extend/stitch candidate. When a
semi-real or real-read panel runner sees a `recall_failure_*` aggregate summary
delta requirement, it automatically forwards
`--recall-failure-summary auto --recall-failure-opportunity-out auto` plus
`--recall-failure-opportunity-plan-out auto` to
`bench/compare.py` unless those sidecars were explicitly configured, so the
strict gate has the backlog columns it needs.
`bench/summarize_compare_variant_delta_groups.py` is the paired discovery
counterpart: it compares baseline/candidate rows by `--pair-key`, groups them
by species/scenario/sample, and emits only groups satisfying both candidate
report sums, aggregate eval deltas, and raw summary deltas when `--passing-only`
is set. Use `--require-summary-sum-delta KEY<=VALUE` directly, or let the
semi-real and real-read panel runners forward
`--variant-delta-require-aggregate-summary-sum-delta`, when paired discovery
should select only groups where a bridge/extend/stitch backlog column such as
`recall_failure_completion_extend_transcripts` actually shrinks. The panel
runners can run the same paired discovery with
`--variant-delta-compare-groups-out PATH`, using the existing
`--variant-delta-require-new-report-sum` and
`--variant-delta-require-aggregate-eval-sum-delta` requirements plus any
summary-delta requirements; add `--variant-delta-filter-to-compare-passing-groups`
to feed only those exercised and metric-moving groups into the strict delta
gate. Passing compare-group rows now also carry `required_eval_sum_delta`,
`required_report_sum`, and, for raw summary deltas, both `candidate_delta_gate`
and `required_summary_sum_delta`, so the strict delta summarizer can recheck eval movement, activity, and
partial-backlog movement inside each selected group instead of relying only on
the global aggregate gate; the per-group requirement rows also point back to
the compare-group TSV that supplied the gate. For read-terminal
relation-guard calibration, combine `--mintx-component-read-terminal-applied-summary auto`
with `bench/summarize_read_terminal_guard_effects.py --summary panel_summary.tsv --recommend`
to aggregate the applied guard sidecars by guard, species, scenario, or variant
before launching a mutating guard sweep, or let `bench/run_real_panel.py` /
`bench/run_real_read_panel.py` write that aggregate directly with
`--read-terminal-guard-effects-out PATH` plus `--read-terminal-guard-effects-recommend`.
Add `--read-terminal-guard-effects-min-contains-truth-retention R` when an
automatic recommendation must preserve rows whose applied sequence already
contains a full truth transcript; this forwards to
`bench/summarize_read_terminal_guard_effects.py --min-contains-truth-retention`.
Add `--read-terminal-guard-effects-min-truth-uncontained-reject-rows N` or the
matching fraction threshold when a recommended guard must prove that it rejects
labeled unsafe rows, not only unlabeled or truth-neutral rows; add
`--read-terminal-guard-effects-require-recommendation` to fail the post-processing
stage while still leaving the aggregate TSV behind when no group has a passing
recommendation; `--read-terminal-guard-effects-recommendation-out PATH` writes
one row per group with the recommended guard plus ready-to-copy `mintx_arg` and
`compare_arg` fields for the follow-up sweep, and
`--read-terminal-guard-effects-variant-plan-out PATH` additionally writes
runner-ready `--compare-variant LABEL "args"` strings that can be fed back with
`--compare-variant-plan PATH`, while
`--read-terminal-guard-effects-single-recommendation-out PATH` plus
`--read-terminal-guard-effects-require-single-recommendation` gates a broad
replay on every group recommending the same guard. Requesting the runner-level
aggregate auto-enables per-run
`--mintx-component-read-terminal-applied-summary auto`; add
`--variant-delta-filter-to-read-terminal-guard-effects-recommendations` when
the strict delta check should reuse the recommended guard groups as additional
`--summary-filter-groups`, matching the candidate, mate-union, boundary-join,
and partial-completion handoffs. Guard-effect recommendation and variant-plan
rows carry
`required_report_sum=read_terminal_applied_summary_guard_mate_evaluated_rows>=1`,
so a replay cannot pass the activity gate unless the applied-row mate relation
guard was actually evaluated. Optional `candidate_delta_gate` values are copied
into `required_summary_sum_delta` when the source rows do not provide a stricter
raw-summary gate. Use `--read-terminal-guard-effects-min-input-rows` when a
guard replay should require repeated sidecar evidence before recommendation and
variant-plan rows become runnable.
Read-terminal candidate gate recommendations have the same panel-level handoff:
add `--read-terminal-candidate-recommendations-out PATH` to aggregate each
compare run's candidate recommendation sidecar, plus
`--read-terminal-candidate-recommendations-recommendation-out PATH` and
`--read-terminal-candidate-recommendations-variant-plan-out PATH` to emit the
rank-1 guarded extend replay rows accepted by `--compare-variant-plan`. Requesting
that aggregate auto-enables per-run
`--mintx-component-read-terminal-candidate-summary auto`. Per-run `summary.tsv`
also lifts the rank-1 candidate recommendation's native `mintx_arg`, compare
`compare_arg`, panel-runner `panel_arg`, and `compare_variant_arg` fields, so a
contained-record or source-support terminal-extend gate can be replayed without
opening the recommendation sidecar. Add
`--mintx-component-read-terminal-candidate-summary-recommendation-require-max-shared-path-relation terminal-extension-or-overlap`
through `bench/compare.py` or either panel runner when those emitted replay args
should also carry the native/compare read-terminal max-shared path-relation guard;
the candidate summarizer exposes the same switch as
`--recommendation-require-max-shared-path-relation`. The panel runners also
accept `auto` for that forwarded switch; in a terminal-extend calibration filter
it resolves to `terminal-extension-or-overlap`, while explicit `any` keeps an
unguarded calibration probe. Panel-level candidate aggregation keeps
guard-qualified replay rows under distinct compare-variant labels, so guarded
and unguarded rank-1 plans can coexist without label collisions.
Candidate gate summaries, per-run recommendations, and panel-level aggregates
now also report `candidate_contains_same_component_records_kept` and
`candidate_contains_same_component_rows_kept`. When safety and retention metrics
tie, rank-1 selection prefers gates that keep more candidates absorbing existing
same-component partial records, nudging guarded extend replays toward
partial-to-full conversion rather than generic source-only evidence.
For a cross-source partial-to-full surface audit before choosing the next
mutation point, run `bench/summarize_candidate_surfaces.py` on candidate TSVs
from boundary joins, read-terminal candidates/applied rows, source-sink truth
sidecars, or mate-union scans. The summary reports truth-supported
non-existing-container rows separately from existing-container no-ops and from
candidates that absorb existing same-component partials, so read-terminal
support-rejected extension backlogs can be compared directly against boundary
or stitch candidates.
To exercise that surface as a calibration replay, pass
`--surface-profile open_terminal` to
`bench/replay_read_terminal_support_rejected.py`, or use
`--mintx-component-read-terminal-support-rejected-replay-surface-profile open_terminal`
through `bench/compare.py`. This opens the `support_rejected`/`not_required`
terminal-extension surface without requiring boundary-container provenance; use
ordinary replay gates such as `--max-trimmed-extension-bases` to keep the
profile conservative before promoting a compare variant.
The named `open_terminal_max5` profile is the conservative short-tail version
of that calibration: it applies the same open-terminal surface and enforces
`--max-trimmed-extension-bases 5` internally, so compare variants can request
the Cycle 101 safe band without hand-copying the length ceiling.
The `open_terminal_bridge12_max30` profile is the first strong-bridge longer-tail
calibration: it keeps the same open-terminal surface, requires
`source_bridge_support_sum>=12`, caps `trimmed_extension_bases` at `30`, and
allows primary rows to add fewer bases than their trimmed extension only when
the candidate sequence is still a concrete prefix/suffix extension.
Use `bench/summarize_read_terminal_primary_shorter_guard.py` to aggregate
primary-shorter replay probes across seeds before promoting one of those wider
profiles. It groups repeated `LABEL=DIR` runs, reports selected rows/bases,
bridge-support minima, interval/k-mer/terminal-gap regressions, and emits a
rank-1 compare-variant arg when the profile passes the configured promotion
guard. The emitted rank-1/variant-plan rows also carry
`required_eval_sum_delta`, `candidate_delta_gate`, `required_summary_sum_delta`,
and strict-delta handoff arguments, so the promoted profile can be replayed as a
normal compare variant with the same safety gates. Add `--target-records-out`
to annotate the replay `delta_records` with recommendation state, target
actions, and next-stage hints, separating safe partial extend/k-mer targets from
rejected regression-review transcripts before bridge/stitch design. Add
`--target-summary-out` to rank those targets by gene and choose the next
bridge/stitch implementation focus. Add `--experiment-worklist-out` to emit the
top gene's safe transcripts, regression-review transcripts, and compare arg as
the next focused implementation worklist. Feed that worklist plus
`evaluate_sim.py --per-transcript-out` tables to
`bench/summarize_partial_bridge_targets.py` to list the exact internal
record-pair gaps that still block partial-to-full conversion for the selected
transcripts.
Use `bench/probe_partial_internal_bridges.py` on those bridge-target rows to
test whether oriented reads support a concrete internal bridge sequence before
mutating the assembler. The probe loads the component FASTA plus matched reads,
requires a same-read `left suffix anchor + bridge + right prefix anchor`
sequence for FASTA candidate emission, counts paired-anchor support separately
when the bridge sequence is not directly observed, and writes candidate,
summary, and bridged-candidate FASTA sidecars.
Use `bench/probe_partial_internal_pair_windows.py` when same-read bridge
sequence is absent but a safe target may still have mate-pair support near the
two boundary records. It indexes paired-read k-mers, scans configurable
left-suffix and right-prefix offset windows, and reports exact-boundary versus
window-only pair support without emitting a FASTA candidate. Treat these rows
as graph-fill or local-walk handoff evidence, not as materialization-ready
bridges by themselves.
Use `bench/validate_partial_internal_local_walks.py` on those pair-window rows
to ask whether the read k-mer graph contains a unique local walk from the left
window seed to the right window seed. When the walk length exactly matches the
target gap geometry, the validator extracts the missing bridge sequence and can
write a `bench/materialize_partial_internal_bridges.py`-compatible selected TSV.
Materialization remains guarded: the validator records k, pair support,
minimum walk-edge count, exact-gap status, and whether the row is
materialization-ready. Add `--min-materialized-endpoint-extension-bases` when a
local walk is allowed to bridge from a materialized terminal-extension endpoint
only after that endpoint already added enough read-supported terminal sequence;
the selected TSV records each endpoint flag, its `extension_bases`, and the
guard pass/fail value.
Use `bench/select_partial_internal_bridge_candidates.py` to collapse those
probe rows by record pair and bridge sequence before materialization. The
selector keeps only guarded groups such as `bridge_bases == gap_bases`,
minimum anchor/read/pair support, and at least one safe-role row, then writes a
deduplicated selected TSV plus candidate FASTA for evaluation.
Use `bench/materialize_partial_internal_bridges.py` after selection to insert
guarded bridge records into a component replay FASTA in deterministic source
record order. It preserves the original records, appends one materialized
bridge record per nonconflicting selected row, and writes applied/summary TSVs
so missing records, record-reuse conflicts, added bases, and role coverage are
auditable before a native assembler mutation. Chained materialization avoids
reusing existing `partial_internal_bridge_N` record names so downstream
per-record and per-transcript evaluation sees every replayed bridge.
Use `bench/guard_partial_internal_bridge_deltas.py` after materialization to
compare the baseline and materialized `evaluate_sim.py --per-transcript-out`
tables for the applied transcript scope. The guard reports interval, k-mer,
largest-gap, status, and full-recall deltas, restores safe/regression-review
roles from the bridge-target TSV, and fails by default on any interval/k-mer
or status regression, any full loss, or no local interval/k-mer improvement.
This keeps a partial-to-longer-partial bridge replay from being promoted merely
because the aggregate table is unchanged.
Use `bench/summarize_partial_terminal_targets.py` after an internal bridge or
local-walk replay to turn remaining partial rows back into terminal extension
targets. It consumes the same experiment worklist plus labeled
`evaluate_sim.py --per-transcript-out` tables, preserves safe,
regression-review, and calibration roles, reports left/right terminal gaps and
their boundary records, and ranks the smallest guarded terminal actions before
the next read-supported extend probe. This is the handoff from
partial-to-longer-partial bridge validation to partial-to-full terminal
completion. Add `--status full` when partial recall is already exhausted but
full-status transcripts still carry terminal gaps; the summary reports
full/partial target counts and `full_status_terminal_gap_bases` so exact-full
polishing remains visible.
Use `bench/probe_partial_terminal_extensions.py` on those terminal-target rows
to test whether matched reads directly extend the left or right boundary
record. The probe requires exact terminal read/record overlap, scans observed
and reverse-complement read orientation by default, keeps unsupported rows in
the TSV, and can emit extended candidate FASTA records for a replay
`evaluate_sim.py` pass. Its summary separates safe, regression-review, and
calibration candidates plus left/right activity, so a short terminal gain can
be checked before stitching the extension back onto a longer partial bridge.
The summary also splits positive-margin candidates whose overlap is only at the
configured min-anchor from non-min-anchor overlaps, including recursive and
left/right counts. Candidate rows preserve the source per-transcript status in
`target_status`, and the summary reports full-status candidate counts so
full-residual polishing can be audited separately from ordinary partial rescue.
Use those columns to promote stronger terminal extensions before considering
min-anchor-only rows.
Use `bench/materialize_partial_terminal_extensions.py --reject-full-status-min-overlap-candidates`
and `--reject-full-status-nonpositive-margin-candidates` when replaying
full-status terminal-polishing rows; these keep read-kmer-safe candidates whose
overlap is only at the configured minimum, or whose support margins are not
positive, from silently adding uncontained sequence.
Use `bench/probe_partial_terminal_walk_extensions.py` when exact read-overlap
terminal extension is exhausted but a boundary k-mer still has a unique read
graph continuation. It builds a compact read de Bruijn graph, walks a left or
right terminal seed while the outgoing edge is unique, records ambiguous and
no-walk rows explicitly, and emits candidate FASTA for guarded replay. This is
intended for the last partial-to-full terminal bases where direct read overlap
support may be shorter than the remaining gap.
The summary records single-edge terminal-walk candidates plus the top
candidate's residual gap, closed fraction, branch points, branch ratio, and
second-edge support, so dominant-branch walks can be audited before replay.
Use `bench/select_partial_terminal_walk_candidates.py` after a terminal-walk
probe to collapse identical extended sequences while preserving the source
candidate IDs, transcripts, and safe/regression-review/calibration roles that
made the sequence eligible. By default it requires at least one safe-role row
per selected sequence, so replay inputs can avoid duplicate candidate records
without losing the guard evidence needed for no-regression checks.
Use `bench/probe_partial_terminal_pair_windows.py` when a terminal walk cannot
extend a remaining gap but paired-read support may still identify a recoverable
boundary. It scans left or right terminal target records for near-boundary
anchor k-mers, counts matched read-pair support across observed and
reverse-complement read orientations, and reports exact-boundary versus
window-only support separately. This distinguishes "no read evidence" from
"paired evidence exists, but no contiguous extension sequence has been
materialized yet."
Use `bench/extract_partial_terminal_mate_sequences.py` after that pair-window
probe to turn supported terminal anchors into mate-read sequence candidates.
The extractor keeps only the opposite read in a pair whose other read carries
the terminal anchor, groups the source pair-window evidence, requires safe-role
support by default, and writes candidate TSV/FASTA for replay. This is a
guarded diagnostic for recovering missing terminal-prefix sequence before
attempting to stitch or chain those reads into longer transcript records.
Use `bench/materialize_partial_terminal_mate_chains.py` after mate-sequence
extraction to compact overlapping mate reads before replay. It selects
reciprocal-best exact suffix-prefix overlaps, emits chained records plus
unchained singleton records, and records the overlap profile and compacted
bases. This keeps mate-derived partial-coverage gains while reducing candidate
record inflation before a later bridge into the terminal record.
Use `bench/materialize_partial_terminal_stitches.py` after that probe to
materialize an ordered exact-overlap chain of existing records and terminal
extension candidates. The selected TSV lists `record:NAME` and
`extension:CANDIDATE_ID` parts plus a minimum suffix-prefix overlap. The tool
adds a new stitched replay record without deleting the sources and writes an
applied/summary TSV with overlap profile, missing-part, short-overlap, and
duplicate accounting, making low-overlap partial-to-full chains auditable by
the per-transcript delta guard before native promotion.
Use `--read-terminal-candidate-recommendations-min-runs`,
`--read-terminal-candidate-recommendations-min-input-rows`, and the matching
truth-supported/uncontained floors when a guarded extend replay should require
repeated labeled evidence before rank-1 promotion.
Candidate-gate recommendation and variant-plan rows also carry
`required_report_sum=component_path_read_terminal_extended_paths>=1`, so replay
validation can reject guarded extend variants that never emit a read-terminal
extension. If upstream recommendation rows include `required_eval_sum_delta`,
`candidate_delta_gate`, or `required_summary_sum_delta`, the aggregate
recommendation and variant-plan rows preserve those gates so the replay can also
prove partial-interval or recall-failure backlog movement without hand-copying
strict-delta flags. When no explicit `candidate_delta_gate` is present,
read-terminal extend recommendation rows default `required_eval_sum_delta` to
`interval_covered_75_recall>=0`, and default both `candidate_delta_gate` and
`required_summary_sum_delta` to
`recall_failure_completion_extend_transcripts<=-1`.
`--variant-delta-filter-to-read-terminal-candidate-recommendations` forwards the
rank-1 recommendation groups into strict delta validation, so an extend replay
can be judged only on the subset where the candidate gate had supporting
evidence. Add
`--read-terminal-candidate-recommendations-filter-to-partial-completion-plan-recommendations`
when the candidate-gate aggregation itself should first be limited to the
groups recommended by `--partial-completion-plan-summary-recommendation-out`,
linking the terminal-extend partial backlog to the guarded extend gate search
before rank-1 replay rows are written. The mate-union and boundary-join
aggregators expose matching partial-queue filters for the `extend_then_stitch`
and `stitch_bridge` follow-up branches. When these filters are enabled through
the panel runners, the forwarded `--summary-filter-groups` input is also scoped
by `next_recommendation_stage`, so each aggregation stage ignores partial
recommendations meant for a different follow-up.
For lower-level read-terminal replay calibration, run
`bench/replay_read_terminal_support_rejected.py` for each guarded variant,
evaluate each replay, summarize per-transcript deltas with
`bench/summarize_support_rejected_replay_deltas.py`, then rank the variants with
`bench/summarize_support_rejected_replay_variants.py`. The variant ranker keeps
the replay arguments, enforces k-mer precision and uncontained-contig guards,
and writes a rank-1 recommendation row for the next native
bridge/extend/stitch candidate without changing MinTx output.
`bench/compare.py --mintx-component-read-terminal-support-rejected-replay auto`
now runs that guarded replay as a compare sidecar, auto-enabling the required
component FASTA, read-terminal candidate summary, boundary-join candidate
records, replay evaluation, and per-transcript delta summary. Add
`--mintx-component-read-terminal-support-rejected-replay-as-assembly` when a
compare variant should evaluate the patched replay FASTA as the MinTx assembly.
The compare sidecar also writes
`mintx.component_read_terminal_support_rejected_replay.applied.tsv`, an
applied-like one-row-per-patched-record handoff with final `sequence_after`,
combined prefix/suffix extension sequence, source evidence, and same-component
sharing fields for mate-union or boundary/graph bridge probes.
When this replay is requested, compare also auto-requests and truth-evaluates
`mintx.source_sink_candidates.fa`, so a safe singleton terminal seed can be
checked against the current source-to-sink graph diagnostic without a separate
rerun. It also auto-requests `mintx.source_sink_candidates.records.tsv`, a
per-candidate gate audit that records selected-similar, missing-baseline,
pair-rejected, envelope-rejected, terminal-supported, and terminal-rejected
source-to-sink paths before the diagnostic FASTA emission gate.
Both `bench/run_real_panel.py` and `bench/run_real_read_panel.py` now forward
the same replay, as-assembly, status, novelty-status, and side filters, so a
single panel dry-run can promote the calibrated singleton replay from the
focused Arabidopsis probe into multi-species simulated or real-read validation.
`bench/summarize_support_rejected_replay_panel.py` aggregates those compare or
panel `summary.tsv` rows, recomputes replay-vs-baseline k-mer/coverage and
uncontained deltas from the lifted sidecars, and emits rank-1 recommendations
plus `compare_variant` plan rows that include replay-as-assembly and strict
summary/eval delta gates. Both panel runners expose that aggregation directly
as `--read-terminal-support-rejected-replay-recommendations-out`, with optional
per-run, rank-1, and variant-plan outputs. Requesting the aggregate auto-enables
per-run `--mintx-component-read-terminal-support-rejected-replay auto` when the
replay sidecar was not already requested, using the calibrated
`support_rejected,novelty_rejected` / `local_pass,source_rejected` /
`prefix,suffix` guard by default. The Arabidopsis smoke in
`work/readterm-support-rejected-panel-aggregate-cycle/` recovers the guarded
prefix/suffix replay as rank 1: `2` selected rows, `60` added bases,
k-mer recall `+0.0002048348`, mean transcript coverage `+0.0001219512`,
`8` k-mer-improved transcripts, terminal gap `-60`, k-mer precision `1.0`,
and uncontained delta `0`. The emitted aggregate, rank-1, and variant-plan rows
now carry `summary_filter_group_paths` plus
`summary_filter_group_next_stage=read_terminal_support_rejected_replay_recommendations`,
so strict-delta audit rows preserve the source summary provenance and mixed
recommendation TSVs can be scoped to this replay branch. Add
`--variant-delta-filter-to-read-terminal-support-rejected-replay-recommendations`
with the matching rank-1 recommendation path to pass those groups into strict
delta as `--summary-filter-groups`; the same flag can reuse an existing rank-1
TSV without rerunning the aggregate stage. The rank-1 rows also expose
`next_strict_delta_filter_args`, `next_replay_strict_delta_out`, and
`next_replay_panel_args`, so the replay-as-assembly strict-delta follow-up can
be copied directly from the recommendation TSV.
Replay `--surface-profile` settings such as `open_terminal_max5` and
`open_terminal_bridge12_max30` are preserved in the emitted compare arg and
reflected in the generated `compare_variant` label, so calibrated
support-rejected surfaces can be promoted through rank-1 recommendation and
variant-plan follow-up without losing their profile.
For the post-read-terminal prefix-graft branch, both panel runners can now
write the replay plan directly with `--post-prefix-graft-variant-plan-out PATH`
using the default relation-guarded contained read-terminal base
`--mintx-component-read-terminal-extend-preset degraded-prefix1-longest-terminal-contained-source`;
override it with `--post-prefix-graft-base-compare-arg "..."` when a replay
should build on a different terminal-extend variant. Add
`--post-prefix-graft-variant-plan-filter-to-partial-completion-plan-recommendations`
to feed the generated or supplied partial recommendation TSV into
`bench/write_post_prefix_graft_variant_plan.py`, preserving its activity,
partial-recovery, backlog gates, source-file provenance, stage metadata, and
replay phase/order metadata before the strict replay consumes the plan.
Partial summary recommendation rows now expose
`next_post_prefix_graft_variant_plan_out` and
`next_post_prefix_graft_variant_plan_panel_args` so terminal-extend groups can
write that post-prefix replay plan without hand-copying the selected group TSV.
They also expose `next_post_prefix_graft_strict_delta_out` and
`next_post_prefix_graft_compare_variant` plus
`next_post_prefix_graft_replay_panel_args`, which combine the generated
post-prefix plan with an explicit strict-delta `--variant-delta-new` label.
The replay handoff uses the post-prefix plan itself as
`--variant-delta-summary-filter-groups`, so the same row that defines the
candidate variant also carries the partial subset, activity requirements, and
backlog gates into strict replay.
When that plan contains multiple recommended groups, the handoff also forwards
the selected candidate label through `--variant-delta-new`. If the copied plan
is supplied directly as `--variant-delta-summary-filter-groups`, the panel
runners now infer the matching `--summary-filter-group-compare-variant` from
the plan's `compare_variant` rows, so generated
`next_post_prefix_graft_replay_panel_args` no longer need to carry an explicit
compare-variant filter for multi-row plans.
Those handoff args now preserve the post-prefix replay's explicit
`required_report_sum`, `required_eval_sum_delta`, `candidate_delta_gate`, and
`required_summary_sum_delta` options as well as the graft thresholds, keeping
copy/paste partial recommendations equivalent to the runner-owned
post-processing stage. The plan rows also carry
`summary_filter_group_paths`,
`summary_filter_group_next_stage`,
`summary_filter_group_replay_phase` and
`summary_filter_group_replay_order`, copied from partial
`next_recommendation_stage`/`next_replay_*` or branch
`summary_filter_group_*` metadata, while missing path provenance is filled from
the selected recommendation TSV. Strict-delta filtering and audit rows therefore
keep both the guarded terminal-extend source queue and replay order when the
post-prefix plan itself is used as `--variant-delta-summary-filter-groups`.
The runner passes `--recommendation-next-stage read_terminal_candidate_recommendations`
to the helper, so a mixed bridge/extend/stitch recommendation file cannot emit
post-prefix rows for mate-union or boundary-join stages.
Strict delta can apply the same stage-aware read with
`--summary-filter-group-next-stage`, forwarded by both panel runners as
`--variant-delta-summary-filter-group-next-stage`, so a replay can consume a
mixed partial recommendation TSV while enforcing only the follow-up branch under
test. The same reader also honors `summary_filter_group_next_stage` from
branch recommendation TSVs, and the panel runners infer that stage automatically
when strict delta filters to a single read-terminal, applied-diagnostic,
support-rejected replay, mate-union, or boundary-join recommendation source.
Copied support-rejected handoffs can also pass
`--variant-delta-summary-filter-group-next-stage read_terminal_support_rejected_replay_recommendations`
explicitly. Support-rejected replay recommendation rows also carry
`required_report_sum=read_terminal_support_rejected_replay_selected_rows>=1;read_terminal_support_rejected_replay_added_bases>=1`,
so no-op copied replays fail strict-delta with an activity gate before they are
treated as recall candidates. If one summary-filter row carries conflicting
`next_recommendation_stage` and `summary_filter_group_next_stage` values, strict
delta rejects the TSV before pairing summary rows. Its `summary_filter_group`
audit rows also preserve `summary_filter_group_paths`,
`summary_filter_group_next_stage`,
`summary_filter_group_replay_phase`, and `summary_filter_group_replay_order`,
reading either partial `summary_filter_group_paths` plus
`next_recommendation_stage`/`next_replay_*` columns or branch/post-prefix
`summary_filter_group_*` columns. The same audit rows now also write
`summary_filter_group_required_report_sum`,
`summary_filter_group_required_eval_sum_delta`,
`summary_filter_group_candidate_delta_gate`, and
`summary_filter_group_required_summary_sum_delta`, so a strict replay TSV shows
the exact activity, eval, and backlog gates it consumed instead of only counting
them in the note column. Audit rows are sorted by replay order when the metadata
is present.
When applied read-terminal rows already point at same-component mate records,
`bench/compare.py --mintx-component-read-terminal-mate-union-summary auto`
now runs the mate-union probe from the same compare invocation, auto-enables the
needed applied TSV/summary and component FASTA sidecars, evaluates candidate
unions when `--truth` is present, and lifts candidate/source gap-improvement and
rank-1 recommendation fields into `summary.tsv`. The default recommendation
floors require at least one candidate truth evaluation, a terminal-gap
improvement, no truth-class or terminal-gap worsening, and no novel
truth-uncontained candidate rows; relax or tighten them with the matching
`--mintx-component-read-terminal-mate-union-summary-min-*` and `--max-*`
options before promoting a stitch rule.
The semi-real and real-read panel runners forward the same compare flags, so
panel-wide collection can use
`--mintx-component-read-terminal-mate-union-summary auto` plus the matching
mate-kind/alignment/threshold controls. When a strict replay adds an aggregate
summary delta gate, a manual report-sum gate, or a plan-derived
`required_report_sum` whose key starts with `read_terminal_mate_union_`, the
panel runners auto-enable the per-run mate-union summary sidecars, mirroring
the recall-failure backlog workflow.
After a panel run, `bench/summarize_read_terminal_mate_union_recommendations.py`
can aggregate the per-run `read_terminal_mate_union_recommendations` sidecars by
all rows, summary label, or summary columns. Use `--recommendation-out` with
floors such as `--min-runs`, `--min-recommended-runs`, and
`--min-terminal-gap-improved` plus the existing no-worsening/novel-uncontained
ceilings to identify source/mate bridge candidates that repeatedly close
terminal gaps before any native stitch behavior is enabled.
When a compare or panel summary records those sidecars as cwd-relative
`work/...` paths, the aggregator now resolves the existing cwd-relative path
before trying a path relative to the summary TSV, so saved `summary.tsv` files
can be replayed directly.
`bench/compare.py --mintx-component-read-terminal-mate-union-rescue-replay auto`
turns those candidate rows into a guarded replay FASTA sidecar by invoking
`bench/materialize_read_terminal_mate_union_rescue.py`; it auto-enables the
needed applied/mate-union summaries and, by default, only materializes
candidates that contain at least one extra same-component partial. Use
`--mintx-component-read-terminal-mate-union-rescue-replay-min-candidate-contains-component-records 2`
with
`--mintx-component-read-terminal-mate-union-rescue-replay-min-candidate-contains-extra-component-records 0`
to test the narrower source+mate consolidation case without requiring a third
partial. `--mintx-component-read-terminal-mate-union-rescue-replay-base-assembly`
selects the replay base as `final`, `primary-output`, or `component-paths`; this
is useful when auditing whether the final component-path surface has dropped a
full interval that is still present in `mintx.fa`. When `--truth` is present,
compare also evaluates the replay FASTA and lifts the
`read_terminal_mate_union_rescue_replay_eval_*` metrics into `summary.tsv`.
Add
`--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates`
to append exact-overlap stitches between the candidates that passed the normal
mate-union materialization gates; use the matching
`--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates-min-overlap`
to tune the exact suffix/prefix overlap floor. Add
`--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-records`
to append long exact-overlap stitches between input assembly records before
mate-union candidates are materialized; the matching
`--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-records-min-overlap`
defaults to `100` to keep this pass focused on high-confidence partial
consolidation. Add
`--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-read-terminal-candidates`
to use read-terminal candidate records as extra guarded stitch targets for the
input assembly. This auto-enables the read-terminal candidate summary, keeps
`status=accepted` rows by default, and selects candidates whose source record
passes either
`--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-read-terminal-candidates-min-source-mean-cov`
or
`--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-read-terminal-candidates-min-source-bridge-support-sum`.
The selected read-terminal sequences are not appended directly; only exact
overlap stitch products that pass the replay gate are emitted. Add
`--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-extend-output-records`
to run a final unique read-k-mer terminal extension pass over the replay output.
This pass builds k-mer counts from the compare FASTQs, extends a record end only
when exactly one predecessor/successor k-mer reaches
`--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-extend-min-count`,
and caps additions with
`--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-extend-max-add-per-side`.
The terminal k-mer extension defaults to `k=17` and a cap of `80` bases per
side; raise `k` or lower the cap for stricter short-padding audits, and use
`--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-extend-min-count`
to keep the read-support floor explicit.
It is intended for short terminal padding after bridge/stitch materialization,
not for ambiguous branch resolution. Add
`--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-restitch-records`
to append a second exact-overlap stitch pass across all replay output records
after terminal k-mer extension; the matching
`--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-restitch-min-overlap`
defaults to `50`.
Add
`--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-restitch-extend-records`
to extend only the newly restitched records again with the same unique read-kmer
rule; the matching
`--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-restitch-extend-max-add-per-side`
defaults to `480`.
Add
`--mintx-component-read-terminal-mate-union-rescue-replay-drop-contained-output-records`
to drop replay output records that are exact-contained in another output record
after all append, stitch, and terminal-extension steps. This keeps the
high-recall replay available while reducing redundant output records and bases.
Add
`--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates-with-assembly-records`
to let those replay-derived candidates exact-overlap onto existing assembly
records, checking both assembly orientations, and use the matching
`--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates-with-assembly-records-min-overlap`
for the assembly-stitch overlap floor. Add
`--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates-with-component-path-records`
when the replay base is a compact primary output but `mintx.component_paths.fa`
still contains terminal bases that should be considered as stitch targets without
copying the component-path records into the replay output. Add
`--mintx-component-read-terminal-mate-union-rescue-replay-as-assembly` when a
guarded replay that appended at least one record should become the official
compare assembly; compare then refreshes `assembly_*`, reruns `eval_*`, and
reruns read remapping when requested. Add
`--mintx-component-read-terminal-mate-union-rescue-replay-as-assembly-gate eval-safe`
on truth-labeled benchmarks to promote only when the replay evaluation preserves
or improves full+contained recall, mean transcript coverage, k-mer recall,
k-mer precision, uncontained count, and path-chimeric rate under the configured
delta/loss thresholds. Mate-union recommendation variant plans can emit the
same safe replay recipe with `--variant-plan-rescue-replay` in
`bench/summarize_read_terminal_mate_union_recommendations.py`; the semi-real and
real-read panel runners forward it with
`--read-terminal-mate-union-recommendations-variant-plan-rescue-replay*`.
The same variant-plan prefix can request appended-candidate stitching with
`--variant-plan-rescue-replay-stitch-appended-candidates`, and assembly-record
extension with
`--variant-plan-rescue-replay-stitch-appended-candidates-with-assembly-records`.
It can also request component-path stitch targets with
`--variant-plan-rescue-replay-stitch-appended-candidates-with-component-path-records`.
Input assembly stitching is available as
`--variant-plan-rescue-replay-stitch-input-assembly-records`.
Add `--variant-plan-rescue-replay-drop-contained-output-records` when the emitted
plan should replay the same high-recall recipe but prune output records that are
exact-contained in another replay output record; the panel-runner forwarding
flag is
`--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-drop-contained-output-records`.
The same aggregation is available directly from the panel runners as
`--read-terminal-mate-union-recommendations-out PATH`, with optional per-run and
rank-1 outputs. `--read-terminal-mate-union-recommendations-variant-plan-out PATH`
also writes runner-ready `compare_variant` / `compare_arg` rows that replay the
recommended diagnostic mate-kind/alignment settings through `--compare-variant-plan`
before any native stitch behavior is enabled. Those rows carry
`required_report_sum=read_terminal_mate_union_summary_terminal_gap_improved>=1`,
so replay validation can reject stitch diagnostics that do not actually close a
terminal gap. Optional `required_eval_sum_delta`, `candidate_delta_gate`, and
`required_summary_sum_delta` columns are preserved through the mate-union
recommendation and variant-plan handoff, matching the read-terminal candidate
path. When no explicit `candidate_delta_gate` is present, mate-union stitch
recommendations default `required_eval_sum_delta` to
`interval_covered_75_recall>=0`, and default both `candidate_delta_gate` and
`required_summary_sum_delta` to
`recall_failure_completion_extend_then_stitch_transcripts<=-1`. Requesting the aggregate
auto-enables per-run mate-union sidecar collection, and
`--variant-delta-filter-to-read-terminal-mate-union-recommendations` can feed the
rank-1 recommendation groups into strict delta validation. Add
`--read-terminal-mate-union-recommendations-filter-to-partial-completion-plan-recommendations`
when the mate-union aggregation should search only the partial-completion
recommendation groups selected for terminal-then-stitch follow-up. Use
`--read-terminal-mate-union-recommendations-min-runs` together with
`--read-terminal-mate-union-recommendations-min-input-rows` when an
`extend_then_stitch` replay should require repeated sidecar evidence before
rank-1 recommendation and variant-plan rows become runnable.
Boundary-join candidate abundance sweeps have the same runner handoff:
`--boundary-join-candidate-sweeps-out PATH` aggregates
`boundary_join_candidate_sweep` sidecars from the panel summary, while
`--boundary-join-candidate-sweeps-recommendation-out PATH` and
`--boundary-join-candidate-sweeps-variant-plan-out PATH` emit the rank-1
bridge/stitch replay plan. The variant plan also requires
`--boundary-join-candidate-sweeps-base-compare-arg "..."` so the calibrated
abundance threshold is replayed with the boundary-join patch/rescue settings
that produced the sweep. Requesting the aggregate also auto-enables per-run
`bench/compare.py --mintx-component-boundary-join-candidate-sweep auto`; add
`--mintx-component-boundary-join-candidate-sweep-thresholds CSV` when the
per-run sweep grid should differ from the default, or rely on
`--boundary-join-candidate-sweeps-thresholds CSV` to drive both generation and
aggregation.
Use `--boundary-join-candidate-sweeps-min-records`,
`--boundary-join-candidate-sweeps-min-runs`,
`--boundary-join-candidate-sweeps-min-input-rows`,
`--boundary-join-candidate-sweeps-min-truth-supported-records`,
`--boundary-join-candidate-sweeps-min-truth-uncontained-records`,
`--boundary-join-candidate-sweeps-min-consolidating-records`,
`--boundary-join-candidate-sweeps-min-kept-consolidating-records`,
`--boundary-join-candidate-sweeps-min-truth-supported-consolidating-records`,
and the
matching retained-candidate recall floors when a recommendation must prove it
has enough repeated/labeled evidence before replay or strict-delta validation;
the defaults (`min-runs=1`, `min-input-rows=0`) preserve one-run smoke
compatibility.
Add `--variant-delta-filter-to-boundary-join-candidate-sweep-recommendations`
when the strict delta check should use the recommended boundary-join groups as
additional `--summary-filter-groups`, matching the partial-completion
recommendation workflow. When this strict-filter path consumes an already
generated boundary rank-1 TSV and `--compare-variant-plan`, the base compare arg
does not need to be repeated; it is required only while generating new boundary
variant-plan rows so those rows carry the replay arguments and
`required_report_sum` activity gate needed to prove the replay emitted at least
one boundary patch in the selected subset. Boundary sweep recommendation and
variant-plan rows also preserve
optional `required_eval_sum_delta`, `candidate_delta_gate`, and
`required_summary_sum_delta` columns from their source sweep rows; when the
source has no explicit gates, the boundary replay row defaults
`required_eval_sum_delta` to `interval_covered_75_recall>=0` and
both `candidate_delta_gate` and `required_summary_sum_delta` to
`recall_failure_completion_stitch_bridge_transcripts<=-1`. Add
`--boundary-join-candidate-sweeps-filter-to-partial-completion-plan-recommendations`
when the boundary sweep aggregation should search only the partial-completion
groups selected for stitch/bridge follow-up.
When adding `--read-remap`, pass `--bowtie2` and
`--bowtie2-build` if Bowtie2 lives in a benchmark environment that is not
currently activated. `--compare-only` checks for existing simulated reads and
truth before running comparisons, so a fresh outdir fails early with a clear
missing-input message.

To assemble real same-species RNA-seq reads and compare the output to a
GENCODE/Ensembl transcript truth set:

```bash
python3 bench/run_real_read_panel.py \
  --panel quick \
  --outdir work/real-read-panel \
  --tools mintx,mintx_adaptive,rnaspades \
  --max-pairs 20000 \
  --per-transcript-details \
  --per-record-details \
  --read-remap
```

The built-in real-read panels fetch public paired RNA-seq FASTQ subsets from
ENA by run accession, prepare the matching transcript reference, run
`bench/compare.py`, and write `real_read_summary.tsv`. `quick` currently covers
GENCODE human plus Ensembl Plants Arabidopsis; `public-eukaryote` also adds
Ensembl vertebrate zebrafish. Custom sample TSVs can specify an accession,
local `left`/`right` FASTQ files, transcript FASTA overrides, and optional
GTEx/Expression-Atlas-style expression tables. When expression weights are
present, `bench/evaluate_sim.py` also emits `eval_expression_weighted_*`
reference-coverage metrics. The same `--compare-variant` mechanism is available
for real-read panels, so high-recall and low-resource wrappers can be compared
on identical ENA or local FASTQ subsets and summarized with
`bench/summarize_compare_variants.py`, or directly from the runner with
`--variant-summary-out PATH` and optional
`--variant-summary-require-report-sum KEY>=VALUE` exercised-candidate gates.
The real-read runner also exposes the same strict no-regression gate as the
semi-real panel runner: `--variant-delta-out PATH --variant-delta-base BASE
--variant-delta-new CANDIDATE` validates `real_read_summary.tsv` with default
keys `sample_id,tool,replicate`, and `--variant-delta-report-sum-groups-out`
can first find species/sample groups where required candidate report counters
are nonzero; `--variant-delta-report-sum-require-passing-group` makes that
discovery step fail when the public-read candidate is only a no-op, while
`--variant-delta-filter-to-report-sum-passing-groups` reuses those passing
groups as the strict delta subset and records the applied groups in the delta TSV.
Use `--variant-delta-compare-groups-out` plus
`--variant-delta-filter-to-compare-passing-groups` when a public-read validation
should require both an exercised report counter and an aggregate eval movement
before narrowing the strict delta subset.
Raw GTEx sequencing reads may require
controlled-access approval; authorized GTEx FASTQs should be supplied as local
`left`/`right` files rather than assuming public download. The real-read runner
also forwards `--bowtie2` and `--bowtie2-build` to `bench/compare.py` when
`--read-remap` is enabled. `--compare-only` validates that the prepared reads
and `real_transcripts.fa` exist before launching comparisons, so a fresh or
wrong outdir fails early with a clear missing-input message.

For quick regression checks against simulated truth:

```bash
python3 bench/evaluate_sim.py \
  --truth work/sim.transcripts.fa \
  --assembly work/mintx.fa \
  --out work/mintx.eval.tsv \
  --per-transcript-out work/mintx.per_transcript.tsv \
  --per-record-out work/mintx.per_record.tsv \
  -k 25
```

The simulator evaluator credits an exact contained assembly record to every truth transcript that contains it, which matters for shared-exon isoform models. It also reports path-level truth metrics: exact single-record recall (`path_exact_recall`), full single-record recall with allowed overhangs (`path_full_recall`), emitted-path inflation (`path_isoform_inflation`), and exact-containment-based chimeric path rate (`path_chimeric_rate`). Interval recovery is reported both as full recall and as partial-inclusive counts: `interval_covered_transcripts`, `partial_interval_transcripts`, and `interval_covered_25/50/75_transcripts` with matching recall fractions. These show whether a rescue is converting missing transcripts into partial hits or moving partial hits toward full recovery. When truth FASTA headers carry `gene_id` or `copy_group`, it also reports gene-level recall, duplicate-copy-group recall, copy-specific diagnostic k-mer recall, and k-mer mixing safety metrics such as `kmer_multi_gene_record_fraction`, `kmer_multi_copy_group_record_fraction`, and `kmer_chimeric_candidate_record_fraction`. These flag assembled records whose own canonical k-mers are split across multiple truth genes or copy groups, which is useful when testing cross-component compaction or paralog-heavy simulations. Exact-containment `uncontained_contigs` is also split into `uncontained_truth_kmer_supported_contigs` and `uncontained_novel_kmer_contigs`, so structural/partial truth-supported records can be separated from records containing novel sequence. The optional per-record table classifies each assembly record as `truth_contained`, `contains_truth`, or `uncontained` and reports per-record truth k-mer precision, novel k-mer count, best truth-transcript k-mer coverage, best record-kmer fraction, and k-mer hit gene/copy-group lists, making it suitable for joining against MinTx component confidence rows. `bench/summarize_recall_failures.py --opportunity-out` can further turn the per-transcript detail TSV into bridge/extend/stitch completion buckets for unresolved partials, including terminal extension, terminal-then-stitch, internal stitch/bridge, k-mer-ordering, and no-hit-k-mer-full classes:

```bash
python3 bench/summarize_recall_failures.py \
  --case mintx:work/mintx.per_transcript.tsv:work/mintx.per_record.tsv \
  --out work/mintx.recall_failures.tsv \
  --opportunity-out work/mintx.partial_completion_opportunities.tsv \
  --opportunity-plan-out work/mintx.partial_completion_plan.tsv
```

`bench/compare.py --recall-failure-summary auto --recall-failure-opportunity-out auto
--recall-failure-opportunity-plan-out auto` automates the same step after
simulated-truth evaluation, writes per-run sidecars, and lifts the
`recall_failure_completion_*` columns into `summary.tsv`; the plan TSV ranks
bridge/extend/stitch families and includes ready-to-use backlog delta gates for
the next variant sweep. The semi-real and real-read panel runners forward the
same options and enable them automatically when a `recall_failure_*` aggregate
summary delta gate is present, or when panel-level partial-completion plan
aggregation/recommendation output is requested.
Cycle333's partial-to-full replay records the current focused workflow:
`bench/probe_partial_terminal_mate_chain_bridges.py --selected-bridge-id` keeps
the broad mate/terminal candidate TSV intact while materializing only audited
candidate IDs. The focused Arabidopsis degraded replay promotes
`terminal_mate_bridge_candidate_27`, extends two `AT1G02010` partial
transcripts by `165` bases, improves mean transcript coverage without
uncontained/chimeric records, and is summarized in
`work/readterm-partial-to-full-cycle333/cycle333_performance_summary.tsv`.
Cycle334 continues the partial-to-full route with a source-anchored
zero-extension stitch, reusing the mate-chain/read-pair style of evidence that
external RNA assemblers use for scaffold-like transcript completion. The
official replay promotes only `terminal_mate_bridge_candidate_40`: a terminal
source plus mate-chain target with exact terminal-boundary support, full
read-kmer support, and pair-supported component-novel k-mers. The selected
bridge adds `111` effective bases beyond the terminal source, improves
`AT4G02725.1` interval coverage and terminal gap, and leaves full/contained
recall flat with precision `1.0`, uncontained contigs `0`, and chimeric rate
`0.0`. The cycle-numbered table is
`work/readterm-partial-to-full-cycle334/cycle334_performance_summary.tsv`.
Cycle335 adds an effective-added-bases gate for that source-anchored stitch
class so diagnostic replays do not materialize rows that add no sequence beyond
their source. The official replay keeps only
`terminal_mate_bridge_candidate_47` with `--min-selected-added-bases 1` and
`--allow-selected-source-anchored-zero-extension-stitch`: it adds `104`
effective bases, improves `AT1G66852.1` k-mer coverage enough to convert one
full-kmer transcript, and keeps precision `1.0`, uncontained contigs `0`, and
chimeric rate `0.0`. Strict full, contained, full-or-contained, partial, and
interval-25/50/75 recall remain flat, so this is a safe k-mer completion step
rather than the still-needed partial-to-full interval breakthrough. The
cycle-numbered table is
`work/readterm-partial-to-full-cycle335/cycle335_performance_summary.tsv`.

Cycle336 moves the fullization focus back to near-full terminal extension and
adds `--min-candidate-gap-closed-bases` to
`bench/materialize_partial_terminal_extensions.py`, so read-kmer-safe terminal
candidates must close a meaningful number of endpoint-gap bases rather than
only pass a fractional gate. The official replay starts from Cycle335 and
selects the paired `partial_terminal_extension_6`/`7` rows for
`AT1G02010.5`/`.4`: one conflict-free 30 bp right-terminal extension closes
each 35 bp terminal gap to 5 bp, leaves full, contained, full-or-contained,
partial, and interval-25/50/75 recall flat, and moves mean transcript coverage
`0.24833826259457006 -> 0.24841410645458253` with precision `1.0`,
uncontained contigs `0`, and chimeric rate `0.0`. The cycle-numbered table is
`work/readterm-partial-to-full-cycle336/cycle336_performance_summary.tsv`.

Cycle337 adds `--allow-trimmed-exact-chained-read-kmer-safe-terminal-extension`
for the next iterative step: after a terminal record has already been
materialized by a previous extension chain, a bounded-overrun raw-read
extension may be trimmed to exactly close the remaining endpoint gap, but only
when the source is selected by `--terminal-record-prefix` and the junction is
read-kmer safe. The official replay starts from Cycle336 and selects the
`cycle336_effective_gap_closed_near_full_completion_` source for
`AT1G02010.5`/`.4`, closing the remaining right-terminal gap from 5 bp to
0 bp for both isoforms. Strict full, contained, full-or-contained, partial, and
interval-25/50/75 recall remain flat because both isoforms still have a large
left-side gap; mean transcript coverage moves
`0.24841410645458253 -> 0.24842674709791793`, with precision `1.0`,
uncontained contigs `0`, and chimeric rate `0.0`. The cycle-numbered table is
`work/readterm-partial-to-full-cycle337/cycle337_performance_summary.tsv`.

Cycle338 shifts the partial-to-full work from single-end residual closure to a
paired-end/mate-chain ordering gate, similar in spirit to the mate-supported
path ordering used by graph transcript assemblers but kept conservative inside
MinTx. The new
`degraded-terminal-mate-contained-order-v1` preset in
`bench/probe_partial_terminal_mate_chain_bridges.py` requires selected rows to
come from the zero-novel mate-chain order family. A broader retained-terminal
mate-graph diagnostic selected 27 rows but dropped precision to
`0.9904285569208896`, created `14` uncontained contigs, and raised chimeric
rate to `0.03056768558951965`, so it remains diagnostic-only. The official
Cycle338 replay starts from Cycle337 and selects only two contained order rows
(`terminal_mate_bridge_candidate_151` and `terminal_mate_bridge_candidate_222`).
Strict full, contained, and full-or-contained recall remain flat, but partial
recall moves `0.66 -> 0.6633333333333333`, interval-25 recall moves
`0.4266666666666667 -> 0.43`, and mean transcript coverage moves
`0.24842674709791793 -> 0.249513217118427` while preserving precision `1.0`,
uncontained contigs `0`, and chimeric rate `0.0`. The cycle-numbered table is
`work/readterm-partial-to-full-cycle338/cycle338_performance_summary.tsv`.

Cycle339 promotes the next mate-supported fullification step with
`degraded-terminal-mate-pair-supported-chain-v1`. It requires selected rows to
match the paired mate-chain bridge family, caps the local walk at two path
edges, requires at least 30 component-novel k-mers with at least 50% paired-read
support, and rejects novel sequence whose support comes only from one source
side. The broad diagnostic still improved coverage but allowed unsafe
uncontained records, so the official replay starts from Cycle338 and selects
four truth-contained paired mate-chain rows for `AT3G46440`, `AT3G48480`,
`AT4G15562`, and `AT3G44560`. Strict full, contained, full-or-contained, and
partial recall remain flat, but interval-25 recall moves `0.43 ->
0.43333333333333335`, interval-50 recall moves `0.18666666666666668 ->
0.19`, mean transcript coverage moves `0.249513217118427 ->
0.2509801168841485`, and k-mer recall moves `0.13060265807270952 ->
0.13200577634089972` while preserving precision `1.0`, uncontained contigs
`0`, and chimeric rate `0.0`. The cycle-numbered table is
`work/readterm-partial-to-full-cycle339/cycle339_performance_summary.tsv`.

Cycle340 adds a narrower overlap-closed paired mate-chain preset,
`degraded-terminal-mate-overlap-closed-pair-chain-v1`. This keeps the
transcript-graph-style paired scaffold logic but only promotes mate-to-mate
bridges whose local walk has `gap_equivalent_bases=0`, at most two path edges,
complete read-kmer support, no single-source-only novel k-mers, and at least
seven paired-supported component-novel k-mers at fraction `0.3`. Starting from
the Cycle339 replay, it selects two truth-contained rows for `AT5G07360` and
`AT4G02725`. Strict full, contained, full-or-contained, partial, interval-25,
interval-50, and interval-75 recall remain flat; mean transcript coverage moves
`0.2509801168841485 -> 0.25102479298243596`, k-mer recall moves
`0.13200577634089972 -> 0.1322071972115158`, and mean largest gap moves
`1371.83 -> 1371.71` while preserving precision `1.0`, uncontained contigs
`0`, and chimeric rate `0.0`. The cycle-numbered table is
`work/readterm-partial-to-full-cycle340/cycle340_performance_summary.tsv`.

Cycle341 moves the partial-to-full workflow from broad diagnostics to a focused
read-backed chain-to-terminal stitch. `bench/materialize_partial_terminal_bridge_stitches.py`
now accepts repeated `--selected-stitch-id` filters, so all bridge/terminal
overlap candidates remain auditable in the TSV while only inspected candidate
IDs are materialized. The official replay starts from Cycle340, scans 17 ready
chain/terminal exact-overlap stitches, and materializes only
`partial_terminal_bridge_stitch_candidate_2`
(`partial_terminal_mate_chain_149` into `partial_terminal_bridge_stitch_14`)
with `--terminal-drop-policy contained`. This replaces the contained terminal
record instead of adding another duplicate fragment.

Strict full, contained, full-or-contained, partial, interval-25, interval-50,
and interval-75 recall remain flat. The useful movement is that `AT3G55380.2`
extends its covered interval from `624-829;864-997` to `624-855;864-997`, so
mean transcript coverage moves `0.25102479298243596 ->
0.25111172043144964` while record inflation stays `1.4633333333333334`.
Precision remains `1.0`, uncontained contigs remain `0`, and chimeric rate
remains `0.0`. The cycle-numbered table is
`work/readterm-partial-to-full-cycle341/cycle341_performance_summary.tsv`.

Cycle342 adds a truth-free target-length guard for the same chain-to-terminal
stitch surface. `bench/materialize_partial_terminal_bridge_stitches.py` now
reports `target_added_bases` and accepts `--max-target-added-bases`, filtering
materialization to stitch rows that add no more than the configured number of
bases beyond the target terminal record. This is a conservative scaffold guard:
the broad Cycle341 residual replay selected 15 rows after the Cycle341 official
stitch, but contained terminal replacement lowered coverage on two transcripts.
With `--max-target-added-bases 0`, Cycle342 keeps only four target-equivalent
replacement rows and filters 12 over-extension rows before materialization.

Strict full, contained, full-or-contained, partial, interval-25, interval-50,
interval-75, mean transcript coverage, and k-mer recall are unchanged versus
Cycle341. Precision remains `1.0`, uncontained contigs remain `0`, chimeric
rate remains `0.0`, record inflation remains `1.4633333333333334`, and assembly
bases remain `131176`. This cycle does not claim recall improvement; it locks
down the broad bridge-stitch surface so future widening cannot silently trade
partial coverage for longer but off-target terminal replacements. The
cycle-numbered table is
`work/readterm-partial-to-full-cycle342/cycle342_performance_summary.tsv`.

Use `bench/summarize_partial_completion_plans.py --summary panel_summary.tsv`
to aggregate those per-run plans by species, scenario, sample, or variant; the
panel runners expose the same post-processing step as
`--partial-completion-plan-summary-out`, with optional per-run output and
completion family/bucket filters. Add
`--partial-completion-plan-summary-recommendation-out` to keep the top passing
plan per group together with a `--variant-delta-summary-filter ...` hint and the
candidate backlog gate for the follow-up strict sweep. Opportunity plans and
recommendation rows also write that backlog movement as
`required_summary_sum_delta`, so strict delta rechecks the selected group's raw
`recall_failure_completion_*` shrinkage without needing an extra candidate-gate
flag. For concrete bridge/extend/stitch families, recommendation rows also default
`required_eval_sum_delta` to `interval_covered_75_recall>=0` unless the source
plan already supplies a stricter eval-delta gate, so the replay cannot pass by
shrinking a partial backlog while losing 75%-covered transcript recovery. Add
`--partial-completion-plan-summary-recommendation-min-full-recovery-coverage-gap-improvement
0.05` when the generated recommendation should also require the selected replay
to shrink the partial-to-full coverage gap under strict delta; use repeated
`--partial-completion-plan-summary-recommendation-required-eval-sum-delta` for
other custom eval-delta gates such as k-mer coverage-gap movement. Use the
`--partial-completion-plan-summary-min-*` runner floors, or the matching
summarizer flags such as `--min-transcripts` and `--min-runs`, when the next
extend/bridge/stitch replay should require enough unresolved, high-coverage,
near-full, or full-kmer partial backlog before a recommendation can pass. The
recommendation TSV can be passed back to
`bench/summarize_mintx_run_deltas.py --summary-filter-groups` so the strict
replay uses exactly the selected species/scenario/sample subset.
When one group contains multiple bridge/extend/stitch follow-up families, add
`--partial-completion-plan-summary-recommendation-split-by-next-stage` in the
panel runners, or `--recommendation-split-by-next-stage` in the summarizer, to
write the top passing recommendation per `group` and `next_recommendation_stage`.
That keeps terminal-extend, terminal-then-stitch, and boundary-join replay
branches visible in one mixed recommendation TSV while preserving the old
one-row-per-group default.
Use `--partial-completion-plan-summary-next-recommendation-stage STAGE` in the
panel runners, or `--next-recommendation-stage STAGE` in the summarizer, when a
discovery pass should emit and require only one follow-up branch. The runner
sidecar auto-enable checks respect that stage filter, so an extend-only partial
queue does not request mate-union summaries just because another family would
use them. Unknown stage names are rejected by the CLI instead of producing an
empty queue after a typo.
When strict delta also consumes the partial recommendation TSV with
`--variant-delta-filter-to-partial-completion-plan-recommendations`, a single
partial queue stage is forwarded automatically as
`--summary-filter-group-next-stage`; use
`--variant-delta-summary-filter-group-next-stage` only when overriding that
inference or when reading a mixed recommendation TSV. If the partial
recommendation output is split by stage and no single stage can be inferred, the
runner now fails fast instead of validating a mixed-stage partial group set.
Aggregate and recommendation rows report both `priority_rank` across the whole
group and `next_stage_priority_rank` within the row's
`next_recommendation_stage`, so a mixed bridge/extend/stitch group can show the
top boundary-join candidate as stage-rank 1 even when terminal extension remains
the global rank-1 backlog. They also expose `next_replay_phase` and
`next_replay_order`, a fixed experimental order (`guarded_terminal_extend` = 1,
`mate_union_stitch` = 2, `boundary_join_bridge` = 3) that downstream automation
can sort on without parsing `completion_family` names.
Partial-completion aggregate and recommendation rows also include
`next_recommendation_stage`, `next_variant_plan_option`, and
`next_required_report_sum` hints. They also include
`next_partial_filter_option`, naming the panel-runner flag that makes the next
read-terminal, mate-union, or boundary-join aggregator consume the selected
partial recommendation subset. Terminal-extend rows also include
`next_applied_replacement_filter_option` and `next_guard_effect_filter_option`
for the optional applied replacement/guard diagnostic aggregators, and
recommendation rows add `summary_filter_group_paths`, mirroring the per-run
opportunity plan `source_paths`, plus
`next_summary_filter_group_args` with the stage-scoped
`--summary-filter-groups ... --summary-filter-group-next-stage ...` handoff plus
`next_panel_filter_args` with the panel-runner
`--partial-completion-plan-summary-recommendation-in ... <branch-filter>` handoff,
and `next_branch_recommendation_panel_args` with the same partial input plus the
branch aggregate/rank-1 recommendation outputs and inferred group-by columns.
The read-terminal candidate, mate-union, and boundary-join branch aggregators
preserve those values as `summary_filter_group_replay_phase` and
`summary_filter_group_replay_order` on their aggregate and rank-1 rows, so the
chosen partial replay order remains visible after branch calibration. They also
preserve semicolon-separated `required_report_sum`, `required_eval_sum_delta`,
`candidate_delta_gate`, and `required_summary_sum_delta` values through branch
aggregate, rank-1 recommendation, and variant-plan rows; a partial
recommendation that combines `interval_covered_50_recall>=0` with
`full_interval_or_truth_contained_coverage_gap<=-0.05` therefore keeps that
partial-to-full coverage-gap shortcut all the way into the branch replay gate.
Use that order as the current bridge/extend/stitch plan for already recovered
partials: first relation-guarded terminal extend on the partial subset with
contained same-component evidence, then mate-union stitch for residual terminal
gap cases, then boundary-join bridge sweeps for internal stitch/bridge cases.
Add `--partial-completion-plan-summary-next-branch-min-runs` and
`--partial-completion-plan-summary-next-branch-min-input-rows` when those
copy/paste branch handoffs should also require repeated evidence in the next
read-terminal candidate, mate-union, or boundary-join aggregator.
Terminal-extend branch handoffs default their emitted candidate-summary replay
args to `--next-branch-read-terminal-candidate-relation-guard
terminal-extension-or-overlap`; pass the panel-runner
`--partial-completion-plan-summary-next-branch-read-terminal-candidate-relation-guard any`
when a calibration handoff should compare unguarded candidate recommendations.
The derived `next_branch_aggregate_out` and
`next_branch_rank1_recommendation_out` columns expose those output paths without
requiring downstream automation to parse the args string.
For read-terminal candidate and mate-union branches,
`next_branch_variant_plan_out` and `next_branch_variant_plan_panel_args` also
emit the safe runner-ready compare-variant plan handoff. Boundary-join rows emit
the same handoff only when the partial summarizer is given
`--boundary-join-candidate-sweeps-base-compare-arg`, because their variant plan
needs an explicit non-no-op base compare argument. The semi-real and real-read
panel runners forward their `--boundary-join-candidate-sweeps-base-compare-arg`
into this partial summary step, so a single panel invocation can carry selected
stitch/bridge partial groups through branch calibration and into a replayable
boundary-join variant plan.
They also include `next_branch_strict_delta_filter_args`, pointing strict delta
at the branch rank-1 recommendation TSV produced by that handoff with the
matching `--summary-filter-group-next-stage`. When a branch variant plan can be
emitted, `next_branch_strict_delta_out` and `next_branch_replay_panel_args`
combine that variant plan, the branch rank-1 recommendation TSV, the matching
runner `--variant-delta-filter-to-*` flag, and a derived strict-delta output
path for the follow-up replay panel. The replay handoff includes an explicit
empty `default` compare variant so the strict delta gate has baseline rows while
the runner infers the branch candidate label from the replay plan, or, for
multi-row replay plans, from the single passing `compare_variant` carried by the
rank-1 recommendation TSV. In that replay-only shape, the branch recommendation
path is treated as an existing strict-delta group TSV when the matching branch
aggregate output is absent, and the runners fail fast if the TSV is missing. The
replay compare-variant plan is also preflighted before variant-label inference,
so missing or malformed plan handoffs fail during runner argument validation.
When the boundary-join rank-1 TSV and compare-variant plan already exist, that
strict-delta replay no longer needs
`--boundary-join-candidate-sweeps-base-compare-arg`; the base arg remains
required only when emitting a new boundary-join variant plan.
Terminal-extend rows also include `next_applied_replacement_panel_filter_args` and
`next_guard_effect_panel_filter_args` handoffs for those diagnostics. Terminal
extend recommendations also include `next_terminal_extend_panel_filter_args`,
which uses
`--read-terminal-extend-calibration-filter-to-partial-completion-plan-recommendations`
to bundle the candidate, applied replacement, and guard-effect partial filters
for a single guarded-extend calibration run. Pair it with
`--read-terminal-extend-calibration-out-prefix PREFIX` in the panel runner to
write the three aggregate, rank-1 recommendation, and variant-plan outputs with
consistent `PREFIX.candidate.*`, `PREFIX.replacement.*`, and `PREFIX.guard.*`
names.
The derived `next_terminal_extend_calibration_out_prefix` column exposes that
prefix without requiring downstream automation to parse the panel args, and
the candidate, replacement, and guard rank-1 recommendation/variant-plan paths
are also exposed as individual `next_terminal_extend_calibration_*_out` columns.
`next_terminal_extend_calibration_compare_variant_plan_args` lists the candidate,
replacement, and guard compare-variant plan TSVs for the replay panel. The
matching strict-delta output path is available as
`next_terminal_extend_calibration_strict_delta_out`, while
`next_terminal_extend_calibration_strict_delta_filter_args` exposes the lower
level `--summary-filter-groups` handoff for the three rank-1 TSVs.
`next_terminal_extend_calibration_replay_panel_args` is the second-stage replay
handoff: it consumes the generated candidate/replacement/guard variant plans and
rank-1 TSVs, enables
`--variant-delta-filter-to-read-terminal-extend-calibration-recommendations`, and
writes the derived strict-delta TSV. Add the chosen `--variant-delta-new LABEL`
when a calibration bundle contains several candidate labels; the panel runners
then use that same label as the default `--summary-filter-group-compare-variant`
for the recommendation TSVs. The per-branch
`next_terminal_extend_calibration_candidate_replay_panel_args`,
`next_terminal_extend_calibration_replacement_replay_panel_args`, and
`next_terminal_extend_calibration_guard_replay_panel_args` columns replay only
one generated variant plan plus its matching rank-1 TSV and strict-delta filter,
letting the runner infer the candidate label from that narrower plan/group pair
when a full calibration bundle would otherwise need a manual label choice. The
matching per-branch strict-delta output paths are exposed separately as
`next_terminal_extend_calibration_candidate_strict_delta_out`,
`next_terminal_extend_calibration_replacement_strict_delta_out`, and
`next_terminal_extend_calibration_guard_strict_delta_out`, so automation can
collect the candidate/replacement/guard replay results without parsing those
copy/paste args strings.
Recommendation rows also include
`next_terminal_extend_calibration_panel_args` as the combined copy/paste form
with the selected partial recommendation input, the calibration filter, a
derived output prefix, and the guarded candidate-summary relation knob. Direct
runner invocations of the calibration filter use the same default through the
candidate-summary relation guard's `auto` mode, so manual terminal-extend probes
start from the guarded partial subset unless `any` is passed explicitly;
terminal-extend backlogs point to the read-terminal candidate recommendation
stage, terminal-then-stitch backlogs to mate-union recommendations, and internal
stitch/bridge backlogs to boundary-join candidate sweeps. These are not strict
gates by themselves; they make the next bridge/extend/stitch calibration step,
its selected partial subset, and its expected replay activity counter
machine-readable beside the selected backlog gate.
Pass
`--partial-completion-plan-summary-recommendation-required-report-sum next` when
those family-level activity hints should be promoted into `required_report_sum`
on the recommendation TSV, allowing a follow-up strict delta run that consumes
the partial recommendation as `--summary-filter-groups` to require that the
matching extend, mate-union, or boundary-join counter actually fired. When this
mode may recommend `extend_then_stitch`, the panel runners also auto-enable
per-run mate-union summaries so the promoted
`read_terminal_mate_union_summary_terminal_gap_improved>=1` activity gate is
available to strict delta; bucket filters such as
`--partial-completion-plan-summary-bucket terminal_extend` keep that mate-union
sidecar disabled when terminal-then-stitch cannot be recommended.
Panel runners can wire that automatically with
`--variant-delta-filter-to-partial-completion-plan-recommendations`, which runs
the recommendation summary before the strict delta gate and reuses the selected
groups as additional `--summary-filter-groups` input. The legacy
`--variant-delta-require-partial-completion-candidate-delta-gates` switch remains
available for older recommendation TSVs that only carry `candidate_delta_gate`;
new recommendation rows use `required_summary_sum_delta` for the same
group-local backlog proof, for example
`recall_failure_completion_extend_transcripts<=-1`. For the concrete guarded
extend replay, `bench/summarize_read_terminal_candidate_recommendations.py
--summary panel_summary.tsv --variant-plan-out PATH` aggregates the candidate
gate recommendation sidecars and writes the `compare_variant` / `compare_arg`
plan that the next panel run can consume directly.
When a later replay should consume a previously generated partial recommendation
TSV instead of regenerating it in the same runner invocation, pass
`--partial-completion-plan-summary-recommendation-in PATH`; follow-up
read-terminal, mate-union, boundary-join, and strict-delta filters use that path
in preference to `--partial-completion-plan-summary-recommendation-out`, and
the runners fail fast when the input TSV is missing. For strict-delta reuse, a
single non-empty `next_recommendation_stage` or
`summary_filter_group_next_stage` in the input TSV is forwarded automatically as
`--summary-filter-group-next-stage`; mixed-stage input requires explicit
`--variant-delta-summary-filter-group-next-stage`.

`bench/probe_component_cross_compact_safety.py` builds a terminal-overlap trap where paired transcripts share only a below-`k` suffix-prefix overlap, simulates reads, and compares same-component approximate overlap compaction against opt-in cross-component compaction. Its summary reports both exact-containment path chimerism and k-mer mixing metrics, covering cases where an unsafe terminal merge is not obvious from multi-gene k-mer hits alone. Cross-component approximate compaction is guarded by `--component-approx-overlap-compact-cross-min-pair-support` and defaults to requiring at least one unique paired-read tail-to-head support; threshold `0` is a diagnostic-only unsafe mode. The current DRR001237 public-read check is summarized in `work/public-panel-20k/d001237-crossguard-summary.tsv`: guarded cross rejects `6262` candidates, performs `4` approximate merges, and keeps remap/Mbase essentially at the same-component baseline (`3.016` versus `3.012`), while the old unsafe threshold-0 run performed `48` merges and is not a preset candidate.

```bash
python3 bench/diagnose_component_confidence_truth.py \
  --confidence work/mintx.component_confidence.tsv \
  --per-record work/mintx.per_record.tsv \
  --out work/mintx.confidence_truth.tsv \
  --summary-out work/mintx.confidence_truth.summary.tsv \
  --filter-summary-out work/mintx.confidence_filter_summary.tsv
```

The optional filter summary ranks simple truth-labeled confidence filter hypotheses by uncontained-drop rate minus truth-supported-drop rate. Component confidence rows also include adjacent-junction pair support diagnostics and same-component exact internal-deletion diagnostics: direct support for each neighboring unitig boundary, broader spanning pair support across a small unitig window on both sides, whether a record can be explained as a one-gap exact deletion of a longer same-component record, how the deleted source-only segment's k-mers are shared with the target and other same-component records, pair-link support from each flank into that source-only segment versus across the skip, and component-local fit error when the target or source alternative is removed. These fields are intended for calibration before changing MinTx defaults, not as assembler-side prunes by themselves.

High-k-mer records that are not exact-contained in truth can be further split
into terminal fragments, near-full internal variants, lower-similarity records,
and left/right truth-gap direction. Exact truth-contained records are summarized
from evaluator hit coordinates instead of realigned, so the same command can be
run without `--only-uncontained` to contrast truth-supported and uncontained
structure classes. The output also reports internal record/truth gap counts,
large-gap counts, maximum internal gap sizes, and an `internal_gap_class` such
as `truth_deletion_like` or `mixed_internal_gaps`:

```bash
python3 bench/diagnose_record_truth_structure.py \
  --truth work/sim.transcripts.fa \
  --assembly work/mintx.component_paths.fa \
  --confidence-truth work/mintx.confidence_truth.tsv \
  --out work/mintx.record_truth_structure.tsv \
  --summary-out work/mintx.record_truth_structure.summary.tsv \
  --filter-summary-out work/mintx.record_truth_structure.filter_summary.tsv \
  --only-uncontained
```

The optional filter summary treats `uncontained + truth_deletion_like` as the
target class and ranks simple truth-free filters, including residual/abundance,
junction-support, and exact-internal-delete compounds, by target-drop rate minus
truth-supported-drop rate. Use it as a selector-audit table before moving any
structural cleanup into Rust.

Variant matrix:

```bash
python3 bench/matrix.py \
  --left work/sim_1.fq \
  --right work/sim_2.fq \
  --truth work/sim.transcripts.fa \
  --outdir work/matrix \
  --mintx-bin target/release/mintx \
  --revcomp-right \
  --gfa \
  --paths \
  --path-mode coverage \
  --per-transcript-details \
  -k 25 \
  --min-len 150
```

Component fit-prune sweep:

```bash
python3 bench/probe_component_fit_prune.py \
  --outdir work/probe-component-fit-prune \
  --mintx-bin target/release/mintx \
  --seeds 7,11,13,17,19,23 \
  --low-fit-fractions 0,0.002,0.005,0.01,0.02,0.05 \
  --high-residual-fractions 0 \
  --component-preset large-clean
```

The probe generates shared-exon isoform simulations, runs `--component-paths`
with each NNLS-fit pruning threshold, evaluates the component FASTA against
truth, and writes both `summary.tsv` and `summary.aggregate.tsv`. Add
`--per-record-details` when calibrating confidence/pruning thresholds so each
run also keeps an assembly-record truth-label table.

Native component terminal-trim sweep:

```bash
python3 bench/probe_component_terminal_trim.py \
  --left work/degraded_1.fq \
  --right work/degraded_2.fq \
  --truth work/degraded.transcripts.fa \
  --outdir work/probe-component-terminal-trim \
  --mintx-bin target/release/mintx \
  --revcomp-right \
  --component-preset degraded-recall \
  --scan-kmers 64 \
  --min-runs 2 \
  --count-slacks 0,1,2 \
  --max-bases 8,16,32 \
  --include-preset degraded-clean
```

The sweep wraps `bench/compare.py --tools mintx`, keeps the component FASTA as
the evaluated assembly, and writes baseline deltas for path recall, precision,
chimeric rate, runtime, RSS, and output size. Use `--read-remap` on real-read
panels when no truth FASTA is available. `--include-preset degraded-clean`
adds the named assembler preset as a separate row beside the manual grid. After
running multiple seeds or species, aggregate the settings with:

```bash
python3 bench/summarize_component_terminal_trim.py \
  --summary seed7 work/probe-component-terminal-trim-degraded-seed7/summary.tsv \
  --summary seed13 work/probe-component-terminal-trim-degraded-seed13/summary.tsv \
  --summary seed17 work/probe-component-terminal-trim-degraded-seed17/summary.tsv \
  --out work/probe-component-terminal-trim-degraded-aggregate/summary.tsv
```

The current three-seed cleanup candidate is available as
`mintx assemble --component-terminal-trim-preset degraded-clean`, and through
`bench/compare.py --mintx-component-terminal-trim-preset degraded-clean`. The
refreshed degraded aggregate keeps a separate `preset_degraded-clean` row; it
passes all three seeds and matches the manual `trim_s64_r2_c0_b16` row on
quality, output-base ratio, and trimmed bases. The aggregate now also writes
`selection_rank`, `recommended`, `selection_status`, and `selection_reason` so
baseline rows are not mistaken for cleanup candidates and rejected settings
carry the threshold that failed. The current refreshed decision table is
`work/probe-component-terminal-trim-degraded-aggregate/summary.selection.tsv`.

To convert raw comparison summaries into a compact SOTA-style tool table, use:

```bash
python3 bench/summarize_tool_leaderboard.py \
  --summary work/compare-large192-skew64-seed37/summary.tsv \
  --summary work/compare-large192-skew64-seed53/summary.tsv \
  --out work/large192-tool-leaderboard.tsv
```

It pairs tools by dataset/sample/seed/replicate, chooses a truth-aware quality
metric when available or read-remap otherwise, and reports win counts plus mean
ranks for quality, partial-inclusive interval recovery, mean transcript
coverage, transcript k-mer recovery, time, RSS, compactness, and remap density
whenever those columns are present. When full-recall and mean-coverage columns
are both available, it also reports full-recovery coverage gaps and conversion
rates, making it easier to spot tools that already cover transcript sequence but
still need bridge/extend/stitch work to emit full single-record transcripts.
For per-cycle review, `bench/summarize_cycle_performance.py` compares a current
leaderboard or summary snapshot against labeled previous snapshots and writes
both TSV and Markdown tables:

```bash
python3 bench/summarize_cycle_performance.py \
  --snapshot "Cycle 28=work/cycle28/leaderboard.tsv" \
  --snapshot "Cycle 37=work/cycle37/leaderboard.tsv" \
  --snapshot "Cycle 38=work/cycle38/leaderboard.tsv" \
  --tool-label mintx \
  --out work/cycle38/performance.tsv \
  --markdown-out work/cycle38/performance.md
```

Snapshots may be raw `summary.tsv`/`panel_summary.tsv` files or aggregated
leaderboards. The script matches rows by `tool_label` (or `tool` when no
`tool_label` column exists), averages repeated rows per snapshot, and reports
current, earlier-cycle, delta, and ratio columns for the requested metrics.
Cycle reports should label every snapshot by an explicit `Cycle N` identifier
rather than relative names such as `current` or `ten cycles ago`, so future
summaries remain traceable after the thread context has moved on.

## CLI

```bash
mintx assemble -1 reads_1.fq.gz -2 reads_2.fq.gz -k 25 -m 4 -l 200 \
  -o mintx.transcripts.fa --report mintx.report.tsv \
  --gfa mintx.graph.gfa --bridges mintx.bridges.tsv \
  --pair-links mintx.pair_links.tsv --components mintx.components.tsv \
  --paths mintx.paths.fa --junction-contigs mintx.junction_contigs.fa \
  --component-paths mintx.component_paths.fa \
  --component-confidence mintx.component_confidence.tsv \
  --component-tier-prefix mintx.component_paths \
  --component-source-sink-candidates mintx.source_sink_candidates.fa \
  --component-source-sink-candidate-records mintx.source_sink_candidates.records.tsv \
  --path-mode coverage --component-preset large-clean
```

Important options:

- `-k, --k`: k-mer length, default `25`; the current u64 backend supports `3..=31`.
- `-m, --min-count`: solid k-mer threshold, default `4`. Lower values can recover very low-coverage sequence but admit more read-error k-mers into transcript paths.
- `-l, --min-len`: minimum output sequence length.
- `--counter memory|bucket`: choose the in-memory counter or the minimizer-bucketed external counter.
- `--buckets`: number of temporary files for `--counter bucket`.
- `--minimizer-len`: minimizer length for `--counter bucket`.
- `--max-bucket-kmers`: recursively split buckets that would load more than this many k-mers.
- `--split-buckets`: number of sub-buckets used for recursive splitting.
- `--bucket-overflow chunk|split`: choose sorted chunk merge or recursive hash splitting for oversized buckets.
- `--merge-fan-in`: maximum chunk files merged at once in chunk overflow mode.
- `--revcomp-right`: reverse-complement right reads before assembly, useful for many paired-end transcriptome libraries.
- `--profile-only`: count k-mers, write the normal report when `--report` is set, and exit before graph assembly. This is intended for cheap preflight tuning such as low-depth public-read heuristics.
- `--primary-output-mode unitigs|component-paths`: choose what `-o/--output` contains. The default `unitigs` preserves the compact graph-contig output; `component-paths` writes the final component-path transcript records to the primary FASTA and records `primary_output_mode=component-paths` in the report. When `--component-paths` is also supplied, MinTx writes the same component FASTA there as a sidecar for existing evaluation scripts.
- `--gfa`: writes a GFA1 graph for emitted unitigs and their directed boundary overlaps.
- `--bridges`: writes read-threaded unitig-to-unitig support for downstream sparse path inference.
- `--pair-links`: writes paired-end fragment unitig-to-unitig span support for downstream component solvers.
- `--components`: writes weak components of the transcript candidate graph, including branch counts and internal/external pair-link support.
- `--paths`: writes a sparse FASTA path cover using bridge-supported graph-compatible unitig joins.
- `--junction-contigs`: writes a supplemental FASTA of high-confidence unambiguous direct-bridge walks. It is useful for diagnostic union experiments and missing-interval analysis, but it is not part of the default transcript output because it raises record inflation.
- `--component-paths`: writes an experimental component-level multi-path FASTA by seeding from the greedy path cover, then adding residual edge-flow paths for large branchy DAG components, with bounded beam fallback for cyclic components. Residual extras are split at weak edges not seen in seed paths, selected paths can be coverage-aware weak-end trimmed within a small base-loss cap, overlapping records in the same component can be stitched with chain-preserving, length-aware tie-breaks, and selected paths can be recombined at shared unitigs, direct existing candidate edges between selected paths, direct shortcut edges within a selected path, or short support-gated connector walks through bounded crossover repair. Junction-prefix stitches can resolve same-overlap ties toward longer component-anchored records before unanchored junction-only records are discarded, long-anchor deletion-only junction patches can add short exon-skipping variants without emitting free junction-only contigs, graph-kmer validated deletion patches can add novel deletion junctions when all crossing k-mers are present in the graph, and optionally allow zero-novel recycled crossing k-mers only under an anchor-parts guard, internal-merge patches can extend a component record from another same-component record when the left suffix exactly anchors inside the right record, prefix-graft patches can add a missing 5' prefix from a graph-fill-free same-component record whose internal sequence anchors the suffix record's start, suffix-graft patches can add a missing 3' suffix from a graph-fill-free same-component record whose internal sequence anchors the prefix record's end, bubble-merge patches can expand reciprocal same-component shared-anchor gaps when the new join's crossing k-mers are graph-supported and novel, reciprocal segment-chain patches can add the shorter direction from a same-component exact-overlap pair after final pruning, singleton high-support segment-chain patches can add a unique same-component exact-overlap candidate when it is long and strongly bridge-supported, and optional boundary-join patches can add strict unitig-boundary prefix/suffix joins that pass pair-consistency and abundance-fit gates. Crossover candidates shorter than a component-relative selected-path length floor are rejected to reduce short redundant records, and final records fully contained in longer same-component records, made contained by trimming a tiny terminal overhang, or optionally short relative to enough longer same-component alternatives are removed. Same-length near-duplicate filtering prefers original non-patch records over patch-derived records before comparing bridge support. Low-novelty graph-fill extras must pass a seed-relative pair-consistency guard. The report records phase-level runtime timings, raw/split/trimmed/stitched/crossover/connector/junction-delete/graph-delete/internal-merge/prefix-graft/suffix-graft/bubble-merge/reciprocal-chain/singleton-chain/boundary-join/contained-filtered/terminal-overhang-filtered/short-relative-filtered/pruned counts, selected-path pair-consistency, long-pair-rate, and graph-fill-fraction summaries, plus non-emitting source-to-sink candidate diagnostics: pair-gate, selected-envelope, combined/source/sink terminal-support, strict edge-support, and terminal-graph-fill counts for full-length path calibration without emitting unsafe candidates.
- Boundary-join non-consolidating rescue is opt-in and still requires an enabled support, score, or abundance rescue gate. `--component-boundary-join-rescue-max-effect-prefix-suffix-overlap-fraction` and `--component-boundary-join-rescue-max-effect-min-end-fraction` add effect-based ceilings against the pre-patch same-component records; `0.0` disables each guard. The min-end guard uses the shorter of the candidate's prefix-supported and suffix-supported effect spans divided by candidate length, and rejected candidate diagnostics report `effect_min_end_fraction_above_max`.
- `--component-output-mode ranked|read-kmer-cover`, `--component-max-output-bases`, `--component-read-kmer-weight-cap`, `--component-read-kmer-cover-candidate-limit`, `--component-read-kmer-cover-record-penalty`, `--component-read-kmer-cover-repeat-component-penalty-fraction`, `--component-read-kmer-cover-total-weight`, `--component-read-kmer-cover-replacement-weight`, `--component-read-kmer-cover-external-pair-bonus-weight`, and `--component-min-novel-kmer-fraction`: optional final selection for `--component-paths`. The default `ranked` with zero budget preserves the previous component FASTA. `read-kmer-cover` greedily maximizes capped read-kmer support per emitted component base within a base budget, can skip records whose component k-mers are mostly already covered by selected records, and reports component-level output/novelty/budget filter counts. The repeat-component penalty fraction defaults to `1.0` for the previous uniform record-opening cost; lower values discount the opening penalty for later records from a component that is already represented in the selected output. The replacement-weight diagnostic adds a fraction of already-covered read-kmer support back to partially overlapping candidates; it defaults to `0.0` and is not part of any public preset. The external-pair bonus is another opt-in selector feature: it adds each record's best pair-link support to another candidate record times the supplied weight before the density denominator. `--component-approx-overlap-compact-min-overlap`, `--component-approx-overlap-compact-max-overlap`, `--component-approx-overlap-compact-min-identity`, `--component-approx-overlap-compact-seed-k`, `--component-approx-overlap-compact-max-prefix-hits`, and `--component-approx-overlap-compact-max-iterations` optionally compact unique same-component approximate suffix-prefix overlaps after final component selection; defaults keep this disabled. `--component-approx-overlap-compact-cross-component` can also consider cross-component overlaps, but those candidates must pass `--component-approx-overlap-compact-cross-min-pair-support` paired-end support from the left record tail to the right record head, ignore shared unitigs when measuring that support, and reject singleton-sided cross merges by default. Set the support threshold to `0` only for unsafe diagnostics.
- `--component-confidence`: writes a TSV for the final component-path records with an exclusive `hard|normal|soft` confidence tier, a lightweight confidence score, NNLS fitted abundance, fitted abundance fraction, fitted mean coverage, residual fraction, bridge-support density, graph-fill fraction, final-record pair-consistency and long-pair support/rate, direct and spanning adjacent-junction pair-support summaries, same-component exact internal-deletion source counts/lengths/source-fit ratios, deleted-segment k-mer sharing summaries, deleted-segment pair-link support summaries, exact-delete leave-one-out fit summaries, patch class, and the original path string. This does not change the primary FASTA.
- `--component-tier-prefix`: writes exclusive tier FASTAs as `<prefix>.hard.fa`, `<prefix>.normal.fa`, and `<prefix>.soft.fa`, preserving the original `MinTx_cpN` record IDs and adding the same confidence/fit/pair/junction/internal-delete/deleted-segment evidence fields to the headers. It can be used together with `--component-confidence`, and both outputs can be requested even when `--component-paths` itself is omitted.
- `--component-prune-low-fit-abundance-fraction`, `--component-prune-high-fit-residual-fraction`, and `--component-prune-fit-soft-only`: optional final component-path pruning based on the same component-local NNLS fit. The thresholds default to `0` and preserve the previous FASTA. When enabled, low fitted-abundance-fraction or high residual records can be removed after output selection; `--component-prune-fit-soft-only` limits those removals to `soft` confidence-tier records so hard/normal records are treated as protected evidence. At least one representative record is kept per component, and the report records prune thresholds, removed counts, protected representative counts, and tier-protected counts.
- `--component-prune-exact-delete-preset none|guarded-isolated`: optional named preset for isolated exact-delete cleanup. `none` preserves the explicit exact-delete prune knobs. `guarded-isolated` expands to `--component-prune-exact-delete-min-deleted-bases 240 --component-prune-exact-delete-max-source-targets 1 --component-prune-exact-delete-max-abundance-fraction-ratio 0.0 --component-prune-exact-delete-max-target-unique-kmers 0 --component-prune-exact-delete-soft-normal-only`, removing only large isolated soft/normal exact-delete targets whose canonical k-mers are contained in non-candidate component records. The lower-level knobs remain available for calibration, and the report records both the preset name and the effective thresholds/protected counts. `bench/compare.py`, `bench/run_real_panel.py`, and `bench/run_real_read_panel.py` forward the same setting as `--mintx-component-prune-exact-delete-preset`, with matching `--mintx-component-prune-exact-delete-*` calibration knobs.
- `--component-source-sink-candidates`: writes the gated source-to-sink candidates to a diagnostic FASTA. This is intentionally not part of the default transcript output; current stress tests show these candidates are unsafe to union into the assembly.
- `--component-source-sink-candidate-records`: writes a TSV audit for every unique enumerated source-to-sink candidate before final FASTA emission. Rows include the candidate path, gate status, pair-consistency threshold, long-pair and graph-fill envelope values, source/sink/combined terminal support thresholds, terminal graph-fill status, strict-edge support, selected-similar flag, and the candidate sequence. Use it when `--component-source-sink-candidates` emits no records but the report counters show raw source-to-sink candidates. When `bench/compare.py` has both this TSV and `mintx.component_paths.fa`, it also writes `mintx.source_sink_candidates.component_relation.tsv` and lifts exact containment plus shared-prefix/shared-suffix/terminal-overlap relation counts into `source_sink_candidate_records_*` summary columns. The relation sidecar also records candidate-only bases, component-only bases, component-shared fraction, candidate-vs-component length delta, and terminal restore tail side/bases/k-mer-window diagnostics, which separates replacement-like rescues from shorter partial branch alternatives and short tails that need read/pair evidence rather than solid-tail restore. Compare also writes `mintx.source_sink_terminal_tail_handoff.tsv` for those terminal restore rows, including the tail sequence and a `short_tail_read_pair` versus `solid_tail_restore_candidate` class for downstream bridge/extend replays.
- When source-sink candidate-record diagnostics are available, `bench/compare.py` also writes `mintx.source_sink_terminal_tail_read_support.tsv` to count exact oriented-read bridge support for each terminal-tail handoff row. The lifted summary columns report supported rows, supported tail bases, short-tail supported rows, pair-rescued supported rows, max bridge-read matches, and the configured anchor/support thresholds.
- `bench/replay_source_sink_terminal_tails.py` is a calibration replayer for those handoff/read-support sidecars. It patches read-supported prefix/suffix tails onto the matching component FASTA record and writes summary/selected TSVs; `bench/compare.py --mintx-source-sink-terminal-tail-replay auto` runs it and can evaluate the replay FASTA with `--mintx-source-sink-terminal-tail-replay-as-assembly`. The default status guard is `selected_similar`; broader statuses such as `pair_rescued` must be requested explicitly during calibration.
- `--component-source-sink-selected-tail-replay`: native opt-in for the safe part of that calibration path. After the final component records have gone through terminal trimming, read-terminal extension, and post-prefix grafting, MinTx scans `selected_similar` source-to-sink candidate records and patches only same-component final records that are exact terminal-contained prefixes/suffixes of the candidate. The default guard requires at least `--component-source-sink-selected-tail-replay-min-bridge-support 1`, at least `--component-source-sink-selected-tail-replay-min-tail-bases 1`, and at most `--component-source-sink-selected-tail-replay-max-tail-bases 60` added bases; set the max to `0` only for unbounded calibration. `bench/compare.py` forwards the same controls as `--mintx-component-source-sink-selected-tail-replay*`, and reports record/base counts plus eligible, terminal-match, and tail-length-rejected candidate counts. On the Cycle 47 Arabidopsis degraded three-seed focused panel, the native 60 bp guard reproduces the Cycle 46 selected-similar replay signal: `6` restored records / `65` bp, mean transcript coverage `0.044019497 -> 0.044103930`, k-mer recall `0.018506823 -> 0.018580791`, interval-covered transcripts `164 -> 164`, k-mer precision `1.0`, and uncontained contigs `0`. Cycle 50 promotes the same guarded replay into `--component-preset degraded-recall`, where it restores `6` records / `65` bp versus Cycle 49 and improves k-mer recall without changing partial/full interval recall or uncontained counts. The unbounded first pass added `279` bp and dropped interval-covered transcripts to `161`, so the length ceiling is part of the native safety guard rather than a cosmetic default.
- `--component-source-sink-rescue-pair-rejected`: opt-in source-to-sink rescue for candidates that fail the normal pair-consistency gate but still pass source, sink, combined terminal support, long-pair envelope, graph-fill envelope, and bridge-support guards. `--component-source-sink-rescue-min-pair-fraction` controls the lower pair-consistency floor relative to the selected-path baseline, and `--component-source-sink-rescue-min-bridge-support` can require every rescued edge to carry direct bridge support. Rescued rows are marked `pair_rescued` in the candidate-record TSV and are sent through the normal component-path containment/output filters before they can affect the final FASTA. `--component-source-sink-rescue-keep-terminal-overhang` is a stricter experiment layered on that rescue: it marks rescued records and lets them survive the tiny terminal-overhang containment filter while preserving exact-contained removal and all other final filters. `--component-source-sink-rescue-restore-sequence` is a further diagnostic opt-in that restores a pair-rescued final record to the full candidate sequence only when the current record is a terminal-contained prefix/suffix of that candidate after weak-terminal trimming. `--component-source-sink-rescue-restore-min-solid-tail-kmers` defaults to `1`, requiring solid k-mers wholly inside the restored tail before that sequence replacement is accepted; set it to `0` only for unguarded calibration. The report records protected/restored and solid-guard-rejected record/base counts, and the compare-lifted component relation sidecar is useful for distinguishing an exact-contained rescue from a partial-prefix/suffix rescue that should target replacement or extension of an existing final record.
- `--component-read-terminal-extend`: opt-in read-supported terminal extension for final component records. It rereads the oriented FASTQs after component trimming, looks for exact read-terminal overlaps, requires compatible support plus raw k-mer support for introduced bases, and applies `--component-read-terminal-extend-min-novel-kmer-fraction` before extending. `--component-read-terminal-extend-select overlap|longest|partial-containing|partial-shared` controls accepted-candidate choice: `overlap` preserves the historical maximum-overlap-first behavior, `longest` considers every accepted overlap and prefers the longest extension before support/conflict/overlap ties, and `partial-containing` first prefers accepted candidates whose `sequence_after` exact-contains more same-component records/bases before falling back to the `longest` tie-breaks. `--component-read-terminal-extend-preset degraded-suffix-source` is an opt-in degraded quick-panel profile that enables read-terminal extension, sets direction `both`, keeps prefix local rescue source-qualified at mean coverage `44`, disables only the suffix source-mean gate, caps suffix additions at `16`, and keeps the suffix same-component shared guard at `0.90`; `--component-read-terminal-extend-preset degraded-prefix1-longest-source` is a stronger recall probe that also sets `longest`, lowers prefix support to `1`, and requires support-1 extensions to pass the effective source-local gate; `--component-read-terminal-extend-preset degraded-prefix1-partial-shared-source` keeps that source-side profile but selects `partial-shared` for partial-oriented replay. `manual` preserves the individual knobs. `--component-read-terminal-extend-min-local-novel-kmer-fraction` is an experimental opt-in rescue for candidates whose whole-record novelty is low but whose extension-introduced terminal k-mers are locally novel; `--component-read-terminal-extend-min-source-bridge-support-sum` and `--component-read-terminal-extend-min-source-mean-cov` can require source-record support before that local rescue is allowed. `--component-read-terminal-extend-singleton-require-source-local` applies the same source-local requirement to support-1 candidates even when they pass the global novelty fraction. `--component-read-terminal-extend-prefix-max-same-component-shared-fraction` and `--component-read-terminal-extend-suffix-max-same-component-shared-fraction` are opt-in apply-time ambiguity guards that reject a side's extension when the post-step `sequence_after` shares more than the threshold with another final same-component record; `--component-read-terminal-extend-prefix-max-same-component-shared-fraction-increase` and `--component-read-terminal-extend-suffix-max-same-component-shared-fraction-increase` instead reject only when that max shared fraction rises by more than the supplied amount compared with the source sequence before the step; `0.0` disables each guard. `--component-read-terminal-extend-prefix-min-contained-records` and `--component-read-terminal-extend-suffix-min-contained-records` are opt-in replacement-aware guards that require the post-step `sequence_after` to exact-contain at least that many other same-component records; report counters record side-specific contained-record rejections. `--component-read-terminal-extend-suffix-min-source-bridge-support-sum` and `--component-read-terminal-extend-suffix-min-source-mean-cov` optionally override those source gates for suffix candidates only; negative values reuse the global gate, and `0` disables that suffix-side gate. `--component-read-terminal-candidates PATH` writes the preflight candidates as a diagnostic TSV, with record id, component, side, overlap, compatible support, conflicts, extension/trimmed lengths, raw-support status, whole-record/source-introduced and component-introduced k-mer novelty, same-component containment and partial-shared context, source-record support evidence, novelty status, final status, extension sequence, and full candidate sequence. When this diagnostic TSV is requested, MinTx also keeps support-1 compatible overlaps that fail the configured side support floor as `status=support_rejected`; those rows are never applied, but they make boundary-container and partial-backlog singleton evidence auditable without lowering the assembly-wide support threshold. The same-component context includes exact containment plus max candidate/shared, terminal-end/shared, and extension/shared fractions against other records in the component, along with the best matching same-component record index/path for each relation. Source evidence includes source length, parts, anchor parts, bridge/graph-fill edge counts, bridge support, graph-fill fraction, and mean coverage. The TSV can be requested without `--component-read-terminal-extend`; in that mode MinTx emits diagnostics without applying extensions or writing a component FASTA sidecar. Candidate rows are emitted in stable record/side/overlap order. `--component-read-terminal-applied PATH` writes a separate TSV of read-terminal extension steps actually applied to final component records, including step number, side, overlap/support/conflicts, raw and novelty status, source evidence, component-level introduced novelty, source-before and sequence-after same-component shared context with best same-component record indexes/paths, extension sequence, and the post-step sequence; it is useful when iterative application differs from the one-shot preflight candidates. `--component-read-terminal-post-prefix-graft-min-anchor-bases`, `--component-read-terminal-post-prefix-graft-min-added-bases`, `--component-read-terminal-post-prefix-graft-max-patches`, and `--component-read-terminal-post-prefix-graft-min-replaced-sources` enable a disabled-by-default diagnostic pass after read-terminal extension; it reruns prefix-graft only for suffix records whose path records a positive read-terminal prefix addition, optionally requiring each retained graft to contain one or both not-yet-replaced prefix/suffix source records before applying the usual same-component containment filter. `bench/summarize_read_terminal_candidates.py` summarizes candidate TSVs, can emit candidate FASTA records for `bench/evaluate_sim.py`, can join label-specific per-record truth tables back onto the candidate rows, and can write `--strata-out` summaries grouped by columns such as side, status, novelty status, and truth class, `--gate-summary-out` numeric threshold audits, and `--compound-gate-summary-out` audits for explicit AND gates such as `source_mean_cov>=44+candidate_terminal_same_component_shared_fraction<=0.2`. It reports `support_rejected` and `boundary_container_source_support_rejected` counts so exact partial-container singleton evidence can be separated from raw/novelty failures. `--recommendation-out` ranks replayable source-support, same-component containment, and same-component-shared gates that retain truth-supported candidates while dropping truth-uncontained rows, and `--variant-plan-out` emits runner-ready `compare_variant` rows so already recovered partial fragments can be sent into the next guarded bridge/extend/stitch sweep without hand-copying MinTx flags; `bench/compare.py --mintx-component-read-terminal-candidate-summary auto` writes those sidecars and lifts the rank-1 recommendation into `summary.tsv`.
- Read-terminal candidate gate summaries and recommendation TSVs count kept candidates that exact-contain same-component records. When safety and retention metrics tie, rank-1 gate selection prefers recommendations with more `candidate_contains_same_component_records_kept`, so guarded extend replays prioritize candidates that can absorb already recovered partial records.
- `bench/materialize_terminal_read_overlap_extensions.py` supports a disabled-by-default count-backed audit for short-overlap terminal ladders. `--count-backed-pair-support-max-overlap-bases`, `--count-backed-min-selected-component-novel-pair-supported-kmers`, and `--count-backed-min-selected-component-novel-pair-supported-fraction` annotate rows whose absolute pair-supported component-novel k-mer count is strong enough to explain a fraction-only rejection, while still requiring the normal read-kmer support gate before selection. Cycle297 showed that relaxing that read-support gate for count-backed rows produces uncontained/path-chimeric joins, so use the annotation as bridge/stitch handoff evidence rather than a global terminal-extension preset.
- The same materializer can now audit terminal-context read support for those count-backed rows with `--allow-count-backed-terminal-context-read-support` and can require paired-end source anchoring via `--min-count-backed-terminal-context-mate-source-kmers`. Cycle298 found that terminal-context support, even with a selected-read mate/source anchor, is still unsafe as a standalone 5 bp-overlap fullification proof; keep it as a disabled calibration surface unless replay evaluation shows no precision, uncontained, path-chimeric, or per-transcript regression.
- `bench/materialize_terminal_read_overlap_extensions.py --selected-out` writes only materialized terminal-overlap extension rows. Use that sidecar, not the full candidate TSV, for replay-delta accounting; Cycle302 uses it to show that a strict zero-novel mate-source extension selected one safe but transcript-metric-neutral row, while broader read-support relaxation still introduced uncontained/path-chimeric rows.
- `bench/materialize_terminal_read_overlap_extensions.py --allow-existing-sequence-source-absorption` can select zero-novel terminal extensions whose full extended sequence is already present in another component record, dropping the source without appending duplicate sequence. Rows report `existing_sequence_record/orientation/offset`, and repeated `--preserve-source-record` keeps regression-sensitive sources during delta-guarded audits; Cycle303 used this to lower record inflation without changing recall, coverage, precision, or chimeric safety.
- `bench/materialize_partial_terminal_bridge_stitches.py --allow-chain-status-bridges` lets mate-chain/singleton output rows from `bench/materialize_partial_terminal_mate_chains.py` act as bridge candidates by using `output_id` when `materialized_record` is absent. Repeated `--selected-stitch-id` filters restrict materialization to audited candidate IDs while still writing every candidate row to the diagnostics TSV. `--max-target-added-bases` caps how many bases a stitch may add beyond the target terminal before it can be selected. Selected stitch rows now preserve target terminal pair-window support (`target_pair_support`, `target_exact_boundary_pair_support`, and `target_boundary_kmers`) and report `target_added_bases`. Cycle304 used a strict exact-boundary pair-support floor plus `--terminal-drop-policy contained` to replace contained terminal records with mate-chain stitches, improving mean transcript coverage slightly without changing precision, uncontained, or chimeric safety; Cycle341 reused that contained replacement path for one inspected read-backed chain/terminal stitch, improving mean transcript coverage without increasing record inflation; Cycle342 adds the target-added cap to block broad residual over-extension replacements that regress partial coverage.
- Add `--left/--right`, `--stitch-read-kmer-support-k`, `--min-stitch-component-novel-read-count`, `--min-stitch-component-novel-read-supported-kmers`, and `--min-stitch-component-novel-read-supported-fraction` to `bench/materialize_partial_terminal_bridge_stitches.py` when widening that mate-chain handoff. These options require stitch k-mers absent from the input component FASTA to be supported by raw reads before selection. Cycle305 used a support-2 terminal-pair replay with a 2-read, 100%-fraction component-novel stitch-kmer guard, recovering extra mean coverage and k-mer recall while keeping precision `1.0`, uncontained `0`, and chimeric `0.0`; Cycle306 relaxes the fraction to `0.3` only when at least `10` component-novel 25-mers have 2-read support, adding one safe AT2G46225 stitch and reducing the largest-gap metric without changing full recall yet.
- `bench/materialize_partial_terminal_extensions.py --selected-out` writes only rows whose final status is `applied`; keep using the full `--applied-out` audit for filtered-row diagnostics, but use the selected sidecar for replay-delta accounting. Cycle307 uses this with an exact, mate-contained AT2G46225 terminal closure from the Cycle306 replay, trims a 14 bp overrun, suppresses the source terminal record, and adds `35` net bp while preserving precision `1.0`, uncontained `0`, chimeric `0.0`, and record inflation. Full recall is still unchanged, so this remains a guarded partial-to-full stepping stone rather than a solved fullification.
- `bench/materialize_partial_terminal_extensions.py --max-exact-closed-read-kmer-safe-mate-confirmed-singleton-bases N` bounds the existing mate-confirmed singleton support bypass for exact gap closures. Use it with `--allow-exact-closed-read-kmer-safe-mate-confirmed-singleton` when borrowing paired/scaffold logic from transcript graph assemblers: a support-1 extension must exactly close the reported gap, pass read-kmer safety, have positive support and distant-support margins, and have at least one supporting mate contained by the source terminal record, while `N` keeps the singleton closure short. Cycle308 sets `N=40`, selects one 38 bp AT1G19715 closure, raises interval-50 recall `0.17 -> 0.17333333333333334`, and keeps precision `1.0`, uncontained `0`, chimeric `0.0`, and record inflation unchanged.
- The partial-terminal extension applied/selected TSV now reports `terminal_materialized_chain_depth`. Pair it with `--require-materialized-partial-terminal-source` when a replay should continue only records that were already materialized by a prior terminal-extension pass. Cycle309 uses that stricter chain-continuation audit to extend the Cycle307 AT2G46225 materialized record by another exact 35 bp, preserving precision/uncontained/chimeric safety while raising mean transcript coverage.
- `bench/materialize_partial_terminal_extensions.py --allow-same-gene-exact-closed-materialized-terminal-source` lets the strict materialized-source guard reuse a same-gene/same-side terminal chain even when the candidate transcript tag does not overlap the source transcript tag, but only for exact-closed read-kmer-safe candidates and only at or above `--min-same-gene-exact-closed-materialized-terminal-source-chain-depth`. This borrows the isoform-shared terminal reuse idea from transcript graph assemblers while keeping the default strict. Cycle310 uses it to close a 19 bp AT2G46225.3 right-terminal gap through the Cycle309 materialized chain, with read/mate support `3`, precision `1.0`, uncontained `0`, and unchanged full/contained recall.
- `bench/materialize_partial_terminal_extensions.py --max-exact-closed-read-kmer-safe-mate-confirmed-support N` widens the exact-closed mate-confirmed support bypass from singleton-only to bounded low support while preserving singleton behavior by default (`N=1`). Use it with the existing mate-confirmed and mate-bypass switches when an exact closure has multiple supporting reads but still falls below the assembly-wide support floor. Cycle311 sets `N=2` for one AT1G19715.1 closure, keeps the source record instead of suppressing it to avoid isoform regression, and improves mean coverage plus k-mer recall while preserving precision/uncontained/chimeric safety.
- `bench/materialize_partial_terminal_extensions.py --max-exact-closed-read-kmer-safe-trim-overrun-bases N` gives exact terminal closures a separate bounded read-overrun trim cap. This keeps the global `--max-candidate-trim-overrun-bases` conservative while allowing read-kmer-safe, mate-confirmed read paths to be cut exactly at the transcript gap. Cycle312 sets `N=40`, selects two materialized-chain right-terminal closures for AT1G16360.2 and AT5G27680.6, raises int25 recall `0.4033333333333333 -> 0.4066666666666667`, mean coverage `0.23576547059778402 -> 0.2358813243457999`, and truth k-mer recall `0.12203373628887167 -> 0.1220917728109136`, with full/contained still `0.0` and precision/uncontained/chimeric safety unchanged.
- `bench/materialize_partial_terminal_extensions.py --allow-same-gene-near-closed-materialized-terminal-source` extends the same-gene materialized-source reuse rule from exact closures to bounded near-closed read-kmer-safe continuations. Use it with `--allow-near-closed-read-kmer-safe`, a short remaining-gap cap, and `--min-same-gene-near-closed-materialized-terminal-source-chain-depth` so isoform-shared terminal chains can continue without dropping the matching-gene/side guard. Cycle313 uses chain depth `2`, gap-closed fraction `0.6`, and remaining-gap cap `30` to add one exact AT1G16360.2 continuation and one shared AT1G16360.1/AT1G16360.5 near-closed continuation, raising int50 recall `0.17333333333333334 -> 0.17666666666666667` and mean coverage `0.2358813243457999 -> 0.23613916877309737` while keeping precision `1.0`, uncontained `0`, and chimeric `0.0`.
- `bench/materialize_partial_terminal_extensions.py --max-same-gene-materialized-terminal-source-extension-bases N` bounds same-gene materialized-source reuse when transcript tags do not overlap. The default `-1` preserves previous behavior; setting a non-negative cap keeps the transcript-graph-style isoform-terminal reuse path focused on short, auditable closures. Cycle314 uses `N=30` after Cycle313, selects two exact AT1G16360 terminal closures totaling `36` added transcript bases, improves mean coverage `0.23613916877309737 -> 0.23628124631466946`, reduces terminal gap bases `243232 -> 243178`, and keeps precision `1.0`, uncontained `0`, and chimeric `0.0`; full/contained recall remains `0.0`, so this is still partial-to-less-partial fullification work rather than a full conversion.
- `bench/materialize_partial_terminal_extensions.py --allow-near-closed-read-kmer-safe-mate-confirmed-low-support` adds a disabled-by-default support and mate-containment bypass for near-closed read-kmer-safe rows with contained mate evidence, positive support margins, bounded remaining gap, and an optional extension-base cap. Cycle315 sets max support `1`, mate-containment floor `1`, extension cap `45`, gap-closed fraction `0.6`, and remaining-gap cap `30`, selecting four low-support terminal closures across AT5G03560, AT5G27680, and AT2G21930. This raises int25 recall `0.4066666666666667 -> 0.41333333333333333`, mean coverage `0.23628124631466946 -> 0.23666382476460532`, and k-mer recall `0.1220917728109136 -> 0.12234781629051035`, while preserving precision `1.0`, uncontained `0`, and chimeric `0.0`; full/contained recall is still `0.0`.
- `bench/materialize_partial_terminal_extensions.py --allow-append-bounded-conflict-strong-pair-gate-bypass` lets append-only bounded-conflict strong-pair terminal extensions satisfy strict global read-support and mate-containment floors through their local paired-evidence thresholds after read-kmer safety has already promoted the row. This borrows the paired scaffolding idea used by transcript graph assemblers while keeping the original source record and requiring append mode, read-kmer-safe terminal context, support/distant-support margins, mate containment, bounded conflicts, a minimum gap-closed fraction, a minimum extension length, and a remaining-gap cap. Cycle316 keeps global `min_candidate_read_support=3` and `min_candidate_mate_containment_support=3`, but allows local support/mate floors of `1`, conflict caps of `0`, extension length at least `39`, gap-closed fraction at least `0.24`, and remaining gap at most `120`. It selects two right-terminal append rows, AT1G02010.2 and a shared AT1G76280.1/.5/.2/.4 row, improves mean coverage `0.23666382476460532 -> 0.23705660065042952` and k-mer recall `0.12234781629051035 -> 0.1224980284652071`, reduces terminal gap bases by `323`, and keeps precision `1.0`, uncontained `0`, and chimeric `0.0`; full/contained recall remains `0.0`. The same materializer also has disabled-by-default `--allow-existing-sequence-source-absorption` for accepted extensions whose full sequence already exists in another record. Cycle316's broad diagnostic absorption run regressed coverage, so the official Cycle316 replay leaves that option off.
- `bench/materialize_partial_terminal_extensions.py --allow-near-full-conflict-free-read-kmer-safe-terminal-extension` adds a disabled-by-default no-mate terminal rescue for the very narrow case where a read-supported extension is conflict-free, read-kmer-safe, closes almost all remaining terminal gap, has support equal to both local support margins, and leaves only a bounded positive residual gap. This borrows the high-confidence terminal read-path idea used by transcript graph assemblers, but keeps it below a strict support floor and records the separate `near_full_conflict_free_read_kmer_safe` mate-containment bypass reason instead of relaxing the global mate gate. Cycle317 keeps global `min_candidate_read_support=3` and `min_candidate_mate_containment_support=3`, sets the local support floor to `6`, requires gap-closed fraction at least `0.90`, extension length at least `20`, remaining gap at most `5`, and selects one AT1G02010.2 right-terminal row adding `48` bases. Mean coverage improves `0.23705660065042952 -> 0.23725199062283997`, terminal gap bases move `242599 -> 242455`, and precision `1.0`, uncontained `0`, and chimeric `0.0` are unchanged. Full/contained recall remains `0.0`, so Cycle317 is an intentionally small partial-to-full step rather than a claimed full conversion.
- `bench/materialize_partial_terminal_extensions.py --allow-bounded-terminal-walk-read-kmer-safe-terminal-extension` adds a disabled-by-default terminal de Bruijn-walk promotion for no-branch `dead_end` walk candidates that pass read-kmer safety, have enough read-graph edge support, do not overrun the reported terminal gap, close a bounded fraction of that gap, and leave only a bounded residual gap. This borrows the unique terminal-path continuation used by transcript graph assemblers while keeping global read-support and mate-containment floors strict and recording `bounded_terminal_walk_read_kmer_safe` bypass reasons. Cycle318 starts from Cycle317, probes terminal walks at `k=21` with edge count `2`, and keeps global `min_candidate_read_support=3` and `min_candidate_mate_containment_support=3`; the local gate requires edge count at least `2`, gap-closed fraction at least `0.35`, extension length at least `20`, and remaining gap at most `120`. It selects three right-terminal walk rows for AT3G48330.1, AT1G76280.1/.5/.2/.4, and AT5G62750.1, adding `142` transcript bases, improving mean coverage `0.23725199062283997 -> 0.23752311140272403` and k-mer recall `0.1224980284652071 -> 0.12272334672725224`, and reducing terminal gap bases `242455 -> 242275`; precision `1.0`, uncontained `0`, and chimeric `0.0` stay unchanged. Full/contained recall remains `0.0`. The same materializer also has `--allow-trimmed-terminal-walk-exact-read-kmer-safe-terminal-extension` for the narrower case where a short terminal-walk overrun can be trimmed to an exact closure; Cycle318's exact-only diagnostic selected two rows but did not move aggregate coverage, so the official replay uses the bounded non-overrun walk gate.
- `bench/materialize_partial_terminal_extensions.py --allow-long-left-terminal-walk-read-kmer-safe-terminal-extension` adds a disabled-by-default left-terminal continuation gate for long 5' gaps. It reuses the unique-path terminal-walk idea from graph assemblers, but only for `walk_candidate` rows whose `terminal_side=left`, `terminal_action=left_terminal_extend`, `walk_stop_reason=dead_end`, branch count is zero, read-kmer safety passes, edge count and extension length clear local floors, no overrun is present, and the remaining terminal gap stays below the configured cap. Cycle319 starts from Cycle318, probes terminal walks at `k=21`, keeps global read-support/mate-containment floors at `3`, and enables the local gate with edge count at least `2`, extension length at least `25`, and remaining gap at most `2000`. It selects five left-terminal walk groups for AT2G46225.3, AT5G61960 isoforms, AT2G37678.2, AT2G37678.1, and AT4G03450.2, adding `206` transcript bases and improving 15 transcripts without measured regressions. Mean coverage improves `0.23752311140272403 -> 0.2380686549164164`, k-mer recall improves `0.12272334672725224 -> 0.12302035716358448`, terminal gap bases move `242275 -> 241842`, precision remains `1.0`, uncontained remains `0`, and chimeric remains `0.0`. Full/contained recall remains `0.0`, so Cycle319 is still partial-to-less-partial fullification; its value is opening the left-terminal backlog safely for the next bridge/stitch pass.
- `bench/materialize_partial_terminal_extensions.py --allow-short-left-terminal-walk-read-kmer-safe-terminal-extension` adds a separate disabled-by-default gate for short 5' terminal-walk tails, keeping them distinct from the Cycle319 long-left gate instead of lowering that threshold globally. The gate requires a left `walk_candidate`, `terminal_action=left_terminal_extend`, `walk_stop_reason=dead_end`, zero branch points, read-kmer safety, local edge count, an extension-length band, no overrun, and a bounded remaining terminal gap before recording `short_left_terminal_walk_read_kmer_safe` support/mate bypass reasons. Cycle320 starts from Cycle319, probes terminal walks at `k=21`, keeps global read-support/mate-containment floors at `3`, and enables local edge count at least `2`, extension length `10..24`, and remaining gap at most `2500`. It selects five short left-terminal walk groups for AT2G27700, AT1G53903, AT5G62260, AT4G03340, and AT4G29950, adding `74` transcript bases and improving 11 transcripts with zero interval/k-mer regressions. Mean coverage improves `0.2380686549164164 -> 0.23836702470583593`, k-mer recall improves `0.12302035716358448 -> 0.12327298673011992`, terminal gap bases move `241842 -> 241674`, precision remains `1.0`, uncontained remains `0`, and chimeric remains `0.0`. Full/contained recall remains `0.0`, so Cycle320 is another guarded partial-extension step, not a solved full conversion.
- `bench/probe_partial_terminal_mate_chain_bridges.py --partial-to-full-selection-preset degraded-terminal-mate-graph-retain-v1` names the current partial-to-full terminal/mate graph-walk profile. It keeps terminal records in the replay, uses plus-oriented terminal anchors with both mate orientations, requires read-kmer support fraction `1.0`, zero read-unsupported k-mers, and source/target seed-pair support at least `1`, and enables the retained-terminal, terminal-target, mate-terminal, terminal-mate junction, paired-mate-chain, zero-novel ordering, and contained-subpath selection families without making them defaults. The new `--reject-selected-reverse-mate-zero-novel-terminal-bridge` guard blocks the high-risk case where a terminal-to-mate bridge uses a reverse-oriented mate target, introduces no component-novel k-mers, is not component-contained, and therefore only rearranges already-seen k-mers. Cycle321 starts from the Cycle320 FASTA, regenerates terminal pair windows and mate chains, and selects eight graph-walk bridge records. Two bridge rows add terminal extension sequence (`122` bp for AT1G52200 and `124` bp for AT1G04310), for `246` selected added bases overall; six transcripts improve, none worsen, terminal/largest gap bases shrink by `481`, interval-25 recall rises `0.41333333333333333 -> 0.4166666666666667`, mean coverage rises `0.23836702470583593 -> 0.23928118344438082`, and k-mer recall rises `0.12327298673011992 -> 0.12419132934360694`. Precision remains `1.0`, uncontained remains `0`, and chimeric remains `0.0`. Full/contained recall remains `0.0`, so Cycle321 is a safe graph-bridge step toward fullification, not a completed full conversion.
- `bench/probe_partial_terminal_mate_chain_bridges.py --reject-selected-terminal-source-reverse-mate-unpaired-novel-bridge` extends the Cycle321 preset safety guard to the next iterative graph-bridge round. It rejects terminal-source to reverse-mate candidates that introduce component-novel k-mers when none of those novel k-mers has read-pair support. Cycle322 reruns the terminal pair-window, mate-sequence, mate-chain, and graph-bridge pipeline on the Cycle321 replay. The ungated round selected one AT3G48330 terminal-source reverse-mate bridge with `21` component-novel k-mers and `0` pair-supported novel k-mers, producing `1` uncontained contig and lowering precision; the new guard removes that row. The official Cycle322 replay keeps `3` selected bridge records, improves one AT5G16970 transcript without interval/k-mer/status regressions, shrinks terminal/largest gap by `17` bases, raises mean coverage `0.23928118344438082 -> 0.2393205079875221`, and raises k-mer recall `0.12419132934360694 -> 0.12424936586564886`, with precision `1.0`, uncontained `0`, and chimeric `0.0`. Full/contained recall remains `0.0`; this cycle is mainly a safety-gated iterative bridge step rather than a dramatic recall jump.
- `bench/probe_partial_terminal_mate_chain_bridges.py --allow-selected-mate-terminal-pair-supported-extension-bridge` adds the mate-source to terminal-target counterpart for boundary-moving graph extensions. It lets the retained-terminal preset accept a mate-to-terminal bridge only when the terminal target has exact-boundary pair support, the mate source is a singleton or sufficiently chained, the extension closes at least `0.1` of the terminal gap, the bridge has bounded read-unsupported k-mers, and component-novel k-mers have ordinary read-pair support. Cycle323 starts from the Cycle322 replay, selects one new AT3G25717 mate-to-terminal extension (`152` added bases, gap `419 -> 267`) while preserving two zero-added retained-terminal rows, raises int25 recall `0.4166666666666667 -> 0.42`, mean coverage `0.2393205079875221 -> 0.24020939687641094`, k-mer recall `0.12424936586564886 -> 0.12476828065096494`, and keeps precision `1.0`, uncontained `0`, and chimeric `0.0`. A looser `0.05` gap-closed diagnostic also selected AT1G71390 but produced `1` uncontained/chimeric contig, so the official gate is deliberately tighter. Full/contained recall remains `0.0`.
- `bench/probe_partial_terminal_mate_chain_bridges.py --allow-selected-short-gap-mate-terminal-pair-supported-extension-bridge` adds a narrower mate-to-terminal extension family for very short endpoint gaps. It borrows the paired/read-threading idea used by transcript graph assemblers but keeps the MinTx gate truth-free and local: the source must be a singleton mate, the terminal target must have exact-boundary pair support, gap-equivalent bases must be `<=5`, extension length must be `70..119`, terminal-extension read support must be complete, whole-bridge read support must clear `0.988` with at most `2` unsupported k-mers, and component-novel k-mers must be capped at `90` with at least `50` ordinary pair-supported novel k-mers at fraction `0.6`. Cycle324 starts from the Cycle323 replay, selects one AT5G18730 short-gap mate-to-terminal extension (`79` added bases, gap `2141 -> 2062`), improves mean coverage `0.24020939687641094 -> 0.24031880000617137`, k-mer recall `0.12476828065096494 -> 0.12503797978280684`, and mean largest gap `1382.5366666666666 -> 1382.2733333333333`, while keeping precision `1.0`, uncontained `0`, and chimeric `0.0`. Full/contained recall remains `0.0`, so this is still partial-to-less-partial bridge/extension work rather than a claimed full conversion.
- `bench/materialize_partial_terminal_extensions.py --allow-long-gap-terminal-walk-read-kmer-safe-terminal-extension` adds a disabled-by-default terminal de Bruijn-walk gate for long unresolved endpoint gaps. It reuses the unique-path continuation logic common in transcript graph assemblers, but keeps the contract local: `walk_candidate`, `dead_end`, zero branch points, no overrun, read-kmer safety, a minimum walk edge count, a minimum added-base count, and a bounded remaining terminal gap. Cycle325 starts from the Cycle324 replay, probes 33 terminal-walk candidates on the same seed3 Arabidopsis degraded reads, and selects 11 right-terminal walk groups. The replay adds `346` selected transcript-extension bases, improves 13 transcripts with zero interval/k-mer/status regressions, moves terminal gap sum by `-241` and largest-gap sum by `-37`, raises mean coverage `0.24031880000617137 -> 0.24106340818256547`, and raises k-mer recall `0.12503797978280684 -> 0.12552275543751004`. Precision remains `1.0`, uncontained remains `0`, and chimeric remains `0.0`; full/contained recall remains `0.0`, so this is a safer partial-to-less-partial step toward fullification, not a solved full conversion.
- `bench/materialize_partial_terminal_extensions.py --allow-left-near-full-singleton-read-kmer-safe-terminal-extension` adds a disabled-by-default fullification gate for the narrow case where a single raw read supplies a left-terminal overlap extension that nearly closes the known terminal gap. It borrows the terminal read-threading idea used by transcript graph assemblers, but keeps the MinTx mutation truth-free and local: `status=candidate`, `terminal_side=left`, `terminal_action=left_terminal_extend`, exactly one supporting read, exact support equal to both support margins, zero local and distant conflicts, enough terminal/read overlap, read-kmer safety, a bounded extension-length band, no overrun, and a small positive remaining terminal gap. Cycle326 starts from the Cycle325 replay, probes left-terminal read overlaps, and selects one AT1G56233.1 singleton row adding `32` bases with `43` bp overlap and `16` bp remaining gap. This converts one transcript from partial to full interval recovery: full recall moves `0.0 -> 0.0033333333333333335`, contained recall remains `0.0`, full-or-contained moves `0.0 -> 0.0033333333333333335`, and partial recall moves `0.6666666666666666 -> 0.6633333333333333` because that same transcript left the partial bucket. Mean coverage improves `0.24106340818256547 -> 0.24138181614276444`, k-mer recall improves `0.12552275543751004 -> 0.1256320006554713`, and mean largest gap improves `1382.15 -> 1382.0433333333333`, while precision remains `1.0`, uncontained remains `0`, and chimeric remains `0.0`.
- `bench/probe_partial_terminal_mate_chain_bridges.py --allow-selected-paired-mate-chain-bridge` now has optional `--max-selected-paired-mate-chain-gap-bases`, `--min-selected-paired-mate-chain-component-novel-pair-supported-kmers`, and `--min-selected-paired-mate-chain-component-novel-pair-supported-fraction` guards. They keep the transcript-graph-style mate-chain ordering bridge local to near-gap, read-pair-supported component-novel sequence instead of accepting every mate-to-mate chained ordering. Cycle327 starts from the Cycle326 replay, regenerates terminal pair windows and mate chains, and selects only one AT1G66852.1 mate-chain ordering bridge (`gap_equivalent_bases=2`, `150` component-novel k-mers, `118` pair-supported at fraction `0.786666666667`). This converts a second transcript to full interval recovery: full recall moves `0.0033333333333333335 -> 0.006666666666666667`, contained recall remains `0.0`, full-or-contained moves `0.0033333333333333335 -> 0.006666666666666667`, and partial recall moves `0.6633333333333333 -> 0.66` because that transcript leaves the partial bucket. Mean coverage improves `0.24138181614276444 -> 0.24311354787449616`, int50 improves `0.17666666666666667 -> 0.18`, int75 improves `0.06 -> 0.06333333333333334`, precision remains `1.0`, uncontained remains `0`, and chimeric remains `0.0`.
- `bench/materialize_partial_terminal_extensions.py --allow-left-tiny-gap-singleton-read-kmer-safe-terminal-extension` adds a disabled-by-default terminal read-threading gate for shorter singleton left extensions that leave only a tiny positive residual gap. It keeps the Cycle326 singleton safety contract but narrows the residual-gap side instead of lowering the existing near-full gate globally: `status=candidate`, `terminal_side=left`, `terminal_action=left_terminal_extend`, exactly one exact supporting read, support margins equal to that singleton support, zero local and distant conflicts, terminal/read overlap at least `45` bp, read-kmer safety, extension length `20..29`, gap-closed fraction at least `0.8`, no overrun, and remaining gap at most `5` bp. Cycle328 starts from the Cycle327 replay, regenerates terminal targets and left read-overlap candidates, and selects one AT3G17140.1 row adding `28` transcript-extension bases with `47` bp overlap and `4` bp residual left gap. This improves one partial transcript without interval/k-mer/status regressions: AT3G17140.1 interval coverage moves `0.383481 -> 0.466077`, k-mer coverage moves `0.323625 -> 0.425397`, and terminal gap moves `209 -> 181`. Full recall stays `0.006666666666666667`, contained recall stays `0.0`, full-or-contained stays `0.006666666666666667`, and partial recall stays `0.66`; mean coverage improves `0.24311354787449616 -> 0.24338886744185112`, k-mer recall improves `0.1261440876146648 -> 0.12623967718038093`, precision remains `1.0`, uncontained remains `0`, and chimeric remains `0.0`.
- `bench/materialize_partial_terminal_extensions.py --allow-single-edge-short-left-terminal-walk-read-kmer-safe-terminal-extension` adds a disabled-by-default single-edge version of the short left terminal-walk gate instead of lowering the existing multi-edge gate. It follows the unique terminal-path continuation used by transcript graph assemblers, but keeps the MinTx replay local and auditable: the row must be a left `walk_candidate` with `terminal_action=left_terminal_extend`, `walk_stop_reason=dead_end`, exactly one path edge, zero branch points, read-kmer-safe extension context, no overrun, extension length `10..24`, and bounded remaining terminal gap. Cycle329 starts from the Cycle328 replay, regenerates terminal targets and k=21 terminal walks, and selects 20 single-edge left-walk groups adding `335` transcript-extension bases. It improves 44 transcripts with zero interval/k-mer/status regressions, reduces terminal gap bases by `698`, raises interval-25 recall `0.42 -> 0.42333333333333334`, mean coverage `0.24338886744185112 -> 0.24505806659352847`, and k-mer recall `0.12623967718038093 -> 0.12738333805591306`, while keeping precision `1.0`, uncontained `0`, and chimeric `0.0`. Full recall stays `0.006666666666666667`, contained recall stays `0.0`, and full-or-contained stays `0.006666666666666667`; a second immediate single-edge pass selected no additional rows, so the remaining near-full tails should feed mate/pair-supported bridge or stitch logic rather than a looser one-edge walk gate.
- `bench/probe_partial_terminal_mate_chain_bridges.py --reject-selected-low-closure-high-novel-terminal-extension` adds a disabled-by-default safety guard for wider paired-read terminal/mate bridge sweeps. It keeps the paired-scaffold logic used by transcript graph assemblers available, but rejects terminal-extension candidates that close too little of the remaining endpoint gap while the materialized bridge is dominated by component-novel k-mers. Cycle330 starts from the Cycle329 replay, regenerates terminal pair windows, mate sequences, and mate chains, then uses a relaxed paired bridge sweep (`gap<=59`, pair-supported component-novel k-mers `>=80`, fraction `>=0.6`) with this guard enabled at gap-closed fraction `<0.15` and component-novel fraction `>0.5`. The ungated diagnostic selected six rows but produced one uncontained/chimeric record; the guard selects five rows, filters five low-closure/high-novel candidates, and keeps all selected records truth-contained. Strict full recall stays `0.006666666666666667`, contained recall stays `0.0`, and full-or-contained stays `0.006666666666666667`, but safe partial recovery improves: interval-25 recall `0.42333333333333334 -> 0.4266666666666667`, interval-50 recall `0.18 -> 0.18666666666666668`, mean coverage `0.24505806659352847 -> 0.2475455432602682`, k-mer recall `0.12738333805591306 -> 0.1296911432853451`, mean largest gap `1379.2233333333334 -> 1374.86`, precision remains `1.0`, uncontained remains `0`, and chimeric remains `0.0`.
- `bench/materialize_partial_terminal_extensions.py --allow-trimmed-exact-closed-read-kmer-safe-terminal-extension` adds a disabled-by-default raw-read terminal-overlap gate for the case where a supporting read overhang can be bounded-trimmed to close the reported terminal gap exactly. This is the MinTx version of transcript-graph read threading, but it records a distinct `trimmed_exact_closed_read_kmer_safe_terminal_extension` promotion reason instead of hiding trimmed closures under the generic exact-closed counter. Cycle331 starts from the Cycle330 guarded mate-chain replay, first adds one safe paired mate-chain bridge, then applies the new trimmed-exact gate with read-kmer safety `k=25`, read/support/distant-support floors `3`, mate-containment floor `1`, exact-closure support bypass up to `6`, and trim-overrun cap `40`. It selects five trimmed exact terminal closures after trimming `106` overrun bases and keeps the unsafe reverse/zero-novel full-closure diagnostic rejected because that diagnostic produced one uncontained/chimeric record. Full recall remains `0.006666666666666667`, contained recall remains `0.0`, and full-or-contained remains `0.006666666666666667`; mean coverage improves `0.2475455432602682 -> 0.2477833700614489`, k-mer recall improves `0.1296911432853451 -> 0.13014519372249667`, precision remains `1.0`, uncontained remains `0`, and chimeric remains `0.0`.
- `bench/materialize_partial_terminal_extensions.py --suppress-extended-terminal-records-promotion-reason` and `--preserve-suppressed-terminal-record` make terminal source replacement delta-guardable. The first option limits `--suppress-extended-terminal-records` to selected promotion or bypass reasons, and the second keeps explicitly named source records when a per-transcript audit shows that a longer closure does not fully replace another isoform's endpoint evidence. Cycle332 starts from the Cycle331 trimmed-exact replay setup, suppresses only `trimmed_exact_closed_read_kmer_safe_terminal_extension` sources, and preserves `cycle314_bounded_same_gene_chain_2` after the all-suppression diagnostic regressed two AT1G16360 isoforms. The guarded official replay still applies the five trimmed exact closures, suppresses three redundant source records, and has zero per-transcript interval/k-mer/status/gap regressions versus Cycle331. Strict full recall, contained recall, full-or-contained recall, partial recall, mean coverage, and k-mer recall remain unchanged from Cycle331, while record inflation improves `1.43 -> 1.42`, records drop `429 -> 426`, bases drop `128181 -> 127369`, precision remains `1.0`, uncontained remains `0`, and chimeric remains `0.0`.
- `bench/materialize_terminal_overlap_stitches.py` writes selected stitch and drop-list sidecars with `--selected-out` and `--drop-list-out`. Use repeated `--preserve-source-record RECORD` with `--drop-source-records` when a pair-threaded zero-novel stitch should be emitted but a delta guard says a particular source endpoint must remain in the replay; Cycle299 uses this to lower record inflation without losing partial coverage.
- `bench/materialize_terminal_source_ladder_walk_stitches.py` supports repeated `--fallback-walk-k` values after the primary `--walk-k` and writes true materialized rows to `--selected-out`. Use this for multi-k source-to-ladder audits inspired by transcript graph assemblers while keeping no-walk or unsupported low-k attempts out of selected-row delta accounting; Cycle300 showed that the focused AT1G30814.2 gap still needs a pair-gap/read-chain bridge rather than another k-only relaxation.
- `bench/materialize_pair_gap_read_chain_segments.py` reports exact/RC containment of every read-chain segment through `existing_sequence_record`, `existing_sequence_orientation`, and `existing_sequence_offset`, plus `terminal_record_overlap_bases`. Cycle301 uses this to separate a real materializable bridge from read-chain evidence already absorbed into the terminal source record; `existing_terminal_record_sequence` rows should stay diagnostic instead of inflating selected fullification counts.
- `bench/summarize_read_terminal_candidates.py --boundary-container-records LABEL=records.tsv` can now join boundary-join candidate records back onto read-terminal candidate rows by `record_idx == container_idx`, defaulting to exact same-component containers. The annotated records and compare-lifted summary columns count boundary-container source rows, accepted/rejected terminal candidates, extension bases, and boundary-side truth-supported/uncontained evidence; `--boundary-container-unmatched-out PATH` additionally writes exact-container rows that still have no read-terminal candidate, making the partial-container backlog explicit before widening terminal extension or bridge/stitch candidate generation.
- `bench/diagnose_boundary_container_terminal_reads.py` scans oriented FASTQ/FASTA reads against those unmatched exact-container rows and reports prefix/suffix terminal-read matches, best compatible support, supported overlap counts under the configured `--min-support`, and a generation hint. Use it before lowering read-terminal support globally; singleton evidence should be promoted only under a boundary-container or partial-backlog guard.
- `bench/replay_read_terminal_support_rejected.py` is a calibration-only FASTA replayer for those singleton rows. It consumes annotated read-terminal records, keeps only guarded rows by default (`status=support_rejected`, boundary-container source, exact same-component boundary evidence, local/source/global novelty pass, and compatible support `1`), selects the longest candidate per record side, writes a patched FASTA plus summary/selected TSVs, and leaves native MinTx apply-time support thresholds unchanged. `--applied-out` additionally writes an applied-like final patched row per selected record, preserving `sequence_after`, extension sequence, source support, novelty, same-component sharing, and source-coverage diagnostics for mate-union or bridge/stitch handoff. `--min-selected-sides-per-record 2` keeps only records with both prefix and suffix replay candidates after the best-per-side selection, `--min-source-bridge-support-sum N` requires source path bridge evidence before replay, `--max-trimmed-extension-bases N` rejects long singleton tails before best-per-side selection (`0` disables the ceiling), and the selected TSV preserves source path, support, novelty, same-component sharing, and source-coverage diagnostics for downstream selector audits. `bench/compare.py --mintx-component-read-terminal-support-rejected-replay auto` can forward calibration loosening through `--mintx-component-read-terminal-support-rejected-replay-min-boundary-container-records`, `--mintx-component-read-terminal-support-rejected-replay-min-selected-sides-per-record`, `--mintx-component-read-terminal-support-rejected-replay-min-source-bridge-support-sum`, `--mintx-component-read-terminal-support-rejected-replay-max-trimmed-extension-bases`, `--mintx-component-read-terminal-support-rejected-replay-allow-primary-shorter-sequence-added-bases`, `--mintx-component-read-terminal-support-rejected-replay-allow-non-boundary-source`, `--mintx-component-read-terminal-support-rejected-replay-allow-non-exact-boundary`, and `--mintx-component-read-terminal-support-rejected-replay-allow-cross-component-boundary`; omit them to keep the exact boundary-container guard.
- `--surface-profile open_terminal_max5` names the conservative short-tail calibration profile for `support_rejected`/`not_required` rows and applies the same five-base trimmed-extension ceiling used by the Cycle 101 safe band. `--surface-profile open_terminal_bridge12_max30` names the Cycle 104 strong-bridge primary-shorter calibration profile: it requires source bridge support at least `12`, caps trimmed extensions at `30`, and enables primary shorter sequence-added replay for concrete prefix/suffix candidates. `bench/compare.py` forwards either profile with `--mintx-component-read-terminal-support-rejected-replay-surface-profile`.
- `bench/summarize_read_terminal_primary_shorter_guard.py` groups repeated primary-shorter replay runs by `LABEL=DIR` and writes guard, rank-1, and variant-plan TSVs. The guard requires selected activity, primary-shorter rows, precision/uncontained safety, bridge-support floors, and zero interval/k-mer/terminal-gap regressions before emitting a compare arg for the recommended surface profile. Its plan rows include the eval/summary delta gates and next strict-delta panel arguments needed to run the promoted profile through the normal compare-variant workflow. `--target-records-out` writes the changed-transcript worklist with `safe_partial_extend_target`, `safe_partial_kmer_target`, and `rejected_regression_review` actions for the next terminal extend / bridge / stitch pass; `--target-summary-out` aggregates that worklist by gene, ranks bridge/stitch-ready targets, and records the recommended next stage plus top transcript; `--experiment-worklist-out` emits the top-ranked gene/transcript set with safe, calibration, and regression-review transcript lists plus the recommended compare arg.
- `bench/summarize_partial_bridge_targets.py` consumes one or more labeled `evaluate_sim.py --per-transcript-out` TSVs plus the experiment worklist and emits record-pair internal bridge gaps for the selected transcripts. It keeps safe, calibration, and regression-review roles on each row, records the left/right component record IDs, transcript coordinates, gap size, and bridge action, and writes a compact summary so a partial-to-full probe can target concrete record pairs instead of a whole gene.
- `bench/probe_partial_internal_bridges.py` consumes those bridge-target rows, a component FASTA, and matched FASTQ/FASTA reads. It emits a bridged candidate only when one read contains the left record suffix anchor, the inferred bridge sequence, and the right record prefix anchor in order; paired-anchor support is reported but remains sequence-unknown. This keeps internal bridge/stitch calibration truth-free while preventing short-anchor pair evidence from becoming a default mutation.
- `bench/select_partial_internal_bridge_candidates.py` reads the probe candidates, groups repeated transcript evidence by label/gene/left/right/bridge sequence, and keeps only groups that pass explicit support and role guards. By default it requires anchor `>=8`, read support `>=2`, pair support `>=1`, at least one safe row, and bridge length equal to the target gap length, then emits one selected FASTA record per guarded group.
- `bench/validate_partial_internal_local_walks.py` can turn pair-window rows into materializer-compatible selected bridge rows when a unique read-kmer graph walk exactly bridges the target gap. The selected output now deduplicates equivalent bridges by label/gene/endpoints/orientations and bridge sequence, aggregating transcripts and source validation IDs so shared isoform evidence does not become repeated materializer input. Pair-window/local-walk replays should still pass component-novel pair evidence through `bench/materialize_partial_internal_bridges.py` before promotion; the Cycle292 replay uses that gate to keep the unsafe `AT3G55380` walk out while applying the `AT2G16970` and `AT5G61960` internal bridges. `--allow-pair-supported-junction-slack` is an opt-in Cycle294 guard for walks whose bridge sequence is read-kmer safe but whose final junction context has a small unsupported fringe; it requires explicit pair-support, max-novel-junction, and support-fraction thresholds and reports `junction_slack_rows` in the validation and selected TSVs. `--low-pair-component-novel-pair-support-below` plus `--component-novel-kmer-k` moves the materializer's component-novel pair-support discriminator into the selector for broad `--no-require-safe` sweeps; Cycle296 uses it to keep pair-unsupported `AT3G28960`/`AT3G55380` local walks out of `selected.tsv` before materialization.
- `bench/summarize_partial_internal_bridge_replacements.py` audits whether endpoints of applied internal bridges can be suppressed after a bridge record is emitted. Bridge-overlapping endpoints now need a component-novel, read-pair-supported containing bridge before they become `bridge_pair_validated_suppression_candidate`; materialized endpoints and zero-novelty bridge endpoints stay under `requires_interval_guard`, even when a non-bridge record also contains their k-mers. `--min-bridge-component-novel-pair-supported-kmers-for-count` enables an opt-in absolute-count companion gate for low-fraction but strongly pair-supported bridges, emitting `bridge_pair_count_validated_suppression_candidate` when the supported k-mer count and the cycle's count-fraction floor both pass. `bench/apply_partial_internal_bridge_replacements.py` can suppress either bridge-pair recommendation explicitly while requiring the containing bridge record to remain. The Cycle293 replay uses the fraction-backed rule to remove only the pair-validated `AT5G61960` endpoint duplicates, avoiding the interval regression seen with the older automatic non-bridge-contained rule; Cycle295 uses the count-backed rule to absorb the two `AT5G66420` endpoint duplicates without transcript-level deltas.
- `bench/materialize_partial_internal_bridges.py` consumes the selected TSV and component FASTA, then writes a replay FASTA with selected bridge records inserted after their left source records. It also writes an applied TSV and summary, rejecting rows with missing source/target records or source/target reuse conflicts.
- `--component-read-terminal-support-rejected-replay`: native opt-in for the guarded singleton replay path. It only reconsiders support-1 read-terminal candidates that were rejected by the configured support floor and whose source record is an exact same-component boundary container, with `--component-read-terminal-support-rejected-replay-min-extension-bases` and `--component-read-terminal-support-rejected-replay-max-extension-bases` bounding the restored tail length. `bench/compare.py` forwards this as `--mintx-component-read-terminal-support-rejected-native-replay`, and both real-panel runners forward the same switch. The Cycle 49 focused Arabidopsis degraded three-seed panel was a safe no-op versus Cycle 48 (`0` eligible exact-boundary container records, `0` restored records/bases, unchanged full/partial recall, k-mer recall, precision, and uncontained counts), so the next recall work is to widen the bridge/stitch handoff that marks eligible exact partial containers.
- `bench/summarize_support_rejected_replay_deltas.py` compares baseline and replay `evaluate_sim.py --per-transcript-out` TSVs, writes changed-transcript records with interval/k-mer/gap/status deltas, and summarizes selected replay bases, improved/worsened transcript counts, interval-50/75/full deltas, and terminal/largest-gap movement. Use it to decide whether a guarded singleton replay should feed another terminal iteration or a stitch/bridge pass.
- `bench/summarize_support_rejected_replay_panel.py` reads compare/panel
  summaries with lifted support-rejected replay fields, aggregates selected
  rows, added bases, precision, uncontained deltas, replay k-mer/coverage
  deltas, and per-transcript improvement/worsening counts by `all`, summary
  label, or chosen summary columns. It can write per-run rows, rank-1
  recommendations, and `--compare-variant-plan`-ready rows whose compare args
  replay the guarded singleton FASTA as the primary assembly and whose strict
  gates require nonnegative k-mer/coverage movement, no uncontained increase,
  k-mer-improved replay rows, and no k-mer/interval worsened replay rows.
  `bench/run_real_panel.py` and `bench/run_real_read_panel.py` call the same
  tool with `--read-terminal-support-rejected-replay-recommendations-out`; the
  matching `--*-per-run-out`, `--*-recommendation-out`, and
  `--*-variant-plan-out` options close the handoff from a panel run to the next
  replay-as-assembly strict-delta probe. The emitted aggregate, rank-1, and
  variant-plan rows also carry `summary_filter_group_paths` and
  `summary_filter_group_next_stage=read_terminal_support_rejected_replay_recommendations`,
  making the files directly usable as stage-scoped strict-delta group filters.
  The rank-1 rows also expose `next_strict_delta_filter_args`,
  `next_replay_strict_delta_out`, and `next_replay_panel_args` for the next
  replay-as-assembly strict-delta panel. Add
  `--variant-delta-filter-to-read-terminal-support-rejected-replay-recommendations`
  with that rank-1 output to forward the selected groups into strict delta; if
  only an existing recommendation TSV is supplied, the runners skip the
  aggregate stage and reuse it directly.
- `--component-read-terminal-extend-select partial-shared`: opt-in read-terminal selector for the next partial bridge/extend/stitch sweeps. It keeps `partial-containing`'s exact-containment priority, then prefers candidates with stronger same-component terminal/shared context before falling back to the `longest` tie-breaks. The quick degraded component-path smoke in `work/readterm-partial-shared-select-cycle/` is quality-neutral versus `partial-containing` (`0.38` mean full/contained recall, `0.66` interval-covered-75 recall, `0.680` mean transcript coverage, `1.0` k-mer precision, `0` novel-kmer uncontained records), so this is a diagnostic selector rather than a default promotion.
- `--component-read-terminal-post-prefix-graft-min-contained-records`: optional companion gate for the disabled post-read-terminal prefix-graft probe. It requires each retained graft to newly contain at least this many same-component records, counted across all source records rather than only the prefix/suffix pair. Combine `--component-read-terminal-post-prefix-graft-min-replaced-sources 2` with `--component-read-terminal-post-prefix-graft-min-contained-records 3` when a replay should prefer candidates that contain the two graft sources plus at least one additional already-recovered partial. Reports include `component_path_read_terminal_post_prefix_graft_contained_record_filtered_candidates`, `*_contained_source_records`, `*_one_contained_record_patch_paths`, `*_multi_contained_record_patch_paths`, and `*_min_contained_records`.
- Both panel runners expose the same post-prefix graft replay-plan handoff through `--post-prefix-graft-variant-plan-out PATH`, optional `--post-prefix-graft-base-compare-arg "..."`, and optional `--post-prefix-graft-variant-plan-recommendation-in PATH` or `--post-prefix-graft-variant-plan-filter-to-partial-completion-plan-recommendations`. The base compare arg now defaults to `--mintx-component-read-terminal-extend-preset degraded-prefix1-longest-terminal-contained-source`, so terminal-extend partial queues get the contained-record guarded read-terminal replay plus the terminal-extension/overlap path-relation guard without another hand-written flag list. The runner stage writes `bench/write_post_prefix_graft_variant_plan.py` commands after partial-completion recommendation generation, can require a passing recommendation with `--post-prefix-graft-variant-plan-require-recommendation`, stage-filters recommendation input to `read_terminal_candidate_recommendations`, and forwards the min-anchor/min-added/max-patches/min-replaced/min-contained knobs plus any explicit strict-delta gate columns into the emitted compare-variant plan. Plan rows also retain stage and replay phase/order metadata from the selected partial or branch recommendation. Strict replays can pass that plan again as `--variant-delta-summary-filter-groups` and, when candidate gates should be enforced, add `--variant-delta-require-summary-filter-group-candidate-delta-gates`.
- Read-terminal candidate recommendation and variant-plan rows include `required_report_sum=component_path_read_terminal_extended_paths>=1`, so the panel runners can apply the same variant-summary and strict-delta activity proof used by boundary replay plans to guarded extend replays. Recommendation and variant-plan emitters preserve optional `required_eval_sum_delta`, `candidate_delta_gate`, and `required_summary_sum_delta` columns, and default missing eval/backlog gates to `interval_covered_75_recall>=0` plus `recall_failure_completion_extend_transcripts<=-1` in both `candidate_delta_gate` and `required_summary_sum_delta`, letting replay plans carry partial-recovery and recall-failure backlog gates into strict delta validation without a separate candidate-gate switch.
- Read-terminal candidate, applied replacement-signal, applied guard-effect, mate-union, and boundary-join sweep aggregation can now consume partial-completion recommendation groups through `--summary-filter-groups`, exposed by both panel runners as `--read-terminal-candidate-recommendations-filter-to-partial-completion-plan-recommendations`, `--read-terminal-applied-replacement-signals-filter-to-partial-completion-plan-recommendations`, `--read-terminal-guard-effects-filter-to-partial-completion-plan-recommendations`, `--read-terminal-mate-union-recommendations-filter-to-partial-completion-plan-recommendations`, and `--boundary-join-candidate-sweeps-filter-to-partial-completion-plan-recommendations`, so terminal-extend, terminal-extend applied diagnostics, terminal-then-stitch, and stitch/bridge backlog recommendations restrict the relevant sidecars before rank-1 replay rows are emitted. `--read-terminal-extend-calibration-filter-to-partial-completion-plan-recommendations` is the terminal-extend convenience flag for applying the candidate, applied replacement, and guard-effect filters together. `--read-terminal-extend-calibration-out-prefix PREFIX` fills any missing aggregate, recommendation, and variant-plan paths for those three terminal-extend aggregations, producing `PREFIX.candidate.tsv`, `PREFIX.candidate.rank1.tsv`, `PREFIX.candidate.variant_plan.tsv`, and matching `replacement`/`guard` outputs. `--variant-delta-filter-to-read-terminal-extend-calibration-recommendations` forwards those three rank-1 recommendation TSVs to strict delta as one terminal-extend calibration filter. The runners also forward the matching `--summary-filter-group-next-stage` value, using `read_terminal_candidate_recommendations` for applied replacement/guard diagnostics, preventing one follow-up branch from reusing partial recommendations intended for another branch. The aggregators treat `summary_filter_group_next_stage` as stage metadata alongside `next_recommendation_stage`, reject rows where both columns disagree, and keep older rows with no stage metadata compatible with the stage-scoped readers. Passing filter rows can also contribute `required_report_sum`, `required_eval_sum_delta`, `candidate_delta_gate`, and `required_summary_sum_delta`, so branch aggregate, recommendation, and variant-plan rows retain the partial queue's activity and backlog-movement requirements instead of only retaining its species/sample subset.
- Those follow-up aggregate, recommendation, and variant-plan TSVs include `summary_filter_group_paths`, `summary_filter_group_next_stage`, `summary_filter_group_replay_phase`, and `summary_filter_group_replay_order` so a replay recommendation records which partial-completion queue file, stage, and planned replay order scoped its evidence. When filter rows already carry `summary_filter_group_paths`, branch aggregators preserve that upstream opportunity-plan provenance; older filter TSVs fall back to the consumed filter path.
- Strict delta applies the same stage metadata rules, preserves source-path provenance plus replay phase/order on its `summary_filter_group` audit rows, sorts those audit rows by replay order when available, and both panel runners auto-forward the matching stage when filtering strict delta to exactly one read-terminal, applied-diagnostic, support-rejected replay, mate-union, or boundary-join recommendation TSV. When such a recommendation filter is paired with `--variant-delta-new LABEL`, the runners also default `--summary-filter-group-compare-variant` to that label, so multi-label recommendation TSVs are scoped to the replayed candidate unless an explicit compare-variant filter is supplied. The same default now applies to direct `--variant-delta-summary-filter-groups` inputs that carry passing `compare_variant` rows, which lets copied multi-row replay plans scope their activity/backlog gates to the selected `--variant-delta-new` label without an extra flag.
- Partial-completion aggregate and recommendation rows include `next_partial_filter_option`, the branch-specific panel-runner flag that wires the recommendation TSV into the next read-terminal, mate-union, or boundary-join aggregator. Terminal-extend rows also include `next_applied_replacement_filter_option` and `next_guard_effect_filter_option` for the optional applied replacement/guard diagnostic aggregators. Recommendation rows additionally mirror `source_paths` into `summary_filter_group_paths`, so downstream branch, post-prefix, and strict-delta consumers can carry the original opportunity-plan provenance without special-casing the partial TSV schema.
- Both panel runners accept `--partial-completion-plan-summary-recommendation-in PATH` so generated partial recommendation TSVs can be reused as input for follow-up branch filters or strict delta without also rerunning partial-plan aggregation; missing input paths and mixed strict-delta stage reuse without an explicit stage are rejected during argument validation. Stage inference reads both `next_recommendation_stage` and `summary_filter_group_next_stage`, so branch/post-prefix-flavored recommendation TSVs keep the same automatic stage handoff as native partial recommendations.
- Partial-completion recommendation rows include `next_summary_filter_group_args`, a ready-to-copy `--summary-filter-groups ... --summary-filter-group-next-stage ...` hint for the next stage-aware read-terminal, mate-union, boundary-join, or strict-delta consumer of the same recommendation TSV.
- Partial-completion recommendation rows also include `next_panel_filter_args`, a ready-to-copy panel-runner handoff that combines `--partial-completion-plan-summary-recommendation-in PATH` with the branch-specific `next_partial_filter_option` for the next extend, mate-union, or boundary-join replay. `next_branch_recommendation_panel_args` is the stricter branch-calibration handoff: it adds branch aggregate and rank-1 recommendation output paths, preserves group columns from the partial recommendation row when possible, and asks the branch aggregator to require a recommendation. The same output paths are exposed separately as `next_branch_aggregate_out` and `next_branch_rank1_recommendation_out`. `next_branch_variant_plan_out` and `next_branch_variant_plan_panel_args` add the compare-variant replay-plan handoff for read-terminal candidate and mate-union branches; boundary-join rows fill those fields only when `--boundary-join-candidate-sweeps-base-compare-arg` supplies the required base replay args, and both panel runners forward that base arg into the partial summary command. `next_branch_strict_delta_out` and `next_branch_replay_panel_args` then combine the branch variant plan, an explicit empty `default` baseline compare variant, the branch rank-1 recommendation TSV, and the branch-specific strict-delta filter flag for the follow-up replay panel. `next_branch_strict_delta_filter_args` remains the lower-level strict-delta summarizer handoff for the rank-1 TSV produced by branch calibration. For terminal-extend rows, `next_applied_replacement_panel_filter_args` and `next_guard_effect_panel_filter_args` provide the matching applied-diagnostic handoffs, while `next_terminal_extend_panel_filter_args` uses `--read-terminal-extend-calibration-filter-to-partial-completion-plan-recommendations` for one guarded-extend calibration pass over the selected partial subset. `next_terminal_extend_calibration_panel_args` is the fuller terminal-extend calibration handoff that also includes `--read-terminal-extend-calibration-out-prefix` with a derived prefix; `next_terminal_extend_calibration_out_prefix`, six candidate/replacement/guard rank-1 recommendation and variant-plan path columns, `next_terminal_extend_calibration_compare_variant_plan_args`, `next_terminal_extend_calibration_strict_delta_out`, `next_terminal_extend_calibration_strict_delta_filter_args`, `next_terminal_extend_calibration_replay_panel_args`, and the three branch-specific `next_terminal_extend_calibration_*_replay_panel_args` columns expose the generated replay inputs, derived strict-delta paths, generated rank-1 TSV filters, the combined second-stage replay command, and one-branch replay commands separately.
- `bench/summarize_partial_completion_plans.py --next-branch-worklist-out PATH` emits only recommended rows with a concrete follow-up stage into a compact next-branch queue. The worklist preserves branch calibration/replay panel args, replay phase/order, stage, gates, and source-plan provenance. Use `--next-branch-worklist-stage STAGE`, `--next-branch-worklist-status STATUS`, and `--next-branch-worklist-max-replay-order N` to keep only a selected follow-up branch, readiness class, or early replay order. Both panel runners forward this as `--partial-completion-plan-summary-next-branch-worklist-out PATH` plus matching `--partial-completion-plan-summary-next-branch-worklist-stage`, `--partial-completion-plan-summary-next-branch-worklist-status`, and `--partial-completion-plan-summary-next-branch-worklist-max-replay-order` filters, making partial-to-full branch queues available directly from simulated and real-read panels.
- Branch strict-delta replay can reuse an existing branch rank-1 recommendation TSV without rerunning that branch aggregation: when a branch `--*-recommendation-out` appears with the matching `--variant-delta-filter-to-*` flag and no branch `--*-out`, both panel runners require the TSV to already exist and pass it to strict delta as `--summary-filter-groups`. If a replay plan carries multiple candidates and `--variant-delta-new` is omitted, the runners infer the candidate from the single passing `compare_variant` in those stage-scoped group TSVs when it matches a plan label. Reused `--compare-variant-plan` paths are also checked before replay label inference, avoiding late FileNotFound failures when a copied branch handoff points at a missing variant-plan TSV.
- Partial-completion aggregate and recommendation rows include `next_stage_priority_rank`, which ranks rows within each follow-up stage separately from the global `priority_rank`.
- Partial-completion recommendations can now be split by `next_recommendation_stage` with `bench/summarize_partial_completion_plans.py --recommendation-split-by-next-stage`, forwarded by both panel runners as `--partial-completion-plan-summary-recommendation-split-by-next-stage`; this lets one species/sample group keep separate extend, mate-union stitch, and boundary-join replay candidates in the same recommendation TSV for later stage-aware filtering.
- Partial-completion plan aggregation can now be filtered directly by follow-up stage with `bench/summarize_partial_completion_plans.py --next-recommendation-stage STAGE`, forwarded by both panel runners as `--partial-completion-plan-summary-next-recommendation-stage`; this creates a stage-specific queue before aggregation/recommendation and keeps sidecar auto-enabling stage-aware.
- Strict delta summary-filter consumption now also accepts `--summary-filter-group-next-stage` and `--summary-filter-group-compare-variant`, forwarded by both panel runners as `--variant-delta-summary-filter-group-next-stage` and `--variant-delta-summary-filter-group-compare-variant`; rows without `next_recommendation_stage` or `compare_variant` remain compatible, while mixed partial recommendation TSVs and multi-row replay-plan TSVs can be scoped to the branch and candidate label currently under replay.
- `--summary-filter-group-compare-variant` compares labels after the same safe-label normalization used by the panel runners, so a recommendation TSV row that records the original display label still matches the replay's sanitized compare-variant label.
- Panel-runner strict-delta, report-sum group, and compare-group discovery commands sanitize explicit `--variant-delta-base` and `--variant-delta-new` labels before filtering summaries, matching the `compare_variant` labels emitted from replay plans.
- Replacement-signal and guard-effect recommendation TSVs mirror their variant-plan `compare_variant` and `compare_variant_arg` fields, so bundled terminal-extend calibration strict-delta filters can scope activity and backlog gates to the selected replay label instead of applying every diagnostic gate to every candidate.
- Read-terminal candidate and applied TSVs append source-vs-mate unitig-path relation columns for each concrete same-component best record they report. The labels match the mate-union audit vocabulary (`mate_extends_source_*`, `source_extends_mate_*`, `internal_variant_same_ends`, terminal path overlaps, shared-prefix/suffix/internal, `disjoint`, and `missing_path`) so production diagnostics can distinguish true terminal path extension/overlap from internal same-end isoform alternatives before any future completion rule changes assembly behavior.
- Read-terminal candidate replay recommendations also support novelty gates: `novel_kmer_fraction>=X` maps to the whole-record read-terminal novelty threshold, and `introduced_novel_kmer_fraction>=X` maps to the extension-local novelty rescue threshold in both MinTx and compare replay arguments.
- `--component-read-terminal-extend-require-max-shared-path-relation any|non-internal-variant|terminal-extension|terminal-overlap|terminal-extension-or-overlap` is a disabled-by-default apply-time path-relation guard for read-terminal extension. When set away from `any`, an extension whose best sequence-after max-shared same-component mate exists but does not satisfy the required source-vs-mate unitig-path relation is rejected and counted in side-specific `component_path_read_terminal_*_same_component_path_relation_rejected_extensions` report fields. `bench/compare.py`, `bench/run_real_panel.py`, and `bench/run_real_read_panel.py` forward the same knob as `--mintx-component-read-terminal-extend-require-max-shared-path-relation`; `bench/matrix.py` forwards the native option directly.
- `bench/summarize_read_terminal_applied.py` summarizes `--component-read-terminal-applied` TSVs, emits each applied step's `sequence_after` as FASTA for `bench/evaluate_sim.py`, and joins the resulting per-record truth labels back onto the applied rows. With repeated `--truth LABEL=truth.fa`, it also annotates truth hit coordinates, left/right terminal truth gaps, and missing-side classes. The summary separates intermediate and final steps, truth-contained versus full-truth-containing outcomes, final-step truth coverage, same-component `sequence_after` context, and per-record coverage deltas so read-terminal rescues can be calibrated against actual replacement/retention effects rather than one-shot preflight candidates alone. `--replacement-summary-out` writes a final-step replacement/equivalence audit by truth-free same-component signals, including contains/contained-by rows, high shared-fraction bins, extension/terminal sharing, and the joined truth/gap distribution for each bin. `bench/compare.py --mintx-component-read-terminal-applied-summary-replacement-signal SIGNAL` copies one of those replacement/equivalence signal rows into `summary.tsv`, so strict panel gates can track whether a completion signal enriches full-containing rows or unsafe uncontained fragments. `--mate-summary-out` groups final applied rows by concrete best same-component mate record for source-before, sequence-after, terminal, extension, and exact containment signals, keeping source-record lists plus joined truth/gap counts for each mate group and classifying source-vs-mate path relations as terminal extension, containment, internal variant, path overlap, or shared-prefix/suffix/internal evidence; `--mate-relation-summary-out` additionally bins all concrete mate rows by mate kind and source-vs-mate path relation for gate calibration. `--mate-relation-guard-summary-out` models the native max-shared path-relation guard choices over final applied rows, reporting mate-evaluated, no-mate, pass/fail, effective-pass/reject, relation-count, and joined truth/gap splits for each guard before running a full sweep. `bench/compare.py` copies the selected guard row's truth-contained, full-containing (`contains_truth`), and uncontained pass/fail counts into `summary.tsv`. `bench/summarize_read_terminal_guard_effects.py` aggregates those guard sidecars from `summary.tsv` or `panel_summary.tsv`, computes retention/reject rates, and can recommend a non-default guard that rejects rows while preserving truth-supported, truth-contained, and full-containing applied rows; `--min-truth-uncontained-reject-rows` and `--min-truth-uncontained-reject-fraction` can require an explicit labeled unsafe-row rejection signal before recommendation, `--require-recommendation` returns nonzero if any group lacks a passing guard while still writing the aggregate, `--recommendation-out` writes compact per-group rows with `mintx_arg`, `compare_arg`, `panel_arg`, and `required_report_sum=read_terminal_applied_summary_guard_mate_evaluated_rows>=1` fields for replay, `--variant-plan-out` writes runner-ready `--compare-variant LABEL "args"` strings consumable by the panel runners' `--compare-variant-plan PATH`, and `--single-recommendation-out` plus `--require-single-recommendation` can require all groups to converge on one replay guard. Panel runners forward the same controls with the `--read-terminal-guard-effects-*` prefix. With `--component-per-record LABEL=per_record.tsv`, the mate summary also labels each mate record as `MinTx_cp{idx+1}` with final-assembly truth status and coverage, and when `--truth` is also provided it annotates mate terminal truth gaps plus source-vs-mate terminal-gap deltas, including same-transcript-only counts.
- Panel runners auto-enable per-run `--mintx-component-read-terminal-applied-summary auto` when a strict `--variant-delta-require-aggregate-summary-sum-delta` key, a manual report-sum gate, or a plan-derived `required_report_sum` key starts with `read_terminal_applied_summary_`, so replacement/guard summary gates collect the required applied sidecars without separate compare flags.
- `bench/summarize_read_terminal_applied_replacement_signals.py` aggregates those replacement/equivalence sidecars from compare or panel summaries, can group by label or summary columns, and writes a rank-1 recommended signal plus replay-ready `--mintx-component-read-terminal-applied-summary-replacement-signal SIGNAL` arguments when full-containing rows are retained without unsafe novel-uncontained growth. Add `--variant-plan-out PATH` to emit runner-ready `compare_variant`/`compare_arg` rows for the next `--compare-variant-plan` replay; recommendation and plan rows also include `required_report_sum=read_terminal_applied_summary_replacement_final_step_rows>=1`, so replay validation can prove the selected replacement signal was present in the applied summary. Optional `candidate_delta_gate` values are copied into `required_summary_sum_delta` when the source rows do not provide a stricter raw-summary gate. The replacement-signal and guard-effect aggregators both accept `--summary-filter-groups` plus `--summary-filter-group-next-stage`, using the same passing/recommended group, stage-metadata, conflict-check, and required-gate propagation rules as the branch follow-up aggregators; this lets a terminal-extend partial queue scope replacement/guard diagnostics to the same selected species/sample subset and carry its activity/backlog gates into the resulting recommendation. Both panel runners expose this as `--read-terminal-applied-replacement-signals-*`, auto-enable per-run applied summaries when the aggregate is requested, can require repeated sidecar evidence with `--read-terminal-applied-replacement-signals-min-input-rows`, can write `--read-terminal-applied-replacement-signals-variant-plan-out PATH`, can scope the aggregate to terminal-extend partial recommendations with `--read-terminal-applied-replacement-signals-filter-to-partial-completion-plan-recommendations`, and can feed the rank-1 recommendation into strict delta through `--variant-delta-filter-to-read-terminal-applied-replacement-signal-recommendations`.
- `bench/probe_read_terminal_mate_unions.py` builds a truth-free audit of exact superstrings or anchor splices between final read-terminal applied `sequence_after` rows and their concrete same-component mate records from a component FASTA. `--alignment-mode terminal|offset|anchor` selects suffix/prefix overlap, fully compatible ungapped offsets, or best-exact-anchor source/mate splices. It annotates source-vs-mate path relations for every row, and `--require-path-relation any|mate_extends_source|source_extends_mate|terminal_extension|terminal_overlap|terminal_extension_or_overlap|non_internal_variant` can retain filtered diagnostic rows while preventing sequence-union probing for unsuitable relations. Candidate rows also report how many same-component FASTA records the proposed union contains, with "extra" contained records excluding the source and mate records themselves. It writes one TSV row per final-row/mate-kind attempt, optional FASTA records for true extension candidates, and a status summary split by mate relation, making it a quick way to test whether source/mate pairs are adjacent fragments, locally spliceable completions, partial-consolidating unions, or merely internally shared alternatives before adding an assembler-side completion rule.
- `bench/summarize_read_terminal_mate_union_candidates.py` joins mate-union candidate TSV rows with candidate and source applied `evaluate_sim.py --per-record-out` labels, then reports candidate-vs-source truth class and k-mer coverage deltas plus median/max contained-component and extra-contained partial counts. With repeated `--truth LABEL=truth.fa`, it also annotates exact truth-hit terminal gaps for the source and candidate records, gap-delta classes, source/candidate/paired gap evaluation counts, an extra-contained subset that counts only candidates absorbing a same-component record beyond the source/mate pair, and an extra-contained terminal-path subset restricted to source/mate terminal extensions or terminal path overlaps. Add `--recommendation-out` with constraints such as `--min-truth-class-improved`, `--min-terminal-gap-improved`, `--min-candidate-contains-truth`, `--min-candidate-contains-extra-component-records`, `--max-truth-class-worsened`, and `--max-candidate-uncontained-novel` to keep only source/mate union groups that show both closure and partial-consolidation signals before considering assembler-side behavior; containment, extra-subset truth positives, and terminal-path extra positives act as tie-breakers after closure/coverage positives and before safety negatives. Repeated `--summary-filter LABEL=KEY=VALUE` entries attach downstream strict-delta filter groups to the recommendation rows. Use it after `probe_read_terminal_mate_unions.py --fasta-out` and candidate FASTA evaluation to see whether a proposed source/mate completion actually improves the source row, closes transcript ends, consolidates existing partial records, or only creates longer partial fragments.
- `bench/evaluate_sim.py` reports `single_record_covered_*`, `single_record_full_recall`, and `mean_single_record_coverage` in addition to interval coverage. These metrics measure the best single assembly record per truth transcript, making bridge/stitch progress visible even when total transcript interval coverage is already high.
- Mate-union recommendation and variant-plan rows include `required_report_sum=read_terminal_mate_union_summary_terminal_gap_improved>=1`, so a diagnostic stitch replay has to emit a measured terminal-gap closure signal before it can pass activity-gated comparison or strict delta. The mate-union candidate and panel-level recommendation emitters preserve optional plan gate columns (`required_eval_sum_delta`, `candidate_delta_gate`, `required_summary_sum_delta`) for the same strict-delta replay path and default missing eval/backlog gates to `interval_covered_75_recall>=0` plus `recall_failure_completion_extend_then_stitch_transcripts<=-1` in both `candidate_delta_gate` and `required_summary_sum_delta`.
- Mate-union panel recommendations also accept `--read-terminal-mate-union-recommendations-min-input-rows`, `--read-terminal-mate-union-recommendations-min-candidate-contains-component-records`, and `--read-terminal-mate-union-recommendations-min-candidate-contains-extra-component-records`, alongside the existing run/recommended/rejected run floors, so one-off or non-consolidating `extend_then_stitch` sidecar rows can remain visible in aggregate output without emitting runnable replay fields.
- `bench/compare.py --mintx-component-read-terminal-mate-union-summary auto` now wires that probe/summarize/evaluate chain into ordinary MinTx comparisons. It requests `--component-read-terminal-applied`, the applied summary, and `mintx.component_paths.fa` when needed, writes mate-union candidates/FASTA/probe-summary/records/recommendation sidecars, and copies aggregate closure, contained-partial maxima, and recommendation counts into `summary.tsv` so already recovered partial fragments can be checked for safe stitch candidates before adding native assembler behavior.
- `bench/run_real_panel.py` and `bench/run_real_read_panel.py` forward the mate-union summary option and calibration knobs, including the contained-component recommendation gates, to each compare run. They also auto-enable `--mintx-component-read-terminal-mate-union-summary auto` when an aggregate summary-delta gate, manual report-sum gate, or plan-derived `required_report_sum` references a `read_terminal_mate_union_*` column, so strict-delta and variant-summary checks that require stitch evidence produce the needed per-run sidecars without extra command-line bookkeeping. The panel-level mate-union recommendation aggregator can now write `--read-terminal-mate-union-recommendations-variant-plan-out`, emitting replayable diagnostic compare variants for the recommended mate-kind/alignment groups.
- `--component-read-terminal-extend-prefix-max-same-component-shared-fraction` / `--component-read-terminal-extend-suffix-max-same-component-shared-fraction` and the matching `*-fraction-increase` knobs: optional side-specific apply-time ambiguity gates for `--component-read-terminal-extend`. Positive absolute values reject an extension when the post-step `sequence_after` shares more than that fraction with another final same-component record; positive increase values reject only when the shared fraction rises by more than that amount from the source-before sequence. Reports include side-specific `component_path_read_terminal_*_same_component_shared_rejected_extensions` and `component_path_read_terminal_*_same_component_shared_increase_rejected_extensions` counters.
- `--component-read-terminal-extend-prefix-max-terminal-same-component-shared-fraction` / `--component-read-terminal-extend-suffix-max-terminal-same-component-shared-fraction`: optional narrower read-terminal ambiguity gates. They reject only when the candidate's extended terminal end is already contained in another same-component record above the threshold, leaving high whole-record sharing alone when the terminal evidence itself is not duplicated. Reports include side-specific `component_path_read_terminal_*_terminal_same_component_shared_rejected_extensions` counters, and the compare, panel, and matrix runners forward the matching knobs.
- `--path-mode greedy|coverage|bridge-length|bridge-span|adaptive|confident|safe`: choose bridge-only, coverage-aware, bridge-first length-aware compact, bridge-first span-length compact, branch-adaptive capped coverage, clear-winner, or unambiguous-edge path join scoring. The default is `coverage`.
- `--min-path-len`: minimum FASTA length for `--paths`; `0` reuses `--min-len`.
- `--min-path-bridge-support`: minimum read-thread support required for a `--paths` join.
- `--path-score-margin`: score gap required by `--path-mode confident`.
- `--max-path-edges`: cap bridge joins per emitted path; `0` means uncapped except that `--path-mode adaptive` scales an effective cap from `3` to `20` when candidate joins contain unresolved branch points.
- `--path-min-mean-cov`: filter final `--paths` FASTA records below this mean k-mer coverage; `0.0` disables it.
- `--path-min-bridge-support-sum`: filter final `--paths` FASTA records below this summed read-thread bridge support; `0` disables it.
- `--path-max-output-bases`: rank final `--paths` records by support/coverage/length and emit at most this many bases; `0` disables it.
- `--path-max-output-read-base-fraction`: derive the `--paths` base budget from input read bases; `0.0` disables it, and an explicit `--path-max-output-bases` takes precedence.
- `--path-min-novel-kmer-fraction`: during ranked `--paths` selection, skip records whose canonical k-mers are mostly already covered by higher-ranked emitted records; `0.0` disables it.
- `--path-output-mode ranked|length-ranked|read-kmer-cover|support-read-kmer-cover|bridge-read-kmer-cover`: choose the final `--paths` selector. `length-ranked` favors longer read-supported records after the compact path cover has been built, `read-kmer-cover` greedily maximizes capped read-kmer support per emitted base, `support-read-kmer-cover` adds bridge support as pseudo read-kmer value in the same greedy density objective, and `bridge-read-kmer-cover` keeps bridge-supported records first before filling the remaining budget by read-kmer coverage for compact public-data probes.
- `--path-read-kmer-weight-cap`: cap per-kmer read support used by `--path-output-mode read-kmer-cover`.
- `--path-read-kmer-cover-candidate-limit`: restrict `read-kmer-cover` to this many pre-ranked path records; `0` considers all candidates.
- `--path-read-kmer-cover-record-penalty`: add this many pseudo-bases to each candidate's read-kmer-cover density denominator. This MDL-style record opening cost is disabled at `0` and is useful for compactness probes that should favor fewer, longer records without hard length filtering.
- `--path-bridge-cover-tail-pure-graph-fill`: in `bridge-read-kmer-cover` mode, send pure graph-fill paths to the read-kmer-cover tail instead of the bridge-first pass. This is an opt-in selector diagnostic; the default keeps previous behavior.
- `--path-bridge-cover-tail-pure-graph-fill-max-len`: in `bridge-read-kmer-cover` mode, send only pure graph-fill records no longer than this to the read-kmer-cover tail. `0` disables this bounded demotion.
- `--path-bridge-cover-tail-pure-graph-fill-max-mean-cov`: optional mean k-mer coverage cap for `--path-bridge-cover-tail-pure-graph-fill-max-len`; `0.0` ignores coverage. Positive values require `--path-bridge-cover-tail-pure-graph-fill-max-len`.
- `--path-overlap-compact-min-overlap` and `--path-overlap-compact-max-overlap`: optional final `--paths` FASTA compaction. After output selection and budgeting, MinTx greedily merges uniquely matching suffix-prefix overlaps whose new junction k-mers are present in the solid read k-mer table. The default minimum `0` disables it; the maximum defaults to `31`.
- `--path-approx-overlap-compact-min-overlap`, `--path-approx-overlap-compact-max-overlap`, `--path-approx-overlap-compact-min-identity`, `--path-approx-overlap-compact-seed-k`, `--path-approx-overlap-compact-max-prefix-hits`, and `--path-approx-overlap-compact-max-iterations`: optional one-pass approximate suffix-prefix compaction after exact overlap compaction. It only merges records whose best outgoing and incoming prefix-seeded overlap is unique, with low-frequency aligned prefix seeds and an ungapped identity check. The implementation probes the start and end seed positions of each candidate overlap and stores the prefix seed index as a sorted vector, so one mismatch in the first seed does not hide an otherwise high-identity overlap. Normal compact windows keep the faster copied index; very wide diagnostic windows compact that index in place to avoid a second large vector. Candidate identity scans stop as soon as the remaining bases cannot reach the requested threshold. Defaults disable it.
- `--path-approx-overlap-candidates-tsv`: write a diagnostic TSV for approximate selected-record overlap candidates without changing the assembly. Rows are grouped by compaction phase, including read-kmer-cover refill passes, and record overlap length, matches, identity, alignment score, whether the candidate was selected by the current reciprocal-chain rule, path compatibility, cross-pair support, solid/source-bridge gate apply/pass flags, solid junction k-mer counts/fraction, source path indices, source counts, bridge/graph-fill edge counts, source bridge-support sums, source mean coverage, terminal unitigs, and the hypothetical joined `candidate_sequence`. This is intended for local transcript-equivalence and low-identity safety analysis. `bench/compare.py --mintx-path-approx-overlap-candidates-tsv auto` places one TSV in each MinTx run directory; `bench/run_mintx_adaptive.py --path-approx-overlap-candidates-tsv PATH` forwards the same diagnostic to the adaptive wrapper. `bench/summarize_approx_overlap_candidates.py candidates.tsv --out summary.tsv` aggregates selected/non-selected counts, phase splits, overlap bins, solid-fraction bins, bridge-support/graph-fill source summaries, and joint low-solid/short-overlap counts for comparing safety gates across runs. When a truth FASTA is available, `bench/label_approx_overlap_candidates.py --truth truth.fa --candidates candidates.tsv --out labeled.tsv -k 31` labels each candidate as truth-contained, single-group k-mer supported, k-mer mixed, unsupported, or missing-sequence, with gene/copy-group hit summaries for training richer local equivalence models. `bench/summarize_labeled_approx_overlap_candidates.py labeled.tsv --out labeled.summary.tsv` then reports selected/unselected safe and unsafe counts plus rule-audit columns for candidate gates. `bench/search_labeled_approx_overlap_rules.py labeled.tsv --out rules.tsv --max-safe-loss 0.15 --max-terms 3` mines bounded one-, two-, and three-term numeric reject rules over production-facing candidate features, and `bench/filter_approx_overlap_rules_by_guard_candidates.py` annotates those rules with unlabeled public guard-candidate rejection counts; use them as model-design diagnostics, not as proof that a rule should be promoted. `bench/probe_path_compact_safety.py --label-approx-candidates` wires candidate TSV generation, truth labeling, and labeled summaries into the synthetic low-identity safety probe.
- `--path-approx-overlap-compact-min-candidate-score-margin`: optional ambiguity gate for approximate selected-record compaction. When positive, a selected overlap's simple alignment score (`matches - mismatches`) must exceed the second-best outgoing and incoming candidate scores by at least this margin before reciprocal-best chain merging can use it. The default `0` preserves the existing unique-best behavior. This is a diagnostic low-identity safety knob and is disabled by default.
- `--path-approx-overlap-compact-require-path-compatible-below-overlap`: require selected path records to have graph-compatible terminal unitigs before approximate suffix-prefix compaction may merge overlaps shorter than this length. `0` disables the guard. This allows short-overlap diagnostic rows to stay conservative; the D001624 density preset uses `10`.
- `--path-approx-overlap-compact-noncompatible-min-pair-support`, `--path-approx-overlap-compact-noncompatible-pair-support-below-overlap`, `--path-approx-overlap-compact-noncompatible-pair-reciprocal-best`, and `--path-approx-overlap-compact-noncompatible-min-pair-dominance`: optional paired-end evidence gates for approximate selected-record compaction. When the minimum support is positive, non-graph-compatible candidate joins must have at least that many cross-pair links; the below-overlap threshold limits this requirement to shorter overlaps, while `0` applies it to all non-compatible overlaps. The reciprocal-best flag additionally requires gated candidates to be locally best by pair support among sequence-compatible overlap candidates. The dominance threshold requires the candidate pair support to explain at least that fraction of both the left endpoint outgoing and right endpoint incoming pair support. These are diagnostic knobs for low-identity compaction and are disabled by default.
- `--path-approx-overlap-compact-noncompatible-min-source-bridge-support-sum`, `--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum`, `--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum-min-graph-fill-fraction`, and `--path-approx-overlap-compact-noncompatible-source-bridge-support-below-overlap`: optional source-structure gates for approximate selected-record compaction. When the minimum support is positive, non-graph-compatible candidate joins must have at least that summed bridge support on both source records. When the maximum support is positive, non-compatible joins whose combined source bridge-support sum reaches that threshold are rejected as likely independent supported fragments; the graph-fill fraction modifier limits that rejection to candidates whose maximum source graph-fill fraction reaches the supplied threshold. The below-overlap threshold limits either source-bridge gate to shorter overlaps, while `0` applies it to all non-compatible overlaps. These are diagnostic local-fragment/equivalence knobs and are disabled by default.
- `--path-approx-overlap-compact-noncompatible-risk-preset none|source-graph-low-evidence-v1|source-graph-strict-low-evidence-v1`: optional fixed aggregate risk scorer for non-graph-compatible approximate selected-record joins. The current presets combine high source bridge support, source graph-fill fraction, missing paired-read support, and low solid-junction fraction; they are diagnostic only and disabled by default.
- `--path-approx-overlap-compact-noncompatible-min-solid-junction-kmers` and `--path-approx-overlap-compact-noncompatible-solid-junction-below-overlap`: optional read-solid junction gate only for non-graph-compatible approximate selected-record joins. The below-overlap threshold limits this requirement to shorter overlaps, while `0` applies it to all non-compatible overlaps. These are diagnostic knobs for low-identity compaction and are disabled by default.
- `--path-approx-overlap-compact-min-solid-junction-kmers` and `--path-approx-overlap-compact-min-solid-junction-fraction`: optional read-solid k-mer gates for approximate selected-record compaction. Approximate merging keeps the left overlap sequence and appends only the right suffix, so these gates count k-mers crossing the left-record/right-suffix join and require a minimum supported count and/or supported fraction in the solid read k-mer table. `0` disables each guard. These are diagnostic safety knobs for low-identity compaction and are disabled by default.
- `--path-near-contained-identity`, `--path-near-contained-max-overhang`, `--path-near-contained-seed-k`, `--path-near-contained-max-len`, and `--path-near-contained-forward-only`: experimental final `--paths` FASTA compaction. When identity is positive, MinTx removes selected records that are approximately contained in a longer selected record or its reverse complement, using a sorted seed index, grouped query seeds, a non-current-hit seed prefilter, and ungapped identity checks. `--path-near-contained-max-len 0` checks all selected records; a positive value only queries records up to that length while still allowing longer records to contain them. `--path-near-contained-forward-only` skips the reverse-complement containment pass and requires a positive identity threshold. This is disabled by default; current D16 probes improve compactness modestly but are not part of the public compact preset because they add runtime or miss reverse-orientation duplicates.
- `--path-prune-pure-graph-fill-max-len`: optional final `--paths` FASTA pruning for short selected records made only from graph-fill joins added by `--path-fill-graph`. `0` disables it. This is a diagnostic density knob for public-data compactness probes, not a remap-preserving default.
- `--path-prune-pure-graph-fill-max-mean-cov`: optional mean k-mer coverage cap for `--path-prune-pure-graph-fill-max-len`; `0.0` ignores coverage. Positive values require `--path-prune-pure-graph-fill-max-len`.
- `--path-prune-pure-graph-fill-keep-min-bridge-support-sum`: optional support exception for pure graph-fill final pruning. When positive, otherwise pruned pure graph-fill records are kept if their summed bridge support reaches this value.
- `--path-skip-pure-graph-fill-max-len`: optional selection-time skip for short candidate `--paths` records made only from graph-fill joins, before the output base budget is consumed. This allows later candidates to refill the budget and is mainly a diagnostic test of whether pure graph-fill pruning should happen before or after budget selection.
- `--path-skip-pure-graph-fill-max-mean-cov`: optional mean k-mer coverage cap for `--path-skip-pure-graph-fill-max-len`; `0.0` ignores coverage. Positive values require `--path-skip-pure-graph-fill-max-len`.
- `--path-fill-graph`: add low-priority graph-compatible joins without read bridge support to raise path recall for stress testing.
- `--path-graph-fill-unbridged-endpoints`: when `--path-fill-graph` is enabled, add graph-fill joins only when the source has no read-supported outgoing join and the target has no read-supported incoming join. This is a diagnostic ambiguity-reduction knob for compact public-data probes and requires `--path-fill-graph`.
- `--path-graph-fill-after-bridge-cover`: when `--path-fill-graph` is enabled, first select the read-supported bridge cover, then add graph-fill joins only at endpoints still open after that cover. This tests whether suppressed graph-compatible fragments can be absorbed after read evidence has resolved competing bridge candidates, and requires `--path-fill-graph`.
- `--path-graph-fill-max-coverage-ratio`: when `--path-fill-graph` is enabled, skip graph-fill joins whose endpoint mean-coverage ratio exceeds this value; `0.0` disables it. This is a diagnostic ambiguity-reduction knob and requires `--path-fill-graph`.
- `--path-graph-fill-min-pair-support`: require at least this many paired-fragment span links for graph-fill joins added by `--path-fill-graph`; `0` disables it. This is a diagnostic pruning knob and requires `--path-fill-graph`.
- `--path-graph-fill-pair-span-bonus`: add this many pseudo-bases per paired-fragment span link when ranking graph-fill joins in length/span-first path modes; `0` disables it. This is a diagnostic soft-ranking knob and requires `--path-fill-graph`.
- `--junction-min-bridge-support`: minimum direct read-thread support for `--junction-contigs`; default `3`.
- `--junction-min-len`: minimum FASTA length for `--junction-contigs`; `0` reuses `--min-len`.
- `--component-preset default|auto-degraded|large-clean|large-recall|large-skew|large-degraded|degraded-recall|degraded-recall-aggressive|degraded-recall-full-chase|degraded-recall-full-chase-noisy`: apply a named component-path tuning bundle. The CLI default is now `degraded-recall-full-chase-noisy`; pass `--component-preset default` explicitly to preserve individual raw option defaults. `auto-degraded` runs a `k=25,min_count=2` preflight count and selects `degraded-recall` when mean read length is at least `95` and the preflight solid/distinct ratio is at least `0.15`, otherwise selecting the raw `default` preset; `large-clean` enables junction stitching, expands every branchy component, sets component path/crossover caps to `4`, and applies the weak-single, weak-patch, and bridge-density-guarded short-relative pruning gates from the large 192-transcript sweeps; `large-recall` raises those caps to `6`; `large-skew` also raises junction-delete, graph-delete, and internal-merge patch caps to `24`, enables guarded recycled graph-delete patches with `--component-graph-delete-min-novel-kmers 0 --component-graph-delete-allow-recycled --component-graph-delete-recycled-min-anchor-parts 1 --component-graph-delete-recycled-emit-min-anchor-parts 2`, enables up to `4` existing-record-kmer deletion patches including guarded plain-source deletion candidates, enables up to `4` reciprocal segment-chain patches with `200` bp minimum overlap, and enables up to `4` singleton segment-chain patches with minimum length `1050` and summed bridge support `7500`; `large-degraded` keeps the older clean degraded setting by switching to `k=31,min_count=6`; `degraded-recall` is the conservative single-pass degraded-RNA setting, using `k=25,min_count=2`, large-clean component gates, the `degraded-clean` weak-terminal trim preset, guarded source-sink selected-tail replay, and conservative terminal repair. `degraded-recall-aggressive` is the named degraded-RNA recall-search setting that allows noisier source/sink rescue, wider terminal replay, read-terminal extension, and limited novel boundary joins; `degraded-recall-full-chase` is a clearer alias for the same setting when the run should be labeled as full-recall-first; `degraded-recall-full-chase-noisy` is the default full-first option that emits a broader candidate set by widening component/path patch caps, lowering the minimum output length, and using a looser read-terminal prefix-add cap. `--component-auto-degraded-ratio-cutoff` and `--component-auto-degraded-read-len-cutoff` tune the native selector.
- `bench/compare.py --tools mintx` uses the same recall-oriented direct MinTx profile when `--mintx-component-preset default` is left unchanged: `degraded-recall-full-chase-noisy`, Swiss-Prot off. Use `--tools mintx_precise` for the conservative direct profile that keeps the former `degraded-recall` behavior. Passing an explicit non-`default` `--mintx-component-preset` overrides both direct aliases.
- `bench/compare.py --tools mintx_multimin` runs the experimental `bench/run_mintx_multimin.py` degraded-RNA rescue wrapper. It executes several k31 min-count component runs, exact-deduplicates and optionally containment-cleans the component FASTAs, applies target-only read-kmer weak-terminal trimming, writes `mintx_multimin.contribution.tsv` with per-min-count input/filter/trim/output counts, and records matching `report_multimin_*_by_count` fields; this is a benchmark path for the next native degraded-RNA cycle, not the default assembler mode. `--mintx-multimin-counts-preset high-recall` selects `m3,m4,m5,m6`, while `low-resource` selects the current candidate `m4,m5,m6`; `manual` uses `--mintx-multimin-counts`. `--mintx-multimin-jobs N` can run the independent min-count assemblies concurrently; the default `1` preserves the lowest peak-RAM mode. `bench/probe_mintx_multimin_subsets.py` sweeps count subsets, can reuse existing per-subset summaries with `--reuse-existing`, and writes `subset_summary.tsv` for recall/time/RSS pruning decisions. `bench/summarize_mintx_multimin_subsets.py` aggregates those summaries across seeds or species, marks subsets that pass configured recall, precision, and uncontained-contig thresholds, and writes `selection_rank`, `recommended`, `selection_status`, and `selection_reason` so the full high-recall subset stays a reference row while the best non-full low-resource candidate is explicit.
- `bench/compare.py --tools mintx_readext` runs `bench/run_mintx_readext.py`, the original Python prototype for read-supported terminal extension. Native MinTx now exposes the same low-count/read-overlap idea directly through `--component-read-terminal-extend`, and `bench/compare.py` forwards it with `--mintx-component-read-terminal-extend`; candidate and applied diagnostics can be requested with `--mintx-component-read-terminal-candidates auto` and `--mintx-component-read-terminal-applied auto`. `--mintx-component-read-terminal-candidate-summary auto` also enables the candidate TSV when needed, writes the summarized candidate/records/FASTA/strata/gate/compound-gate TSV bundle, and evaluates candidate FASTA records when `--truth` is present; the panel runners forward the same option plus repeated candidate gate fields and compound gates. `--mintx-component-read-terminal-applied-summary auto` similarly enables the applied TSV when needed, writes the summarized applied/records/FASTA/replacement/mate/relation/guard TSV bundle, evaluates applied `sequence_after` records when `--truth` is present, and copies a configurable guard row into `summary.tsv` via `--mintx-component-read-terminal-applied-summary-guard`. The external wrapper also forwards `--mintx-readext-suffix-min-support`, `--mintx-readext-min-novel-kmer-fraction`, and `--mintx-readext-suffix-max-add-per-side`, so suffix, novelty, and cap probes can be replayed against the older Python implementation. The wrapper remains useful as a reference implementation and for suffix-direction experiments not yet promoted into the Rust path.
- `--component-paths-per-component`: maximum component-solver paths emitted per large branchy component; default `10`.
- `--component-beam`: fallback beam width for cyclic component-solver graphs.
- `--component-max-edges`: cap component-solver path length in candidate edges; `0` derives a cap from component size.
- `--component-expand-branch-points`: expand residual component paths when a component has at least this many branch points; default `16`, and `0` disables this trigger. Lower values increase recall on larger skewed isoform simulations but can emit more unsupported recombinations.
- `--component-max-long-pair-rate`: maximum long-range pair-link support per edge for residual component extras; lower values prune more chimeric extras. The default `-1.0` derives a k-dependent threshold (`8.5` for `k<=25`, otherwise `9.5`); `0.0` disables this filter.
- `--component-recycled-pair-fraction`: minimum fraction of component seed pair-consistency required for low-novelty graph-fill extras; default `0.95`.
- `--component-min-novel-edge-support`: split residual extras at seed-novel edges below this direct support before filtering; default `5`, `0` disables it.
- `--component-min-extra-edges`: require seeded residual component extras to contain at least this many unitig edges; default `5`, `0` disables it. This trims short over-enumerated extras without affecting seed paths.
- `--component-trim-weak-end-bases`: trim weak selected-path end edges when the sequence loss is at most this many bases; default `32`, `0` disables it.
- `--component-trim-weak-end-max-cov-ratio`: only trim weak selected-path ends when at least one clipped unitig has coverage at or below this fraction of the retained neighbor; default `0.55`, negative disables this coverage guard.
- `--component-stitch-overlap-bases`: stitch component-path FASTA records from the same graph component when their sequences have a unique suffix-prefix overlap of at least this many bases; default `16`, `0` disables it.
- `--component-contained-trim-bases`: remove a same-component record if trimming at most this many terminal overhang bases makes it contained in a longer record; default `4`, `0` disables it.
- `--component-near-duplicate-max-diffs`: remove same-component, same-length near-duplicate records and shorter near-contained records within this many mismatches, preferring original non-patch records over patch-derived records and otherwise keeping the stronger supported record; default `1`, `0` disables it.
- `--component-terminal-trim-preset manual|off|degraded-clean`: named final component-path weak-terminal trim settings. `manual` preserves the explicit options below, `off` disables the cleanup, and `degraded-clean` applies the current calibrated degraded-RNA cleanup candidate (`scan=64`, `min-run=2`, `count-slack=0`, `max-bases=16`).
- `--component-terminal-trim-weak-kmers`: optionally trim final component-path prefixes and suffixes when a terminal scan window contains a weak k-mer run with solid-count support at or below `min_count - 1 + --component-terminal-trim-count-slack`. Prefix cleanup is restricted to weak runs starting at the first k-mer; suffix cleanup trims from the first weak run in the scanned tail. It is disabled by default; the default slack `0` only trims k-mers absent from the solid table, while `--component-terminal-trim-scan-kmers`, `--component-terminal-trim-min-run`, and the default 8 bp `--component-terminal-trim-max-bases` cap control how aggressive the cleanup can be. The report records trimmed paths, trimmed bases, max bases, and the effective max count. This is the native counterpart of the post-merge `mintx_multimin` weak-terminal cleanup, but uses the assembler's solid k-mer table rather than rereading FASTQs.
- `--component-read-terminal-extend`: optional native degraded-RNA rescue for component-path output. It rereads the oriented input FASTQs, indexes read terminal anchors, and extends selected component-path termini when an exact read-overlap overhang is supported by raw read k-mers. `--component-read-terminal-extend-direction prefix|suffix|both` controls the eligible side and defaults to the current safer `prefix` behavior; the compatible overhang support default is `2` after the 4-species/3-seed degraded core panel rejected the older prefix-support-1 and guarded-both probes for occasional full-recall or uncontained-record regressions. `--component-read-terminal-extend-select overlap|longest|partial-containing|partial-shared` defaults to `overlap`; `longest` is an opt-in apply-time selector for source-side completion experiments, and `partial-containing` is an opt-in selector that prioritizes accepted extensions whose post-step sequence exact-contains more same-component partial records before using the `longest` ties. When suffixes are enabled, `--component-read-terminal-extend-suffix-min-support 2` remains the guarded default because unguarded `both` caused a mouse full-interval recall loss on the core panel. `--component-read-terminal-extend-suffix-max-add-per-side` can independently cap suffix additions while leaving prefix rescue length unchanged; `0` reuses the normal `--component-read-terminal-extend-max-add-per-side` cap. The default support settings are `--component-read-terminal-extend-k 25`, `--component-read-terminal-extend-min-anchor 35`, `--component-read-terminal-extend-max-overlap 140`, `--component-read-terminal-extend-min-support 2`, `--component-read-terminal-extend-suffix-min-support 2`, `--component-read-terminal-extend-min-raw-kmer-count 2`, `--component-read-terminal-extend-min-novel-kmer-fraction 0.12`, disabled `--component-read-terminal-extend-min-local-novel-kmer-fraction 0.0`, disabled source-local gates `--component-read-terminal-extend-min-source-bridge-support-sum 0` / `--component-read-terminal-extend-min-source-mean-cov 0.0`, suffix source overrides reusing the global gates by default (`--component-read-terminal-extend-suffix-min-source-bridge-support-sum -1` / `--component-read-terminal-extend-suffix-min-source-mean-cov -1.0`), and disabled independent suffix cap `--component-read-terminal-extend-suffix-max-add-per-side 0`. The default novelty guard requires a candidate extension to introduce at least that fraction of the final record's unique canonical k-mers, which rejects low-information overhangs that previously created truth-kmer-supported exact-uncontained fragments. The local-novelty threshold, when positive, can rescue a candidate that fails the whole-record fraction if the k-mers introduced by the terminal extension itself meet the local threshold; when either effective source gate is positive, that local rescue must also pass the source-record bridge-support/coverage gate and is reported as `source_local_pass`. Suffix override values of `0` can disable only the suffix side's source gate while keeping prefix source rescue strict. Before building full extension evidence, the preflight records prefix/suffix candidate counts split into raw-supported, raw-rejected, novelty-rejected, local-novelty-rescued, source-local-rescued, and accepted candidates, then only accepted candidates trigger the full evidence pass. `--component-read-terminal-applied PATH` records each applied iteration separately, or writes a header-only TSV when diagnostics are requested but no extension is applied. In `work/real-panel-core-50tx-10k-readext-novelguard-thresholds.summary.strict.tsv`, the `0.12` prefix setting raises mean full-interval-or-contained recall from native `0.1950` to `0.1983` and mean k-mer recall from `0.76518` to `0.76745` while keeping max truth-kmer-supported and novel-kmer uncontained deltas at `0`; `0.10` is rejected by a truth-supported uncontained increase, and `0.16` is faster but gives up recall. It is disabled by default; reports include `component_path_read_terminal_*` counters, `component_path_read_terminal_extend_select`, and `component_path_phase_read_terminal_extend_ms`.
- `--component-read-terminal-extend-select partial-shared`: optional selector for partial-completion experiments. It behaves like `partial-containing` when an accepted extension exact-contains same-component records, but when that signal is absent it prefers stronger terminal/shared same-component context before the normal `longest` ordering. The current quick smoke keeps full/partial recall and precision unchanged, so keep it as an opt-in diagnostic for richer partial-containing panels.
- `--component-read-terminal-extend-suffix-max-same-component-shared-fraction`: optional suffix-side ambiguity guard for diagnostic `direction=both` runs. On the quick degraded cap16/source-local probe, `0.90` rejects `3` Arabidopsis suffix extensions, cuts suffix bases from `171` to `146`, preserves `9/9` final applied truth-supported rows, reduces final applied truth-uncontained rows from `7` to `4`, and keeps assembly-level full recall (`0.32` Arabidopsis, `0.42` yeast), k-mer precision (`1.0`), and novel-kmer uncontained records (`0`) unchanged in `work/real-panel-quick-degraded-readterm-sharedgate-cycle/sharedgate_vs_cap16.tsv`. It remains opt-in because it does not yet improve full-transcript recall.
- `--component-read-terminal-extend-suffix-min-source-bridge-support-sum` / `--component-read-terminal-extend-suffix-min-source-mean-cov`: optional suffix-only source-gate overrides for local-novelty read-terminal rescue. The quick degraded replay in `work/real-panel-quick-degraded-readterm-suffixsource-cycle/suffix_source_override_vs_sharedgate.tsv` keeps prefix rescue at `--component-read-terminal-extend-min-source-mean-cov 44` while setting suffix mean coverage to `0`: yeast full-interval-or-contained recall rises from `0.42` to `0.44`, k-mer precision remains `1.0`, novel-kmer uncontained records remain `0`, and suffix added bases increase from `113` to `293`; Arabidopsis full recall remains `0.32` while mean transcript k-mer coverage rises from `0.880182` to `0.881073`. The applied-step labels show yeast final suffix records are `31/31` truth-contained, while Arabidopsis has `18/25` truth-contained and `7/25` truth-kmer-supported uncontained finals, so this is still an opt-in calibration knob rather than a preset promotion.
- `--component-read-terminal-extend-preset degraded-suffix-source`: named opt-in wrapper for the same quick degraded suffix-source profile. `bench/compare.py` and `bench/run_real_panel.py` forward it as `--mintx-component-read-terminal-extend-preset degraded-suffix-source`; `bench/matrix.py` forwards the native assembler option directly, and reports include `component_read_terminal_extend_preset`. The preset replay in `work/real-panel-quick-degraded-readterm-preset-cycle/preset_vs_manual.tsv` reproduces the manual suffix-source FASTA checksums for both Arabidopsis and yeast while preserving the same recall, precision, uncontained, and read-terminal counter values.
- `--component-read-terminal-extend-preset degraded-prefix1-longest-source`: named opt-in recall probe for degraded source-side completion. It keeps the suffix-source profile, forces `longest` selection, lowers prefix support to `1`, and enables `--component-read-terminal-extend-singleton-require-source-local`. On the quick degraded seed1 panel in `work/real-panel-quick-degraded-readterm-prefix1-guard-preset-cycle/`, Arabidopsis full-interval-or-contained recall rises `0.32 -> 0.38` and yeast stays `0.44`, with k-mer precision `1.0` and no uncontained-count increase. The broader seed2 core smoke in `work/real-panel-core-seed2-readterm-prefix1-guard-preset-cycle/` is mixed, so this remains an opt-in probe rather than a default.
- `--component-read-terminal-extend-preset degraded-prefix1-partial-shared-source`: same source-side recall probe, but using `partial-shared` selection instead of `longest`. The quick degraded component-path smoke in `work/readterm-prefix1-partial-shared-preset-cycle/` raises mean full/contained recall versus the previous selector-only cycle (`0.38 -> 0.40`) and full-transcript k-mer recall (`0.50 -> 0.53`) with k-mer precision `1.0` and `0` novel-kmer uncontained records, but lowers interval-covered-75 recall (`0.66 -> 0.65`) and mean transcript coverage (`0.680 -> 0.669`), so it is a recall signal, not a preset promotion.
- `--component-read-terminal-extend-preset degraded-prefix1-partial-shared-contained-source`: contained-record guarded version of that partial-shared source probe. The quick degraded component-path smoke in `work/readterm-prefix1-partial-shared-contained-preset-cycle/` rejects all read-terminal extensions, keeping k-mer precision `1.0`, `0` novel-kmer uncontained records, and exact uncontained mean `7.5`, but drops mean full/contained recall to `0.37`; it is useful evidence that a simple contained-record gate is too strict for the current partial queue.
- `--component-read-terminal-extend-preset degraded-prefix1-partial-shared-prefix-shared-source`: partial-shared source probe plus a prefix same-component shared-fraction cap of `0.60`. On `work/readterm-prefix1-partial-shared-prefixshared-preset-cycle/`, it preserves the previous full/contained recall (`0.40`), full-transcript k-mer recall (`0.53`), k-mer precision (`1.0`), and `0` novel-kmer uncontained records while cutting read-terminal extension steps (`55.5 -> 47`) and prefix added bases (`602.5 -> 377.5`), so this is the lighter opt-in replay handle for the current recall signal.
- `--component-read-terminal-extend-preset degraded-prefix1-partial-shared-prefix-shared-increase-source`: partial-shared source probe plus a prefix same-component shared-fraction increase cap of `0.05`. The quick degraded smoke in `work/readterm-prefix1-partial-shared-prefixincrease05-preset-cycle/` preserves full/contained recall (`0.40`), full-transcript k-mer recall (`0.53`), k-mer precision (`1.0`), and `0` novel-kmer uncontained records, but rejects `0` prefix steps and therefore reverts to the unguarded prefix-added-base load (`602.5`). A stricter `0.02` probe dropped Arabidopsis full recall, so this is diagnostic threshold evidence rather than a promotion.
- `--component-read-terminal-extend-preset degraded-prefix1-partial-shared-prefix-shared-increase-source-loose`: same partial-shared/increase guard as above, but raises the prefix add cap from `10` to `12` bases for noisy full-chase runs. Cycle347 kept this behind `--component-preset degraded-recall-full-chase-noisy`; Cycle487 makes the corresponding full-chase-noisy component preset the main CLI default after the quick degraded panel showed the best recall-oriented balance. Cycle348 adds a gated cleanup for this loose/noisy path: after read-terminal extension, MinTx may trim a weak k-mer run only when it lies wholly inside the newly added prefix, leaving normal full-chase and suffix additions unchanged.
- `--component-read-terminal-extend-preset degraded-prefix1-longest-contained-source`: contained-record guarded variant of the prefix1/longest source-side probe. It keeps the same recall-search settings but also requires prefix and suffix read-terminal `sequence_after` records to exact-contain at least one other same-component record, giving partial-recovery replays a short opt-in handle for "extend only when an already recovered partial is absorbed" before trying broader bridge/stitch promotion.
- `--component-read-terminal-extend-preset degraded-prefix1-longest-terminal-contained-source`: relation-guarded form of the contained replay. It keeps the same contained-record requirements and additionally sets `--component-read-terminal-extend-require-max-shared-path-relation terminal-extension-or-overlap`, so same-component best mates must look like true terminal extension/overlap evidence rather than internal same-end alternatives before an extension is applied.
- `--component-read-terminal-extend-prefix-max-same-component-shared-fraction`: optional prefix-side counterpart to the suffix shared guard. It can be combined with named read-terminal presets; the preset replay smoke in `work/readterm-prefix-shared-preset-override-smoke` confirms `degraded-prefix1-longest-source` plus threshold `0.6` records the threshold and rejects `12` Arabidopsis prefix extensions. On the quick seed1 panel in `work/real-panel-quick-degraded-readterm-prefix-sharedgate-manual-cycle/`, threshold `0.6` preserves mean recall `0.41`, k-mer precision `1.0`, and uncontained counts while reducing Arabidopsis prefix bases from `1097` to `647`. Core seed2 sweeps at `0.6`, `0.8`, and `0.9` are rejected for quality loss, so this remains a diagnostic ambiguity gate rather than a preset.
- `--component-read-terminal-extend-prefix-max-same-component-shared-fraction-increase`: narrower prefix ambiguity guard based on the increase from source-before to `sequence_after`, with panel wrappers forwarding the matching `--mintx-...-increase` options. In `work/readterm-shared-increase-cycle/`, the quick seed1 `0.01` probe preserves Arabidopsis/yeast full-kmer recall (`0.64`/`0.42`), k-mer precision `1.0`, and uncontained counts while rejecting only one Arabidopsis prefix step and cutting Arabidopsis prefix bases `1097 -> 992`; core seed2 keeps mean full-kmer recall `0.665` and uncontained `10.75` while rejecting `3` prefix steps across four species. The applied-summary smoke shows Arabidopsis final source-before max shared median `0.507015`, sequence-after median `0.505120`, and increase median `0.0`, so this is diagnostic safety evidence, not a recall-improving preset.
- `--component-read-terminal-post-prefix-graft-min-anchor-bases` / `--component-read-terminal-post-prefix-graft-min-added-bases` / `--component-read-terminal-post-prefix-graft-max-patches` / `--component-read-terminal-post-prefix-graft-min-replaced-sources`: disabled-by-default post-read-terminal prefix-graft probe. It tests whether a read-terminal prefix extension can make a suffix record anchor against another same-component record and become a longer 5' completion, with an optional source-pair replacement gate before retention. `bench/compare.py`, `bench/matrix.py`, `bench/run_real_panel.py`, and `bench/run_real_read_panel.py` forward the knobs and reports include `component_path_read_terminal_post_prefix_graft_*` counters. The report now splits retained grafts by replacement strength with `component_path_read_terminal_post_prefix_graft_replaced_source_records`, `component_path_read_terminal_post_prefix_graft_one_source_patch_paths`, and `component_path_read_terminal_post_prefix_graft_two_source_patch_paths`, so strict replays can gate on source consolidation instead of patch count alone. The `a80/add80/max8` replay in `work/readterm-post-prefix-graft-cycle/` rejects ungated promotion: quick seed1 emits `0` post-graft candidates on Arabidopsis/yeast and leaves recall, precision, records, and uncontained counts unchanged, while the seed2 four-species core emits `16` candidates and `11` patches with no recall or precision gain and raises mean exact uncontained records `10.75 -> 11.75` through human (`15 -> 19`). The replacement-gated replay in `work/readterm-post-prefix-graft-replacement-cycle/` keeps that conclusion: `min_replaced_sources=1` retains `6` core patches but still has no recall gain and raises mean exact uncontained to `11.0`, while `min_replaced_sources=2` rejects all retained patches and restores baseline uncontained `10.75` with no recall gain. Keep this as a diagnostic only until a completion model can produce true full-containing replacements.
- `--component-read-terminal-post-prefix-graft-min-contained-records`: companion disabled-by-default post-prefix graft gate. It enumerates every same-component record contained by a retained graft, tracks only newly contained records across retained patches, and can filter candidates that do not consolidate enough already-recovered partials. Duplicate graft sequences are marked seen only after they pass the replacement/contained-record gates, so a weak source pair no longer blocks an equivalent sequence supported by a stronger source pair. The compare, matrix, simulated-panel, and real-read-panel wrappers forward the knob, and summary/report columns include the contained-record filter and retained-contained-record counters for report-sum discovery. The strict quick smoke in `work/readterm-postprefix-duplicate-seen-cycle/` keeps the previous full/contained recall `0.40`, full-kmer recall `0.53`, k-mer precision `1.0`, and `0` novel-kmer uncontained records, but emits `0` post-prefix candidates at `min_replaced_sources=2,min_contained_records=3`; this fix is a correctness guard for future contained-source stitch candidates, not a current recall gain.
- `bench/write_post_prefix_graft_variant_plan.py`: writes replay-ready `--compare-variant-plan` rows for the post-prefix graft probe. Pass the read-terminal base variant with `--base-compare-arg=...`; the helper appends the post-prefix graft knobs, derives stable variant labels, and defaults `required_report_sum` to the strongest retained activity counter implied by the replacement/contained-record gates. With `--recommendation-in partial_completion_recommendations.tsv`, it emits one row per recommended partial-completion group and carries that group's report, eval, backlog gates, source path provenance, stage, and replay-order metadata into the post-prefix replay plan. The same TSV is also valid as a strict-delta `--summary-filter-groups` input because the rows include `group`, `summary_filter_group_paths`, `summary_filter_group_next_stage`, `recommended=true`, and the required gate columns.
- `--component-prune-short-single-max-edges` and `--component-prune-short-single-max-bases`: optional final FASTA pruning for short, single-part component records with few bridge edges. `max-bases` defaults to `0`, so this is disabled unless explicitly requested.
- `--component-prune-weak-single-max-len-fraction` and `--component-prune-weak-single-min-adj-pair-fraction`: optional component-relative final pruning for short, single-part records whose adjacent-pair support is weak relative to same-component records. Both default to `0.0`, so this is disabled unless explicitly requested.
- `--component-prune-delete-patch-min-bridge-cov-ratio` and `--component-prune-graph-delete-min-bridge-cov-ratio`: optional final pruning for deletion-patch records whose average bridge support per edge is weak relative to path mean coverage. Both default to `0.0`, so this is disabled unless explicitly requested.
- `--component-prune-short-relative-max-len-fraction`, `--component-prune-short-relative-min-longer-paths`, and `--component-prune-short-relative-max-bridge-cov-ratio`: optional final pruning for records shorter than a component-relative length fraction when enough longer same-component alternatives exist. The bridge/coverage ratio guard keeps well-supported short records from being pruned. These default to disabled (`0.0`, `0`, and `0.0`); the current robust large 192-transcript clean preset (`--component-preset large-clean`) uses `0.75`, `4`, and `1.1`. The large recall preset keeps that short-relative gate but raises both `--component-paths-per-component` and `--component-crossover-paths-per-component` to `6`; the aggressive large-skew preset also raises junction-delete, graph-delete, and internal-merge patch caps to `24`, enables guarded recycled graph-delete patch search with a stricter final emit gate, turns on a small existing-record-kmer deletion pass with plain-source candidates allowed, and adds top-ranked reciprocal plus singleton high-support segment-chain patches.
- `--component-junction-stitch`: experimentally stitch high-confidence `--junction-contigs` evidence into component-path records, then retain only records still anchored by at least one component path. This can close short missing intervals without increasing record count.
- `--component-junction-stitch-overlap-bases`: minimum suffix-prefix overlap for `--component-junction-stitch`; default `16`.
- `--component-junction-delete-min-anchor-bases`: minimum exact prefix/suffix anchor length for deletion-only junction patches; default `80`, and `0` disables this patch class.
- `--component-junction-delete-min-bases`: minimum internal component segment removed by a deletion-only junction patch; default `40`.
- `--component-junction-delete-max-bases`: maximum internal component segment removed by a deletion-only junction patch; default `360`.
- `--component-junction-delete-max-patches`: maximum deletion-only junction patches added to component paths; default `8`, and `0` disables patch emission.
- `--component-graph-delete-min-novel-kmers`: minimum graph-supported crossing k-mers that are novel relative to existing component records before a graph-kmer deletion patch can be emitted; default `20`. Setting this to `0` only emits zero-novel recycled patches when `--component-graph-delete-allow-recycled` is also set; otherwise it disables this patch class.
- `--component-graph-delete-min-bases`: minimum internal component segment removed by a graph-kmer deletion patch; default `40`.
- `--component-graph-delete-max-bases`: maximum internal component segment removed by a graph-kmer deletion patch; default `360`.
- `--component-graph-delete-max-patches`: maximum graph-kmer deletion patches added to component paths; default `8`, and `0` disables patch emission.
- `--component-graph-delete-allow-recycled`: allow graph-delete patches whose crossing k-mers are already present in existing component records. This is guarded by the recycled anchor thresholds and is enabled by `--component-preset large-skew`.
- `--component-graph-delete-recycled-min-anchor-parts`: minimum component-anchor parts required to consider zero-novel graph-delete patches during search; default `2`, and `large-skew` lowers it to `1`.
- `--component-graph-delete-recycled-emit-min-anchor-parts`: minimum component-anchor parts required to emit a zero-novel graph-delete patch in final component paths; default `2`. Underanchored recycled candidates can still seed later supported repairs, but are filtered before final FASTA emission.
- `--component-record-delete-min-source-novel-kmers`, `--component-record-delete-min-bases`, `--component-record-delete-max-bases`, and `--component-record-delete-max-patches`: optional deletion patching using k-mers already present in other component records instead of the unitig graph. It normally uses bubble-merge or pure internal-merge source records, requires a continuous existing-record junction context, and requires the crossing k-mers to be novel relative to the source record. Candidates are ranked by source-novel junction k-mers, graph-fill-free source evidence, bridge support, anchors, and length; disabled by default with `max-patches=0`, while `large-skew` uses up to `4` patches.
- `--component-record-delete-allow-plain-source`: allow existing-record-kmer deletion patching to also use plain source records. This is disabled by default and enabled by `--component-preset large-skew` after the large uniform/skew probe showed neutral uniform behavior and a small skew recall gain.
- `--component-reciprocal-chain-min-overlap-bases`, `--component-reciprocal-chain-min-prefix-bases`, `--component-reciprocal-chain-min-suffix-bases`, `--component-reciprocal-chain-min-discard-bases`, and `--component-reciprocal-chain-max-patches`: optional exact-overlap segment-chain patching. It emits only the shorter direction when reciprocal same-component candidates exist, after final pruning, with at most one ranked patch per component. Disabled by default; `large-skew` uses `min-overlap=200` and up to `4` patches.
- `--component-singleton-chain-min-length`, `--component-singleton-chain-min-bridge-support-sum`, and `--component-singleton-chain-max-patches`: optional high-support exact-overlap segment-chain patching for components with a single non-reciprocal candidate. Disabled by default; `large-skew` uses length `1050`, summed bridge support `7500`, and up to `4` patches.
- `--component-boundary-join-max-patches`: optional strict unitig-boundary prefix/suffix join patching. It is disabled by default; values such as `8` enable a high-recall diagnostic that requires no novel crossing k-mers by default plus local abundance-fit, pair-consistency, long-pair-rate, and per-component conflict gates, annotates accepted path headers with `boundary_join_evidence`, then reruns the contained-record filter after accepted boundary joins are added and rolls back any component whose boundary joins do not consolidate a same-component record. `--component-boundary-join-min-local-fit-abundance-fraction` is an additional opt-in abundance gate; the default `0.0` preserves the previous selector while candidate FASTA headers still report fitted `abundance` and `abundance_fraction` for calibration. `bench/summarize_boundary_join_candidates.py` can sweep those candidate FASTAs across abundance-fraction thresholds and report retained positive versus dropped rejected candidates, optionally joined to `evaluate_sim.py --per-record-out` truth labels; repeated `--per-record LABEL=PATH` arguments keep same-named candidate records separate across seed labels. `bench/compare.py --mintx-component-boundary-join-candidate-sweep` and `bench/matrix.py --component-boundary-join-candidate-sweep` also auto-enable the candidate FASTA, write a parsed per-candidate `boundary_join_candidate_sweep_records` TSV, and record the gate-threshold sweep counts in their summary TSVs, including truth-supported/uncontained counts when `--truth` is provided. `bench/aggregate_boundary_join_candidate_sweeps.py` then combines those sweep TSVs across matrix or compare summary runs, can group by selected metadata columns, and can rank abundance thresholds that preserve truth/status-supported candidates while maximizing truth-uncontained or rejected drops. Add `--recommendation-out` to keep one rank-1 threshold per group, and add `--variant-plan-out` with `--base-compare-arg "..."` to replace the replay argument's local-fit abundance threshold and emit `compare_variant` / `compare_arg` rows accepted by `--compare-variant-plan`; `--base-compare-arg` should include the boundary-join patch/rescue settings being calibrated so the plan cannot become a threshold-only no-op. `bench/analyze_boundary_join_candidate_records.py` summarizes the parsed records by status/truth strata and evaluates arbitrary numeric gates or compound AND gates such as score plus fitted abundance before changing rescue defaults; compound terms may mix lower and upper bounds, for example `bridge_support_sum=1000+effect_prefix_suffix_overlap_fraction<=0.25`. With `--recommend-out`, it also marks the top passing gate per label after applying positive/truth-supported retention constraints. `--component-boundary-join-rescue-min-score`, for example `45`, can rescue high-scoring non-consolidating boundary joins with graph-fill evidence and low minimum bridge support; `--component-boundary-join-rescue-min-local-fit-abundance-fraction` adds a fitted-abundance floor to that rescue corner, `--component-boundary-join-rescue-min-bridge-support-sum` is the older absolute-support rescue threshold, `--component-boundary-join-rescue-max-min-bridge-support` controls the low-minimum-support cap, and `--component-boundary-join-rescue-allow-graph-fill-free` is a diagnostic-only opt-in that removes the graph-fill-evidence precondition while keeping the scalar rescue gates. Candidate FASTA rows for rescued or no-containment-rejected paths include `rescue_eligible` and `rescue_reason`, so failed rescue preconditions can be grouped without reparsing Rust reports. Rescue mode is a more aggressive recall diagnostic and is reported separately. Reports include boundary-join candidate-pair gate counts, pending/top-bound-skipped/raw/prefit/postfit candidate counts, and setup/pair-scan/fit/select/containment timings. `--component-boundary-join-diagnostics` additionally collects detailed cutpoint, length-skip, novel-kmer, and first/last/middle-crossing novel rejection counters; it is off by default to keep the normal boundary-join path lean. `--component-boundary-join-candidates` writes a diagnostic FASTA of evaluated boundary-join candidates with `boundary_join_candidate_status` values such as `accepted`, `rescued`, `no_containment_rejected`, `selection_rejected`, and `fit_rejected`, without changing component-path selection.
- Boundary-join candidate diagnostics also write `boundary_join_effect` fields for every emitted candidate status when `--component-boundary-join-candidates` is active, including same-component record counts, maximum exact shared bases, and prefix/suffix support spans against the pre-patch component output.
- Boundary-join reports and compare/matrix summaries also carry discovery counters for candidate-producing components before candidate-pair gates fire: `component_path_boundary_join_components`, `component_path_boundary_join_stage`, `component_path_boundary_join_component_records`, `component_path_boundary_join_candidate_pairable_components`, `component_path_boundary_join_pair_median_skipped_components`, `component_path_boundary_join_pair_median_zero_allowed_components`, `component_path_boundary_join_long_median_skipped_components`, `component_path_boundary_join_long_median_zero_allowed_components`, `component_path_boundary_join_prefix_cutpoint_records`, `component_path_boundary_join_suffix_cutpoint_records`, `component_path_boundary_join_existing_skipped_candidates`, and `component_path_boundary_join_duplicate_skipped_candidates`. These explain zero-candidate runs where component records and cutpoints exist but either pair/long-rate medians remove every component before abundance or consolidating sweeps can see a row, no component contains distinct prefix/suffix records to pair, or pending joins are already contained in existing component records. Setting `--component-boundary-join-min-pair-consistency-fraction 0.0` now truly disables the pair-median gate for diagnostic replays, matching the existing `--component-boundary-join-min-long-pair-fraction 0.0` long-gate behavior. `--component-boundary-join-stage pre-containment` is an opt-in diagnostic/replay mode that runs the same guarded boundary-join selector before the initial same-component containment filter; the default `final` preserves existing behavior. Candidate FASTA diagnostics now keep post-pending skips as `existing_contained_rejected` or `duplicate_rejected`, so truth joins can tell whether recycled boundary joins are safe partial evidence instead of disappearing before candidate-sweep analysis. Existing-contained candidate records also report the containing record index, start, length, left/right overhang, relation (`exact`, `prefix`, `suffix`, or `internal`), candidate fraction, component-match flag, bridge support, graph-fill fraction, and mean coverage.
- Boundary-join abundance sweeps also report `*_consolidating_*` subsets for candidates whose effect fields show at least one same-component record being absorbed. They also report `non_existing_container_*` subsets for candidates that are not existing-container rediscoveries, so truth-supported non-contained bridge surfaces can be separated from exact-container no-op evidence. `bench/compare.py`, `bench/matrix.py`, and `bench/aggregate_boundary_join_candidate_sweeps.py` carry those counts through summaries and recommendations, and the aggregate helper can require `--min-consolidating-records`, `--min-kept-consolidating-records`, `--min-truth-supported-consolidating-records`, or `--min-kept-truth-supported-non-existing-container-records` before a bridge/stitch replay is considered. Existing-container relation counts are carried the same way; use `--min-existing-container-records`, `--min-existing-container-same-component-records`, or `--min-existing-container-exact-records` when a boundary replay should prove it rediscovered a same-component partial container instead of emitting a patch. When exact-container evidence is required, generated recommendation/variant-plan rows use `required_report_sum=boundary_join_candidate_sweep_gate_existing_container_exact_records>=1` so strict delta can verify the evidence sidecar was present.
- `bench/analyze_boundary_join_candidate_records.py` can join truth labels from another records TSV with `--truth-record` and evaluate upper-bound calibration gates with `--max-gate FIELD=t1,t2,...`; the default gate grid includes boundary-effect overlap and shorter-end support fractions.
- `bench/analyze_boundary_join_candidate_records.py --variant-plan-out PATH --base-compare-arg "..."` turns replayable record-level recommendations into `compare_variant` / `compare_arg` rows accepted by `--compare-variant-plan`. Supported replay gates map score, abundance, bridge-support, low-min-bridge, and boundary-effect fraction thresholds onto the matching boundary-join rescue knobs, while unsupported recommended gates stay visible with empty replay fields. Add `--require-variant-plan` when a calibration run should fail unless at least one recommendation is replay-ready.
- Boundary-join variant plans and abundance-sweep recommendation rows also write `required_report_sum`: record-level rescue plans require `component_path_boundary_join_nonconsolidating_rescued_paths>=1`, while abundance-sweep patch plans require `component_path_boundary_join_patch_paths>=1`. Panel runners consume that column for the matching `--variant-delta-new` replay, and `summary-filter-groups` consumes it per selected group, so strict validation fails when a boundary bridge/stitch candidate is recommended but the replayed assembler run never exercises the boundary-join path.
- `bench/rerun_mintx_matrix.py` can chain boundary candidate FASTA summarization, parsed records, gate grids, recommendations, and optional record-level `--compare-variant-plan` rows from rerun roots with `--boundary-candidate-analysis-out`; repeated base and per-record patterns support split seed panels. Add `--boundary-candidate-analysis-variant-plan-out` plus `--boundary-candidate-analysis-base-compare-arg "..."` when the same rerun should leave a replayable bridge/stitch plan, and `--boundary-candidate-analysis-require-variant-plan` when an empty or unsupported plan should fail the rerun helper.
- `--component-internal-merge-min-overlap-bases`: minimum exact suffix/internal overlap for component internal-merge patches; default `0` derives `k-1`.
- `--component-internal-merge-max-overlap-bases`: maximum suffix/internal overlap scanned for component internal-merge patches; default `160`.
- `--component-internal-merge-min-added-bases`: minimum suffix bases added by a component internal-merge patch; default `100`.
- `--component-internal-merge-max-patches`: maximum component internal-merge patches added to component paths; default `8`, and `0` disables patch emission.
- `--component-prefix-graft-min-anchor-bases`: minimum exact prefix anchor for component prefix-graft patches; default `80`, and `0` disables this patch class.
- `--component-prefix-graft-min-added-bases`: minimum 5' prefix bases added by a component prefix-graft patch; default `80`.
- `--component-prefix-graft-max-patches`: maximum component prefix-graft patches added to component paths; default `8`, and `0` disables patch emission.
- `--component-suffix-graft-min-anchor-bases`: minimum exact suffix anchor for component suffix-graft patches; default `80`, and `0` disables this patch class.
- `--component-suffix-graft-min-added-bases`: minimum 3' suffix bases added by a component suffix-graft patch; default `80`.
- `--component-suffix-graft-max-patches`: maximum component suffix-graft patches added to component paths; default `8`, and `0` disables patch emission.
- `--component-bubble-merge-min-anchor-bases`: minimum upstream/downstream shared-anchor length for reciprocal gap bubble-merge patches; default `80`, and `0` disables this patch class.
- `--component-bubble-merge-min-gap-bases`: minimum alternative gap length on both same-component records for bubble-merge patching; default `40`.
- `--component-bubble-merge-max-gap-bases`: maximum alternative gap length on either record for bubble-merge patching; default `360`.
- `--component-bubble-merge-min-novel-kmers`: minimum graph-supported crossing k-mers that are novel relative to existing component records before a bubble-merge patch can be emitted; default `20`, and `0` disables patch emission.
- `--component-bubble-merge-max-patches`: maximum bubble-merge patches added to component paths; default `8`, and `0` disables patch emission.
- `--component-terminal-extend-edges`: extend component paths along unambiguous terminal candidate edges by up to this many edges per side; default `2`, and `0` disables it.
- `--component-crossover-paths-per-component`: add selected-path prefix/suffix recombinations at shared unitigs, direct existing candidate edges between selected paths, or direct shortcut edges within a selected path; default `8`, `0` disables it.
- `--component-crossover-min-length-fraction`: reject crossover paths shorter than this fraction of the longest selected path in the same component; default `0.55`, `0.0` disables it.
- `--component-crossover-connector-edges`: selected-path crossover through short non-graph-fill connector walks; default `2`, values below `2` keep direct-edge crossover only.
- `--component-crossover-connector-min-support`: require every edge inside a connector-walk crossover to have at least this direct support; default `5`, `0` disables this guard.
- `--component-min-residual-coverage-fraction`: experimental seed-subtracted coverage-fit filter for residual extras; default `0.0` disables it.
- `--component-min-fit-abundance-fraction`: experimental coordinate-descent abundance-fit filter for residual extras; default `0.0` disables it.

## Benchmark Harness

`bench/compare.py --tools mintx_adaptive` runs `bench/run_mintx_adaptive.py`, a public-read benchmark wrapper that uses `mintx assemble --profile-only` to choose among a short-read low-depth component setting, a `k=21` higher-remap path-fill setting, and a `k=31` long-read path-fill setting before running the final assembly. The wrapper is measured as one tool, so its preflight cost is included in wall time and peak RSS. Native `mintx --component-preset auto-degraded` is preferred for transcriptome component auto-selection; the wrapper's `--mintx-adaptive-selector-mode auto` exposes the same degraded component variant for comparison workflows that already benchmark `mintx_adaptive`. The default wrapper selector mode remains `public` for the existing public-read remap panels. `bench/compare.py --mintx-revcomp-left/--mintx-revcomp-right` is also forwarded to the adaptive wrapper, so simulated paired-end orientation checks can use the same read orientation as direct MinTx runs.

For compact long-read path-output probes, the wrapper's `--path-mode auto` can keep `coverage` or switch to a bridge-first compact path mode. It still uses the solid/distinct k-mer preflight for generic `ranked` and `length-ranked` compact output, but skips that preflight for explicit D16-style support-cover selectors and resolves them directly to `bridge-span`. Its `--min-path-bridge-support 0` means auto: the current rule resolves to `4` for D16-style bridge-first + `length-ranked`, `support-read-kmer-cover`, or `bridge-read-kmer-cover` compact settings and to `2` otherwise. The D16 remap-preserving compact bridge-cover benchmark uses a `506kb` output budget, an `8000`-record read-kmer-cover tail pool, and passes `--path-overlap-compact-min-overlap 10 --path-overlap-compact-max-overlap 31` to remove solid-kmer-supported short suffix-prefix duplicates after selection. Adding approximate overlap compaction with `20..80` bp, identity `0.95`, seed `15`, and prefix-hit cap `32` merges another `42` records and improves that `506kb` row to `503,586` bases, remap `0.5627`, and remap/Mbase `1.11738610684`. A follow-up budget sweep with the same approximate compactor lowers the remap-preserving D16 diagnostic point to a `500kb` budget: `497,577` emitted bases, `3,231` records, remap `0.5606`, and remap/Mbase `1.12665979336`; the adjacent `499kb` smoke falls just below rnaSPAdes-level remap at `0.5602`. Adding `--path-graph-fill-unbridged-endpoints` cuts the candidate graph from `23,387` to `19,506` edges and lowers the rounded remap-preserving boundary to `499kb`: `496,631` emitted bases, `3,221` records, remap `0.5603`, and remap/Mbase `1.12820182389`, matching the local rnaSPAdes D16 remap while staying faster/lower-RSS in the direct 3-run mean (`4.13666666667s`, `161,166,677.333` bytes vs `4.153s`, `188,066,474.667` bytes). Adding `--path-graph-fill-max-coverage-ratio 4` then skips coverage-discordant graph-fill joins, reduces graph-fill candidates to `14,850`, and lowers the 3-run remap-preserving D16 boundary to `480kb`: `478,360` emitted bases, `3,043` records, remap `0.5613`, remap/Mbase `1.17338406221`, `4.25166666667s`, and `157,865,301.333` bytes RSS; the adjacent `470kb` smoke slips to remap `0.5566`. The same coverage-ratio gate also improves the D67 compact coverage-mode row: `316kb`, `read-kmer-cover`, `limit5900`, and ratio `4` emits `315,972` bases with remap `0.2766`, remap/Mbase `0.875394022255`, and `165,975,381.333` bytes RSS, versus the previous `317,145` bases/remap `0.2764`/remap-Mbase `0.871525642845`; the adaptive smoke passthrough reproduces this with preflight skipped, resolved `coverage`, min bridge support `2`, and graph-fill coverage ratio `4`. A bounded near-contained probe on the D16 `480kb` gfcov4 row uses `--path-near-contained-identity 0.94 --path-near-contained-max-len 250`, removes `28` short approximate-contained records, and emits `474,422` bases with remap `0.5612` and remap/Mbase `1.18291310268`; the sorted seed-index plus grouped-query rewrite lowers the uncapped near-contained RSS from `213,041,152` to `173,096,960` bytes, and the non-current-hit prefilter keeps the capped FASTA checksum identical while the direct 3-run mean records `4.826s`/`178,092,714.667` bytes RSS and still spends `1,859ms` in `write_paths`, so it remains diagnostic rather than a public preset. A density-oriented `400kb` D16 variant lowers remap from `0.5607` to `0.5112` but raises remap per assembly Mbase to `1.27893682122`, slightly above the local rnaSPAdes D16 value. A newer `506kb` pure graph-fill prune probe keeps the same initial budget, filters `800` short low-coverage graph-fill-only records with `--path-prune-pure-graph-fill-max-len 190 --path-prune-pure-graph-fill-max-mean-cov 1.5 --path-prune-pure-graph-fill-keep-min-bridge-support-sum 8`, and emits `392,996` bases with remap `0.5133` and remap/Mbase `1.30612016407`; adding the same approximate overlap compaction filters `792` pure graph-fill records after merging, emits `392,084` bases with remap `0.5159` and remap/Mbase `1.31578947368`, making it a non-remap-preserving D16 density diagnostic point. Selection-time pure graph-fill skip/refill is available but currently rejected for D16 compact density: with the same `190/1.5` gate it refills to `505,631` bases and remap `0.5513`, but drops remap/Mbase to `1.09032080707`, below the no-skip bridge-cover row. `support-read-kmer-cover` is also diagnostic: on the same D16 506kb setting it reaches remap `0.5428` and remap/Mbase `1.07373522576`, below `bridge-read-kmer-cover`. The graph-fill unbridged-endpoint gate, graph-fill coverage-ratio gate, graph-fill reciprocal-best gate, forward and reverse-complement approximate overlap compactors, near-contained path filter, pure graph-fill final prune, selection-time pure graph-fill skip, support-read-kmer-cover selector, graph-fill pair-support hard gate, and graph-fill pair-support soft span bonus are available to benchmark explicitly; the explicit `d16-density` wrapper preset now enables the graph-fill ambiguity gates, bounded pure graph-fill tailing, and both approximate-overlap compaction passes, while the default `manual` preset preserves previous behavior. The `mintx assemble` CLI itself still requires a positive `--min-path-bridge-support`.

The read-kmer-cover implementation now deduplicates per-record weighted canonical k-mers with sort/dedup instead of a temporary `HashSet`, preserving identical FASTA output while lowering tail-selection overhead. On D16, the `480kb/novel30/limit8000/gfcov4` row keeps the same `478,360` bases and remap `0.5613` but improves to `4.06333333333s`, `154,585,770.667` bytes RSS, and `1,062.33333333ms` `write_paths`. A retuned D16 `475kb/novel45/limit8000/gfcov4` row now records `3.89933333333s`, `159,899,648` bytes RSS, `473,613` bases, remap `0.5604`, and remap/Mbase `1.18324454776`, preserving the local rnaSPAdes-level remap while improving compactness over the `480kb/novel30` row. On D67, the same implementation keeps the `316kb/read-kmer-cover/limit5900/gfcov4` FASTA checksum unchanged and a smoke run lowers `write_paths` from the old `485ms` 3-run mean to `339ms`; retuning to `312.5kb/read-kmer-cover/limit7500/gfcov4` records a direct 3-run mean of `4.24033333333s`, `165,220,352` bytes RSS, `312,424` bases, remap `0.2763`, remap/Mbase `0.884375080019`, and `405.333333333ms` `write_paths`.

The D67 `312.5kb/limit7500/gfcov4` setting is also reproducible through `bench/compare.py --tools mintx_adaptive`: `work/compare-public-drr067136-20k-adaptive-auto-rollingcover-readcover-budget312500-limit7500-gfcov4-sortdedup-smoke-remap/summary.tsv` emits the same `312,424` bases, remap `0.2763`, remap/Mbase `0.884375080019`, and FASTA checksum while keeping adaptive mode resolved to `coverage` with preflight skipped.

Adding a read-kmer-cover record-opening penalty is a stronger D67 compactness knob. With `--path-read-kmer-cover-record-penalty 700`, the D67 `285kb/limit7500/gfcov4` row records `4.29733333333s`, `169,593,514.667` bytes RSS, `1,631` records, `284,964` bases, N50 `166`, remap `0.2765`, remap/Mbase `0.970298002555`, and `396.666666667ms` `write_paths`; the adaptive smoke reproduces the same FASTA checksum at remap `0.2765`. The same idea is only a minor D16 diagnostic: `475kb/novel45/penalty100` keeps remap `0.5605` and improves N50/record count, but slows the direct 3-run mean to `4.11866666667s`, so it is not the D16 compact preset.

`bench/run_mintx_adaptive.py --path-compact-preset d067136-density` now exposes that D67 compact row as an explicit wrapper preset. It fills otherwise-default path knobs as `coverage`, `read-kmer-cover`, `285kb`, candidate limit `7500`, record penalty `700`, graph-fill coverage ratio `4`, and auto min bridge support `2`, while skipping the profile-only k-mer preflight. The adaptive 3-run row in `work/compare-public-drr067136-20k-adaptive-pathpreset-d067136-density-r3-remap/summary.aggregate.tsv` records `4.345s`, `168,067,072` bytes RSS, `1,631` records, `284,964` bases, N50 `166`, remap `0.2765`, and remap/Mbase `0.970298002555`; the smoke FASTA checksum matches the direct `285kb/penalty700` row. On this local D67 comparison it clears the rnaSPAdes row on wall time (`4.80533333333s`), peak RSS (`182,778,538.667` bytes), rounded remap (`0.2763`), and remap/Mbase (`0.871202088615`).

The approximate overlap compactor now uses two aligned seeds per candidate overlap without per-overlap allocation. On D16, the current remap-preserving compact bridge-cover row is `470kb/novel45/limit7500/gfcov4` with approximate overlap `20..80` at identity `0.95`: `4.03833333333s`, `177,239,381.333` bytes RSS, `2,973` records, `467,477` bases, N50 `153`, remap `0.5604`, remap/Mbase `1.19877555473`, and `66` approximate merges. This keeps the local rnaSPAdes-level remap while staying faster/lower-RSS and improves compactness over the previous `475kb/novel45/limit8000` row. The adaptive smoke passthrough reproduces the same FASTA checksum, remap, and remap/Mbase with preflight skipped, resolved mode `bridge-span`, and auto min bridge support `4`. A two-stage `--path-graph-fill-after-bridge-cover` smoke on the same row emitted only one extra base (`467,478`), kept remap `0.5604`, slightly lowered remap/Mbase to `1.19877299039`, and took `4.217s`/`178,339,840` bytes RSS, so it remains a negative diagnostic rather than the D16 public preset.

`bench/run_mintx_adaptive.py --path-compact-preset d16-density` is an explicit D16-tuned compact preset, while the default `manual` preset preserves the previous wrapper behavior. It fills otherwise-default compact knobs as `457.8kb`, `novel45`, `bridge-read-kmer-cover`, `limit7500`, exact overlap min `10`, forward approximate overlap `10..80` at identity `0.92` with seed `10`, reverse-complement approximate overlap compaction up to `120` bp, unbridged endpoint graph-fill, graph-fill reciprocal-best, graph-fill coverage ratio `3`, bounded pure graph-fill tailing at `max_len=125,max_mean_cov=1.1`, and auto min bridge support `5`. The direct 3-run row in `work/compare-public-drr016127-20k-mintx-k31-bridge457800-minbridge5-gfcov3-approx10id92-recipgf-tailpgf125cov1p1-rcmax120-offsetvec-r3-remap/summary.aggregate.tsv` records `4.285s`, `177,741,824` bytes RSS, `2,576` records, `442,716` bases, N50 `165`, remap `0.5603`, remap/Mbase `1.26559690637`, `154` forward approximate-overlap merges, `208` reverse-complement approximate-overlap merges, and `1,302.33333333ms` `write_paths`. It keeps the local rnaSPAdes rounded remap while cutting `13,292` bases from the previous `460.5kb` bounded-tail row. The adaptive preset smoke in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-d16-density-recipgf-tailpgf125cov1p1-rcmax120-budget457800-preset-offsetvec-smoke-remap/summary.tsv` reproduces the same bases/remap/remap-Mbase through `d16-density` and records `4.273s`/`174,759,936` bytes RSS.

`bench/run_mintx_adaptive.py --path-compact-preset d16-density-aggressive` keeps that D16 density backbone but lowers the forward approximate-overlap gate to `6..80`, identity `0.90`, seed `6`. When the seed-6 primary pass barely moves (`<= max_prefix_hits` forward merges), MinTx now runs a second long-seed rescue pass over `>=10` bp overlaps with seed `10` and identity at least `0.92`; public rows that already compact well skip this rescue and keep the cheaper single-pass output. The direct 3-run row in `work/compare-public-drr016127-20k-mintx-k31-bridge457800-minbridge5-gfcov3-approx6id090-seed6-pathcompat-recipgf-tailpgf125cov1p1-rcmax120-r3-remap/summary.aggregate.tsv` records `4.221s`, `182,950,570.667` bytes RSS, `1,790` records, `440,458` bases, N50 `317`, remap `0.5640`, remap/Mbase `1.28048531302`, `882` forward approximate-overlap merges, `266` reverse-complement merges, and `1,275.66666667ms` `write_paths`. That pre-runtime-optimization direct row beats the local D16 rnaSPAdes row on rounded remap and remap/Mbase while using lower RSS (`188,066,474.667` bytes for rnaSPAdes), but remained slightly slower than rnaSPAdes `4.153s`; the bounded reverse-prefix adaptive rerun below is the current runtime point for the same output. The earlier adaptive smoke in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-d16-density-aggressive-noguard-recover-budget457800-preset-smoke-remap/summary.tsv` preserves the same records/bases/remap/remap-Mbase through the preset and records `4.460s`/`174,649,344` bytes RSS. `bench/probe_path_compact_safety.py` now captures the simulated safety trade-off for this preset. On uniform isoform seeds `7,11,13,17,19,23` in `work/probe-path-compact-safety-small-seeds7-23-noguard-recover/summary.tsv`, aggressive raises mean full-transcript k-mer recall from `0.7962962962962963` to `0.8009259259259259`, mean k-mer recall from `0.9268329526543593` to `0.9286248360837837`, and mean precision from `0.48917386540913943` to `0.4924254208639013`, while lowering mean record inflation from `3.5046296296296298` to `3.162037037037037` and mean uncontained contigs from `117.83333333333333` to `106.0`. On skew64 seeds `7,13,19` in `work/probe-path-compact-safety-skew64-seeds7-13-19-noguard-recover/summary.tsv`, full-transcript k-mer recall rises from `0.5740740740740741` to `0.5925925925925926`, precision rises from `0.3953893496630925` to `0.401104263971129`, and record inflation falls from `4.361111111111111` to `3.9907407407407405`; mean k-mer recall is essentially flat at `0.9029469604057895` to `0.9013957020496568`. Across all nine runs, aggressive now raises full-transcript k-mer recall from `0.7222222222222222` to `0.7314814814814815`, raises k-mer recall from `0.918870955238` to `0.919548458072`, raises precision from `0.457912360028` to `0.461985035233`, lowers record inflation from `3.7901234567901234` to `3.4382716049382713`, and lowers uncontained contigs from `126.22222222222223` to `113.88888888888889`. The older `457.8kb/rcapprox`, `rcmax100`, `460.5kb`, `462.3kb`, `462kb`, `464.22kb/10..80/id0.92/seed10`, `15..80/id0.94/seed13`, and unbounded pure graph-fill tail rows remain in the public panel as history.

Exact and approximate overlap compaction now move selected `SelectedPathRecord`s into the produced vector instead of cloning every merged and unmerged record after candidate selection. Reverse-complement approximate compaction materializes only the bounded reverse-complement prefix needed by the index and emits the selected suffix on demand, avoiding full reverse-complement copies of every selected path. These changes preserve the D16 aggressive adaptive FASTA checksum (`f8454413ab6a5a550dc58783f38076500d27fa56aad0f7e31c6288beca85d8b5`) and all remap metrics. The approximate-move 3-run adaptive check in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-d16-density-aggressive-movecompact-r3-remap/summary.aggregate.tsv` records `4.19533333333s`, `175,144,960` bytes RSS, `1,790` records, `440,458` bases, remap `0.5640`, remap/Mbase `1.28048531302`, and `1,283ms` mean `write_paths`; the bounded reverse-prefix rerun in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-d16-density-aggressive-revprefix-r3-remap/summary.aggregate.tsv` keeps the same output and records `4.11933333333s`, `180,352,341.333` bytes RSS, and `1,235.33333333ms` mean `write_paths`. On this local D16 20k comparison it now clears the rnaSPAdes row on wall time (`4.119s` vs `4.153s`), peak RSS (`180.35MB` vs `188.07MB`), remap (`0.5640` vs `0.5603`), and remap/Mbase (`1.28048531302` vs `1.27622839546`), while the RSS mean remains noisier than the move-only rerun. A flat reverse-prefix buffer probe in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-d16-density-aggressive-flatprefix-r3-remap/summary.aggregate.tsv` preserved the same FASTA checksum and lowered mean RSS to `178,118,656` bytes, but slowed mean wall time to `4.31933333333s`, so it was rejected.

After the bridge-threading, packed-bucket-run, and parallel bridge-index runtime cleanups, the current-binary public compact refresh now has 3-run remap evidence across the four 20k-pair public species with explicit Bowtie2 paths. `work/public-panel-20k/current-compact-r3-view.tsv` summarizes the rows, and `work/public-panel-20k/current-compact-r3-deltas.tsv` keeps deltas against rnaSPAdes, RNA-Bloom, Trinity where available, and the previous accepted MinTx aggregates. Against rnaSPAdes, current MinTx is faster and lower-RSS on all four species while matching or slightly improving remap: DRR001237 `3.45x` faster and `86.4%` lower RSS, DRR001624 `1.33x` faster and `32.0%` lower RSS, DRR016127 `1.19x` faster and `19.6%` lower RSS, and DRR067136 `1.32x` faster and `14.7%` lower RSS. The D16 and D67 compact rows also beat rnaSPAdes on remap/Mbase (`1.003x` and `1.114x`), while DRR001237 and DRR001624 still trail rnaSPAdes on remap density (`0.768x` and `0.846x`) because their current compact outputs are larger. A single-run budget-squeeze smoke in `work/public-panel-20k/d001237-d001624-budget-squeeze-smoke.tsv` rejected blind output-budget cuts for those two rows: rnaSPAdes-sized outputs lose too much remap, and near-current remap still trails on remap/Mbase. The next public compactness target is therefore better component/path selector evidence rather than a lower byte budget alone.

The unitig k-mer bridge index now stores a small prefix-offset table over the sorted `(kmer, unitig)` vector, narrowing each read-thread lookup before the final binary search. This keeps duplicate-kmer exclusion semantics unchanged while cutting residual bridge lookup cost. On the large 192-transcript skew64 profile, `work/profile-large192-skew64-prefixindex-lastcheck/summary.tsv` preserves the seed37 and seed53 component FASTA SHA256 hashes and truth metrics from `work/profile-large192-skew64-fixed-pack-lastcheck/summary.tsv`; seed37 drops from total `7465ms`/`thread_bridges=1320ms` to `6942ms`/`1068ms`, and seed53 drops from `7839ms`/`1397ms` to `7371ms`/`1089ms`. A D67 compact preset smoke keeps the same FASTA checksum (`aedea71c381e7846872c77c11a630b76e6a4a2e3b651d755fcf2f7e4770e48e2`) and remap `0.2765`.

The shared subsequence scanner used by component containment and patch searches now filters by the first two query bases before comparing full slices, replacing the previous `windows()` scan without changing search semantics. `work/profile-large192-skew64-subseqscan-lastcheck/summary.tsv` keeps the same seed37 and seed53 component FASTA SHA256 hashes and truth metrics as the prefix-index profile while lowering seed37 to total `6219ms` with `write_component_paths=2602ms`, and seed53 to total `6443ms` with `write_component_paths=2849ms`. The D67 `d067136-density` smoke preserves the same path FASTA checksum and remap/Mbase (`0.970298002555`).

Exact-segment chain and bubble patch searches now build the right-record seed index once per right record and reuse it across all left records, then drop it before moving to the next right record. This avoids the high RSS of pre-indexing every record at once while cutting repeated exact-match index construction. `work/profile-large192-skew64-exactsegment-stream-lastcheck/summary.tsv` keeps the seed37 and seed53 component FASTA SHA256 hashes and truth metrics identical to the subsequence-scan profile; seed37 improves to total `5882ms` with `write_component_paths=2213ms`, and seed53 improves to total `6421ms` with `write_component_paths=2691ms`. The D67 `d067136-density` smoke keeps the same path FASTA checksum and remap/Mbase.

The exact-segment finder now skips seed hits that are inside an already-left-extendable exact run, no longer needs the per-call `seen` segment set, and drops the now-redundant left-extension loop for processed seeds. This keeps maximal exact-segment output identical while avoiding repeated expansion from every internal seed in long shared anchors. `work/profile-large192-skew64-exactsegment-no-left-expand-lastcheck/summary.tsv` preserves the seed37 and seed53 component FASTA SHA256 hashes and truth metrics from the streamed exact-index profile; seed37 reports total `5393ms` with `write_component_paths=1798ms`, and seed53 reports total `5555ms` with `write_component_paths=2008ms`. Single-run RSS is still mixed (`33,734,656` and `31,232,000` bytes versus the streamed baseline's `29,761,536` and `29,925,376`), so this is retained as a runtime cleanup rather than a RAM win. The D67 smoke in `work/compare-public-drr067136-20k-adaptive-pathpreset-d067136-density-no-left-expand-smoke-remap/summary.tsv` keeps the same path FASTA checksum, remap `0.2765`, and remap/Mbase `0.970298002555`.

Component-path reports now include `component_path_phase_*_ms` subphase timings for the final FASTA write path. That profile showed graph-delete and record-delete crossing-kmer checks as the next local bottleneck, so the deletion patchers now count crossing k-mers directly from the two flanks instead of allocating a temporary crossing sequence and k-mer vector for every candidate. `work/profile-large192-skew64-crossing-count-lastcheck/summary.tsv` and the rerun in `work/profile-large192-skew64-crossing-count-rerun-lastcheck/summary.tsv` preserve the seed37 and seed53 component FASTA SHA256 hashes and truth metrics from the no-left-expand baseline. The rerun reports seed37 total `5166ms` with `write_component_paths=1612ms`, and seed53 total `5320ms` with `write_component_paths=1722ms`; single-run RSS remains mixed, so this is also a runtime cleanup rather than a memory claim.

Internal-merge patch search now builds the right record's minimum-anchor index once and tests only seed-compatible suffix anchors, preserving the previous descending-overlap and ascending-right-offset candidate order. `work/profile-large192-skew64-internal-index-lastcheck/summary.tsv` and `work/profile-large192-skew64-internal-index-rerun-lastcheck/summary.tsv` keep the crossing-count component FASTA SHA256 hashes and truth metrics identical. The rerun lowers seed37 to total `5275ms` with `write_component_paths=1374ms` and seed53 to total `5043ms` with `write_component_paths=1428ms`; internal-merge itself falls to `67ms` and `70ms`.

Canonical k-mer set construction for graph/delete/bubble patch filters now uses the existing rolling forward/reverse k-mer scanner instead of re-encoding every `k`-mer window from scratch. `work/profile-large192-skew64-rolling-canonical-kmers-lastcheck/summary.tsv` and `work/profile-large192-skew64-rolling-canonical-kmers-rerun-lastcheck/summary.tsv` preserve the internal-index component FASTA SHA256 hashes and truth metrics. The rerun lowers seed37 total to `4950ms` with `write_component_paths=1143ms`, and seed53 total to `4925ms` with `write_component_paths=1297ms`; RSS is mixed, so this is a runtime cleanup.

Graph-delete and record-delete now pre-encode the left flank once per deletion start before testing the three alternative first crossing bases. This preserves the crossing-kmer fail-fast order and candidate ranking while avoiding repeated left-flank forward/reverse encoding. `work/profile-large192-skew64-fast-first-crossing-rerun-lastcheck/summary.tsv` keeps the rolling-canonical component FASTA SHA256 hashes and truth metrics identical. The rerun lowers seed37 total to `4476ms` with `write_component_paths=845ms` (`graph_delete=188ms`, `record_delete=208ms`) and seed53 total to `4479ms` with `write_component_paths=914ms` (`graph_delete=199ms`, `record_delete=223ms`). A sequential check remains faster than the baseline at `4599ms` total and `907/933ms` `write_component_paths` on seed37/53. RSS is still mixed, so this is retained as a runtime cleanup rather than a RAM claim.

Cross-pair support and pair-dominance checks now keep shared-unitig evidence inline for the common case: shared sets up to `64` unitigs use a fixed buffer with heap fallback only for longer path pairs, the dominance left endpoint window is scanned directly, and the deduplicated right endpoint window also uses a fixed `64`-slot buffer. When approximate-overlap diagnostics and reciprocal-best pair filters need both support and dominance for the same selected-record pair, they now fetch the source paths once and reuse the same shared-unitig set for both checks; support-only and dominance-only callers keep the old helper shape. This keeps the old shared-unitig exclusion semantics, including duplicate handling in the left/right endpoint windows, while reducing hot allocation in approximate-overlap and segment-chain evidence checks. The local skewed-isoform smoke in `work/cycle-crosspair-window/` preserves the primary/component FASTA SHA256 (`ed6e1bb7057ec9552aa2c7a0e8da107e48859b087ac81247b43f1dd5996bfba1`) and all non-timing report fields; the first post-change run records the same `0.54s` wall time with lower sampled RSS (`14,692,352` vs `15,642,624` bytes), the left-window cleanup rerun in `work/cycle-dominance-window/` keeps the same SHA/report/eval with sampled RSS `13,430,784` bytes, the fixed-right-window rerun in `work/cycle-rightwindow-stack/` again preserves SHA/report/eval, the inline-shared-set rerun in `work/cycle-shared-inline/` preserves the same SHA/report/eval, and the combined pair-evidence rerun in `work/cycle-pair-evidence-combined/` again preserves the same SHA/report/eval with sampled RSS `13,717,504` bytes. Treat these as small allocation cleanups rather than broad performance evidence.

Boundary-join setup now reuses the combined component pair-evidence scan when building each collapsed record's internal pair-consistency and long-pair supports, avoiding two separate support scans before the pair gate. The six-seed large-skew rerun in `work/rust-boundary-rateinfo-smoke-seed*/` keeps report counters unchanged versus `work/rust-boundary-rateevidence-smoke-seed*/`, preserves component-path sequence order for all seeds, and matches the saved component-path eval metrics from `work/rust-component-pairevidence-smoke-seed*/`. Byte-level component FASTA comparison against older runs is affected by newer header metadata, so this is recorded as an output-equivalent duplicate-scan cleanup rather than a broad runtime claim.

Component extra-path filtering now reuses the same combined pair-evidence scan when both the long-pair outlier gate and recycled graph-fill pair-consistency gate are active for a candidate. Single-gate configurations still use the old single-metric scans, preserving the cheap path for simpler presets. `work/rust-extra-pairevidence-smoke-seed*/` is byte-identical to `work/rust-boundary-rateinfo-smoke-seed*/` across the six large-skew seeds for the principal MinTx outputs and report counters; aggregate timing is noisy, so treat this as another duplicate-scan cleanup.

Source/sink calibration now summarizes each selected path's combined, source-side, and sink-side terminal edge support from one terminal-edge lookup instead of three separate scans over the selected paths. Candidate diagnostics also reuse that terminal-edge evidence for source/sink support and terminal-graph-fill counts, sharing the first/last edge lookup for each enumerated source-to-sink candidate. `work/rust-source-sink-terminal-smoke-seed*/` is byte-identical to `work/rust-extra-pairevidence-smoke-seed*/`, and `work/rust-source-sink-evidence-smoke-seed*/` is byte-identical to `work/rust-source-sink-terminal-smoke-seed*/`, across the six large-skew seeds for principal outputs and report counters. This keeps the source/sink diagnostic gates unchanged while trimming duplicate baseline and candidate work.

The first broad default public panel is now in `work/public-panel-20k/broad-default-summary.tsv`. It reruns DRR001237 and DRR001624 with the current `target/release/mintx` bucket-counter wrapper and combines them with the existing bucket-counter DRR016127 and DRR067136 rnaSPAdes comparisons. Across the four 20k-pair public samples, MinTx adaptive beats rnaSPAdes on wall time, peak RSS, and overall read remap in all four cases: DRR001237 `0.703s`/`19.0MB`/remap `0.1307` vs rnaSPAdes `2.070s`/`147.0MB`/`0.0824`; DRR001624 `3.306s`/`130.0MB`/`0.1705` vs `4.154s`/`181.1MB`/`0.1503`; DRR016127 `3.773s`/`126.3MB`/`0.9630` vs `4.153s`/`188.1MB`/`0.5603`; and DRR067136 `4.694s`/`150.8MB`/`0.7903` vs `4.805s`/`182.8MB`/`0.2763`. The broad default emits more assembly bases and loses remap/Mbase to rnaSPAdes on all four samples, so the compact D001/D16/D67 presets remain the density workstream rather than replacing the broad high-remap default.

`bench/summarize_public_operating_points.py` now pairs public-panel rows against the same dataset's baseline tool (default `rnaspades`) and reports remap, remap/Mbase, runtime, RSS, and assembly-size deltas/ratios. The current paired view in `work/public-panel-20k/operating-point-deltas.tsv` shows the D16 `d16-density-aggressive` revprefix row and the D67 `d067136-density` preset clearing local rnaSPAdes on remap, remap/Mbase, wall time, and peak RSS together (`all_core_win=true`). D001237 `d001237-density` and the updated D001624 `d001624-density` near90 path row remain three-of-four compact points: remap, speed, and RSS are above/below rnaSPAdes in the desired direction, but remap/Mbase is still lower.
Add `--require-all-core-win` to make the summarizer return non-zero unless every emitted candidate row has `all_core_win=true`; combine it with `--top-per-group 1` when a validation run should fail unless each dataset's selected operating point clears remap, remap/Mbase, wall time, and peak RSS versus the baseline while still writing the paired TSV for inspection.

The adaptive wrapper can now run the low-depth D001237 variant in broad component-output mode or compact paths-output mode via `bench/compare.py --mintx-low-depth-output component|paths` and `bench/run_mintx_adaptive.py --low-depth-output component|paths`. The default remains `component` for the high-remap broad panel. The focused compact panel in `work/public-panel-20k/d001237-compact-pathcover-summary.tsv` uses `--mintx-low-depth-output paths` with read-kmer-cover path selection. Its smallest remap-preserving point, `compact_pathcover29k_penalty500`, records `0.578333333333s`, `16,840,021.3333` bytes RSS, `441` records, `28,979` bases, N50 `63`, remap `0.0832`, and remap/Mbase `2.8710445495`. This stays faster, lower-RSS, and slightly higher-remap than the local DRR001237 rnaSPAdes row (`2.07033333333s`, `146,987,690.667` bytes RSS, remap `0.0824`), while cutting MinTx broad output from `81,102` to `28,979` bases. It still trails rnaSPAdes density (`3.9297977871` remap/Mbase), so it is a compact D001237 operating point rather than a density win.

The component-level selector improves that D001237 compact boundary slightly when the evaluated low-depth assembly remains `component_paths.fa`. The current focused table is `work/public-panel-20k/d001237-component-readcover-summary-current.tsv`, with `work/public-panel-20k/d001237-component-readcover-view-current.tsv` and `work/public-panel-20k/d001237-component-readcover-operating-points-current.tsv` as compact views. The current `d001237-density` preset now adds selected-output same-component approximate overlap compaction: `bench/run_mintx_adaptive.py --component-compact-preset d001237-density` expands to `--low-depth-output component --component-output-mode read-kmer-cover --component-max-output-bases 27550 --component-read-kmer-cover-candidate-limit 1450 --component-read-kmer-cover-record-penalty 500 --component-read-kmer-cover-total-weight 0.05 --component-stitch-overlap-bases 12 --component-near-duplicate-max-diffs 4 --component-approx-overlap-compact-min-overlap 10 --component-approx-overlap-compact-max-overlap 80 --component-approx-overlap-compact-min-identity 0.90 --component-approx-overlap-compact-seed-k 6`. Its 3-run check in `work/compare-public-drr001237-20k-adaptive-component-preset-d001237-density-approxoverlap-b27550-r3-remap/summary.aggregate.tsv` records `0.570333333333s`, `23,108,266.6667` bytes RSS, `404` records, `27,423` bases, remap `0.0826`, remap/Mbase `3.01207016008`, and `3` approximate component merges, preserving the old preset's rounded remap while improving density from `3.00823075242`. The adjacent explicit `10..80/id0.95` row can reach remap `0.0827` at lower density, while the robust-remap `28k` row remains remap `0.0828` and remap/Mbase `2.95862216823`. These rows are denser than the paths-only 29k row while still faster/lower-RSS than rnaSPAdes, but they do not close the rnaSPAdes density gap. An unsafe diagnostic `--component-approx-overlap-compact-cross-component --component-approx-overlap-compact-cross-min-pair-support 0` row (`compact_componentpreset_d001237_density_crossapprox_risky`) reaches `26,456` bases, remap `0.0839`, and remap/Mbase `3.17130329604` with `48` approximate merges, but it crosses weak component boundaries and drops the final pair-consistency median from `3` to `2` on this sample, so it remains outside the safe preset. The guarded cross-component implementation now requires paired-end support from the left record tail to the right record head, ignores unitigs shared by both candidate records when measuring that support, and rejects singleton-sided cross merges. The terminal-overlap trap shows the difference: unsafe cross mode in `work/probe-component-cross-compact-safety-unsafe-smoke/summary.tsv` makes `3` merges and raises path chimeric rate from `0.4074` to `0.4583`, while guarded mode in `work/probe-component-cross-compact-safety-guarded-singleton-smoke/summary.tsv` rejects `15` cross candidates, makes `0` merges, and keeps path chimeric rate at `0.4074`. A later pre-selection compaction probe added the opt-in `--component-approx-overlap-compact-preselect` flag and kept it diagnostic-only for D001237: same-component preselect records `0.0826` remap and `3.00658828668` remap/Mbase, guarded cross preselect records `0.0825` and `3.007326942`, while unsafe cross preselect reaches `0.0864` and `3.1528244052` by making `178` preselect merges. `work/probe-d001237-prepool-compact-diagnostics/unsafe_cross_merges.tsv` shows why that gain is rejected: among `182` prototype unsafe prepool merges, `176` share no unitigs, `136` have no bridge support on either side, `116` join two singleton records, and `131` use overlaps shorter than `20bp`. Raising the overlap to `20bp` keeps only a small unsafe lift (`0.0831` remap, `3.03384323318` remap/Mbase), and every production-plausible filter in `work/probe-d001237-prepool-compact-filter-sweep/summary.tsv` falls below the current safe row.

`bench/diagnose_component_read_remap.py` is the current D001237 oracle check for that gap. It maps reads back to the broad component FASTA with Bowtie2, ranks records by primary alignments per emitted base, and writes budgeted FASTA probes. On the same broad component pool, the 27k oracle emits `26,991` bases with remap `0.0830` and remap/Mbase `3.07509910711`; the 28k oracle emits `27,961` bases with remap `0.0845` and remap/Mbase `3.0220664497`. `bench/diagnose_component_selector_gap.py` compares that oracle against the selected FASTA: at budget `27610`, the oracle-only side has `127` records, `7,171` bases, and `516` primary alignments, while the current-only side has `128` records, `7,178` bases, and `305` primary alignments; most oracle-only records are short singleton candidates with novel k-mers against the current output. `bench/proto_component_kmer_selector.py` then tested runtime-plausible marginal-plus-total k-mer support and pair-link evidence blends. The adopted Rust option `--component-read-kmer-cover-total-weight 0.05` gives a small D001237 density lift, and the new opt-in `--component-read-kmer-cover-external-pair-bonus-weight` can add the best external pair-link support for each candidate record to the same selector numerator. With the guarded D001237 cross-compaction row, `--component-read-kmer-cover-total-weight 0.02 --component-read-kmer-cover-external-pair-bonus-weight 15 --component-max-output-bases 27384` records `401` records, `27,275` bases, remap `0.0826`, and remap/Mbase `3.02841429881` in `work/compare-public-drr001237-20k-adaptive-d001237-externalpairbonus-cross-r1/summary.tsv`, improving over the current safe row's `403` records, `27,384` bases, remap `0.0826`, and remap/Mbase `3.0163599182`. This remains opt-in until it clears the broader public panel. A non-marginal total read-kmer-density selector remains rejected because its 28k row fell to remap `0.0793`. `bench/proto_component_read_assignment.py` now covers exact hard assignment, paired combined/agreement assignment, and fractional near-best k-mer assignment; the latest DRR001237 smoke in `work/public-panel-20k/d001237-read-assignment-smoke.tsv` is still negative, with the best fractional row reaching only remap `0.0798` and remap/Mbase `2.8977087040` versus the current `0.0826` and `3.0163599182`. The component novelty, residual/fit extra-path gates, transcript-equivalence-style repeat-component penalty, and safe pre-selection approximate-overlap compaction were all negative on this boundary. `bench/proto_component_overlap_compact.py --merge-tsv` now records the unsafe merge classes that explain the rejected prepool ceiling, and `--same-component-only` requires non-empty matching `component_id=` headers instead of silently becoming cross-component mode when headers lack component IDs. Candidate-limit shrinkage is only a runtime/RSS retune here: `limit1450` preserves the pure-marginal selected FASTA, while `limit1000` falls to remap/Mbase `2.9449606862`.

A 3-run confirmation of the external-pair bonus row is in `work/compare-public-drr001237-20k-adaptive-d001237-externalpairbonus-cross-r3/summary.aggregate.tsv`: mean wall time `0.573666666667s`, mean RSS `19,021,824` bytes, `401` records, `27,275` bases, remap `0.0826`, and remap/Mbase `3.02841429881`. The matched current safe aggregate remains `0.554666666667s`, `19,797,333.3333` bytes RSS, `403` records, `27,384` bases, remap `0.0826`, and remap/Mbase `3.0163599182`.

The shared-core replacement-credit diagnostic is also rejected for D001237. `work/public-panel-20k/d001237-replacement-weight-smoke.tsv` sweeps `--component-read-kmer-cover-replacement-weight 0.02..1.0` on the guarded `d001237-density` preset. Every nonzero weight loses rounded remap (`0.0824` at `0.02`, down to `0.0792` at `1.0`) and lowers remap/Mbase from the current `3.0163599182`, so the option remains a probe for future selectors rather than a promoted setting.

A DRR001624-focused compact read-kmer-cover panel is in `work/public-panel-20k/d001624-compact-readcover-summary.tsv`, with a compact view in `work/public-panel-20k/d001624-compact-readcover-view.tsv`. The previous density-boundary low-depth human point used adaptive `coverage` path output with `--path-graph-fill-after-bridge-cover --path-output-mode read-kmer-cover --path-max-output-bases 80315 --path-compact-refill-passes 6 --path-read-kmer-cover-candidate-limit 950 --path-read-kmer-cover-record-penalty 1000 --path-approx-overlap-compact-min-overlap 6 --path-approx-overlap-compact-max-overlap 60 --path-approx-overlap-compact-min-identity 0.90 --path-approx-overlap-compact-seed-k 6 --path-approx-overlap-compact-revcomp --path-approx-overlap-compact-revcomp-max-overlap 150`. Its 3-run mean in `work/compare-public-drr001624-20k-adaptive-d001624-density-aftercover-b80315-limit950-r3-remap/summary.aggregate.tsv` records `3.61566666667s`, `136,545,621.333` bytes RSS, `358` records, `80,315` bases, N50 `254`, remap `0.1504`, remap/Mbase `1.87262653303`, `116` forward approximate-overlap merges, and `48` reverse-complement approximate-overlap merges. The bridge-cover-delayed graph-fill step cuts graph-fill candidates from `23,201` to `20,374` and unresolved branch points from `11,426` to `9,369`; refill then rescans the budget tail by current marginal read-kmer density after compaction. Tightening the after-cover budget from `80.65kb` to `80.315kb` and shrinking the candidate pool from `5000` to `950` preserves rounded remap, removes another `278` bases versus the first after-cover row (`80,593` bases, remap/Mbase `1.86616703684`), and lowers the 3-run RSS/time versus the `80.374kb/limit5000` retune. This also improves over the previous `83.75kb/rev150` row (`81,086` bases, remap `0.1503`, remap/Mbase `1.85358754902`), the older tail-order `81kb/refill6` row (`80,984` bases, remap `0.1504`, remap/Mbase `1.85715696928`), and the pre-aftercover marginal-refill row (`80,622` bases, remap `0.1503`, remap/Mbase `1.86425541415`) while remaining faster/lower-RSS than the local DRR001624 rnaSPAdes row. The earlier `86k/penalty1000/approx6id90` row remains as the no-revcomp reference at `84,732` bases, remap `0.1503`, and remap/Mbase `1.77382806968`; `90.8k/penalty1000` is the no-approximate-compaction reference at remap/Mbase `1.65543219667`; `92k/penalty500` is a remap-margin reference at remap `0.1506`; and `95k/penalty1000` reaches remap `0.1522`. The after-cover refill row narrows the D001624 density gap but still trails rnaSPAdes remap/Mbase `2.21403844737`, so it is an improved compactness preset rather than a solved density preset.

The current D001624 compact boundary starts from `--path-approx-overlap-compact-require-path-compatible-below-overlap 10`, so only graph-compatible path endpoints can use very short approximate overlaps, then lowers the forward approximate-overlap gate to `4..60/id0.90/seed4`, sets the output budget to `79.75kb`, and now adds `--path-near-contained-identity 0.90`. The promoted 3-run row in `work/compare-public-drr001624-20k-adaptive-d001624-density-near90-b79750-r3-remap/summary.aggregate.tsv` records `3.388s`, `133,608,789.333` bytes RSS, `351` records, `79,484` bases, N50 `265`, remap `0.1504`, remap/Mbase `1.89220472045`, `44` forward approximate-overlap merges, `123` reverse-complement merges, and `1` near-contained filtered record. The previous accepted pathcompat-only row remains in `work/compare-public-drr001624-20k-adaptive-d001624-density-approx4-pathcompat10-b79750-r3-remap/summary.aggregate.tsv` at `3.26666666667s`, `128,917,504` bytes RSS, `352` records, `79,740` bases, and remap/Mbase `1.88612992225`. The boundary table in `work/public-panel-20k/d001624-approx4-pathcompat10-boundary.tsv` shows `79.7kb` drops to remap `0.1503`, while `79.75kb` preserves the rounded local rnaSPAdes-level remap; `work/public-panel-20k/d001624-accepted79750-upstream-gates-view.tsv` rejects reciprocal-best and graph-fill coverage gates, keeps unbridged identical, and shows `near85` slipping to remap `0.1503`. The pair-span bonus smoke in `work/public-panel-20k/d001624-current80315-gfpairbonus-smoke.tsv` remains rejected because every tested bonus lowered remap.

Lowering the D001624 approximate-overlap identity is a useful but currently unsafe-looking diagnostic. The sweep in `work/public-panel-20k/d001624-lowid-approx-sweep-view.tsv` shows `4..120/id0.85` reaching a 3-run D001624 row of `3.596s`, `147,084,629.333` bytes RSS, `295` records, `79,422` bases, remap `0.1515`, and remap/Mbase `1.90753191811`, while `id0.88` reaches remap `0.1509` in a smoke. However, the safety view in `work/public-panel-20k/d001624-lowid-approx-safety-view.tsv` shows the same low-identity family reducing simulated k-mer recall on both uniform and skew64 isoform panels: uniform `d16-density-aggressive` k-mer recall `0.928624836084` falls to `0.914303115122` at `id0.88` and `0.916111352134` at `id0.85`, while skew64 falls from `0.90139570205` to `0.891535258676`/`0.894583338453`. Forcing all `<=120bp` approximate overlaps to be path-compatible also removes the D001624 remap gain (`id0.88/pathcompat121` remap `0.1483`). Paired-end gates were therefore added for non-compatible low-identity joins; the D001624 view in `work/public-panel-20k/d001624-lowid-pairgate-sweep-view.tsv` shows that requiring support for every non-compatible `id0.85` join drops to remap `0.1501`, while the best smoke, support `1` below `20bp`, reaches remap `0.1510` and remap/Mbase `1.89458099647`. Adding reciprocal-best leaves that output unchanged; adding dominance `0.2` or `0.5` makes it slightly more conservative at remap `0.1509` and remap/Mbase `1.89339757585`. The matching safety view in `work/public-panel-20k/d001624-lowid-pairgate-safety-view.tsv` still rejects promotion: uniform lowid085-pairbelow20, reciprocal-best, and dominance `0.2` all have k-mer recall `0.912623175972` with record inflation `2.44907407407`, and skew64 k-mer recall `0.892933644496` with inflation `3.09259259259`, worse than the already-rejected ungated lowid085 on recall/inflation. This keeps low-identity approximate compaction as a rejected/aggressive diagnostic until a stronger evidence model can separate true transcript fragments from unsafe merges.

Read-solid junction gates were also tested for this low-identity family. The D001624 view in `work/public-panel-20k/d001624-lowid-solidjunc-sweep-view.tsv` shows `id0.85/solidjunc1`, `solidjunc3`, and `solidjunc-all` at remap/Mbase `1.90592562733`, `1.90520563125`, and `1.90292437483`, all below the ungated `1.90753191811`. The safety view in `work/public-panel-20k/d001624-lowid-solidjunc-safety-view.tsv` likewise rejects promotion: `solidjunc1` lowers mean k-mer precision to `0.524358848097` and slightly raises inflation to `2.13425925926`, `solidjunc3` raises mean k-mer recall to `0.918825093034` but lowers precision to `0.52273872393` and raises inflation to `2.2037037037`, and `solidjunc-all` raises recall to `0.932438941862` only by inflating records to `3.55092592593` with `121` uncontained contigs on average. Keep these gates as instrumentation rather than a preset.

Candidate-score margin gates were tested on the same low-identity family with `--path-approx-overlap-compact-min-candidate-score-margin`. The D001624 smoke view in `work/public-panel-20k/d001624-lowid-margin-sweep-view.tsv` shows margins `2`, `4`, and `8` are output-identical to ungated `id0.85`: `295` records, `79,422` bases, N50 `360`, remap `0.1515`, remap/Mbase `1.90753191811`, `54` forward approximate merges, and `180` reverse-complement merges. The safety view in `work/public-panel-20k/d001624-lowid-margin-safety-view.tsv` rejects promotion anyway: margin `2` lowers mean k-mer recall from `0.916111352134` to `0.912995488986`, lowers full-transcript k-mer recall from `0.74537037037` to `0.736111111111`, and raises record inflation from `2.11111111111` to `2.36574074074`; stronger margins further reduce compaction and raise inflation. Keep this margin as a diagnostic ambiguity probe, not a preset gate.

Targeting read-solid junction support only to non-graph-compatible low-identity joins was the next narrow check. The new `--path-approx-overlap-compact-noncompatible-min-solid-junction-kmers` gate is report-only/opt-in by default. `work/public-panel-20k/d001624-lowid-ncsolid-sweep-view.tsv` shows the only mildly positive D001624 smoke is `ncsolid1below20`, which keeps remap `0.1515`, lowers bases from `79,422` to `79,403`, and raises remap/Mbase from `1.90753191811` to `1.90798836316`. The safety view in `work/public-panel-20k/d001624-lowid-ncsolid-safety-view.tsv` is too mixed for promotion: on uniform6 it slightly improves precision (`0.529438188781` to `0.529564998278`), inflation (`2.11111111111` to `2.10648148148`), and uncontained contigs (`71.5` to `71.3333333333`) while lowering k-mer recall to `0.915783520741`; on skew64_3 it leaves recall unchanged but lowers precision (`0.467111421446` to `0.466493787897`) and raises inflation (`2.85185185185` to `2.86111111111`). Keep the targeted gate as instrumentation until a stronger local transcript-fragment model can explain these borderline joins.

The source-bridge support gate is implemented as another targeted source-structure diagnostic and is not promoted. On the current D001624 preset, `work/probe-d001624-current-gate-srcbridge1below20-smoke-remap/summary.tsv` reduces forward approximate compactions from `44` to `33`, but records rise from `351` to `360`, N50 drops from `265` to `256`, remap falls from `0.1504` to `0.1502`, and remap/Mbase falls from `1.89220472045` to `1.89018788619`. On the aggressive low-identity smoke, `work/probe-d001624-lowid085-srcbridge1below20-smoke-remap/summary.tsv` is essentially neutral versus `work/probe-d001624-lowid085-baseline-smoke-remap/summary.tsv`: remap `0.1516` versus `0.1515` and remap/Mbase `1.90756609163` versus `1.90753191811`, with more records (`303` versus `295`). The two-seed synthetic probes in `work/probe-path-compact-safety-srcbridge-smoke/summary.tsv` show `srcbridge1-below20` output-identical to ungated lowid085, while `work/probe-path-compact-safety-srcbridge-global-smoke/summary.tsv` shows the all-overlap source gate making only tiny mixed changes and adding no benefit when combined with `pair1-below20`. Keep it as a feature for richer local equivalence scoring, not a standalone preset gate.

Candidate-level truth labeling is now available for those richer models. `work/probe-approx-candidate-labeler-seed7-lowid085/approx_candidates.tsv` first reran the synthetic seed7 lowid085 probe with `candidate_sequence`, and `work/probe-approx-candidate-labeler-seed7-lowid085/approx_candidates.labeled.tsv` labels the hypothetical joins against `iso.transcripts.fa`. The integrated two-seed audit in `work/probe-path-compact-candidate-labeler-lowid-pair-srcbridge-smoke/` then runs lowid085, `pair1-below20`, and `srcbridge1-below20` with `bench/probe_path_compact_safety.py --label-approx-candidates`. Across the six labeled runs, `626` selected approximate candidates split into `361` truth-safe and `265` truth-unsafe joins, with class counts `15` truth-contained, `358` single-group k-mer supported, `141` k-mer mixed, and `112` unsupported at `k=31`. `pair1-below20` does not improve selected safe fraction and raises record inflation, while `srcbridge1-below20` is output-identical to ungated lowid085 on these seeds. The first mined-rule table in `work/probe-path-compact-candidate-labeler-lowid-pair-srcbridge-smoke/labeled_candidate_rule_search.and.maxsafe015.tsv` makes high source support the strongest simple signal: `bridge_support_sum_total >= 10` rejects `174/265` unsafe selected candidates while losing `32/361` safe candidates, and the stricter `>=11` version still rejects `156/265` unsafe with only `14/361` safe losses. The opt-in max-source bridge gate exposes that signal in Rust, but the first production check keeps it diagnostic: `work/probe-path-compact-srcbridgetotal-smoke/summary.tsv` halves selected unsafe joins in the two-seed synthetic smoke, while `work/probe-d001624-density-near90-srcbridgetotal11-smoke-remap-bt2/summary.tsv` drops D001624 remap from `0.1515` to `0.1491` and remap/Mbase from `1.90753191811` to `1.89177187084`. The three-term rule-search and guard annotator (`bench/filter_approx_overlap_rules_by_guard_candidates.py`) show that adding a graph-fill source condition is safer but still not preset-ready: `work/probe-path-compact-srcbridgetotal-gf095-smoke/summary.tsv` lowers synthetic selected unsafe joins from `46.5` to `33` but also lowers precision and raises inflation, while `work/probe-d001624-density-near90-srcbridgetotal14-gf095-smoke-remap-bt2/summary.tsv` preserves D001624 remap `0.1515` with essentially unchanged remap/Mbase. The first aggregate risk scorers are now implemented as opt-in `source-graph-low-evidence-v1` and `source-graph-strict-low-evidence-v1`: the low-evidence smoke lowers synthetic selected unsafe joins from `46.5` to `32` with near-flat precision, but drops D001624 remap/Mbase to `1.88543882393`; the strict version lowers synthetic selected unsafe joins only to `37` and drops D001624 remap/Mbase to `1.89220833176`, so both stay diagnostic. High independent source support and graph-fill structure should feed a richer local transcript-fragment equivalence model rather than act as standalone global gates.


`bench/run_mintx_adaptive.py --path-compact-preset d001624-density` is an explicit DRR001624-tuned wrapper preset for reproducing the current compact row without passing the long knob set. It now fills otherwise-default path knobs as `79.75kb`, `compact-refill-passes=6`, `graph-fill-after-bridge-cover`, `read-kmer-cover`, `limit950`, `penalty1000`, forward approximate overlap `4..60/id0.90/seed4`, `--path-approx-overlap-compact-require-path-compatible-below-overlap 10`, reverse-complement approximate overlap up to `150` bp, and near-contained identity `0.90`, while leaving `--path-mode auto` to resolve to `coverage`. The rejected no-refill `81kb` smoke emitted only `78,478` bases and remapped `0.1489`, showing the gain comes from refilling bases freed by selected-record compaction rather than from simply lowering the budget. The older stricter near-contained smokes at identity `0.92..0.94` filtered `0` records on the older `83.75kb/rev150` row, so the promoted near90 setting is a narrow current-boundary cleanup rather than a general final-filter solution. Because the preset is fitted to one low-depth human subset, it remains opt-in rather than the adaptive default.

A D001624 path-record audit still bounds the remaining final-selector headroom. `work/probe-d001624-current80315-trace` reproduces the previous `80,315` base FASTA checksum while also writing bridges, pair links, and components for diagnostics. `bench/diagnose_path_terminal_links.py` on that trace finds only `2` graph-compatible cross-record selected links and `0` record/source-terminal links, so a pair-link-guided selected-record terminal merge is not the missing lever on D001624. `bench/diagnose_path_records.py` finds only `1` zero-primary-alignment record (`107` bases) and `13` records with at most one primary alignment (`1,509` bases). The current Bowtie2 `-k 5` oracle selector in `work/probe-d001624-current80315-alignment-setcover/summary.tsv`, summarized with the production-feature micro-filter in `work/public-panel-20k/d001624-current80315-trace-feature-filter.tsv`, confirms the small ceiling: at rnaSPAdes-sized `67,866` bases it reaches only remap `0.1448`, at `78,906` bases it reaches remap `0.1500`, and at the near-full `80,208` base subset it keeps remap `0.1504` by removing only that one `107` bp dead record. A production-computable rule (`read_kmer_hit_fraction < 0.75` plus external pair support `<=1`) isolates the same record and raises remap/Mbase only from `1.87262653303` to `1.87512467584`, too small to justify a new preset. The next D001624 density step therefore has to happen before or during candidate generation, through stronger transcript-equivalence-aware candidate merging or upstream path generation.

The wider path-candidate selector audit reaches the same conclusion. `work/probe-d001624-readcover-candidate-pool/paths.greedy.nocompact.fa` contains `1039` candidate paths and `148,213` bases from the matching unitig graph. Adding path-level external-pair evidence in `work/public-panel-20k/d001624-path-selector-proto-evidence-view.tsv` improves the prototype selector by at most remap `+0.0001` and remap/Mbase `+0.0008` inside that pool, while the existing `support-read-kmer-cover` smoke falls to remap `0.1462` and the `bridge-read-kmer-cover` smoke falls to `0.1377`. A Bowtie2 `-k 5` oracle set-cover over the same broad pool in `work/probe-d001624-candidate-pool-alignment-setcover/summary.tsv` reaches only remap `0.1463` at the accepted `79.75kb` budget, below the production compact row. The remaining D001624 compactness gap is therefore upstream candidate generation/merging, not another final selector weight.

The new component external-pair selector bonus is also negative on that D001624 component-output diagnostic. `work/public-panel-20k/d001624-component-external-pair-bonus-view.tsv` compares the older `80kb` and `92kb` component read-kmer-cover rows against bonus weights `5`, `10`, and `15` plus the D001237-style `total_weight=0.02` combination. The `80kb` baseline remains best at remap `0.1500` and remap/Mbase `1.87504687617`; the closest bonus row is weight `10` at remap `0.1497` and `1.87211585358`. The `92kb` baseline remains best at remap `0.1564` and `1.70083192866`; weight `5` reaches only `0.1560` and `1.69672184638`. This keeps the bonus opt-in for D001237 rather than a shared D001 selector rule.

`--path-graph-fill-reciprocal-best` is an upstream graph-fill ambiguity gate. It keeps direct read-supported path joins unchanged, but retains a graph-fill join only when it is the top-ranked graph-fill candidate for both endpoints under the active path mode. The implementation now buffers graph-fill candidates locally before appending the retained reciprocal-best subset, preserving the FASTA checksum on the D16 `462kb` row while improving the 3-run mean from the older retain-after-append `4.18933333333s` to `3.94966666667s`. On the reciprocal-best D16 density backbone it cuts graph-fill candidates from `15,265` to `7,770`, emits `457,439` bases, keeps remap `0.5603`, improves remap/Mbase to `1.22486276859`, and remains part of the explicit `d16-density` preset.

The remaining conservative D16 density gap is mostly not dead FASTA. A current `bench/diagnose_path_records.py` audit of the `462kb` reciprocal-best row in `work/probe-d16-density462000-recipgf-record-diagnostics.tsv` finds only `17` alignment-zero records (`2,029` bases), while the `1,038` no-edge/zero-bridge records still recruit `2,307` primary and `570` proper read alignments. Pair-link diagnostics again show that most of that singleton tail is not simply mate-linked to larger selected records: `909` no-edge records have zero external pair-link support but still carry `1,940` primary alignments. The report-only pure graph-fill split shows that the previous reciprocal-best row has `1,778` graph-fill-containing records (`340,633` bases), of which `1,652` are pure graph-fill (`279,289` bases). Bounded pure graph-fill tailing first raised remap at the `462kb` budget, the `460.5kb` retune kept local rnaSPAdes rounded remap, the first reverse-complement approximate-overlap pass raised remap/Mbase to `1.25479253261`, the revcomp-only `100` bp window raised it to `1.26344795239`, and the current `120` bp window raises it to `1.26559690637`. The aggressive `6..80/id0.90/seed6` gate plus bounded reverse-prefix runtime pass crosses the local rnaSPAdes wall-time/RSS/remap/Mbase line on this public D16 sample, and the low-seed rescue pass improves the tested simulation recall/redundancy trade-off instead of simply inflating records. The next target is therefore broader public-panel validation and RSS variance reduction before changing the conservative default.

The comparison harness records truth-free FASTA redundancy and compactness metrics alongside time/RSS/remap, including exact duplicate records, strict longer-record containment, nonredundant bases, and remap per assembly Mbase. MinTx path reports also include selected-output diagnostics for `path_zero_bridge_support_records/bases`, `path_no_edge_records/bases`, `path_graph_fill_records/bases`, and `path_pure_graph_fill_records/bases`, making the low-support single-unitig and pure graph-fill tails visible during compact-output tuning.

A follow-up D16 selector diagnostic added `--path-bridge-cover-tail-pure-graph-fill`. It preserves the default FASTA checksum when disabled. Enabled on the earlier `466kb/minbridge5/gfcov3` density row, it emits `462,600` bases but drops remap to `0.5428` and remap/Mbase to `1.17336792045`, so wholesale pure graph-fill tailing is rejected. The bounded form, `--path-bridge-cover-tail-pure-graph-fill-max-len 125 --path-bridge-cover-tail-pure-graph-fill-max-mean-cov 1.1`, is now the D16 density preset because it preserves the bridge-first priority of longer or higher-coverage pure graph-fill paths while letting the read-kmer-cover tail replace the weakest short graph-fill-only records.

## Roadmap

- Tune chunk overflow fan-in and split heuristics for larger datasets.
- Add a memory cap and sampled peak temporary-disk accounting to the benchmark harness; final retained output footprint is already recorded by `bench/compare.py`.
- Add canonical/bidirected graph support for unstranded paired-end RNA-seq.
- Improve component-level transcript inference beyond the current experimental residual-flow baseline.
- Use shared-exon isoform simulations to drive component-level path solver development.
- Use `--components` plus `--pair-links` as the inspectable input to a constrained component solver.
- Add EM/NNLS pruning for low-support isoforms.
- Build reproducible benchmarks for Trinity, rnaSPAdes, RNA-Bloom, TransLiG, and MinTx.

See [docs/design.md](docs/design.md), [docs/benchmarking.md](docs/benchmarking.md), and [docs/next_performance_cycle.md](docs/next_performance_cycle.md).
