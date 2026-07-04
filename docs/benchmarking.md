# Benchmarking Plan

MinTx should be evaluated in cycles against:

- Trinity
- rnaSPAdes
- RNA-Bloom
- TransLiG

When a comparison tool is not on `PATH`, the harness records it as `missing` rather than silently skipping the comparison.
The benchmark summary records peak RSS as `peak_rss_bytes`, normalized from platform-specific `/usr/bin/time` output.
It also records each assembler's final output footprint as `tool_output_bytes` and `tool_output_files`, excluding harness logs and optional read-remapping indexes.

## Metrics

Primary engineering metrics:

- wall-clock time;
- peak resident memory;
- temporary disk use;
- output size and N50.

Primary assembly metrics:

- exact full-length transcript recall on simulated data;
- transcript-level k-mer recall, which measures whether each truth transcript's sequence evidence is present even when contigs are fragmented or chimeric;
- partial-completion opportunity counts from `bench/summarize_recall_failures.py --opportunity-out`, which split unresolved partials into terminal extend, terminal-then-stitch, internal stitch/bridge, k-mer-ordering, and no-hit-k-mer-full buckets before promoting a bridge/extend/stitch rule;
- gene-level recall and copy-specific diagnostic k-mer recall when simulated truth carries `gene_id` and `copy_group` metadata;
- precision/chimeric rate, including `path_chimeric_rate` for assembled records that are neither contained in truth nor contain a full truth transcript;
- read remapping rate;
- BUSCO completeness for biological datasets;
- isoform inflation relative to truth or annotation when available, reported as `path_isoform_inflation` on simulated truth.

Guarded bridge/extend/stitch sweeps should keep strict full-recall metrics next
to partial-inclusive recovery and guard-retention metrics. When panel runners
aggregate read-terminal relation-guard sidecars, use
`--read-terminal-guard-effects-min-contains-truth-retention` to require
automatic guard recommendations to preserve applied rows that already contain a
full truth transcript.

Per-cycle performance reports should label comparison snapshots with explicit
cycle numbers such as `Cycle 28`, `Cycle 37`, and `Cycle 38`, not relative names.
If a historical cycle number is only recoverable approximately, pick the
traceable number used by the saved artifact or commit history and keep it
consistent across the table, docs, and commit message.

Source-to-sink bridge/extend/stitch probes should inspect the compare-lifted
`mintx.source_sink_candidates.component_relation.tsv` before treating a rescue
as a replacement candidate. Candidate-only bases, component-only bases,
component-shared fraction, and length delta show whether the new sequence
extends an existing final record, is shorter than an already-emitted component
record, or is an alternate partial branch that should remain opt-in.

## Suggested Smoke Benchmark

```bash
cargo build --release
target/release/mintx simulate -o work/smoke --transcripts 64 --fragments 20000 --read-len 100
python3 bench/compare.py \
  --left work/smoke_1.fq \
  --right work/smoke_2.fq \
  --outdir work/bench-smoke \
  --mintx-bin target/release/mintx \
  --mintx-revcomp-right \
  --mintx-counter bucket \
  --mintx-buckets 64 \
  --mintx-minimizer-len 10 \
  --mintx-max-bucket-kmers 1000000 \
  --mintx-bucket-overflow chunk \
  --mintx-merge-fan-in 64 \
  --mintx-gfa \
  --mintx-paths \
  --mintx-path-mode coverage \
  --k 25 \
  --min-len 100
```

## Semi-Real Simulation

`mintx simulate` can now use real transcript sequences as the truth template while retaining controlled read generation:

```bash
target/release/mintx simulate -o work/real/real \
  --transcript-fasta real_transcripts.fa \
  --gene-map transcript_gene_map.tsv \
  --expression-tsv transcript_or_gene_expression.tsv \
  --fragments 100000 --read-len 100 --frag-mean 260 \
  --positional-bias exponential-3prime --degradation-strength 3
```

The optional `--gene-map` format is `transcript_id<TAB>gene_id[<TAB>copy_group]`; `copy_group` should identify known duplicate/paralog families when available. The optional `--expression-tsv` format is `transcript_id_or_gene_id<TAB>weight`, with transcript-level weights taking precedence over gene-level weights. `linear-3prime` and `exponential-3prime` positional bias modes enrich fragment starts toward transcript 3' ends, giving a simple RNA-degradation/5'-dropout stress model. The generated truth FASTA includes `gene_id`, `copy_group`, `expression_weight`, `expression_fraction`, `fragment_count`, and `fragment_fraction`. `bench/evaluate_sim.py` reports gene-level recall, duplicate-group full recall, copy-specific diagnostic k-mer recall, fragment-supported recall, and fragment-weighted recall from those fields. The fragment-aware columns are important for sparse panels where a transcript may have too few observed fragments for full-length recovery to be a fair failure label.

### Preparing GENCODE and Ensembl References

`bench/prepare_real_transcriptome.py` creates the three simulator inputs from public transcript references:

```bash
python3 bench/prepare_real_transcriptome.py \
  --provider gencode --species human \
  --outdir work/ref/gencode-human

python3 bench/prepare_real_transcriptome.py \
  --provider gencode --species mouse \
  --outdir work/ref/gencode-mouse

python3 bench/prepare_real_transcriptome.py \
  --provider ensembl --division vertebrates --species homo_sapiens \
  --outdir work/ref/ensembl-human

python3 bench/prepare_real_transcriptome.py \
  --provider ensembl --division plants --species arabidopsis_thaliana \
  --outdir work/ref/ensembl-plants-arabidopsis
```

The script writes `real_transcripts.fa`, `gene_map.tsv`, `expression.tsv`, and `metadata.json`. GENCODE uses the human/mouse `latest_release` transcript FASTA. Ensembl vertebrates use `current_fasta/<species>/cdna`, and Ensembl Genomes divisions use `current/<division>/fasta/<species>/cdna`; `plants`, `fungi`, `protists`, and `metazoa` give a practical eukaryote diversity panel beyond human/mouse.

Expression is optional. When a matching `--expression-tsv` or GTEx/Expression-Atlas-style `--expression-gct --expression-tissue <column>` is supplied, the script resolves transcript IDs, gene IDs, version-stripped Ensembl IDs, and gene symbols, then emits transcript-level weights for `mintx simulate`. Gene-level weights are split equally across a gene's transcript isoforms by default; use `--gene-expression-mode copy` to assign the full gene weight to every transcript. Without expression input, the output `expression.tsv` uses a uniform weight so the same simulation command remains valid.

Useful filters for small calibration panels:

```bash
python3 bench/prepare_real_transcriptome.py \
  --provider ensembl --division fungi --species saccharomyces_cerevisiae \
  --include-biotype protein_coding \
  --min-transcript-len 300 \
  --max-transcripts 5000 \
  --outdir work/ref/ensembl-fungi-yeast
```

For copy/isoform-aware truth metrics, `--copy-group-source gene` fills the `copy_group` column with the gene ID. This is best interpreted as isoform separation within genes, not as a curated paralog-family label. Curated paralog families from Ensembl Compara or sequence-cluster-derived copy groups should be added later for stricter duplicate-gene evaluation.

### Multi-Species Semi-Real Panels

`bench/run_real_panel.py` wraps the reference preparation, read simulation, assembler comparison, and result aggregation steps:

```bash
python3 bench/run_real_panel.py \
  --panel eukaryote-core \
  --outdir work/real-panel-core \
  --tools mintx,mintx_adaptive,rnaspades,trinity,rnabloom \
  --seeds 1,7,11 \
  --fragments 50000 \
  --per-transcript-details
```

Built-in panels:

- `quick`: Ensembl Genomes plants Arabidopsis plus fungi yeast.
- `eukaryote-core`: GENCODE human/mouse plus Arabidopsis and yeast.
- `eukaryote-extended`: the core panel plus Ensembl Genomes metazoa Drosophila and protists Dictyostelium.

The default scenarios are `fresh:uniform:0` and `degraded:exponential-3prime:3`, so the output compares normal fragment placement against a simple degraded-RNA 3' enrichment model. The runner writes `panel_manifest.tsv`, `panel_commands.tsv`, and `panel_summary.tsv`. The summary prepends `panel_id`, provider/division/species, scenario, positional-bias, degradation strength, seed, compare variant, and input paths to every `bench/compare.py` row, so runtime/RSS, retained output footprint, truth metrics, fragment-supported and fragment-weighted recall, gene-level recall, duplicate/copy-specific metrics, redundancy metrics, and optional read-remap metrics can be grouped by species and degradation condition. Public panel comparisons use the conservative MinTx `--mintx-component-preset default` unless another preset is explicitly requested; the larger synthetic skew-tuned `large-skew` preset can add output and runtime without improving this public panel.

For a custom panel, write a tab-separated reference file:

```text
label	provider	division	species	transcript_fasta	expression_tsv	include_biotype	max_transcripts	min_transcript_len
local-arabidopsis	ensembl	plants	arabidopsis_thaliana			protein_coding	5000	300
```

Then run:

```bash
python3 bench/run_real_panel.py \
  --panel none \
  --reference-tsv refs.tsv \
  --outdir work/real-panel-custom \
  --scenario fresh:uniform:0 \
  --scenario degraded:exponential-3prime:3 \
  --tools mintx
```

Use `--dry-run` first for large public panels; it writes the exact prepare/simulate/compare commands without downloading or running assemblers. `--compare-only` now checks that `reads_1.fq`, `reads_2.fq`, and `reads.transcripts.fa` already exist before running comparisons, so an accidental fresh outdir fails early instead of producing tool-level failed rows with zero input records. Use `--read-remap` to add truth-free Bowtie2 remap compactness metrics when Bowtie2 is available. If Bowtie2 is installed in a non-active benchmark environment, pass `--bowtie2 /path/to/bowtie2 --bowtie2-build /path/to/bowtie2-build`; the panel runner forwards those paths into every `bench/compare.py` command.

To compare several `bench/compare.py` operating points on exactly the same prepared reference/read panel, repeat `--compare-variant LABEL "extra args"`. When variants are supplied, compare outputs are written below a label-specific subdirectory and `compare_variant` is copied into the manifest, command log, and summary rows:

```bash
python3 bench/run_real_panel.py \
  --panel eukaryote-core \
  --outdir work/real-panel-multimin-presets \
  --tools mintx_multimin,rnaspades,trinity,rnabloom \
  --scenario degraded:exponential-3prime:3 \
  --compare-variant high "--mintx-multimin-counts-preset high-recall" \
  --compare-variant low "--mintx-multimin-counts-preset low-resource"
```

Then summarize variant tradeoffs against the high-recall baseline:

```bash
python3 bench/summarize_compare_variants.py \
  --summary work/real-panel-multimin-presets/panel_summary.tsv \
  --baseline-variant high \
  --max-quality-loss 0.028 \
  --max-precision-loss 0 \
  --max-uncontained-delta 0 \
  --out work/real-panel-multimin-presets/variant_summary.tsv
```

The variant summarizer pairs rows by panel/sample identity, seed, replicate, and tool within each input summary file. It reports absolute means, baseline deltas, and resource ratios for preferred truth/remap/runtime/footprint metrics. `passes_thresholds` is useful for low-resource acceptance checks: by default it requires no failed rows, a paired baseline for every row, coverage of every ok baseline group by the candidate variant, no precision loss, no uncontained-contig increase, and quality loss no worse than the configured allowance. It also writes `expected_baseline_groups` and `missing_variant_groups` so partial variant sweeps cannot be recommended accidentally; `--allow-incomplete-variants` preserves the older permissive behavior for exploratory summaries. Add `--require-report-sum KEY>=VALUE` when a candidate should only be recommended if a MinTx report counter fired in aggregate; unprefixed keys resolve to `report_KEY`, so read-terminal sweeps can require `component_path_read_terminal_extended_paths>=1` and exact-delete sweeps can require `component_path_exact_delete_pruned_paths>=1`. Add `--selection-metric interval_covered_75_recall` when passing rescue variants should be ranked by partial-coverage gain before speed; unprefixed eval names resolve to `eval_*`, and `--selection-metric-direction min` handles lower-is-better deltas. When full-recall and mean-coverage columns are present, derived metrics such as `full_interval_or_truth_contained_coverage_gap` and `full_interval_or_truth_contained_conversion_rate` are also accepted, so bridge/extend/stitch probes can be ranked by how much covered partial sequence becomes full single-record recovery. Add `--min-selection-delta VALUE` when the selected mean delta must improve by at least that amount before a non-baseline row can pass; for `direction=min`, the gate uses the negated mean delta as the improvement. The TSV records `selection_min_delta`, `selection_metric_mean_delta`, and `selection_metric_improvement`, and rejected rows carry `selection_metric_delta`. `run_real_panel.py --variant-summary-out PATH` runs this same summarizer automatically after `panel_summary.tsv` is written, and `run_real_read_panel.py --variant-summary-out PATH` mirrors it after `real_read_summary.tsv`; both expose matching `--variant-summary-baseline`, threshold, metric, selection-metric, `--variant-summary-min-selection-delta`, and `--variant-summary-require-report-sum` options. The output includes `selection_rank`, `recommended`, `selection_status`, and `selection_reason`; the baseline variant is marked `baseline_reference`, the first threshold-passing non-baseline row per tool is marked `recommended=true`, and missing-baseline, missing-variant, report-sum, selected-delta, or quality/resource failures carry explicit rejection reasons.

For strict candidate acceptance, `run_real_panel.py --variant-delta-out PATH --variant-delta-base BASE --variant-delta-new CANDIDATE` now runs `bench/summarize_mintx_run_deltas.py` after `panel_summary.tsv` is written. It filters the same summary by `compare_variant`, pairs rows by `panel_id,scenario,seed,tool,replicate` by default, requires no loss in recall/coverage/precision metrics, requires no increase in uncontained/path-chimeric records, and can enforce candidate report fields with repeated `--variant-delta-require-new-report KEY=VALUE`. Add repeated `--variant-delta-require-new-report-sum KEY>=VALUE` when a candidate gate must show that a numeric report counter fired in aggregate; this separates no-op safety checks from exercised candidate evidence. Add `--variant-delta-require-aggregate-eval-sum-delta KEY<=VALUE` or `KEY>=VALUE` when an exercised cleanup must also prove an aggregate eval-count movement, for example `uncontained_contigs<=-1` after an exact-delete prune. Add `--variant-delta-require-aggregate-summary-sum-delta KEY<=VALUE` for raw wide-summary columns, for example `recall_failure_completion_extend_transcripts<=-1` when a bridge/extend/stitch candidate should reduce the partial-completion backlog even before full recall moves; both semi-real and real-read panel runners automatically enable `bench/compare.py --recall-failure-summary auto --recall-failure-opportunity-out auto` for `recall_failure_*` summary-delta gates unless explicit sidecar settings were supplied. Repeated `--variant-delta-summary-filter KEY=VALUE` narrows the gate to a species, scenario, or other evaluated subset when a full panel contains intentionally diagnostic or evaluation-missing rows. Before choosing those subset filters, `bench/summarize_mintx_report_sum_groups.py --summary panel_summary.tsv --filter tool=mintx --filter compare_variant=CANDIDATE --group-by scenario --group-by species --require-sum component_path_exact_delete_pruned_paths>=1` ranks candidate report-sum groups and emits ready-to-copy `--variant-delta-summary-filter` hints. When the subset should be discovered from both report activity and paired eval movement, use `bench/summarize_compare_variant_delta_groups.py --baseline-variant BASE --candidate-variant CANDIDATE --pair-key ... --require-report-sum KEY>=VALUE --require-eval-sum-delta KEY<=VALUE`; with `--passing-only`, it emits only groups satisfying every requested report and eval-delta requirement plus matching filter hints. The runner can write the report-only discovery table before the strict gate with `--variant-delta-report-sum-groups-out PATH`, defaulting the discovery grouping to `scenario,species` and reusing every `--variant-delta-require-new-report-sum` requirement; add `--variant-delta-filter-to-report-sum-passing-groups` to feed the passing groups directly into the strict delta gate instead of copying filters by hand. Direct `--passing-only` discovery output is group-strict for repeated `--require-sum`, so partial report-sum passes cannot hide a failed metric before the TSV is consumed downstream; the panel runners add `--passing-only` automatically when they will feed those groups into the strict delta gate. The resulting delta TSV records those applied groups as `row_type=summary_filter_group` rows, aggregate eval requirements as `row_type=aggregate_eval_sum_delta_requirement`, and raw summary-column requirements as `row_type=aggregate_summary_sum_delta_requirement`.

The delta TSV includes partial interval recovery metrics such as `interval_covered_50_recall` and `interval_covered_75_recall` when they are present. Add them explicitly with repeated `--variant-delta-require-eval-nonnegative` when a rescue must preserve partial coverage; the default runner gate keeps older summaries usable when those newer columns are absent. When full/contained recall and mean transcript coverage are both present, strict delta also derives `full_interval_or_truth_contained_coverage_gap`, `full_interval_or_truth_contained_conversion_rate`, `full_transcript_coverage_gap`, `full_transcript_conversion_rate`, and the matching k-mer gap/conversion metrics. Use `--variant-delta-require-eval-nonincreasing full_interval_or_truth_contained_coverage_gap` for per-row no-regression, or `--variant-delta-require-aggregate-eval-sum-delta full_interval_or_truth_contained_coverage_gap<=-0.05` when a bridge/extend/stitch replay should prove that partial coverage is converting into full/contained recovery across the selected group.

When `--summary-filter-groups` comes from partial-completion recommendations,
add
`bench/summarize_mintx_run_deltas.py --require-summary-filter-group-candidate-delta-gates`
or the runner-side
`--variant-delta-require-partial-completion-candidate-delta-gates` to read each
passing row's `candidate_delta_gate` and enforce it as a group-specific
aggregate raw-summary delta requirement. This closes the loop from a selected
extend/stitch/bridge backlog family to a strict validation row, without hand-copying
`recall_failure_completion_*<=-1` gates.

For one-off read-terminal bridge/extend calibration before a native replay is
promoted, pair `bench/replay_read_terminal_support_rejected.py` with
`bench/summarize_support_rejected_replay_deltas.py` for each candidate guard,
then aggregate those variant directories with
`bench/summarize_support_rejected_replay_variants.py`. The ranker reads
`replay_summary.tsv`, `replay.eval.tsv`, and `replay_delta_summary.tsv`, applies
k-mer precision, uncontained-contig, selected-row, and k-mer-recall-delta
thresholds, and writes a `recommended=true` row that preserves the replay
argument string. This is useful when partials gain k-mer or terminal-gap
coverage but have not yet crossed full or 75% interval recall.
The same guarded replay can be exercised inside `bench/compare.py` with
`--mintx-component-read-terminal-support-rejected-replay auto`. Compare will
auto-write the required read-terminal candidate and boundary-container sidecars,
run the replay, evaluate both baseline and replay FASTAs when `--truth` is
present, and lift replay summary/eval/delta fields into `summary.tsv`. It also
writes `mintx.component_read_terminal_support_rejected_replay.applied.tsv`,
an applied-like handoff with one final patched `sequence_after` row per record
plus source/support/sharing fields. That TSV can be passed directly to
`bench/probe_read_terminal_mate_unions.py` to check whether newly safe terminal
extensions already have same-component mate records for an extend-then-stitch
follow-up; a `missing_mate` summary is still useful evidence that the next
attempt should route the seed into boundary/graph bridge calibration instead.
Support-rejected replay also auto-enables `--component-source-sink-candidates`
inside MinTx and evaluates the resulting `mintx.source_sink_candidates.fa`
when `--truth` is present. It now also auto-enables
`--component-source-sink-candidate-records` and lifts
`source_sink_candidate_records_*` columns from
`mintx.source_sink_candidates.records.tsv`, including row totals, status
counts, `pair_rescued` rows from the opt-in near-pair source-to-sink rescue,
terminal-support booleans, terminal-graph-fill, strict-edge support, and
selected-similar counts. Candidate-record TSVs now include the reconstructed
candidate sequence; when `mintx.component_paths.fa` is present, compare also
writes `mintx.source_sink_candidates.component_relation.tsv` and lifts exact
containment plus shared-prefix/shared-suffix/terminal-overlap counts by status.
The relation sidecar also reports `terminal_restore_side`,
`terminal_restore_bases`, `terminal_restore_tail_kmer_windows`, and
`terminal_restore_k_possible`, plus status-level summary counters, so panels can
separate source-sink candidates that could pass a tail-internal k-mer restore
guard from short terminal tails that need read/pair bridge evidence.
Compare additionally writes `mintx.source_sink_terminal_tail_handoff.tsv` with
the tail sequence, candidate sequence, target component record, and
`handoff_class` (`short_tail_read_pair` or `solid_tail_restore_candidate`) so the
next replay can consume the short-tail backlog without reparsing the full
relation TSV.
When reads are available, compare also writes
`mintx.source_sink_terminal_tail_read_support.tsv`, testing each handoff tail
against exact oriented read bridges. The default diagnostic requires a component
anchor between `20` and `60` bp and at least `1` bridge read; the lifted summary
columns include supported rows/bases, supported short-tail rows,
pair-rescued-supported rows, max bridge-read matches, and the configured
thresholds.
`bench/replay_source_sink_terminal_tails.py` can then patch those supported
prefix/suffix tails onto the matching component FASTA record and report selected
rows, added bases, bridge-read support, and replay deltas. `bench/compare.py`
forwards this through `--mintx-source-sink-terminal-tail-replay auto`; add
`--mintx-source-sink-terminal-tail-replay-as-assembly` only for calibration
runs where the patched FASTA should replace the normal MinTx assembly in the
main eval columns. The replayer defaults to `status=selected_similar`; use
explicit `--mintx-source-sink-terminal-tail-replay-status` values for broader
unsafe probes such as `pair_rescued`.
Together, the `source_sink_candidate_*` and `source_sink_candidate_records_*`
columns make it clear whether the current graph-side source-to-sink gates
emitted replayable candidates, whether an opt-in rescue survived into
component-path output, whether it is exact-contained by a final record, or
whether the remaining opportunity is a partial shared-prefix/suffix replacement
rather than another standalone candidate-FASTA replay.
`--mintx-component-source-sink-rescue-keep-terminal-overhang` forwards MinTx's
matching opt-in emission guard for these near-contained rescues. It keeps
`pair_rescued` component records through the tiny terminal-overhang containment
filter only after the normal near-pair, terminal-support, graph-fill, and
bridge-support gates have passed; exact-contained records and unrelated
component paths still use the normal filters.
`--mintx-component-source-sink-rescue-restore-sequence` forwards the still
stricter diagnostic restore pass. It can prove that terminal trimming removed
candidate-only source-sink bases, but it must pass strict no-regression gates on
partial interval recovery and mean transcript coverage before promotion.
`--mintx-component-source-sink-rescue-restore-min-solid-tail-kmers` forwards the
matching native guard and requires at least that many solid k-mers wholly inside
the restored tail. The default is `1`; set it to `0` only for unguarded
calibration. Short weak-terminal tails supported only by boundary crossing
k-mers are therefore counted as solid-guard rejections instead of silently
lowering partial interval recovery.
Boundary-source calibration can be run in the same compare invocation with
`--mintx-component-read-terminal-support-rejected-replay-min-boundary-container-records`,
`--mintx-component-read-terminal-support-rejected-replay-min-selected-sides-per-record`,
`--mintx-component-read-terminal-support-rejected-replay-min-source-bridge-support-sum`,
`--mintx-component-read-terminal-support-rejected-replay-max-trimmed-extension-bases`,
`--mintx-component-read-terminal-support-rejected-replay-allow-non-boundary-source`,
`--mintx-component-read-terminal-support-rejected-replay-allow-non-exact-boundary`,
and
`--mintx-component-read-terminal-support-rejected-replay-allow-cross-component-boundary`.
Leave these unset for the default exact same-component boundary-container guard;
when any guard is loosened, pair the replay with activity, no-uncontained, and
partial/full coverage-gap strict-delta gates before treating it as promotion
evidence. `--mintx-component-read-terminal-support-rejected-replay-min-selected-sides-per-record 2`
is a truth-free way to split two-ended terminal replay records from single-ended
tail probes; it should be interpreted as a diagnostic selector unless it also
removes interval/status worsening in strict delta.
`--mintx-component-read-terminal-support-rejected-replay-min-source-bridge-support-sum 1`
is a stricter source-structure guard for loose non-boundary replays: it keeps
only candidates whose source record is supported by at least one native bridge
edge, usually trading away broad partial-coverage lift to remove weak singleton
tails before a bridge/stitch follow-up.
`--mintx-component-read-terminal-support-rejected-replay-max-trimmed-extension-bases N`
caps the replayed trimmed tail length before per-record/side selection; `0`
keeps the calibration replayer unbounded, while `60` mirrors the source-sink
selected-tail guard used for native replay promotion checks.
Use `--mintx-component-read-terminal-support-rejected-replay-as-assembly` for a
candidate compare variant that should report the patched replay FASTA as the
primary MinTx assembly while still retaining the replay sidecar paths. Both
panel runners forward the replay path/`auto`, as-assembly switch, and repeated
status, novelty-status, and side filters, which lets a guarded singleton replay
be validated through the same panel dry-run, compare-variant, and strict-delta
handoffs as native read-terminal extension probes.
After a panel or set of compare runs finishes, use
`bench/summarize_support_rejected_replay_panel.py --summary LABEL=summary.tsv`
to aggregate the lifted support-rejected replay columns. The tool groups by
`all`, summary label, or selected summary columns, recomputes
replay-minus-baseline k-mer recall, mean transcript coverage, and uncontained deltas from the
baseline eval sidecar when present, ranks safe active replays, and can emit a
rank-1 `--variant-plan-out`. Emitted compare args include
`--mintx-component-read-terminal-support-rejected-replay-as-assembly` by default
so strict delta can judge the patched FASTA through the primary eval metrics;
the rows also carry summary-delta gates requiring k-mer-improved replay rows and
no k-mer/interval worsened replay rows.
Both panel runners expose this as
`--read-terminal-support-rejected-replay-recommendations-out`, plus optional
per-run, rank-1 recommendation, and variant-plan outputs. Requesting the
aggregate auto-forwards per-run replay sidecars when needed, defaulting to the
current guarded `both_source_local` filter:
`support_rejected,novelty_rejected`, `local_pass,source_rejected`, and
`prefix,suffix`. The emitted aggregate, rank-1, and variant-plan rows include
`summary_filter_group_paths` and
`summary_filter_group_next_stage=read_terminal_support_rejected_replay_recommendations`,
so strict-delta `summary_filter_group` audit rows keep the source summary path
and mixed recommendation TSVs can be stage-scoped. Rank-1 rows also include
`next_strict_delta_filter_args`, `next_replay_strict_delta_out`, and
`next_replay_panel_args`; use the last of those as the ready-to-copy panel
handoff for replay-as-assembly strict delta. Add
`--variant-delta-filter-to-read-terminal-support-rejected-replay-recommendations`
beside `--variant-delta-out` and the rank-1 recommendation path to make strict
delta consume those selected groups as `--summary-filter-groups`. The same flag
also supports reuse mode: pass an existing
`--read-terminal-support-rejected-replay-recommendations-recommendation-out`
without `--read-terminal-support-rejected-replay-recommendations-out`, and the
runner validates the TSV exists instead of rerunning the aggregate. Copied
handoffs may also pass
`--variant-delta-summary-filter-group-next-stage read_terminal_support_rejected_replay_recommendations`
explicitly; the simulated and real-read panel runners accept that stage name
the same way they infer it from support-rejected recommendation rows. The
support-rejected aggregate now also writes
`required_report_sum=read_terminal_support_rejected_replay_selected_rows>=1;read_terminal_support_rejected_replay_added_bases>=1`,
so strict-delta rejects copied replay plans that select no boundary-container
candidate rows before treating them as recall-improving candidates.

`bench/prepare_real_transcriptome.py` accepts Ensembl metadata fields written
with either `key:value` or `key=value` separators. This keeps local prepared
FASTA files whose headers contain `transcript_biotype=protein_coding`
compatible with the panel runners' `include_biotype` filters.

`bench/summarize_recall_failures.py --opportunity-plan-out` now groups
unresolved partials by bridge/extend/stitch family, completion bucket, action,
and missing side, then writes priority ranks, gap totals, mean coverage, and a
candidate `recall_failure_completion_*<=-1` backlog gate. `bench/compare.py`
and both panel runners expose this as
`--recall-failure-opportunity-plan-out`; runner auto-forwarding enables it with
the recall-failure summary/opportunity sidecars whenever a `recall_failure_*`
summary-delta gate is present.
`bench/summarize_partial_completion_plans.py --summary panel_summary.tsv` then
follows the `recall_failure_opportunity_plan` sidecars, recomputes priority
ranks after grouping by columns such as species/scenario/compare_variant, and
preserves the candidate backlog gate. The panel runners can run this directly
with `--partial-completion-plan-summary-out`, optional `--per-run-out`
forwarding, and completion family/bucket filters. Add
`--partial-completion-plan-summary-recommendation-out` and optionally
`--partial-completion-plan-summary-require-recommendation` when a replay should
fail fast unless every group has a passing completion family; the recommendation
rows include the group-specific `--variant-delta-summary-filter` arguments plus
the candidate backlog gate. Add
`--partial-completion-plan-summary-recommendation-min-full-recovery-coverage-gap-improvement
0.05` when those recommendation rows should also carry a strict-delta proof that
covered partial sequence is moving toward full/contained recovery; repeated
`--partial-completion-plan-summary-recommendation-required-eval-sum-delta`
still adds arbitrary extra eval-delta gates. The recommendation step can require
minimum runs, input rows, unresolved transcripts, high-coverage partials,
near-full partials, or full-kmer misses before a group can pass, and the panel
runners forward those floors with the `--partial-completion-plan-summary-min-*`
options.
When the recommendation TSV should also generate branch-calibration commands
with evidence floors, add
`--partial-completion-plan-summary-next-branch-min-runs` and
`--partial-completion-plan-summary-next-branch-min-input-rows`; the emitted
`next_branch_recommendation_panel_args` and
`next_branch_variant_plan_panel_args` translate them to the matching
read-terminal candidate, mate-union, or boundary-join aggregate flags.
Aggregate and recommendation TSVs also expose `next_replay_phase` plus
`next_replay_order`, so a mixed partial queue can be sorted as guarded terminal
extend first, mate-union stitch second, and boundary-join bridge third without
reverse-mapping `next_recommendation_stage`. When that TSV is consumed as
`--summary-filter-groups`, the read-terminal candidate, mate-union, and
boundary-join branch aggregators copy the same values into
`summary_filter_group_replay_phase` and `summary_filter_group_replay_order` on
their aggregate and rank-1 outputs. Strict delta preserves those same values on
its `summary_filter_group` audit rows, whether they arrive from the original
partial recommendation columns or from a branch rank-1 TSV, and sorts those
audit rows by replay order when the metadata is present. The same handoff keeps
compound semicolon-separated gates in `required_eval_sum_delta` and the other
plan-gate columns, so a branch aggregate can be scoped by the partial TSV while
still requiring both nonnegative partial coverage and a negative
`full_interval_or_truth_contained_coverage_gap` delta in the replay plan. The
strict-delta audit row now writes those consumed gates back out in
`summary_filter_group_required_*` and `summary_filter_group_candidate_delta_gate`
columns, making copied replay TSVs self-describing after the command log scrolls
away.
For the current partial-recovery cycle, promote only the first runnable stage at a
time: relation-guarded terminal extend for contained same-component partials,
mate-union stitch for the remaining terminal-gap subset, then boundary-join
bridge sweeps for internal stitch/bridge rows. Read-terminal candidate replay
recommendations can append the same relation guard with
`--recommendation-require-max-shared-path-relation terminal-extension-or-overlap`,
forwarded by `bench/compare.py` and both panel runners as
`--mintx-component-read-terminal-candidate-summary-recommendation-require-max-shared-path-relation`.
The panel-level candidate aggregator includes that guard in generated
compare-variant labels, so strict replay plans can compare guarded and unguarded
forms without overwriting one another.
Partial-completion recommendation handoffs now emit the same relation-guarded
terminal-extend candidate-summary knob by default through
`--next-branch-read-terminal-candidate-relation-guard
terminal-extension-or-overlap`, including the terminal-extend calibration-bundle
handoff that writes candidate, replacement, and guard outputs together; set the
panel-runner
`--partial-completion-plan-summary-next-branch-read-terminal-candidate-relation-guard any`
for an explicit unguarded calibration handoff.
For the post-read-terminal prefix-graft follow-up, both panel runners can write
the replay plan directly after this recommendation step with
`--post-prefix-graft-variant-plan-out PATH`; the read-terminal base replay
defaults to
`--mintx-component-read-terminal-extend-preset degraded-prefix1-longest-terminal-contained-source`
and can be overridden with `--post-prefix-graft-base-compare-arg "..."`. Add
`--post-prefix-graft-variant-plan-filter-to-partial-completion-plan-recommendations`
or `--post-prefix-graft-variant-plan-recommendation-in PATH` to feed the selected
partial groups into `bench/write_post_prefix_graft_variant_plan.py`; the plan
keeps the partial recommendation's activity, partial-recovery, and
`recall_failure_completion_*` backlog gates while adding the configured
post-prefix graft min-contained/min-replaced activity gate. The runner forwards
`--recommendation-next-stage read_terminal_candidate_recommendations` to that
helper. `bench/summarize_partial_completion_plans.py` now emits
`next_post_prefix_graft_variant_plan_out` plus
`next_post_prefix_graft_variant_plan_panel_args` on terminal-extend
recommendations, so mixed-stage recommendation TSVs remain safe to reuse. It
also emits `next_post_prefix_graft_strict_delta_out` and
`next_post_prefix_graft_replay_panel_args`, pairing the generated
post-prefix compare-variant plan with the same partial recommendation TSV for
the follow-up strict-delta run. The generated replay args set
`--variant-delta-new` and reuse the plan as
`--variant-delta-summary-filter-groups`; the panel runner then infers the
strict-delta compare-variant filter from the plan rows, so multi-row plans stay
candidate-scoped without another copied flag.
`bench/summarize_mintx_run_deltas.py --summary-filter-groups` now accepts those
`recommended=true` rows directly, so the strict no-regression gate can consume
the selected partial-completion subset
without translating it through a report-sum TSV. Both panel runners can also
do this in one pass with
`--variant-delta-filter-to-partial-completion-plan-recommendations`, which makes
the recommendation stage fail-fast and forwards its TSV into the following
strict delta validation. Add
`--variant-delta-require-partial-completion-candidate-delta-gates` to make that
same strict delta command consume the recommendation row's `candidate_delta_gate`
as a group-specific aggregate summary-delta requirement, so a replay must reduce
the selected partial-completion backlog for each recommended group rather than
merely pass no-regression filters or hide a failed group in the aggregate.

Current public quick smoke evidence:

- The partial-completion plan TSV is the handoff point from diagnosis to the next
  mutating sweep: start with rank-1 terminal `extend` rows, then move to
  `extend_then_stitch` and internal `stitch_bridge` rows only after the guard and
  no-regression gates preserve full-containing and uncontained safety.
- `work/real-panel-quick-public-50tx-10k/panel_summary.tsv` uses 50 protein-coding transcripts per species, 10,000 paired fragments, seed `1`, and fresh/degraded scenarios. Median observed fragments per transcript are about `200`, so the full-length metrics are meaningful.
- `work/partial-completion-opportunities-smoke.tsv` and `work/partial-completion-opportunities-smoke.records.tsv` exercise the new `bench/summarize_recall_failures.py --opportunity-out` path on Arabidopsis degraded default per-transcript details from the quick public panel. The unresolved set has `28` hit partials, `24` high-coverage partials, and `12` near-full partials; the suggested completion split is `18` terminal-extend transcripts, `6` terminal-then-stitch/internal stitch-bridge transcripts, `4` low-coverage expansions, and `6` no-hit-k-mer-full cases. This makes the next rescue target explicit: most currently recovered partials need source-side terminal completion first, with a smaller mixed/internal stitch/bridge tail.
- `work/compare-recall-failure-summary-smoke/summary.tsv` exercises the same completion summary through `bench/compare.py --recall-failure-summary auto --recall-failure-opportunity-out auto` on a tiny simulated MinTx component run. It writes `mintx.recall_failures.tsv` and `mintx.partial_completion_opportunities.tsv`, lifts `recall_failure_completion_*` columns into `summary.tsv`, and records `recall_failure_summary_status=ok`; this is the harness path to use before comparing bridge/extend/stitch variants across a panel.
- `work/recall-failure-summary-delta-smoke.tsv` verifies the strict delta gate can consume those raw summary columns: `bench/summarize_mintx_run_deltas.py --summary-metric recall_failure_completion_extend_transcripts --require-aggregate-summary-sum-delta recall_failure_completion_extend_transcripts<=0` emits `summary` source rows plus an `aggregate_summary_sum_delta_requirement` row. Panel runners expose the same gate as `--variant-delta-require-aggregate-summary-sum-delta` and now auto-forward the recall-failure summary/opportunity sidecars whenever that gate references `recall_failure_*`.
- `work/real-panel-quick-public-smoke-exactprune-delta-cycle/exactprune-guarded-degraded-delta.tsv` uses the new strict variant-delta hook on the prepared quick public-simulation smoke, comparing `base` against `guarded` (`--component-prune-exact-delete-preset guarded-isolated`) on degraded Arabidopsis and yeast component outputs. Both evaluated species pass the no-loss gate: mean full recall, coverage, k-mer recall, k-mer precision, uncontained/path-chimeric records, assembly records, and assembly bases are unchanged, and the guarded preset prunes `0` records. The exercised gate in `work/real-panel-quick-public-smoke-exactprune-delta-cycle/exactprune-guarded-degraded-delta-exercised.tsv` adds `--variant-delta-require-new-report-sum component_path_exact_delete_pruned_paths>=1` and fails as intended because the pruned sum remains `0`; `work/real-panel-quick-public-smoke-exactprune-delta-cycle/exactprune-guarded-report-sum-groups-runner.tsv` was produced through `run_real_panel.py --variant-delta-report-sum-groups-out` and confirms every guarded species/scenario group has sum `0`. That makes this no-op safety evidence, not promotion evidence. The broader all-scenario strict gate intentionally fails because yeast fresh has missing eval metrics under this low-recall `large-skew` smoke; use summary filters for evaluated subsets rather than treating missing metrics as success.
- `work/compare-variant-report-sum-gate-cycle/exactprune_variant_summary.tsv` exercises the lighter `bench/summarize_compare_variants.py --require-report-sum` gate on the same quick exact-prune panel summary. The `guarded` variant is rejected with `selection_reason=report_sum_requirement` because `report_component_path_exact_delete_pruned_paths=0>=1`, preventing a no-op candidate from being marked recommended during exploratory ranking. The positive read-terminal smoke in `work/compare-variant-report-sum-gate-cycle/readterm_variant_summary.tsv` uses the preset/manual quick-degraded replay, requires `component_path_read_terminal_extended_paths>=1`, and keeps the exercised `preset` row recommended while preserving zero quality and novel-uncontained deltas versus the manual suffix-source baseline. The runner dry-run smoke under `work/variant-summary-runner-dryrun-cycle.*` confirms that `run_real_panel.py --variant-summary-out` records the matching `summarize_compare_variants.py` command in `panel_commands.tsv`, including the report-sum requirement.
- `work/real-panel-quick-multimin-highlow-reuse/variant_summary.tsv` reuses that quick panel's degraded simulated reads for an explicit `mintx_multimin` high/low comparison on Arabidopsis and yeast. The `low-resource` row is correctly rejected by `quality_loss`: mean full-interval-or-contained recall drops from `0.23` to `0.13` (`-0.10`), while mean wall time, RSS, assembly bases, and retained tool bytes improve to `0.816`, `0.955`, `0.913`, and `0.743` of high-recall. This keeps `high-recall` as the degraded operating point on this quick public-simulation smoke despite the low-resource savings.
- `work/real-panel-quick-native-degraded-recall-kmerclass-reuse/variant_summary.novel.tsv` records the current native single-pass degraded setting with evaluator-level uncontained k-mer classes. `--component-preset degraded-recall` uses `k=25,min_count=3`, large-clean component gates, weak-terminal `degraded-clean` trimming, and disables internal-merge/prefix-graft/suffix-graft/bubble-merge patches. Against the m4 `large-skew` baseline it raises mean full-interval-or-contained recall from `0.26` to `0.37` (`+0.11`), preserves k-mer precision at `1.0`, keeps mean uncontained contigs unchanged at `7.5`, keeps novel-kmer uncontained contigs at `0`, lowers mean wall time to `0.670` of baseline, and keeps RSS at `0.802` of baseline. With `--uncontained-metric eval_uncontained_novel_kmer_contigs --max-uncontained-delta 0`, it is the recommended native degraded operating point on this quick panel. The paired `variant_summary.strict.tsv` still rejects the row because exact-containment uncontained contigs have species max delta `+1`; every uncontained record in this smoke is now labeled truth-kmer-supported, so the novel-kmer split separates likely structural/partial variants from true novel/chimeric sequence.
- `bench/summarize_recall_failures.py` now reports terminal near-miss and truncation counts by left/right/both gap side. The direction-aware quick degraded summary in `work/probe-quick-recall-failures-direction-cycle/summary.tsv` shows the current `degraded-recall` misses are source-side: Arabidopsis has `21/21` terminal truncations and `10/10` near misses on the left gap, and yeast has `20/20` truncations and `11/11` near misses on the left gap. The matching patch reprobe in `work/real-panel-quick-degraded-patch-reprobe-cycle/compare` keeps prefix/suffix-graft and bubble-merge at zero emitted patches, while `internal8` leaves recall unchanged and raises Arabidopsis truth-kmer-supported uncontained records from `12` to `13`. Source-to-sink diagnostics now split terminal support into source and sink edges. The refreshed report check in `work/real-panel-quick-degraded-source-sink-side-cycle/compare` shows Arabidopsis has two envelope-consistent source-to-sink candidates, but `0/2` pass the source-terminal baseline while `1/2` passes the sink-terminal baseline; yeast has no envelope-consistent candidates. Read-terminal preflight diagnostics in `work/real-panel-quick-degraded-readterm-preflight-cycle/compare` show the default `readext012` no-op is not raw-support limited: Arabidopsis has `6` prefix candidates and yeast has `2`, all raw-supported and all novelty-rejected. Setting novelty to `0` accepts the same candidates and extends `2` paths per species (`212` and `3` prefix bases) without changing recall (`0.32`/`0.42`) or k-mer precision (`1.0`), while increasing RSS to `45..48MB`; global novelty relaxation is therefore not the next rescue. The row-level candidate TSV check in `work/real-panel-quick-degraded-readterm-candidate-tsv-cycle/compare` reproduces those default counts as `6` Arabidopsis rows and `2` yeast rows, all `side=prefix`, `raw_status=guaranteed`, `status=novelty_rejected`, support `2`, and conflict `0`. Arabidopsis candidate extensions total `180` bases with novel-kmer fraction `0.000000..0.087683`, while yeast totals `3` bases with fraction `0.002571..0.005391`; a candidate-only CLI smoke writes the same `6` Arabidopsis rows without a component FASTA sidecar and with `0` extended paths. `work/real-panel-quick-degraded-readterm-localnovel-cycle/compare` adds introduced-kmer novelty columns and an opt-in local novelty rescue. The default FASTAs remain byte-identical to the previous candidate-TSV cycle. With `--component-read-terminal-extend-min-local-novel-kmer-fraction 0.6`, Arabidopsis rescues `1/6` prefix candidates, extends `1` path by `77` bases, and yeast rescues `2/2` candidates, extending `2` paths by `3` bases; recall stays `0.32`/`0.42`, k-mer precision stays `1.0`, and novel-kmer uncontained records stay `0`, while RSS rises to about `49MB`. This makes local novelty a useful targeted diagnostic, not a default rescue yet. Existing patch promotion is therefore not the next degraded-recall lever; the next rescue should target left/source-side terminal evidence directly.
- `bench/summarize_read_terminal_candidates.py` summarizes read-terminal candidate TSVs, writes optional candidate FASTA for `bench/evaluate_sim.py`, and joins label-specific per-record truth tables back onto candidate rows. It can also write `--strata-out`, grouped by repeated `--strata-by` fields or by the default `side,status,novelty_status,truth_class`, so prefix/suffix and accepted/rejected candidate classes can be audited without hand-splitting the records table. The quick degraded label pass in `work/real-panel-quick-degraded-readterm-candidate-label-cycle/combined.summary.tsv` shows that the local-novelty accepted rows are truth-supported (`1/1` Arabidopsis and `2/2` yeast), while Arabidopsis still has `2` rejected truth-contained rows plus `3` rejected truth-kmer-supported uncontained rows. The refreshed strata smoke in `work/readterm-candidate-strata-cycle/strata.tsv` makes that split explicit: Arabidopsis has one accepted prefix local-pass truth-supported row, two rejected prefix truth-supported rows, and three rejected prefix truth-uncontained rows; yeast has two accepted prefix local-pass truth-supported rows. This keeps local novelty as a targeted diagnostic and makes the next source-side terminal model a candidate-ranking problem, not a simple novelty-threshold relaxation. When candidate rows already identify partial fragments, add `--recommendation-out` and `--variant-plan-out` to turn the safest source-support or terminal-shared gate into replayable MinTx/compare flags before spending a mutating bridge/extend/stitch sweep.
- Read-terminal candidate TSVs now also report component-level introduced-kmer novelty and same-component containment context, and their row order is stable by record, side, and overlap. The non-mutating replay in `work/real-panel-quick-degraded-readterm-componentctx-cycle/compare` keeps `mintx.fa` and `mintx.component_paths.fa` SHA256-identical to the local-novelty run for both Arabidopsis and yeast. Its labeled summary in `work/real-panel-quick-degraded-readterm-componentctx-cycle/labels/combined.summary.tsv` shows Arabidopsis has component-introduced novelty `0.0` for all `6` candidates, including the accepted truth-contained row and the rejected truth-contained/uncontained rows, while yeast has `1.0` for both accepted truth-contained candidates. This separates recycled same-component source-side terminal evidence from read-only terminal sequence for the next candidate-ranking pass.
- Read-terminal candidate TSVs now append partial shared-context features against other same-component records: max shared candidate fraction, terminal-end shared fraction, and extension shared fraction, plus the corresponding base counts. The non-mutating replay in `work/real-panel-quick-degraded-readterm-sharedctx-cycle/compare` keeps both Arabidopsis and yeast `mintx.fa` / `mintx.component_paths.fa` SHA256-identical to the component-context run. The labeled summary in `work/real-panel-quick-degraded-readterm-sharedctx-cycle/labels/combined.summary.tsv` shows Arabidopsis has extension shared fraction `1.0` for all `6` candidates, max shared fraction `0.570600..0.631692`, and terminal shared fraction `0.064240..0.154739`, while yeast has `0.0` for all three shared fractions and component-introduced novelty `1.0` for both accepted truth-contained rows. The paired Arabidopsis rows show the same shared-context pattern for truth-contained and truth-kmer-supported uncontained candidates, so these features are useful ranking context but not a standalone promotion gate.
- Read-terminal candidate TSVs now append source-record evidence columns for the record being extended: source length, unitigs/parts/anchor parts, bridge and graph-fill edge counts, graph-fill fraction, min bridge support, bridge support sum, and mean coverage. The non-mutating replay in `work/real-panel-quick-degraded-readterm-sourcectx-cycle/compare` keeps both species' `mintx.fa` and `mintx.component_paths.fa` SHA256-identical to the shared-context run. The labeled rows in `work/real-panel-quick-degraded-readterm-sourcectx-cycle/labels/combined.records.tsv` show the Arabidopsis truth-contained source (`record_idx=43`) has stronger source evidence (`min_bridge_support=34`, `bridge_support_sum=183`, `source_mean_cov=44.304444`) than the paired truth-kmer-supported uncontained source (`record_idx=44`, `25`, `149`, `41.857778`), while yeast's two accepted truth-contained singleton sources have no bridge edges and mean coverage `71.456359` / `75.425134`. This makes source evidence a plausible next rank feature to combine with local novelty, not a standalone rule yet.
- Read-terminal local novelty rescue can now be source-qualified with `--component-read-terminal-extend-min-source-bridge-support-sum` and/or `--component-read-terminal-extend-min-source-mean-cov`; `bench/compare.py` forwards these as `--mintx-component-read-terminal-extend-min-source-*`, reports count `source_local_pass` candidates, and `bench/summarize_read_terminal_candidates.py` counts source-local truth support separately. The quick degraded smoke `work/real-panel-quick-degraded-readterm-sourcegate-cycle/compare` uses `min_local=0.55` plus `min_source_mean_cov=44`: Arabidopsis has `2/6` source-local accepted candidates and yeast has `2/2`; the joined labels in `work/real-panel-quick-degraded-readterm-sourcegate-cycle/labels/combined.records.tsv` show all four source-local accepted rows are truth-supported/truth-contained and `0` accepted rows are truth-uncontained. The resulting `mintx.fa` / `mintx.component_paths.fa` SHA256 values remain identical to the source-context replay (`15dae8ab...` / `e6fc6546...` for Arabidopsis and `b88df979...` / `eed5c203...` for yeast), so this is a safer ranking/guard primitive rather than a recall-improving promotion on the two-species quick panel.
- `--component-read-terminal-applied` now records the read-terminal extension steps that are actually applied to final component records, while `bench/compare.py --mintx-component-read-terminal-applied auto` writes `<tool>.component_read_terminal_applied.tsv` next to the assembly. The quick source-gated replay in `work/real-panel-quick-degraded-readterm-applied-cycle/compare` is non-mutating: Arabidopsis remains at full-interval-or-contained recall `0.32`, full-transcript k-mer recall `0.56`, k-mer precision `1.0`, `1` extended path, and `77` prefix bases; yeast remains at recall `0.42`, k-mer recall `0.42`, precision `1.0`, `2` extended paths, and `3` prefix bases. The final FASTA SHA256 values are still identical to the source-gated/source-context run (`15dae8ab...` / `e6fc6546...` for Arabidopsis and `b88df979...` / `eed5c203...` for yeast). The applied TSV exposes why the one-shot preflight rows were not enough: the Arabidopsis 77 bp rescue is three source-local prefix iterations on the same source record (`30`, `25`, and `22` bases with overlaps `70`, `75`, and `78`, source mean coverage `44.304444`, and bridge support sum `183`), while yeast applies two bridge-free high-coverage prefix steps (`1` and `2` bases, mean coverages `71.456359` and `75.425134`). This gives the next selector the replacement-aware sequence-after evidence needed to explain why truth-supported terminal additions have not yet lifted full recall.
- `bench/summarize_read_terminal_applied.py` now converts applied read-terminal rows into per-step FASTA records, rejoins `bench/evaluate_sim.py --per-record-out` labels, and summarizes intermediate versus final applied-step truth effects. The quick label pass in `work/real-panel-quick-degraded-readterm-applied-label-cycle/labels/combined.applied.summary.tsv` shows all applied steps are truth-contained with `0` novel k-mers, but none contains a full truth transcript. Arabidopsis improves the same transcript's k-mer coverage across the three steps from `0.540476` to `0.596429` (`+0.055952`) and stops as a truth-contained fragment; yeast final steps are also truth-contained fragments with coverage `0.960494` and `0.981481`. This explains the unchanged full recall and makes the next read-terminal selector target longer source-side completion or component replacement, not merely safer short terminal additions.
- The same applied-step summarizer now accepts repeated `--truth LABEL=truth.fa` references and annotates exact truth hit coordinates plus left/right terminal gaps for each applied `sequence_after` record. The gap replay in `work/real-panel-quick-degraded-readterm-applied-gap-cycle/labels/combined.applied.summary.tsv` shows the Arabidopsis final applied record maps to `AT4G16955.1:352-891` of a `902` bp truth transcript, leaving `352` bp on the left and `11` bp on the right after the three source-local prefix steps. Yeast's two final applied records are much closer but still not full-containing: both are missing `2` bp on the left and `5` / `14` bp on the right. This reframes the next rescue as a full-containing completion problem with residual right-end cleanup, not just more left-prefix acceptance.
- `--component-read-terminal-extend-suffix-max-add-per-side` now caps suffix-side read-terminal additions independently from the normal per-side extension cap, and `bench/compare.py` forwards it as `--mintx-component-read-terminal-extend-suffix-max-add-per-side`. The quick degraded cap sweep in `work/real-panel-quick-degraded-readterm-suffixcap-cycle/compare` keeps full-interval-or-contained recall unchanged (`0.32` Arabidopsis, `0.42` yeast), k-mer precision `1.0`, and novel-kmer uncontained records `0` for both cap16 and cap8. The cap does reduce suffix work: Arabidopsis suffix bases/steps drop from uncapped `213/107` to `171/90` at cap16 and `111/62` at cap8, while yeast drops from `113/83` to `113/83` at cap16 and `81/63` at cap8. Applied truth labels show cap16 still leaves `7/16` Arabidopsis final applied records truth-uncontained, so this is a diagnostic/calibration control rather than a preset promotion.
- Applied read-terminal TSVs now also report component-level introduced novelty plus same-component containment/shared context for every `sequence_after` record, and `bench/summarize_read_terminal_applied.py` lifts the final-step context into summary TSVs. The non-mutating replay in `work/real-panel-quick-degraded-readterm-appliedctx-cycle/compare` keeps every cap16/cap8 component-path FASTA SHA256-identical to the suffix-cap cycle. The component-path metrics are unchanged (`0.32` Arabidopsis recall, `0.42` yeast recall, k-mer precision `1.0`, novel-kmer uncontained `0`), while the new truth join in `work/real-panel-quick-degraded-readterm-appliedctx-cycle/labels` shows no final applied row is contained by another same-component record. Arabidopsis cap16 still has `7/16` truth-uncontained final rows; their median `sequence_after_max_same_component_shared_fraction` is higher than truth-supported finals (`0.793893` vs `0.518851`), but terminal shared fraction stays near zero (`0.004029` vs `0.002992`) and extension shared fraction is `1.0` for both groups. Therefore suffix safety needs a sequence-after replacement/ambiguity model, not an extension-shared or containment-only gate.
- `--component-read-terminal-extend-suffix-max-same-component-shared-fraction` is now an opt-in suffix apply-time gate, forwarded by `bench/compare.py` as `--mintx-component-read-terminal-extend-suffix-max-same-component-shared-fraction`, with report counter `component_path_read_terminal_suffix_same_component_shared_rejected_extensions`. The quick degraded cap16/source-local replay in `work/real-panel-quick-degraded-readterm-sharedgate-cycle/sharedgate_vs_cap16.tsv` tests threshold `0.90`: Arabidopsis rejects `3` suffix extensions, cuts suffix bases/steps from `171/90` to `146/81`, preserves full-interval-or-contained recall `0.32`, k-mer precision `1.0`, and `0` novel-kmer uncontained records, and reduces final applied truth-uncontained rows from `7` to `4` while preserving `9` truth-supported finals. Yeast is unchanged and rejects `0` suffixes. This is useful suffix safety calibration, but still not a recall-improving preset.
- `--component-read-terminal-extend-suffix-min-source-bridge-support-sum` and `--component-read-terminal-extend-suffix-min-source-mean-cov` now override the local-novelty source gate on suffix candidates only; negative values reuse the global read-terminal source gate, and `0` disables the suffix-side gate. `bench/compare.py` forwards the matching `--mintx-component-read-terminal-extend-suffix-min-source-*` options using `--flag=value` form so default negative values round-trip through clap. The quick degraded replay in `work/real-panel-quick-degraded-readterm-suffixsource-cycle/suffix_source_override_vs_sharedgate.tsv` keeps the prefix source mean gate at `44` while setting suffix source mean coverage to `0`: yeast full-interval-or-contained recall improves from `0.42` to `0.44`, precision stays `1.0`, novel-kmer uncontained stays `0`, suffix bases/steps rise from `113/83` to `293/117`, and final applied rows are `31/31` truth-contained. Arabidopsis full recall remains `0.32`, mean transcript k-mer coverage improves slightly (`0.880182` to `0.881073`), precision and novel-kmer uncontained stay unchanged, and applied labels show `18/25` final rows truth-contained plus `7/25` truth-kmer-supported uncontained. This is the first suffix-source read-terminal knob in this line with a quick-panel recall gain, but it still needs broader-panel safety before promotion.
- `--component-read-terminal-extend-preset degraded-suffix-source` now names that exact quick degraded suffix-source profile so validation runs no longer need the full hand-entered knob list. The preset enables read-terminal extension, uses `direction=both`, local novelty `0.55`, prefix source mean coverage `44`, suffix source mean coverage `0`, suffix add cap `16`, and suffix same-component shared fraction `0.90`; `bench/compare.py` forwards it as `--mintx-component-read-terminal-extend-preset`, and reports expose `component_read_terminal_extend_preset`. The replay in `work/real-panel-quick-degraded-readterm-preset-cycle/preset_vs_manual.tsv` confirms the preset reproduces the manual suffix-source FASTA checksums on both quick degraded species, with the same metrics: Arabidopsis recall `0.32`, k-mer precision `1.0`, `0` novel-kmer uncontained records, and yeast recall `0.44` with the same precision and uncontained safety.
- `--component-read-terminal-extend-singleton-require-source-local` is now an opt-in guard for support-1 read-terminal candidates: a singleton extension must pass the effective source-local gate for its side even when the global novelty fraction passes. The guard is reported in both top-level and component-path reports, and rejected singleton candidates are surfaced as `singleton_source_rejected` in preflight diagnostics. `--component-read-terminal-extend-preset degraded-prefix1-longest-source` packages the current guarded prefix-support-1 source-side probe by building on `degraded-suffix-source`, forcing `longest` selection, setting prefix support to `1`, and enabling the singleton source-local guard. In `work/real-panel-quick-degraded-readterm-prefix1-guard-preset-cycle/`, it improves Arabidopsis full-interval-or-contained recall from `0.32` to `0.38` while yeast stays `0.44`; k-mer precision remains `1.0`, exact uncontained counts do not increase, and applied labels show `0` final novel-kmer rows. The broader seed2 core smoke in `work/real-panel-core-seed2-readterm-prefix1-guard-preset-cycle/` is mixed: mouse improves `0.12 -> 0.14`, Arabidopsis regresses `0.34 -> 0.32`, mean full recall stays `0.215`, exact uncontained mean rises from `10.0` to `10.75`, and mean seconds rise to `2.28x`. Quick/core cap probes in `work/real-panel-quick-degraded-readterm-prefix1-guard-cap-probe-cycle/` and `work/real-panel-core-seed2-readterm-prefix1-guard-cap-probe-cycle/` do not rescue the core regression, so this remains an opt-in recall probe rather than a default or broad preset promotion.
- `--component-read-terminal-extend-preset degraded-prefix1-partial-shared-contained-source` adds the same contained-record guard shape to the partial-shared source-side probe. The quick degraded component-path smoke in `work/readterm-prefix1-partial-shared-contained-preset-cycle/` rejects every read-terminal extension, keeps k-mer precision `1.0`, `0` novel-kmer uncontained records, and exact uncontained mean `7.5`, but lowers full/contained recall to `0.37`; use it as a strict diagnostic rather than a replay default.
- `--component-read-terminal-extend-preset degraded-prefix1-partial-shared-prefix-shared-source` packages the partial-shared source-side probe with prefix max same-component shared fraction `0.60`. In `work/readterm-prefix1-partial-shared-prefixshared-preset-cycle/`, it keeps mean full/contained recall `0.40`, full-transcript k-mer recall `0.53`, k-mer precision `1.0`, and `0` novel-kmer uncontained records versus the unguarded partial-shared source probe, while lowering read-terminal steps from `55.5` to `47` and prefix added bases from `602.5` to `377.5`; broader replay still needs partial-inclusive gates because interval-covered-75 recall remains `0.65`.
- `--component-read-terminal-extend-preset degraded-prefix1-partial-shared-prefix-shared-increase-source` packages the same partial-shared source-side probe with prefix max same-component shared-fraction increase `0.05`. In `work/readterm-prefix1-partial-shared-prefixincrease05-preset-cycle/`, it preserves mean full/contained recall `0.40`, full-transcript k-mer recall `0.53`, k-mer precision `1.0`, and `0` novel-kmer uncontained records, but rejects `0` prefix steps and returns to the unguarded prefix-added-base load. A stricter `0.02` probe in `work/readterm-prefix1-partial-shared-prefixincrease-preset-cycle/` rejected one Arabidopsis prefix step and lowered mean full/contained recall to `0.39`, so the increase guard is too coarse here without a row-level retention model.
- `--component-read-terminal-extend-preset degraded-prefix1-longest-contained-source` is the contained-record guarded replay form of that prefix1/longest source-side probe. It adds prefix/suffix min-contained-record requirements of `1`, so a partial-completion sweep can ask for terminal extension only when the resulting record absorbs another already recovered same-component partial. Treat it as an opt-in bridge/extend/stitch planning preset until strict panel deltas show backlog reduction without uncontained or precision loss.
- `--component-read-terminal-extend-preset degraded-prefix1-longest-terminal-contained-source` layers the native max-shared path-relation guard onto the contained replay by setting `terminal-extension-or-overlap`. Use it for the first guarded partial-recovery replay when existing diagnostics show internal same-end alternatives dominate candidate mates; it keeps bridge/stitch candidates out of the mutating path until the extension also has terminal source/mate relation evidence.
- Candidate-summary replay rows can now emit that relation-guarded form directly with `--recommendation-require-max-shared-path-relation terminal-extension-or-overlap`; panel-level dry-runs should use the forwarded `--mintx-component-read-terminal-candidate-summary-recommendation-require-max-shared-path-relation` knob so the generated compare-variant plan is already guarded.
- `--component-read-terminal-extend-prefix-max-same-component-shared-fraction` is now the prefix-side apply-time counterpart to the suffix sequence-after shared guard, with report counter `component_path_read_terminal_prefix_same_component_shared_rejected_extensions`. Prefix thresholds can be layered on named read-terminal presets; `work/readterm-prefix-shared-preset-override-smoke` confirms `degraded-prefix1-longest-source` plus threshold `0.6` records the threshold and rejects `12` Arabidopsis prefix extensions. On the quick seed1 panel in `work/real-panel-quick-degraded-readterm-prefix-sharedgate-manual-cycle/`, threshold `0.6` preserves mean full-interval-or-contained recall `0.41`, k-mer precision `1.0`, and uncontained counts, while cutting Arabidopsis prefix bases/steps from `1097/55` to `647/40`. The core seed2 sweeps reject promotion: threshold `0.6` lowers mean recall `0.215 -> 0.205` despite reducing mean uncontained `10.75 -> 10.0`; threshold `0.8` preserves mean recall but loses mouse recall `0.14 -> 0.10` and full-kmer recall `0.665 -> 0.635`; threshold `0.9` still loses mouse recall `0.14 -> 0.12` without uncontained gain. This is useful ambiguity calibration, but not a preset.
- `--component-read-terminal-extend-prefix-max-same-component-shared-fraction-increase` and the suffix counterpart now reject only read-terminal steps whose `sequence_after` max same-component shared fraction rises by more than the threshold relative to the source-before sequence. `bench/compare.py`, `bench/matrix.py`, `bench/run_real_panel.py`, and `bench/run_real_read_panel.py` forward the matching options, reports include side-specific `component_path_read_terminal_*_same_component_shared_increase_rejected_extensions` counters, and applied TSV rows include `source_max_same_component_shared_fraction` plus `sequence_after_max_same_component_shared_fraction_increase`. In `work/readterm-shared-increase-cycle/`, the quick seed1 `0.01` probe preserves Arabidopsis/yeast full-kmer recall (`0.64`/`0.42`), k-mer precision `1.0`, and uncontained counts while rejecting only one Arabidopsis prefix step and reducing Arabidopsis prefix bases `1097 -> 992`. Core seed2 keeps mean full-kmer recall `0.665`, mean k-mer precision `1.0`, and mean uncontained `10.75` while rejecting `3` prefix steps across human/Arabidopsis and none on mouse/yeast. The non-mutating applied-summary smoke shows Arabidopsis final source-before max shared median `0.507015`, sequence-after median `0.505120`, and increase median `0.0`; this confirms absolute high sharing mostly reflects pre-existing component alternatives, so increase is a diagnostic/safety feature rather than a recall preset.
- `--component-read-terminal-extend-prefix-max-terminal-same-component-shared-fraction` and the suffix counterpart are narrower apply-time gates for the terminal-shared context already emitted in candidate/applied TSVs. They reject only when the extended terminal end is already represented in another same-component record above the threshold, report side-specific `component_path_read_terminal_*_terminal_same_component_shared_rejected_extensions`, and are forwarded by `bench/compare.py`, `bench/matrix.py`, `bench/run_real_panel.py`, and `bench/run_real_read_panel.py`. This keeps the source-side partial-completion sweep focused on duplicated terminal evidence instead of rejecting records solely because their internal sequence has high same-component sharing.
- Arabidopsis fresh, direct MinTx component output with the default preset records `0.62` full transcript recall, `0.96` full transcript k-mer recall, `0.8667` gene full recall, `0.7827` copy-specific k-mer recall, `0.536s`, and about `18.8MB` RSS. The adaptive compact path row records higher k-mer completeness (`1.0`) but lower exact full recall (`0.36`), indicating fragmented or misjoined segment coverage rather than missing sequence.
- Arabidopsis degraded drops exact direct recall to `0.28`; adaptive recovers more exact full transcripts (`0.42`) and much higher k-mer coverage (`0.9739` fragment-weighted mean transcript k-mer coverage), but still leaves many full-kmer-not-full interval misses.
- Yeast fresh is easier for direct component output (`0.88` exact full recall, `0.84` full k-mer recall). Yeast degraded again favors adaptive for exact recall (`0.60` vs `0.38`) and k-mer coverage (`0.9492` fragment-weighted mean transcript k-mer coverage).
- The Arabidopsis fresh adaptive diagnostic `work/real-panel-quick-public-50tx-10k/diag-arabidopsis-fresh-adaptive-segment.tsv` shows all `32` full-kmer-not-full misses are long-segment-cover cases with segment coverage at least `0.9213` and median `0.9984`. Only `8` have exact/contained boundary chains; most boundary chains are uncontained, so the next solver work should focus on stricter evidence-ranked segment/boundary joins rather than broad k-mer recovery.
- The first Rust boundary-join public-panel pilot allows components with no long-pair median when `--component-boundary-join-min-long-pair-fraction 0.0`, which makes the truth-supported Arabidopsis fresh join reachable. However, the current selector/containment phase still emits `0` accepted patch paths in the tested rescue sweeps (`5` patch candidates, `4` non-containment rejected paths). `mintx assemble --component-boundary-join-candidates PATH` now writes the evaluated boundary-join candidate FASTA with `accepted`, `rescued`, `no_containment_rejected`, `selection_rejected`, and `fit_rejected` status labels plus fitted local `abundance_fraction`; `bench/compare.py --mintx-component-boundary-join-candidates auto` forwards it to the comparison outdir. `--component-boundary-join-min-local-fit-abundance-fraction` can now reject low-abundance boundary candidates without changing the default, and `bench/summarize_boundary_join_candidates.py` turns candidate FASTAs into abundance-threshold retention/drop sweeps for calibration, optionally joined to simulated-truth per-record labels. `bench/compare.py --mintx-component-boundary-join-candidate-sweep` and `bench/matrix.py --component-boundary-join-candidate-sweep` now run that sweep automatically, write parsed per-candidate records TSVs, and lift the active gate-threshold counts into summary TSVs; when `--truth` is available, they also evaluate the candidate FASTA and report truth-supported versus uncontained retention. `bench/aggregate_boundary_join_candidate_sweeps.py --recommend` aggregates those sweep TSVs across seeds or compare runs, can group compare-summary rows by metadata columns, and ranks abundance thresholds under retention constraints, while `bench/analyze_boundary_join_candidate_records.py` reads the parsed records to compare single or compound score/abundance/support gates by status/truth strata and can write a `--recommend-out` TSV that marks the highest-ranked passing gate per label. Together these keep the next boundary-join iteration calibration-first before promoting this path beyond diagnostics.

- Boundary-join candidate sweep aggregation can now require repeated evidence
  before a partial-completion `stitch_bridge` handoff is replayed. Use
  `--boundary-join-candidate-sweeps-min-runs` and
  `--boundary-join-candidate-sweeps-min-input-rows` on either panel runner to
  reject one-off threshold rows while keeping them visible in the aggregate;
  rejected rows do not emit replay fields in the variant plan.
- The same panel-runner handoff now forwards the consolidating subset floors:
  `--boundary-join-candidate-sweeps-min-consolidating-records`,
  `--boundary-join-candidate-sweeps-min-kept-consolidating-records`, and
  `--boundary-join-candidate-sweeps-min-truth-supported-consolidating-records`.
  Use these with partial-completion filters when a boundary replay must show
  retained candidates that absorb already emitted same-component partials, not
  just generic boundary records.

### Real RNA-Seq Reads Against GENCODE/Ensembl Truth

`bench/run_real_read_panel.py` evaluates the practical setting where reads are real public RNA-seq runs rather than simulated fragments:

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

The runner prepares a GENCODE or Ensembl transcript reference, fetches a same-species paired FASTQ subset through ENA using `bench/prepare_public_reads.py`, runs `bench/compare.py` with the reference FASTA as `--truth`, and writes `real_read_manifest.tsv`, `real_read_commands.tsv`, and `real_read_summary.tsv`. The built-in `quick` panel uses public human (`DRR001624`) and Arabidopsis (`DRR016127`) RNA-seq runs; `public-eukaryote` adds zebrafish (`DRR067136`). The ENA scientific name is checked against the configured reference species to avoid accidental cross-species comparisons. `--compare-variant` works here as it does for simulated panels, allowing high-recall and low-resource MinTx wrappers to be compared on identical public or local read subsets. Add `--variant-summary-out PATH` to run the compare-variant summarizer immediately after `real_read_summary.tsv`, with the same `--variant-summary-baseline`, threshold, metric, and `--variant-summary-require-report-sum` options used by simulated panels. `--bowtie2` and `--bowtie2-build` are forwarded when `--read-remap` is enabled, so real-read panel command logs remain reproducible even when the benchmark conda environment is not active. `--compare-only` now validates that the prepared reads and `real_transcripts.fa` exist before invoking `bench/compare.py`, so a fresh or wrong outdir fails with an explicit missing-input message.

Custom rows can be supplied with `--panel none --sample-tsv samples.tsv`:

```text
label	provider	division	species	scientific_name	accession	left	right	transcript_fasta	expression_gct	expression_tissue	include_biotype	max_transcripts
human-local-gtex	gencode	vertebrates	human	Homo sapiens		/path/gtex_1.fq.gz	/path/gtex_2.fq.gz		/path/gtex.gct	Whole Blood	protein_coding	5000
arabidopsis-auto	ensembl	plants	arabidopsis_thaliana	Arabidopsis thaliana	DRR016127						protein_coding	5000
```

For blank `accession` and no local reads, pass `--discover-accessions` to query ENA for paired public RNA-seq runs by `scientific_name`. This is useful for broad Ensembl species sweeps, but fixed accessions are preferred for reproducible published comparisons. GTEx processed expression matrices can be used as reference weights through `--expression-gct --expression-tissue`; raw GTEx sequencing reads are not assumed to be openly downloadable, so authorized GTEx FASTQs should be passed via local `left`/`right`.

Interpretation is stricter than simulated panels: a real tissue or condition expresses only a subset of the reference transcriptome, so full-reference recall is a reference-coverage diagnostic rather than a fair transcript-by-transcript sensitivity estimate. When the prepared truth carries expression weights, `bench/evaluate_sim.py` also reports `expression_weighted_*` recall and coverage metrics; use these with expression-filtered/custom references, per-transcript output, and `--read-remap` when comparing assemblers on real reads.

## Per-Cycle Performance Tables

Use `bench/summarize_cycle_performance.py` when a development cycle needs the
current metrics shown beside previous cycle-numbered snapshots:

```bash
python3 bench/summarize_cycle_performance.py \
  --snapshot "Cycle 35=work/cycle35/leaderboard.tsv" \
  --snapshot "Cycle 44=work/cycle44/leaderboard.tsv" \
  --snapshot "Cycle 45=work/cycle45/leaderboard.tsv" \
  --tool-label mintx \
  --out work/cycle-current/performance.tsv \
  --markdown-out work/cycle-current/performance.md
```

The inputs can be raw compare/panel summaries or tool leaderboards. The helper
matches rows by `tool_label`, falls back to `tool`, averages repeated rows
within each snapshot, and writes current, previous, baseline-cycle, delta, and
ratio columns. The Markdown output is intended for the short table pasted into
the cycle report, while the TSV keeps raw numeric values for later aggregation.
Use explicit labels such as `Cycle 45`; performance reports should keep those
cycle numbers in the table headers instead of using relative headers such as
`current` or `ten cycles ago`.

## Optional Tool Environment

The comparison tools are available from Bioconda on supported platforms. A starter environment is provided at `bench/environment.yml`:

```bash
mamba env create -f bench/environment.yml
# or: conda env create -f bench/environment.yml
conda activate mintx-bench
```

The package names used there are `trinity`, `spades` for `rnaspades.py`, `rnabloom`, and `bowtie2` for optional read-remapping metrics. When the environment is installed but not activated, pass explicit remap tool paths to `bench/compare.py`, for example `--bowtie2 /path/to/env/bin/bowtie2 --bowtie2-build /path/to/env/bin/bowtie2-build`; these paths are recorded in `remap_bowtie2`, `remap_bowtie2_build`, and the remap command columns.
On this macOS conda setup, Bioconda currently resolves Trinity with Salmon 2.x, whose command-line interface is incompatible with Trinity 2.15's final abundance-filtering step. `bench/compare.py` therefore passes `--no_salmon` to Trinity by default; use `--no-trinity-no-salmon` only with a compatible Salmon/Trinity pairing.
`TransLiG` is not consistently available from the current conda channels on this machine's platform. If a native build is available, pass it with `--translig-bin /path/to/TransLiG`; `bench/compare.py` now calls the native TransLiG CLI as `-s fq -p pair -l LEFT -r RIGHT` or `-p single -u READS`, and forwards `--translig-extra` for options such as strand mode or gap length. A container fallback is provided for reproducible local comparisons:

```bash
docker build -t mintx-translig:1.3 -f bench/containers/translig/Dockerfile .

python3 bench/compare.py \
  --left work/smoke_1.fq \
  --right work/smoke_2.fq \
  --outdir work/compare-translig-container \
  --tools translig \
  --translig-bin bench/run_translig_container.sh \
  --translig-extra "-m RF -g 260" \
  --check-tools-only
```

The wrapper also works with Podman by setting `MINTX_CONTAINER_ENGINE=podman`, and uses `MINTX_TRANSLIG_IMAGE` to override the image tag. Run it from the project root, or another directory that contains all input and output paths, because the wrapper mounts the current working directory as `/work` inside the container.

To check the comparison environment without running any assembler, use:

```bash
python3 bench/compare.py \
  --left work/isoform-smoke/iso_1.fq \
  --right work/isoform-smoke/iso_2.fq \
  --outdir work/compare-check-tools \
  --mintx-bin target/release/mintx \
  --tools mintx,mintx_adaptive,mintx_multimin,mintx_readext,rnaspades,trinity,rnabloom,translig \
  --check-tools-only
```

Use `--tools` to restrict a check or comparison to a comma-separated subset, for example `--tools mintx,rnabloom`. `mintx_adaptive` runs `bench/run_mintx_adaptive.py`, which profiles k-mer retention with `mintx assemble --profile-only`, then chooses between the low-depth component setting and the public-remap path-fill setting; its wall time and peak RSS are measured outside the wrapper, so the preflight cost is included. `mintx_multimin` runs `bench/run_mintx_multimin.py`, an experimental degraded-RNA wrapper that executes MinTx at several k31 min-counts, exact-deduplicates component FASTAs, applies a merge minimum length, optionally drops strictly contained records, then trims weak terminal k-mer runs using a target-only read-kmer counter before writing `mintx_multimin.fa`; it also writes `mintx_multimin.contribution.tsv` and `report_multimin_*_by_count` fields so each min-count's input, filtered, trimmed, and retained output records can be audited. `mintx_readext` runs `bench/run_mintx_readext.py`, the original Python degraded-RNA wrapper that post-extends component-path prefixes with exact read-overlap overhangs guarded by raw read k-mer counts; it now also forwards suffix-specific support, suffix-add caps, and global novelty-fraction guards (`--mintx-readext-suffix-min-support`, `--mintx-readext-suffix-max-add-per-side`, `--mintx-readext-min-novel-kmer-fraction`). It writes `mintx_readext.fa` plus `report_read_terminal_extend_*` fields and remains a reference/prototype path now that native MinTx exposes the rescue directly. `--mintx-multimin-counts-preset high-recall` maps to `m3,m4,m5,m6`, `low-resource` maps to the current candidate `m4,m5,m6`, and `manual` preserves explicit `--mintx-multimin-counts`; `--mintx-multimin-merge-min-len`, `--mintx-multimin-terminal-trim-*`, `--mintx-multimin-jobs`, and `--mintx-multimin-component-preset` tune the remaining wrapper behavior. `bench/probe_mintx_multimin_subsets.py` repeatedly invokes the same compare path for generated or explicit count subsets, writes `subset_summary.tsv` with full-subset deltas and time/RSS ratios, and supports `--reuse-existing` so partially completed subset sweeps can be extended without rerunning finished subsets. `bench/summarize_mintx_multimin_subsets.py` aggregates multiple `subset_summary.tsv` files, ranks threshold-passing subsets by time/RSS, marks whether each subset stays within configured recall, precision, and uncontained-contig loss bounds across all supplied runs, and writes `selection_rank`, `recommended`, `selection_status`, and `selection_reason` so the full high-recall subset remains a reference while the best non-full low-resource candidate is explicit. Native MinTx component tuning bundles can be selected as `--component-preset` in `bench/matrix.py` and `--mintx-component-preset` in `bench/compare.py`, with `large-clean`, `large-recall`, `large-skew`, `large-degraded`, and `auto-degraded` matching the documented simulation sweeps. Native component-path weak-terminal trimming is exposed through `mintx assemble --component-terminal-trim-weak-kmers` and forwarded by `bench/compare.py`/`bench/run_mintx_adaptive.py` as `--mintx-component-terminal-trim-*`; unlike `mintx_multimin`'s post-merge FASTQ recount, it uses the in-memory solid k-mer table, defaults to an 8 bp base-loss cap, and reports `component_path_terminal_trim_*` fields. Native read-supported terminal rescue is exposed through `mintx assemble --component-read-terminal-extend` and forwarded by `bench/compare.py` as `--mintx-component-read-terminal-extend` plus the matching `--mintx-component-read-terminal-extend-*` knobs, including suffix-only source-local override controls `--mintx-component-read-terminal-extend-suffix-min-source-bridge-support-sum`, `--mintx-component-read-terminal-extend-suffix-min-source-mean-cov`, accepted-candidate selector `--mintx-component-read-terminal-extend-select overlap|longest|partial-containing|partial-shared`, singleton guard `--mintx-component-read-terminal-extend-singleton-require-source-local`, prefix/suffix sequence-after shared guards `--mintx-component-read-terminal-extend-prefix-max-same-component-shared-fraction` and `--mintx-component-read-terminal-extend-suffix-max-same-component-shared-fraction`, increase guards `--mintx-component-read-terminal-extend-prefix-max-same-component-shared-fraction-increase` and `--mintx-component-read-terminal-extend-suffix-max-same-component-shared-fraction-increase`, terminal-shared guards `--mintx-component-read-terminal-extend-prefix-max-terminal-same-component-shared-fraction` and `--mintx-component-read-terminal-extend-suffix-max-terminal-same-component-shared-fraction`, path-relation guard `--mintx-component-read-terminal-extend-require-max-shared-path-relation`, applied-row summary bundle `--mintx-component-read-terminal-applied-summary auto` with representative row selection through `--mintx-component-read-terminal-applied-summary-guard`, post-read-terminal prefix-graft diagnostics `--mintx-component-read-terminal-post-prefix-graft-min-anchor-bases`, `--mintx-component-read-terminal-post-prefix-graft-min-added-bases`, `--mintx-component-read-terminal-post-prefix-graft-max-patches`, and `--mintx-component-read-terminal-post-prefix-graft-min-replaced-sources`, and named quick profiles `--mintx-component-read-terminal-extend-preset degraded-suffix-source`, `--mintx-component-read-terminal-extend-preset degraded-prefix1-longest-source`, `--mintx-component-read-terminal-extend-preset degraded-prefix1-partial-shared-source`, `--mintx-component-read-terminal-extend-preset degraded-prefix1-partial-shared-prefix-shared-source`, and `--mintx-component-read-terminal-extend-preset degraded-prefix1-partial-shared-prefix-shared-increase-source`; `--mintx-component-read-terminal-extend-direction prefix|suffix|both` controls which termini are tested. The applied summary flag enables `--component-read-terminal-applied` automatically when needed, writes summary/records/FASTA/replacement/mate/relation/guard TSVs next to the MinTx run, evaluates applied `sequence_after` records when `--truth` is present, and copies the selected guard row into `summary.tsv` for panel aggregation. The native implementation rereads the oriented FASTQs, uses read terminal-anchor indexes plus raw read k-mer counts, and reports `component_path_read_terminal_*` fields. The named `--component-terminal-trim-preset degraded-clean` and matching `--mintx-component-terminal-trim-preset degraded-clean` wrapper option apply the current calibrated cleanup candidate (`scan=64,min-run=2,count-slack=0,max-bases=16`) while keeping the default path manual. `auto-degraded` runs an internal `k=25,min_count=2` preflight and switches to `degraded-recall` when mean read length is at least `95` and the preflight solid/distinct ratio is at least `0.15`; the report records `component_auto_degraded_*` fields for reproducibility. The default adaptive wrapper selector remains `public`, but `--mintx-adaptive-selector-mode auto` exposes the same degraded component variant for comparison workflows that already use `mintx_adaptive`; `--mintx-adaptive-selector-mode degraded` forces that variant. The comparison harness forwards `--mintx-revcomp-left/--mintx-revcomp-right` into the adaptive, multimin, and readext wrappers, which is required for orientation-correct synthetic paired-end comparisons. Use `--threads N` to fix the thread count passed to Trinity, rnaSPAdes, RNA-Bloom, and optional read remapping; `--rnaspades-memory-gb` and `--trinity-max-memory` fix their memory ceilings. The harness also sanitizes Python environment leakage for external tools (`PYTHONNOUSERSITE=1`, no inherited `PYTHONPATH`/`PYTHONHOME`, and active conda `bin` first on `PATH`) so Trinity's Python helper scripts do not pick up user-site packages. Use `--repeats N` for full comparison runs when timing noise matters; repeated runs write per-replicate outputs under `rep1/`, `rep2/`, and so on, keep every replicate in `summary.tsv`, and add a tool-level `summary.aggregate.tsv` with mean, standard deviation, min, max, count columns for numeric metrics, plus representative adaptive selector/variant columns when present. Each run records final assembler output footprint in `tool_output_bytes` and `tool_output_files`; this is not a sampled peak temporary-disk metric, but it keeps retained work/output bloat visible across tools. Every successful assembly gets truth-free FASTA stats in `assembly_file_bytes`, `assembly_records`, `assembly_bases`, `assembly_unique_sequences`, exact duplicate counts, strict longer-record containment counts, nonredundant record/base counts, redundant fractions, `assembly_n50`, `assembly_l50`, `assembly_n90`, `assembly_l90`, `assembly_max_len`, `assembly_mean_len`, and `assembly_gc_fraction`. Add `--read-remap` to map the input reads back to each successful assembly with Bowtie2; this is a truth-free public-dataset metric and records `remap_status`, `remap_seconds`, `remap_bowtie2_input_reads`, `remap_overall_alignment_rate`, `remap_per_assembly_mbase`, `remap_per_nonredundant_mbase`, inverse assembly-Mbase-per-remap compactness columns, `remap_log`, and `remap_command`. The resulting `summary.tsv` records each tool's status, resolved executable path, version probe status, normalized version text, version command, full run command, and replicate id. This is intentionally recorded even for missing tools so comparison runs remain interpretable after the environment changes. Full comparison runs also fold MinTx wrapper reports into the MinTx rows with `report_*` columns, so solver settings and internal diagnostics travel with the external-tool summary.

`bench/run_real_panel.py` and `bench/run_real_read_panel.py` also forward the named read-terminal wrapper preset as `--mintx-component-read-terminal-extend-preset`, with choices including `degraded-suffix-source`, `degraded-prefix1-longest-source`, `degraded-prefix1-partial-shared-source`, `degraded-prefix1-partial-shared-contained-source`, `degraded-prefix1-partial-shared-prefix-shared-source`, `degraded-prefix1-partial-shared-prefix-shared-increase-source`, `degraded-prefix1-longest-contained-source`, and `degraded-prefix1-longest-terminal-contained-source`, plus the path-relation guard as `--mintx-component-read-terminal-extend-require-max-shared-path-relation`, the applied summary bundle as `--mintx-component-read-terminal-applied-summary`, and the post-read-terminal prefix-graft probe as `--mintx-component-read-terminal-post-prefix-graft-*`. `bench/matrix.py` forwards the same native assembler options through `--component-read-terminal-extend-preset` with the same preset choices, `--component-read-terminal-extend-select longest|partial-containing|partial-shared`, `--component-read-terminal-extend-require-max-shared-path-relation`, and `--component-read-terminal-post-prefix-graft-*`, including the source-replacement gate. Use these first-class flags for panel, real-read, and matrix sweeps instead of repeating the full knob lists. The forwarding smoke in `work/readterm-preset-forwarding-matrix-smoke/matrix.tsv` confirms that matrix command logs and report columns record the named preset.

The same preset choice lists now include `degraded-prefix1-partial-shared-source` for replaying the prefix1 source-side completion probe with partial-shared candidate selection, `degraded-prefix1-partial-shared-contained-source` for the strict contained-record diagnostic, `degraded-prefix1-partial-shared-prefix-shared-source` for the lighter prefix-shared ambiguity guard, `degraded-prefix1-partial-shared-prefix-shared-increase-source` for the increase-threshold diagnostic, plus `degraded-prefix1-longest-contained-source` and `degraded-prefix1-longest-terminal-contained-source` as the shortest compare/panel/matrix entry points for replaying the prefix1/longest source-side completion probe with same-component contained-record gates enabled on both sides, optionally plus terminal-extension/overlap path-relation evidence.

The post-prefix graft forwarding now also includes `--mintx-component-read-terminal-post-prefix-graft-min-contained-records` in compare and panel runners, and `--component-read-terminal-post-prefix-graft-min-contained-records` in matrix runs. This keeps contained-record consolidation gates available in the same dry-run command logs and wide report summaries as the older source-replacement gate.

`bench/compare.py --mintx-component-read-terminal-applied-summary-replacement-signal`
now selects one replacement/equivalence row from the applied replacement summary
and lifts its truth/gap distribution into `summary.tsv`; both panel runners
forward the same option. This lets strict-delta and panel summaries track
whether a terminal completion signal enriches full-containing rows, remains a
near-full fragment, or concentrates truth-kmer-supported uncontained records
before native bridge/extend/stitch behavior is promoted.

When a strict `--variant-delta-require-aggregate-summary-sum-delta` key starts
with `read_terminal_applied_summary_`, both panel runners now auto-enable
per-run `--mintx-component-read-terminal-applied-summary auto`. Replacement and
guard summary gates therefore collect their required applied sidecars without
separate compare flag bookkeeping.

`bench/summarize_read_terminal_applied_replacement_signals.py` aggregates the
replacement/equivalence sidecars named by compare or panel summaries and can
write a rank-1 recommended signal with replay-ready
`--mintx-component-read-terminal-applied-summary-replacement-signal SIGNAL`
arguments. Add `--variant-plan-out PATH` to emit the same rank-1 rows with
`compare_variant`/`compare_arg` columns accepted by panel-runner
`--compare-variant-plan`. The default recommendation keeps `all_final` as a
baseline, requires at least one full-containing row, and rejects signals that
add novel-uncontained rows, so replacement-like completion checks can be scoped
before a mutating bridge/extend/stitch replay.

Both panel runners expose that aggregate through
`--read-terminal-applied-replacement-signals-*`. Requesting it auto-enables
per-run applied summary sidecars; use
`--read-terminal-applied-replacement-signals-min-input-rows` when a replacement
signal needs repeated sidecar evidence before a rank-1 replay plan is emitted,
and use
`--read-terminal-applied-replacement-signals-variant-plan-out PATH` to leave a
runner-ready replay plan next to the aggregate. The
`--variant-delta-filter-to-read-terminal-applied-replacement-signal-recommendations`
adds the rank-1 recommendation TSV as strict-delta summary-filter groups before
the delta gate runs.

Current degraded native selection: `--component-preset auto-degraded` now selects `degraded-recall`, not the older `large-degraded`, when its preflight passes the degraded-read thresholds. The `mintx_adaptive` `auto` and `degraded` selector modes forward the same `degraded-recall` component variant for compatibility with wrapper-based comparisons.

`bench/evaluate_sim.py` also splits exact-containment `uncontained_contigs` by k-mer support. `uncontained_truth_kmer_supported_contigs` counts records that are not contained in any one truth transcript but whose canonical k-mers are all present in the truth set; `uncontained_novel_kmer_contigs` counts uncontained records with at least one novel k-mer. The per-record table adds `novel_kmers` and `uncontained_truth_kmer_supported`. For degraded variant acceptance, `bench/summarize_compare_variants.py --uncontained-metric eval_uncontained_novel_kmer_contigs` is often more specific than raw exact-containment uncontained counts.

The first current-binary external quick degraded comparison with this evaluator is in `work/real-panel-quick-degraded-external-kmerclass-reuse/panel_summary.tsv` plus the split Trinity run `work/real-panel-quick-degraded-trinity-kmerclass-reuse/panel_summary.tsv`, merged as `work/real-panel-quick-degraded-external-kmerclass-leaderboard.tsv`. On the 50-transcript Arabidopsis/yeast degraded panel, MinTx `degraded-recall` is the fastest and lowest-RSS tool (`0.1555s`, `14,802,944` bytes mean), has the highest k-mer precision (`1.0`), and has `0` novel-kmer uncontained records. It does not yet win the primary full-interval-or-contained recall: Trinity averages `0.60`, rnaSPAdes `0.53`, RNA-Bloom `0.51`, and MinTx `0.37`. The next degraded-RNA algorithm target is therefore additional recall without giving up the current novel-kmer safety and low-RAM profile.

The first read-supported terminal-extension probe is in `work/real-panel-quick-degraded-readext-compare-reuse/panel_summary.tsv`, with the external merge in `work/real-panel-quick-degraded-readext-external-leaderboard.tsv`. `mintx_readext` raises mean full-interval-or-contained recall from native MinTx `0.37` to `0.40`, keeps k-mer precision `1.0` and `0` novel-kmer uncontained records, and remains below rnaSPAdes on mean wall time/RSS (`1.2185s` and `44,808,192` bytes versus `1.803s` and `90,667,008` bytes). The Rust native prefix port is in `work/real-panel-quick-degraded-native-readext-reuse/panel_summary.tsv`: on the same two-species quick degraded panel, `--component-read-terminal-extend` raises mean full-interval-or-contained recall from `0.37` to `0.42` and mean k-mer recall from `0.771` to `0.800`, keeps k-mer precision `1.0` and `0` novel-kmer uncontained records, and costs only `0.220s` / `27.3MB` mean versus `0.178s` / `17.8MB` without extension. The first direction sweep in `work/real-panel-quick-degraded-native-readext-direction-reuse/panel_summary.tsv` showed unguarded `both` as the best quick-panel row, but the broader four-species GENCODE/Ensembl core check in `work/real-panel-core-50tx-10k-readext-both/panel_summary.tsv` rejected unguarded `both` because mouse full-interval recall dropped by `0.02`. The first suffix-support guard sweep in `work/real-panel-core-50tx-10k-readext-suffixguard-reuse/panel_summary.tsv` looked promising on seed `1`, but the 4-species/3-seed follow-up in `work/real-panel-core-50tx-10k-readext-suffixguard-seeds1-3.summary.novel.tsv` rejected both the old prefix-support-1 row and `both_suffix2` because some seed/species groups lost full recall, precision, or uncontained safety. The follow-up grid in `work/real-panel-core-50tx-10k-readext-suffixguard-seeds1-3.grid.summary.novel.tsv` showed safer prefix-support-2 behavior under the novel-kmer criterion, but strict exact containment still rejected the unguarded `prefix_s2` row because truth-kmer-supported uncontained fragments could increase. The native extension now adds `--component-read-terminal-extend-min-novel-kmer-fraction`, default `0.12`, which requires the final extended record to contain enough newly introduced unique canonical k-mers. The threshold sweep in `work/real-panel-core-50tx-10k-readext-novelguard-thresholds.summary.strict.tsv` marks `prefix_novel012` strict-safe across the 4-species/3-seed core: mean full-interval-or-contained recall rises to `0.1983` versus native `0.1950`, mean k-mer recall rises to `0.76745` versus `0.76518`, and max truth-kmer-supported and novel-kmer uncontained deltas both stay `0`. The looser `0.10` row is rejected by a `+1` truth-supported uncontained increase, while `0.16` is the fastest strict-safe row but gives up the `0.12` recall gain. Public real-read validation now covers 20k paired reads from human DRR001624, Arabidopsis DRR016127, and zebrafish DRR067136 against capped GENCODE/Ensembl truth. `work/real-read-panel-readext012-public-eukaryote-20k.summary.remap.tsv` keeps strict zero precision-loss and therefore rejects `readext012` for a tiny capped-truth k-mer precision decrease (`mean -5.78e-6`, minimum `-1.735e-5`). Under a remap-oriented real-read rule with `--max-precision-loss 0.0001`, `work/real-read-panel-readext012-public-eukaryote-20k.summary.remap_precision1e-4.tsv` recommends `readext012`: mean Bowtie2 remap rises from `0.1424` to `0.1461`, no sample loses remap, no novel-kmer uncontained contigs are added, and remap/Mbase increases by `0.0312`. The gain comes from Arabidopsis only (`0.3036 -> 0.3146`, `943` added prefix bases across `10` records); human and zebrafish emit byte-identical assemblies with no terminal extensions. The raw read k-mer support table used by native read-terminal extension is now stored as a sorted compressed count vector rather than a `HashMap`, and a novelty-aware exact-overlap preflight skips the full evidence pass when terminal-anchor support either fails the compatible-support threshold or cannot satisfy the configured novel-kmer fraction. The raw-aware preflight now accepts only candidates whose terminal-overlap reads already guarantee the introduced raw k-mers, or recounts just the candidate-introduced k-mers and applies the same raw-support trim plus novelty check before building full evidence. Unit tests cover raw-unsupported rejection, raw-trimmed acceptance, and a default-threshold raw-trimmed novelty rejection. The refreshed three-species 20k run preserves the same readext FASTAs, lowers mean read-terminal phase time to `87.3ms`, and keeps overhead to `1.19x` mean seconds / `1.94x` mean RSS versus native. Human is now a cheap no-op (`35ms` phase and readext RSS `11,616,256` bytes versus native `11,075,584`), zebrafish remains a no-op skip (`46ms` phase and readext RSS `20,877,312` bytes versus native `24,154,112`), and Arabidopsis legitimately runs the full evidence pass for the remap-improving extensions. On the current two-species quick degraded smoke in `work/real-panel-quick-degraded-native-readext-rawpreflight-cycle2/compare`, default `readext012` remains quality-neutral with `0` extended paths on both species, unchanged recall (`0.32` Arabidopsis, `0.42` yeast), k-mer precision `1.0`, and `0` novel-kmer uncontained records; `readext_novel0` still exercises the extension path with `2` extended paths per species and `212`/`3` added prefix bases while keeping precision `1.0` and `0` novel-kmer uncontained records. Overall readext remains opt-in: preset promotion now needs broader panel validation that the remap gain is worth the residual overhead.

`--component-read-terminal-extend-select longest` is an opt-in accepted-candidate selector for reducing iterative terminal-extension overhead without loosening the existing raw, novelty, source, or suffix-sharing gates. The quick degraded compare-only smoke in `work/real-panel-quick-degraded-readterm-longest-cycle/` compares the `degraded-suffix-source` profile with default `overlap` selection against `longest`. Full-interval-or-contained recall stays `0.32` on Arabidopsis and `0.44` on yeast, k-mer precision stays `1.0`, and novel-kmer uncontained records stay `0`; read-terminal steps fall from `96/117` to `28/33`, mean seconds fall from `0.7245` to `0.445`, and mean RSS falls from `47,370,240` to `45,699,072` bytes. This is an overhead improvement for the current suffix-source rescue, not a recall promotion.

`--component-read-terminal-extend-select partial-containing` is the companion partial-to-full selector. It scans the same accepted candidates as `longest`, but ranks candidates by how many same-component records and bases the post-extension sequence exact-contains before falling back to extension length, support, conflicts, and overlap. A focused Rust test covers the intended split where the longest accepted overhang does not absorb an existing same-component partial but a shorter accepted overhang does. The component-path quick degraded smoke in `work/readterm-partial-containing-select-smoke/` confirms compare/CLI/report forwarding for Arabidopsis and yeast: under `degraded-suffix-source`, `partial-containing` matches `longest` on full-interval recall (`0.32`/`0.44`), mean transcript coverage, full-kmer recall, k-mer precision `1.0`, uncontained counts, extended paths (`25`/`31`), and extension steps (`28`/`33`). Treat this as a no-regression selector primitive for richer partial-containing panels rather than a current quick-panel recall promotion.

`--component-read-terminal-extend-select partial-shared` extends that selector family for cases where a candidate does not exact-contain another same-component record but still shares terminal context with one. It keeps the `partial-containing` exact-containment priority first, then ranks by terminal/shared same-component bases before the normal `longest` support/conflict/overlap ties. The quick degraded component-path smoke in `work/readterm-partial-shared-select-cycle/` keeps the same mean full-interval-or-contained recall (`0.38`), interval-covered-75 recall (`0.66`), mean transcript coverage (`0.680`), full-transcript k-mer recall (`0.50`), k-mer precision (`1.0`), and `0` novel-kmer uncontained records versus `partial-containing`; extension steps rise slightly (`30.5 -> 34.5`) and tiny-smoke wall/RSS measurements are higher, so this remains an opt-in diagnostic selector rather than a preset promotion.

`--component-read-terminal-extend-preset degraded-prefix1-longest-source` is the current guarded source-side completion probe. It keeps the suffix-source profile, forces `longest` selection, lowers prefix support to `1`, and enables `--component-read-terminal-extend-singleton-require-source-local` so singleton prefix additions must pass source-local evidence. The quick degraded seed1 comparison in `work/real-panel-quick-degraded-readterm-prefix1-guard-preset-cycle/` raises Arabidopsis full-interval-or-contained recall from `0.32` to `0.38` while yeast remains `0.44`; full-transcript k-mer recall rises for Arabidopsis (`0.58 -> 0.64`), k-mer precision remains `1.0`, and exact uncontained counts do not increase. Applied-step labels show yeast final records are `31/31` truth-contained, while Arabidopsis has `19/30` truth-contained finals, `11/30` truth-kmer-supported uncontained finals, and `0` final novel-kmer rows. The broader seed2 core smoke in `work/real-panel-core-seed2-readterm-prefix1-guard-preset-cycle/` rejects broad promotion for now: mouse improves `0.12 -> 0.14`, Arabidopsis regresses `0.34 -> 0.32`, mean full recall stays `0.215`, exact uncontained mean rises from `10.0` to `10.75`, and mean seconds rise to `2.28x`. Suffix/prefix cap probes in `work/real-panel-quick-degraded-readterm-prefix1-guard-cap-probe-cycle/` and `work/real-panel-core-seed2-readterm-prefix1-guard-cap-probe-cycle/` do not recover core safety. Treat this as an opt-in recall signal and continue toward component-local replacement or ambiguity-aware retention before default promotion.

`--component-read-terminal-extend-preset degraded-prefix1-partial-shared-source` packages the same prefix-support-1 source-side probe with `partial-shared` accepted-candidate selection. The quick degraded component-path smoke in `work/readterm-prefix1-partial-shared-preset-cycle/` raises mean full-interval-or-contained recall from the previous selector-only cycle (`0.38 -> 0.40`) and full-transcript k-mer recall (`0.50 -> 0.53`) while keeping k-mer precision `1.0` and `0` novel-kmer uncontained records. It also lowers interval-covered-75 recall (`0.66 -> 0.65`), lowers mean transcript coverage (`0.680 -> 0.669`), and raises exact uncontained records (`7.5 -> 8.0`), so it is useful as a recall-search preset and should not be promoted without a partial-inclusive strict gate.

`--component-read-terminal-extend-preset degraded-prefix1-partial-shared-contained-source` keeps the same partial-shared source-side settings but requires each applied prefix/suffix extension to exact-contain another same-component record. The quick degraded smoke in `work/readterm-prefix1-partial-shared-contained-preset-cycle/` shows that this simple absorption gate is currently too strict: it applies `0` extensions, returns mean full/contained recall `0.37`, and keeps precision/uncontained safety unchanged.

`--component-read-terminal-extend-preset degraded-prefix1-partial-shared-prefix-shared-source` keeps the same recall-search settings and adds `--component-read-terminal-extend-prefix-max-same-component-shared-fraction 0.60`. The quick degraded smoke in `work/readterm-prefix1-partial-shared-prefixshared-preset-cycle/` preserves the unguarded preset's mean full/contained recall `0.40`, full-transcript k-mer recall `0.53`, k-mer precision `1.0`, and `0` novel-kmer uncontained records, while reducing read-terminal extension steps (`55.5 -> 47`) and prefix added bases (`602.5 -> 377.5`). This is a lighter replay preset for the current full-recall signal, not a default promotion.

`--component-read-terminal-extend-preset degraded-prefix1-partial-shared-prefix-shared-increase-source` uses the narrower sequence-after shared-fraction increase guard instead of the absolute shared-fraction cap. The `0.05` quick degraded smoke in `work/readterm-prefix1-partial-shared-prefixincrease05-preset-cycle/` preserves full/contained recall (`0.40`), full-kmer recall (`0.53`), precision (`1.0`), and novel-kmer safety, but rejects no prefix steps; the stricter `0.02` probe rejects one Arabidopsis step and lowers mean full/contained recall to `0.39`. Keep this preset diagnostic until the retention model can distinguish full-containing gains from harmful high-sharing additions per row.

`--component-read-terminal-extend-preset degraded-prefix1-longest-contained-source` keeps the same source-side completion signal but adds the existing contained-record apply-time guards to both termini. Use it when the partial-recovery queue should prove that terminal extension consolidates an already emitted same-component partial before spending a mate-union stitch or boundary-join bridge replay.

`--component-read-terminal-extend-preset degraded-prefix1-longest-terminal-contained-source` adds `--component-read-terminal-extend-require-max-shared-path-relation terminal-extension-or-overlap` to that contained replay. This is the stricter bridge/extend/stitch staging profile: first extend only when the result absorbs an emitted partial, then require the best same-component mate to support a terminal path extension or terminal overlap, and leave the remaining non-terminal partial gaps for later stitch/bridge probes.

`--component-read-terminal-extend-prefix-max-same-component-shared-fraction` mirrors the suffix shared guard for prefix extensions and can be combined with named presets through `bench/compare.py --mintx-component-read-terminal-extend-prefix-max-same-component-shared-fraction` or `bench/matrix.py --component-read-terminal-extend-prefix-max-same-component-shared-fraction`. The one-sample smoke in `work/readterm-prefix-shared-preset-override-smoke` verifies that `degraded-prefix1-longest-source` plus threshold `0.6` is not overwritten by the preset and rejects `12` Arabidopsis prefix extensions. The quick panel in `work/real-panel-quick-degraded-readterm-prefix-sharedgate-manual-cycle/` keeps mean recall `0.41`, k-mer precision `1.0`, and uncontained counts unchanged at threshold `0.6`, while reducing Arabidopsis prefix bases from `1097` to `647`. Core seed2 sweeps in `work/real-panel-core-seed2-readterm-prefix-sharedgate-manual-cycle/`, `work/real-panel-core-seed2-readterm-prefix-sharedgate08-cycle/`, and `work/real-panel-core-seed2-readterm-prefix-sharedgate09-cycle/` reject the gate as a broad promotion: `0.6` loses mean recall, `0.8` keeps mean recall only by trading mouse loss for Arabidopsis gain and lowers full-kmer recall, and `0.9` still loses mouse recall without reducing uncontained records. The follow-up increase guard in `work/readterm-shared-increase-cycle/` is much narrower: threshold `0.01` preserves quick/core full-kmer recall, precision, and uncontained counts while rejecting only one quick Arabidopsis prefix step and three core prefix steps, and applied summaries show median increase `0.0`.

Read-terminal candidate/applied TSVs now include production-facing unitig-path relation diagnostics for their concrete same-component best mates. The relation vocabulary matches the source/mate union probes, so `internal_variant_same_ends`, terminal path overlaps, and true mate/source extension cases can be audited from native MinTx output without recomputing path strings in a benchmark helper. `bench/summarize_read_terminal_applied.py --mate-relation-summary-out` bins final applied rows by mate kind and path relation, with an `all_mates` aggregate plus joined truth/gap counts when labels are present, making relation guard sweeps easier to compare across quick/core panels. `--mate-relation-guard-summary-out` complements that with one row per native max-shared guard choice, counting mate-evaluated rows, no-mate rows that would still pass, pass/fail rows, effective rejects, relation counts, and truth/gap splits. After running `bench/compare.py --mintx-component-read-terminal-applied-summary auto` or the matching panel-runner forwarding flag, use `bench/summarize_read_terminal_guard_effects.py --summary panel_summary.tsv --recommend` to aggregate those guard sidecars, compute truth-supported/truth-contained/full-containing retention and truth-uncontained rejection rates, and pick a safe candidate guard before running a mutating sweep. Compare summaries also lift the selected guard row's truth-contained, `contains_truth`, and uncontained pass/fail counts so strict variant gates can catch full-containing losses directly. Add `--min-truth-uncontained-reject-rows` or `--min-truth-uncontained-reject-fraction` when the recommendation must show labeled unsafe-row rejection rather than only unlabeled rejects, add `--require-recommendation` when the replay should fail if any group lacks a passing guard, add `--recommendation-out` to emit per-group `mintx_arg` / `compare_arg` replay flags, and add `--single-recommendation-out --require-single-recommendation` when a broad replay should proceed only if every group recommends the same guard. `bench/run_real_panel.py` and `bench/run_real_read_panel.py` can run the same post-processing stage directly with `--read-terminal-guard-effects-out PATH`, plus matching recommendation, single-recommendation, require, and threshold flags when a recommendation row is wanted. For source/mate union probes, `bench/summarize_read_terminal_mate_union_candidates.py --recommendation-out` can now require truth-class improvement, terminal-gap improvement, full-containing candidates, and no worsened/novel-uncontained rows before a union group is treated as a candidate implementation target; repeated `--summary-filter LABEL=KEY=VALUE` attaches the same strict-delta filter hints used by other recommendation TSVs. After panel collection, `bench/summarize_read_terminal_mate_union_recommendations.py --summary panel_summary.tsv --recommendation-out PATH` follows each `read_terminal_mate_union_recommendations` sidecar, aggregates repeated mate-kind/alignment/candidate-status evidence by `all`, summary label, or summary columns, and ranks only aggregate candidates that keep the terminal-gap and no-worsening constraints. The panel runners expose this as `--read-terminal-mate-union-recommendations-out PATH`; requesting it auto-enables per-run mate-union sidecar collection, `--read-terminal-mate-union-recommendations-min-input-rows` can require more than one aggregated sidecar row before a rank-1 stitch replay is emitted, and `--variant-delta-filter-to-read-terminal-mate-union-recommendations` forwards the rank-1 groups into strict delta validation. This is deliberately non-mutating: the current Arabidopsis anchor-union evidence rejects naive same-component completion, so the next safe step is to require terminal-extension/overlap evidence in diagnostics before promoting any source/mate completion behavior. Per-run compare summaries also lift candidate recommendation `mintx_arg`, `compare_arg`, `panel_arg`, and `compare_variant_arg` fields, making the first partial-recovery branch a guarded terminal extend replay; mate-union stitch and boundary-join bridge branches should consume the same stage-scoped partial subset only after that extend gate is proven by strict delta.

Mate-union candidate rows now also carry a truth-free consolidation signal: `candidate_contains_component_records` / `candidate_contains_component_bases` / `candidate_contains_component_record_ids` count same-component records contained by the candidate sequence, and the matching `candidate_contains_extra_*` fields exclude the source and mate records. Probe summaries, candidate summaries, recommendations, and compare `summary.tsv` lift median/max contained-record counts so a future stitch replay can prefer candidates that actually consolidate already recovered partials instead of only adding sequence around an anchor. Use `bench/summarize_read_terminal_mate_union_candidates.py --min-candidate-contains-extra-component-records N`, or the compare/panel forwarding flags with the same suffix, when a recommendation should require source/mate unions to absorb at least one additional already recovered partial before becoming runnable. The panel aggregator preserves max/mean contained-count evidence and uses it in rank-1 scoring after closure/support positives and before safety penalties.

The extra-contained subset now has its own safety counters in per-run, aggregate,
and compare summaries. In `work/readterm-mate-union-extra-subset-cycle/`, the
two-species quick degraded replay keeps headline metrics unchanged from the
previous mate-union gate cycle (`0.40` mean full/contained recall, `0.65`
interval-75 recall, `0.53` full-transcript k-mer recall, `1.0` k-mer precision,
and `0` novel-kmer uncontained records), but the new subset split shows the
Arabidopsis extra-contained rows are not safe promotion evidence: `3` candidates
absorb an additional same-component partial, yet all `3` are truth-uncontained,
with `0` truth-supported rows, `0` truth-class improvements, and `0` terminal-gap
delta evaluations. Treat extra containment as an opportunity filter only; a
stitch replay still needs independent terminal-gap closure, true terminal path
relation, or partial-scoped strict-delta evidence before native behavior changes.

The follow-up terminal-path subset in
`work/readterm-mate-union-extra-terminal-path-cycle/` keeps the same headline
metrics and exposes why the extra-contained candidates fail reference-free
promotion: all three Arabidopsis extra-contained rows have internal/shared path
relations (`internal_shared` or `internal_variant_same_ends`), so the
extra-contained terminal-path subset has `0` rows, `0` truth-supported rows, `0`
truth-uncontained rows, and no terminal-gap delta evaluations. This is the
current stop condition for native mate-union stitch promotion on the quick
panel; the next bridge/stitch cycle should search graph-derived or
boundary-join evidence rather than broadening source/mate anchor unions.

Panel-runner guard-effect aggregation now follows the same strict-delta handoff
shape as the partial-completion, candidate, boundary-join, and mate-union
recommendation paths. Requesting `--read-terminal-guard-effects-out` auto-enables
per-run `bench/compare.py --mintx-component-read-terminal-applied-summary auto`;
`--read-terminal-guard-effects-min-input-rows` can require repeated guard sidecar
evidence before a non-default guard replay is emitted;
`--variant-delta-filter-to-read-terminal-guard-effects-recommendations` then runs
the guard-effects stage before strict delta, requires a passing recommendation,
and forwards the recommendation TSV as another `--summary-filter-groups` source.

`--component-read-terminal-extend-require-max-shared-path-relation` is the matching opt-in apply-time guard. It defaults to `any`; `non-internal-variant` rejects internal same-end best mates, while `terminal-extension`, `terminal-overlap`, and `terminal-extension-or-overlap` require stronger source/mate unitig-path evidence before an extension can be applied. The guard only fires when a best max-shared same-component mate exists, and reports side-specific rejected-extension counters. `bench/compare.py`, `bench/run_real_panel.py`, and `bench/run_real_read_panel.py` forward it for quick/core/public sweeps, `bench/matrix.py` forwards the native option for local matrix runs, and `degraded-prefix1-longest-terminal-contained-source` packages the `terminal-extension-or-overlap` setting for contained partial-extension replays.

`--component-read-terminal-post-prefix-graft-*` is an opt-in diagnostic pass that runs after read-terminal extension and reruns prefix-graft only for suffix records with a positive read-terminal prefix addition in their path metadata. `--component-read-terminal-post-prefix-graft-min-replaced-sources` can require each retained graft to contain one or both not-yet-replaced prefix/suffix source records before final containment filtering. Reports now include `component_path_read_terminal_post_prefix_graft_replaced_source_records`, `*_one_source_patch_paths`, and `*_two_source_patch_paths`, so report-sum discovery or strict delta can require actual source consolidation instead of only `patch_paths>=1`. The ungated `a80/add80/max8` replay in `work/readterm-post-prefix-graft-cycle/` shows why it is not promoted: quick seed1 emits no post-graft candidates on Arabidopsis or yeast and leaves all assembly metrics unchanged, while the seed2 four-species core emits `16` candidates and `11` patches without changing mean full recall (`0.21`), full-kmer recall (`0.665`), coverage (`0.872599`), or precision (`1.0`) and raises mean exact uncontained records `10.75 -> 11.75` through human (`15 -> 19`). The replacement-gated replay in `work/readterm-post-prefix-graft-replacement-cycle/` reduces but does not solve the problem: `min_replaced_sources=1` keeps `6` core patches and mean assembly records flat but still raises exact uncontained `10.75 -> 11.0`, while `min_replaced_sources=2` rejects all emitted patches and restores uncontained `10.75` with no recall gain. Treat this as evidence that a future completion path needs a stronger full-containing replacement model, not only source containment.

`--component-read-terminal-post-prefix-graft-min-contained-records` is the first explicit full-containing replacement hook for that probe. It counts all same-component source records contained by a candidate graft, not only the prefix/suffix pair, and filters retained grafts unless enough newly contained records are consolidated. Use `min_replaced_sources=2,min_contained_records=3` to require the two graft sources plus at least one additional existing partial before a post-prefix completion is retained. Reports add `component_path_read_terminal_post_prefix_graft_contained_record_filtered_candidates`, `*_contained_source_records`, `*_one_contained_record_patch_paths`, `*_multi_contained_record_patch_paths`, and `*_min_contained_records`; `bench/compare.py`, `bench/matrix.py`, `bench/run_real_panel.py`, and `bench/run_real_read_panel.py` all forward the knob and surface the report fields in summaries, so report-sum discovery can require contained-record consolidation before strict delta validation.

The post-prefix retained-sequence de-duplication now runs after the replacement and contained-record gates, not before them. That matters when two source pairs create the same grafted sequence: a weak pair that fails `min_replaced_sources` no longer prevents the equivalent sequence from being retained through a later stronger pair. The focused unit fixture covers that duplicate-source-pair rescue. The quick degraded replay in `work/readterm-postprefix-duplicate-seen-cycle/` uses the previous `degraded-prefix1-partial-shared-prefix-shared-increase-source` read-terminal preset plus `min_anchor=80,min_added=80,max_patches=8,min_replaced_sources=2,min_contained_records=3`; Arabidopsis/yeast headline metrics stay unchanged versus the previous cycle (mean full/contained recall `0.40`, interval-75 recall `0.65`, mean transcript coverage `0.669`, full-kmer recall `0.53`, k-mer precision `1.0`, `0` novel-kmer uncontained records), and post-prefix activity remains `0` candidates/patches. Treat this as a correctness fix and negative activity smoke for strict post-read-terminal grafting, not a promotion.

The follow-up direct mate-union diagnostic in `work/readterm-mate-union-contained-signal-cycle/` keeps the same quick degraded headline metrics as the post-prefix smoke (mean full/contained recall `0.40`, interval-75 recall `0.65`, mean transcript coverage `0.669`, full-kmer recall `0.53`, k-mer precision `1.0`, and `0` novel-kmer uncontained records) because it is still non-mutating. With path relation relaxed to `any`, Arabidopsis emits `96` mate-union rows and `53` unique candidate sequences, including `22` truth-supported candidates and `50` truth-uncontained candidates, but `0` candidates contain a full truth transcript and the rank-1 recommendation is rejected for truth-class worsening. The new contained-partial counters do fire weakly (`candidate_contains_extra_component_records_max=1` on Arabidopsis, `0` on yeast), which is useful enough to guide the next bridge/stitch filter but not enough to promote a native union rule.

The next quick gate smoke in `work/readterm-mate-union-extra-gate-cycle/` forwards `--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-extra-component-records 1` through `bench/compare.py`. Headline assembly metrics remain unchanged versus the contained-signal cycle, and the diagnostic still rejects promotion: Arabidopsis has `96` rows, `53` unique candidates, `22` truth-supported candidates, `50` truth-uncontained candidates, `0` full-containing candidates, and `candidate_contains_extra_component_records_max=1`; yeast remains a no-candidate run. This proves the new partial-consolidation gate is wired and exercised while confirming the current union candidate family is still unsafe.

`bench/write_post_prefix_graft_variant_plan.py` creates the matching strict replay plan without hand-copying the long compare argument. For example:

```bash
python bench/write_post_prefix_graft_variant_plan.py \
  --out work/postprefix.contained.variant_plan.tsv \
  --base-compare-arg="--mintx-component-read-terminal-extend-preset degraded-prefix1-longest-terminal-contained-source" \
  --min-replaced-sources 2 \
  --min-contained-records 3
```

The output can be passed to both panel runners with `--compare-variant-plan`; by default it carries `required_report_sum=component_path_read_terminal_post_prefix_graft_contained_source_records>=3`, so variant summaries and strict deltas fail if the replay never retains a contained-record-consolidating graft.

When the source subset comes from `bench/summarize_partial_completion_plans.py --recommendation-out`, pass that TSV with `--recommendation-in`. The helper then writes one variant-plan row per recommended partial-completion group, suffixes the variant label with the group name, and carries that row's `required_report_sum`, `required_eval_sum_delta`, `candidate_delta_gate`, and `required_summary_sum_delta` into the post-prefix replay plan before adding the contained-record activity gate. This keeps terminal-extension activity proof and partial-backlog movement coupled to the same groups that motivated the post-prefix graft replay. The `next_post_prefix_graft_variant_plan_panel_args` handoff preserves explicit post-prefix gate options, so copied partial recommendations keep the same activity/eval/backlog proof as a runner-owned post-processing stage. For strict replay, pass the same generated plan both as `--compare-variant-plan` and `--variant-delta-summary-filter-groups`, set `--variant-delta-new` to the plan row's `compare_variant`, and add `--variant-delta-require-summary-filter-group-candidate-delta-gates` when the row-level `candidate_delta_gate` should be enforced. When a direct summary-filter plan carries `compare_variant` rows, both panel runners automatically forward the selected `--variant-delta-new` label as the strict-delta compare-variant filter, so multi-row plans do not apply gates from unreplayed candidates.

For `--read-remap`, `bench/compare.py --bowtie2` and `--bowtie2-build` can point at a non-active conda environment or local build. The resolved paths and commands are recorded as `remap_bowtie2`, `remap_bowtie2_build`, `remap_index_command`, and `remap_command`, and `summary.aggregate.tsv` keeps representative values for repeated runs.

## Interpreting Results

The MVP output is unitig-level. Do not compare it as if it were final isoform-resolved transcript output. The first benchmark cycle is intended to expose runtime, memory, k-mer threshold sensitivity, and obvious correctness failures.

For simulated MinTx data, evaluate assembly quality with:

```bash
python3 bench/evaluate_sim.py \
  --truth work/smoke.transcripts.fa \
  --assembly work/bench-smoke/mintx.fa \
  --out work/bench-smoke/mintx.eval.tsv \
  --per-transcript-out work/bench-smoke/mintx.per_transcript.tsv \
  --per-record-out work/bench-smoke/mintx.per_record.tsv \
  -k 25
```

For MinTx implementation variants, run the matrix aggregator:

```bash
python3 bench/matrix.py \
  --left work/smoke_1.fq \
  --right work/smoke_2.fq \
  --truth work/smoke.transcripts.fa \
  --outdir work/matrix-smoke \
  --mintx-bin target/release/mintx \
  --revcomp-right \
  --gfa \
  --paths \
  --path-mode coverage \
  --per-transcript-details \
  -k 25 \
  --min-count 4 \
  --min-len 100 \
  --variants memory,bucket,tight-chunk,tight-split
```

This writes one merged `matrix.tsv` with runtime, peak RSS, MinTx report metrics, phase-level `report_phase_*_ms` timings, optional `gfa_links`, optional sparse path metrics, simulated truth metrics for both unitig and path FASTA outputs, and optional `*.per_transcript.tsv` detail tables. The per-transcript tables report interval coverage, transcript-level k-mer coverage, full/partial/missing status, contig hit counts, prefix/suffix gaps, largest uncovered gap, covered intervals, and the assembly records that exactly map to each truth transcript. The wide summaries also expose partial-inclusive interval counts: `eval_interval_covered_transcripts`, `eval_partial_interval_transcripts`, and `eval_interval_covered_25/50/75_transcripts` plus matching recall fractions. These make bridge, extension, and stitch experiments visible when full recall is unchanged but partial truth coverage improves. Exact contained contigs are credited to every truth transcript that contains them, so shared-exon fragments in multi-isoform simulations do not get assigned to only the first matching isoform. `bench/evaluate_sim.py --per-record-out` also writes an assembly-record table with `truth_contained`, `contains_truth`, and `uncontained` labels, per-record truth k-mer precision, best truth-transcript k-mer coverage, best record-kmer fraction, k-mer hit transcript/gene/copy-group lists, and multi-gene/copy-group flags; `bench/compare.py --per-record-details` forwards the same output during normal tool comparisons. The summary metrics `eval_kmer_multi_gene_record_fraction`, `eval_kmer_multi_copy_group_record_fraction`, and `eval_kmer_chimeric_candidate_record_fraction` are lower-is-better safety checks for paralog-heavy or cross-component-compaction probes, and they are included in variant summaries/leaderboards. Cross-component approximate-overlap compaction has an additional production-facing guard, `--component-approx-overlap-compact-cross-min-pair-support`, which requires unique paired-read support for cross-component tail-to-head merges and reports rejected cross candidates in `component_path_approx_overlap_compact_cross_pair_rejected_candidates`; threshold `0` is kept only for reproducing unsafe diagnostics. The opt-in pre-selection variant reports `component_path_preselect_approx_overlap_compacted_paths` and `component_path_preselect_approx_overlap_compact_cross_pair_rejected_candidates`; `bench/proto_component_overlap_compact.py --merge-tsv` is the companion diagnostic for inspecting the exact merge classes before promoting any pre-selection compaction rule. `bench/diagnose_component_confidence_truth.py` joins the per-record table to `mintx.component_confidence.tsv` and writes tier-level truth-contained/uncontained plus k-mer-support summaries for calibrating component cleanup thresholds. `bench/diagnose_record_truth_structure.py` then aligns high-k-mer records against their best truth transcript and classifies non-exact records as terminal fragments/truncations, near-full internal variants, truth fragments, partial internal variants, or low-similarity records.

Matrix outputs keep the same partial interval metrics near full recall for `path_eval_*`, `component_eval_*`, `junction_eval_*`, and source/sink union prefixes, so internal MinTx variants can be compared at the component-output level before changing the final selector.

For simulated runs, `bench/diagnose_deletion_rescue.py` reads a truth FASTA, assembly FASTA, and per-transcript TSV, then reports full-kmer-but-not-full transcripts that could be recovered by deleting one interval from an existing assembly record. This is a truth-assisted diagnostic for designing graph-delete scoring; it is not used for final assembly evaluation.

`bench/diagnose_segment_cover.py` is a broader truth-assisted follow-up diagnostic for full-kmer-but-not-full transcripts. It records whether a miss is explained by a single existing-record deletion, by long exact assembly segments whose union covers most of the truth transcript, by shorter secondary segments, or by genuinely uncovered sequence. It now also reports the greedy truth-coordinate cover records, adjacent transition truth overlap/gap, discarded record prefix/suffix lengths, and whether a truth-trimmed or record-boundary chain would be exact, contained, or uncontained. It is intended to guide evidence scoring for future segment-chain recombination, not to justify adding unscored segment unions to the default transcript output.

The refreshed current-output transition diagnostics in `work/diag-segment-cover-current-seed37.tsv` and `work/diag-segment-cover-current-seed53.tsv` show that many remaining large-skew misses are endpoint-join problems rather than missing-sequence problems. Seed37 has `16` long-segment-cover misses; `10` record-boundary chains are exact and `6` are contained, but true transitions include `0`, `2`, `24`, and `45` bp overlaps and discarded record sequence up to `753` bases. Seed53 has `6` exact, `4` contained, and `5` uncontained boundary chains across `15` misses. A fresh `proto_segment_chain.py` check creates output directories automatically and keeps broad emission rejected: the 200 bp exact-overlap gate emits `21`/`24` candidates with `0` truth-contained candidates on seed37/seed53, while a relaxed 25 bp gate with permissive graph-fill/min-bridge settings emits `31`/`37` candidates but only `2` truth-contained candidates per seed. Low-overlap segment-chain emission remains diagnostic until a structural boundary gate can distinguish true endpoint joins from alternative-isoform tails.

`bench/proto_segment_chain.py` is the broad truth-free exact-overlap segment-chain prototype. It pre-indexes record k-mers for repeated same-component candidate scans, can optionally scan paired FASTQ reads, can read MinTx `--pair-links` and unitig FASTA coverage, and reports candidate k-mer novelty, a nominal minimum marker span (`overlap + 2k`), whether that span fits the simulator fragment mean/max (`frag_mean..frag_mean+read_len`), reciprocal exact-overlap ambiguity, adjacent/pair/long-pair support rates, component-median normalized pair-support fractions, global and local NNLS-style abundance-fit diagnostics, and truth-contained/uncontained candidate counts when a truth FASTA is supplied. The seed53 ambiguity probe in `work/proto-segchain-seed53-ambiguity` reinforces why broad segment-chain emission remains diagnostic: all `24` emitted candidates have `0` novel record k-mers, only one is truth-contained, `fragment_support>=1` selects two uncontained candidates and no contained candidate, `fragment_max_spannable` selects `18` uncontained candidates and rejects the contained one, and the contained candidate is reciprocal to an uncontained candidate with the same `523` bp overlap and no fragment-span support. The paired-link and abundance calibration in `work/proto-segchain-large-fitdiag-plain-rd` shows the same caution at the component level: the pre-reciprocal plain-source record-delete probe has `6` truth-contained and `272` uncontained broad candidates, but truth-contained pair-consistency fractions (`1.20327..1.73688`) overlap heavily with uncontained candidates (`0.835002..1.74094`). Global abundance-fit improvement is effectively zero for both classes because the existing overcomplete record set already explains unitig coverage; local replacement fit reacts to true candidates (`0.0208883..0.762045`) but also to uncontained candidates (`0..0.762045`). After the accepted reciprocal and singleton passes, the refreshed current-output probe in `work/proto-segchain-singleton-current-fitdiag` emits `273` candidates across the twelve large uniform/skew runs, with `0` truth-contained and `273` truth-uncontained candidates, even though the maximum pair-consistency fraction is `1.74094` and the maximum local abundance-fit improvement is `0.567768`; broadening this exact-overlap path after singleton repair is therefore rejected for now. Long shared exact segments can exceed the fragment span, and loose markers can produce spurious support, so read-pair, pair-link, abundance-fit, or k-mer-presence support alone cannot safely resolve every remaining recombination; the accepted Rust path is the narrower reciprocal shorter-direction plus singleton high-support final patch.

`bench/diagnose_boundary_joins.py` is the narrower calibration step after `diagnose_segment_cover.py`. It reconstructs only the local boundary joins implied by the truth-coordinate cover-chain transitions, then labels them with truth while reporting features that can come from MinTx records, components, pair links, and record k-mers. The current seed37/seed53 runs are `work/diag-boundary-joins-current-seed37.tsv` and `work/diag-boundary-joins-current-seed53.tsv`, with summaries beside them. Seed37 has `17` transition rows and all are truth-contained. Seed53 has `10` truth-contained and `6` truth-uncontained rows; the uncontained rows all have `pair_consistency_fraction <= 1.00855` and `long_pair_rate_fraction <= 1.01719`, while the contained rows start at `1.08393` and `1.30056`. Across both seeds, a simple `pair_consistency_fraction >= 1.05` diagnostic gate keeps `25` of `27` truth-contained rows and `0` of `6` uncontained rows. This is encouraging, but it is not a production rule yet: the rows are seeded by truth-derived breakpoints, direct endpoint pair support is zero for all contained rows, and k-mer novelty alone does not separate the classes. The next implementation step should therefore discover candidate prefix/suffix breakpoints structurally first, then apply a high-confidence pair-consistency gate.

`bench/proto_boundary_join.py` is the first truth-free breakpoint generator for that next step. It requires component paths plus a diagnostic unitig FASTA that retains internal unitigs, so the current runs first regenerate MinTx with `-l 0` under `work/boundary-raw-unitigs-seed37/` and `work/boundary-raw-unitigs-seed53/`, then map component-path unitigs back to the original current-output records. This confirmed that the truth-derived cut points are almost exactly unitig-boundary cuts when internal unitigs are available: all seed37 transition endpoints are within `5` bp of a mapped unitig boundary, and all seed53 endpoints are within `5` bp. The production problem is therefore not arbitrary base-position search; it is cut selection among many possible unitig-boundary pairs.

The same prototype remains diagnostic-only. With the conservative default per-record-pair cap (`work/proto-boundary-join-current-seed37/summary.tsv` and `work/proto-boundary-join-current-seed53/summary.tsv`), junction-local novel-kmer ranking emits only `17` and `15` candidates, with `6` and `4` truth-contained candidates. Widening to `--max-candidates-per-pair 32` emits `132` and `96` candidates but still only `6` truth-contained candidates per seed. A wide `--max-candidates-per-component 100 --max-total 5000` diagnostic reaches `9` truth-contained candidates on seed37 and `8` on seed53, but also emits `223` and `288` truth-uncontained candidates. It recovers some current misses (`6` seed37 and `4` seed53 miss transcripts in the wide details), proving that structural boundary candidates can reach real missing transcripts, but the false-positive load is too high for default output. The next filter should rank cuts within a record pair using local junction novelty plus a second independent signal, such as read-pair support anchored around the proposed cut or an abundance/residual check over the trimmed prefix/suffix, before any Rust emission path is enabled.

The cut-local read-pair marker follow-up is implemented in `proto_boundary_join.py` as optional `--left-reads/--right-reads` diagnostics. It does not yet provide a production gate. With loose `160` bp anchors and `--max-marker-records 8`, `work/proto-boundary-join-current-seed37-wide-frag/summary.tsv` and `work/proto-boundary-join-current-seed53-wide-frag/summary.tsv` mark almost everything as fragment-supported: seed37 has `9/9` truth-contained and `209/223` truth-uncontained candidates with support, while seed53 has `7/8` truth-contained and `274/288` truth-uncontained candidates with support. Record-unique `80` bp markers in the `*-wide-frag-uniq80` runs are too strict and remove all fragment support, including true candidates. The intermediate `--anchor-bases 80 --max-marker-records 4` runs still overlap heavily: `join_novel_kmers=0` plus `fragment_support>=500` gives seed37 `4` contained and `0` uncontained candidates, but seed53 still has `2` contained and `1` uncontained candidate; higher thresholds preserve only one seed53 true candidate. Treat cut-local read-pair support as a useful diagnostic column, not as a standalone boundary-join emission rule.

The trimmed-candidate abundance/residual follow-up is also diagnostic-only. `proto_boundary_join.py --abundance-fit` now reports global component NNLS fit and local left/right-replacement fit over the candidate's trimmed unitig path. In `work/proto-boundary-join-current-seed37-wide-fit/summary.tsv` and `work/proto-boundary-join-current-seed53-wide-fit/summary.tsv`, local fit improvement overlaps strongly between truth-contained and uncontained candidates. On seed37, contained local improvement spans approximately `0..0.391`, while uncontained candidates reach `0.568771`; on seed53, contained candidates reach `0.682187`, but uncontained candidates reach `0.810146`. Combining `join_novel_kmers=0` with local improvement helps only partially: seed53 has a clean small corner at `local_improvement>=0.1` (`2` contained, `0` uncontained), but seed37 keeps `3` contained and `2` uncontained at the same threshold. Residual/abundance fit can prioritize diagnostics, but it is not a robust production emission gate without an isoform-set-level ambiguity model.

`bench/select_boundary_join_set.py` is the first component-level ambiguity selector on top of the same boundary-join details. It filters for a high-confidence corner (`join_novel_kmers=0`, local abundance-fit improvement at least `0.10`, pair-consistency fraction at least `1.20`, and long-pair fraction in `2..100`), scores the remaining rows, and greedily keeps a small non-conflicting set per component; it can also emit selected candidate FASTA and a union FASTA with an existing component-path assembly. On the wide fit candidate sets regenerated with FASTA in `work/proto-boundary-join-current-seed37-wide-fit-fasta32/` and `work/proto-boundary-join-current-seed53-wide-fit-fasta32/`, it reduces `232` and `296` candidates to `3` and `2` selected joins, all truth-contained and with `0` selected truth-uncontained candidates. Unioning these selected joins with the current component paths raises seed37 full transcript recall from `0.8958333333333334` to `0.9010416666666666`, and seed53 from `0.921875` to `0.9322916666666666`, while k-mer precision and uncontained-contig counts stay unchanged.

The strict selector has now been ported into the Rust component writer as optional boundary-join patching, enabled with `--component-boundary-join-max-patches N` and reported through `component_path_boundary_join_patch_*` plus `component_path_phase_boundary_join_*_ms`. Direct Rust checks with `N=8` reproduced the Python selected-union FASTA on seeds `37` and `53`; follow-up implementation cleanup builds a sparse pair-link adjacency for cross-pair support, annotates boundary FASTA paths with local-fit/cross-support evidence, reruns the contained-record filter after adding boundary joins, and rolls back each component's boundary patches when that component does not make any same-component record contained or terminal-overhang-contained. The current six-seed large-skew check (`31,37,43,47,53,59`) changes full transcript recall from the no-boundary baseline `0.9635,0.8958,0.9167,0.8906,0.9219,0.8698` to clean boundary `0.9635,0.9010,0.9219,0.8958,0.9323,0.8698`. K-mer precision is unchanged or slightly improved, uncontained contigs are no worse than baseline on every seed and improve on seed53 (`15` to `14`), and record inflation stays at the baseline value on all six seeds. The no-containment gate rejects `2,1,2,1,0,4` boundary patches across the six seeds. A broad diagnostic over the rejected graph-fill rescue corner labels `5` additional non-consolidating candidates as `3` truth-contained and `2` truth-uncontained; the normalized path evidence score separates the useful seed59 pair better than the absolute bridge-sum threshold. Setting `--component-boundary-join-rescue-min-score 45` rescues two high-score non-consolidating seed59 joins, lifting seed59 full recall to `0.8750` and the six-seed mean from `0.9141` to `0.9149` with unchanged k-mer precision and uncontained counts, but raises seed59 record inflation from `1.0260` to `1.0365`. `--component-boundary-join-rescue-min-local-fit-abundance-fraction` is now available as an additional fitted-abundance guard for that rescue corner after the parsed-record analysis showed score-only rescue can drop truth-supported candidates on the combined calibration set. Runtime still rises from about `3.4..4.0s` baseline to `4.3..9.5s` clean boundary and about `4.4..9.3s` score-rescue mode, so keep both as explicit high-recall diagnostics rather than enabling them in `large-skew` by default.

`--component-boundary-join-rescue-allow-graph-fill-free` is now available for diagnostic replays that remove only the graph-fill-evidence precondition while retaining the configured support/score/abundance and minimum-bridge-support rescue gates. The four available current-binary large-skew memory reruns in `work/boundary-gffree-rescue-cycle-seed{31,43,47,59}` used `--component-boundary-join-rescue-min-bridge-support-sum 1000 --component-boundary-join-rescue-max-min-bridge-support 100 --component-boundary-join-rescue-allow-graph-fill-free`. They left seeds `31` and `59` byte-identical, rescued one seed43 candidate and two seed47 candidates, and confirmed the flag is not promotable as a default gate: full transcript recall stayed unchanged on all four seeds, seed47 mean transcript coverage rose from `0.9263962029390354` to `0.9306545539464585` at +2 records, but seed43 rescued a known `truth_uncontained` candidate and raised uncontained contigs from `11` to `12`. Keep graph-fill-free rescue as a calibration switch for candidate records; the next rescue attempt should score containment effect or isoform-set ambiguity before accepting no-containment patches.

Boundary-join instrumentation now reports candidate-pair gates (`component_path_boundary_join_candidate_pairs`, `*_cross_supported_pairs`, `*_rate_supported_pairs`), pending/top-bound-skipped candidates, raw/prefit/postfit candidate counts, and setup/pair-scan/fit/select/containment subphase timings. In `work/rust-boundary-score45-cutpointlists-seed*/`, component FASTA SHA256 values match the prior instrumented score-rescue run on all six seeds. Raw and prefit counts remain `9,15,13,19,9,32`, post-fit candidates remain `2,3,3,4,2,12`, and candidate-pair gates remain `178,330,320,244,300,308` -> `178,329,320,212,293,308` after cross support -> `136,186,186,183,154,262` after pair/long-rate gates. The component candidate cap is not the limiter, and local-fit NNLS is not the runtime bottleneck: current fit time is `0,0,0,0,0,0ms`. The promoted behavior-preserving speedups are: precompute per-record pair/long support, materialize only the per-pair top `max_candidates_per_pair` specs, skip crossing-k-mer work when a cutpoint candidate cannot enter that top set even with `novel=0`, and keep lightweight valid-prefix/suffix cutpoint lists instead of rescanning unitig coordinates inside every cutpoint pair. Top-bound skips are substantial (`38559,158643,268589,209292,132530,406643`), leaving `8251,15917,18833,17412,13564,28285` pending candidates to evaluate before the usual duplicate/containment checks. The first optimization wave lowered six-seed boundary-join phase time from the original instrumented `1040,3388,3859,3991,2262,6105ms` (`20645ms` aggregate) to `628,1845,2395,1827,1424,2887ms` (`11006ms` aggregate), with identical component FASTA. `--component-boundary-join-diagnostics` enables extra cutpoint-grid counters without changing output. Before the crossing-marker optimization, the six diagnostic runs had `2695309` valid cutpoint candidates: `136998` length skips, `1241793` novel-kmer rejections, `1214256` top-bound skips, and `102262` generated/pending candidates. The accepted crossing-marker novel checks now test the first, last, and middle junction k-mers before the full crossing-kmer count when zero novel k-mers are allowed; in `work/rust-boundary-score45-crossmarkers-diag-seed*/` they catch `911542`, `166335`, and `163916` novel rejections respectively, covering all `1241793` novel rejects before the full scan. The normal `work/rust-boundary-score45-crossmarkers-seed*/` runs preserve component FASTA SHA256 on all six seeds and lower the boundary-join phase aggregate from the first-crossing `5717ms` to `4097ms`, with candidate generation falling from `5429ms` to `3798ms` (`11006ms` and `10730ms` before the crossing-marker wave). The follow-up zero-novel predicate skips exact unique-novel counting for `max_join_novel_kmers=0`: after the marker checks, marker-pass candidates are accepted with `join_novel_kmers=0` only if a fixed-buffer joined-context scan finds no absent crossing k-mer. `work/rust-boundary-score45-zeropredbuf-seed*/` again preserves component FASTA SHA256 on all six seeds and lowers the normal boundary-join aggregate to `3860ms`, with candidate generation at `3578ms`; `work/rust-boundary-score45-zeropredbuf-diag-seed*/` reports the same diagnostic marker counts and lowers the diagnostic aggregate to `3820ms`. Rejected behavior-preserving probes include heavy cutpoint prefix/suffix unitig-list precomputation, delayed suffix extraction, `max_candidates_per_component=32`, NNLS `80 -> 40`, baseline-warm-start candidate NNLS, component-index caching for fit records, allocation-free crossing-kmer counting, cached-worst top-K bookkeeping, and optimistic pre-overlap output-length/top-bound pruning. The next performance attempt should target the remaining top-bound and cutpoint-grid work without repeating the rejected pre-overlap bound.

Boundary-join discovery reporting now also records the component-level pre-candidate gate state before `component_path_boundary_join_candidate_pairs`: component count, boundary-join component-record count, components that contain distinct prefix/suffix records to pair, pair-median skipped or explicitly allowed components, long-median skipped or explicitly allowed components, and records with prefix/suffix cutpoint lists. The focused Arabidopsis component-path probe in `work/boundary-discovery-counters-cycle/probe-arabidopsis-componentpaths/` is behavior-preserving but shows the first discovery blocker directly: `20` components and `20` component records have both prefix and suffix cutpoints, yet `17` components are skipped by a zero pair median and the remaining `3` by a zero long-pair median while `min_long_pair_fraction` is active, leaving `0` candidate pairs and `0` patch paths. The follow-up `work/boundary-pairgate-scope-cycle/probe-arabidopsis-componentpaths-{default,relaxed}/` replays the same case after making `--component-boundary-join-min-pair-consistency-fraction 0.0` a real pair-gate opt-out. The relaxed run changes pair-median zero components from skipped to allowed (`17 -> 0` skipped, `0 -> 17` allowed) and long-median zero components from skipped to allowed (`3 -> 0` skipped, `0 -> 20` allowed), but `component_path_boundary_join_candidate_pairable_components` remains `0`, so candidate pairs and patch paths still stay at `0`. The next bridge/stitch implementation should therefore either preserve multiple partial records per component until boundary join runs, or add a strict cross-component boundary-pair scope, before spending another cycle on abundance or candidate-sweep thresholds.

`--component-boundary-join-stage pre-containment` is now available as an opt-in boundary-scope replay that runs the same guarded boundary-join selector before the initial same-component containment filter. The Arabidopsis replay in `work/boundary-precontainment-cycle/` shows that this moves the blocker forward: final-stage relaxed remains at `candidate_pairable_components=0` and `candidate_pairs=0`, while pre-containment relaxed reaches `candidate_pairable_components=1` and `candidate_pairs=2`. With the cross-pair support floor also set to `0`, the same pre-containment run reaches `cross_supported_pairs=2`, `rate_supported_pairs=2`, and `pending_candidates=3`; the new post-pending counters then show all three are `existing_skipped_candidates`, with `duplicate_skipped_candidates=0`, `raw_candidates=0`, and `patch_paths=0`. This confirms the next mutating bridge/stitch step should examine contained/recycled pending joins as partial-consolidation evidence, rather than spending another cycle on pairable scope or median thresholds.

Boundary candidate FASTA diagnostics now preserve those post-pending skips as rejected candidate records instead of dropping them before the sweep. `existing_contained_rejected` and `duplicate_rejected` are treated as rejected statuses by `bench/summarize_boundary_join_candidates.py`, allowing the usual truth join and threshold summaries to see them. In `work/boundary-existing-diagnostics-cycle/probe-arabidopsis-precontainment-cross0/`, the same pre-containment cross-floor replay reports `pending_candidates=3`, `existing_skipped_candidates=3`, `raw_candidates=0`, and `patch_paths=0`, but the candidate sweep now has `3` gate records. All three records are `existing_contained_rejected`, all three are `truth_contained`, and all have `best_truth_record_kmer_fraction=1.0` with `best_truth_kmer_coverage=0.4385`, confirming they are safe partial/recycled boundary evidence rather than uncontained false positives. The next implementation step should score or rescue existing-contained boundary joins only when they demonstrably consolidate a same-component partial or move a partial-completion backlog class.

Existing-contained boundary diagnostics now also identify the containing component record. Candidate FASTA headers and parsed records include `container_idx`, `container_start`, `container_len`, `container_fraction`, `container_component_match`, `container_bridge_support_sum`, `container_graph_fill_fraction`, and `container_mean_cov`. The refreshed Arabidopsis replay in `work/boundary-existing-container-cycle/probe-arabidopsis-precontainment-cross0/` keeps the same `3` existing-contained rejected records and `3/3` truth-contained result, but shows all three are exactly the same existing same-component partial record: `container_idx=0`, `container_start=0`, `container_len=716`, `container_fraction=1.0`, `container_component_match=true`, `container_bridge_support_sum=13`, `container_graph_fill_fraction=0.0`, and `container_mean_cov=7.6`. That means this specific case is not a missing emitted sequence; it is a partial record that boundary discovery rediscovers. The next mutating attempt should therefore avoid re-emitting these candidates and instead use them as evidence to protect, extend, or bridge the container record under a partial-backlog gate.

Existing-container boundary records now also classify the containment relation. Headers and parsed records include `container_left_overhang`, `container_right_overhang`, and `container_relation` (`exact`, `prefix`, `suffix`, or `internal`), while the abundance sweep summary counts each relation. The refreshed replay in `work/boundary-existing-container-relation-cycle/probe-arabidopsis-precontainment-cross0/` again reports `3` existing-contained truth-supported rows, but all `3/3` are `container_relation=exact` with both overhangs `0`, matching `container_idx=0`, `container_len=716`, and `container_fraction=1.0`. This confirms the current Arabidopsis cross-floor signal should not emit or stitch a new sequence; it should become an exact-container evidence/protection row, while future `prefix`, `suffix`, or `internal` rows can be routed to terminal extension or bridge/stitch planning.

Exact-container boundary evidence can now pass through compare/matrix summaries and aggregate recommendations as a strict-delta activity gate. The `work/boundary-existing-container-gate-cycle/probe-arabidopsis-precontainment-cross0/` replay copies the relation counts into `summary.tsv`: `boundary_join_candidate_sweep_gate_existing_container_records=3`, `*_same_component_records=3`, `*_exact_records=3`, and all non-exact/overhang counts are `0`, with `3` truth-supported and `0` truth-uncontained rows. Aggregating that run with `--min-existing-container-exact-records 1` selects threshold `0` and writes `required_report_sum=boundary_join_candidate_sweep_gate_existing_container_exact_records>=1` into both `work/boundary-existing-container-gate-cycle/recommendations.tsv` and `variant_plan.tsv`. This keeps exact partial-container rediscovery visible to downstream strict validation without pretending that a boundary patch was emitted.

A fixed-buffer KMP suffix-prefix overlap probe was rejected after `work/rust-boundary-score45-overlapkmp-seed*/` preserved component FASTA SHA256 but worsened the boundary-join aggregate to `5619ms` and candidate generation to `5317ms`; for the default `max_exact_overlap=80`, the existing descending slice comparison wins through early mismatch. Pre-filtering prefix/suffix cutpoint lists by `min_prefix_bases` and `min_suffix_bases` was also rejected: `work/rust-boundary-score45-cutfilter-seed*/` kept SHA256 and counters unchanged but worsened the normal boundary-join aggregate to `4251ms`. A stricter no-overlap min-output precheck likewise stayed out of source: `work/check-boundary-minlen-ab-{old,new}-seed37` and `seed53` kept component FASTA SHA256 identical, but boundary-join time changed from `398 -> 512ms` and `415 -> 438ms`, respectively.

The accepted overlap follow-up keeps the descending length order but skips lengths whose right-prefix terminal base cannot match the left suffix terminal base. `work/rust-boundary-score45-overlaplastbyte-seed*/` preserves component FASTA SHA256 on all six seeds and lowers the normal boundary-join aggregate from `3860ms` to `3540ms`, with candidate generation falling from `3578ms` to `3250ms`. The diagnostic rerun keeps the same cutpoint/top-bound/novel-marker counters and reports `3623ms` boundary-join aggregate.

Adding the other endpoint necessary condition before the slice comparison was rejected: `work/rust-boundary-score45-overlapendpoints-seed*/` preserved SHA256 but worsened the normal boundary-join aggregate to `3762ms`, so the extra branch loses to the existing cheap first-byte mismatch inside slice comparison.

Reversing the per-pair right cutpoint traversal was rejected: `work/rust-boundary-score45-rightrev-seed*/` preserved component FASTA SHA256, but the normal boundary-join aggregate was essentially unchanged (`3536ms`) while diagnostics counters drifted because different transient candidates reached the per-pair top set before final replacement. The accepted top-bound follow-up instead keeps traversal order fixed and replaces the `Ordering::then_with` chain in `BoundaryJoinPendingSpec` comparisons with a strict hand-written `is_better` predicate used by both top-bound checks and push-top replacement. `work/rust-boundary-score45-speccmp-seed*/` preserves SHA256 and counters on all six seeds while lowering the normal boundary-join aggregate from `3540ms` to `3291ms`, with candidate generation falling from `3250ms` to `3006ms`; the diagnostic aggregate falls to `3142ms`. A smaller candidate-local top-entry reuse was tested but rejected after rebuilding the release binary for a fair comparison: `work/rust-boundary-score45-speccmp-current-seed*/` preserves SHA256 and gives a current baseline of `3163ms` boundary-join aggregate and `2886ms` candidate generation, while rebuilt top-entry runs `work/rust-boundary-score45-topentry-final-seed*/` and `work/rust-boundary-score45-topentry-final-repeat-seed*/` preserve SHA256 and counters but worsen the aggregate to `3632ms`/`3457ms` and candidate generation to `3345ms`/`3188ms`. Earlier topentry-named runs made before `target/release/mintx` was rebuilt should not be used as timing evidence.

The next source cleanup removes a redundant per-pair pending-candidate sort and truncate in the boundary-join caller. `boundary_join_pair_candidates` already keeps only the top `max_candidates_per_pair` specs and returns them in the same ranking order, so the caller can stream those candidates directly into duplicate/containment checks. A unit test fixes that ranked-and-capped contract. The controlled six-seed large-skew A/B (`work/rust-boundary-score45-pendingsort-{restore,cleanup}-seed*/`) preserves both `mintx.component_paths.fa` and `mintx.paths.fa` SHA256 on every seed, but does not support a boundary-join speed claim: aggregate boundary-join time changes from `3295ms` to `3355ms`, candidate generation from `3016ms` to `3083ms`, and write-component-paths from `9255ms` to `9081ms`. Treat this as source simplification with output equivalence, not as a promoted performance win.

The bucket counter now uses a fixed 32-slot monotone minimizer deque instead of a per-read `VecDeque`, plus a bitmask bucket index for power-of-two bucket counts. The six-seed `work/rust-bucket-minideque*` checks preserve component FASTA SHA256 and all count/output cardinalities versus `work/rust-boundary-score45-speccmp-current-seed*/`. Aggregate `phase_count_kmers_ms` drops from `9718` to `9519` and `9367` on the two fixed-deque runs; the combined fixed-deque/power-of-two run reports `9517`. Total runtime remains noisy because component-path and bridge-thread timings varied independently, so record this as a count-side runtime cleanup rather than a new end-to-end speed claim.

Bucket run writing now reuses one `PendingRun` suffix buffer across input reads instead of allocating a fresh suffix vector for every bucket run. `work/rust-bucket-runscratch-seed*/` and `work/rust-bucket-runscratch-repeat-seed*/` keep all principal FASTA/TSV outputs byte-identical to `work/rust-bridge-packedlinks-repeat-seed*/`, with unchanged bucket temp bytes, max-loaded bucket k-mers, solid k-mers, unitigs, pair-link counts, and component-path counts. Aggregate `phase_count_kmers_ms` improves from `9042` to `8967` and `8743`; total runtime is mixed/noisy in the first run (`23982ms` to `24025ms`) but improves in the repeat (`23616ms`), so keep this as a count-side allocation cleanup.

Bucket run decoding now mirrors that allocation cleanup by reusing one packed-suffix scratch buffer while streaming run-compressed bucket files, instead of allocating a fresh suffix byte vector for each decoded run. `work/rust-bucket-decodescratch-smoke-seed*/` preserves both component-path and path FASTA SHA256 on all six large-skew seeds, with unchanged solid k-mers, distinct k-mers, bucket temp bytes, max-loaded bucket k-mers, and component-path counts versus `work/rust-boundary-score45-pendingsort-cleanup-seed*/`. Aggregate `phase_count_kmers_ms` improves from `8325` to `7813`; total phase time changes from `24170ms` to `23948ms`, so keep the claim focused on count-side allocation/runtime cleanup.

The paired-read bridge threader no longer materializes a temporary concatenated fragment unitig list before updating `pair_links`; it adds left-read windows, the left/right boundary window, and right-read windows directly. `work/rust-bridge-nofragcopy-seed*/` and `work/rust-bridge-nofragcopy-repeat-seed*/` preserve component FASTA SHA256 plus `pair_link_edges`, `pair_fragments`, bridge-index k-mer counts, duplicate-kmer counts, and component-path counts versus `work/rust-bucket-minideque-mask-seed*/`. Aggregate `phase_thread_bridges_ms` improves from `4739` to `4463` and `4375`; treat this as a bridge-threading allocation/runtime cleanup.

The bridge/pair-link collection maps now count hot-path links with packed `u64` unitig-pair keys and a direct `u64` hasher, then convert back to the public `HashMap<(usize, usize), u32>` shape before downstream component analysis. `work/rust-bridge-packedlinks-seed*/` and `work/rust-bridge-packedlinks-repeat-seed*/` keep `mintx.fa`, component paths, components, pair links, paths, and junction contigs byte-identical to `work/rust-bridge-nofragcopy-repeat-seed*/` across all six large-skew seeds, with unchanged `pair_link_edges`, `pair_fragments`, bridge-index counts, duplicate-kmer counts, and component-path counts. Aggregate `phase_thread_bridges_ms` drops from `4375` to `4037` and `4079` in the two packed runs; total runtime also improves modestly (`24219ms` to `23956ms` and `23982ms`), while count/component-path phases still show normal noise.

The bridge window updater now counts packed adjacent links with an explicit previous/current loop instead of `seen.windows(2)` in the hot path. `work/rust-bridge-seenloop-smoke-seed*/` keeps component paths, paths, pair links, components, and junction contigs byte-identical to `work/rust-bucket-decodescratch-smoke-seed*/` on all six large-skew seeds, with unchanged pair-link edge and component-path counts. Aggregate `phase_thread_bridges_ms` changes from `4066` to `4019`, and total phase time moves from `23948ms` to `23540ms`; record this as a small bridge hot-loop cleanup, not as an independent component-path speed claim.

The paired-read bridge updater now updates bridge links and pair links for within-read windows in one adjacent-window pass, then adds only the cross-read boundary window to pair links. `work/rust-bridge-dualmap-smoke-seed*/` preserves raw unitigs, component paths, paths, pair links, components, and junction contigs byte-identically against `work/rust-bridge-seenloop-smoke-seed*/` across all six large-skew seeds, with unchanged pair-link edges, pair fragments, and component-path counts. Aggregate `phase_thread_bridges_ms` changes from `4019` to `3973`; total phase time is flat (`23540ms` to `23526ms`), so keep the claim scoped to paired bridge-loop cleanup.

Paired-mode pair-link construction now clones the completed within-read bridge map and merges a boundary-only pair-link map, avoiding paired map updates for every within-read window. `work/rust-bridge-boundarymerge-smoke-seed*/` keeps raw unitigs, component paths, paths, pair links, components, and junction contigs byte-identical to `work/rust-bridge-dualmap-smoke-seed*/` on all six large-skew seeds, with unchanged pair-link edges, pair fragments, and component-path counts. Aggregate `phase_thread_bridges_ms` changes from `3973` to `3929`; total phase time worsens in the same noisy run (`23526ms` to `24624ms`), so this is retained as a bridge-only hash-update cleanup rather than an end-to-end speed result.

Component pair-evidence reporting now computes pair-consistency and long-pair support together when both are needed, avoiding duplicate path scans in confidence/source-sink summaries while leaving the single-metric helpers intact. `work/rust-component-pairevidence-smoke-seed*/` keeps raw unitigs, component paths, paths, pair links, components, and junction contigs byte-identical to `work/rust-bridge-boundarymerge-smoke-seed*/` across all six large-skew seeds, with unchanged pair-link edges and component-path counts. Aggregate `phase_write_component_paths_ms` changes from `9491` to `9176`, and total phase time changes from `24624ms` to `23835ms`; the boundary-join timing movement in the same run is treated as normal phase noise because candidate generation logic did not change.

The direct-rate-vector variant of that summary cleanup was rejected. `work/rust-component-pairsummary-smoke-seed*/` preserves all principal outputs against `work/rust-component-pairevidence-smoke-seed*/`, but worsens aggregate `phase_write_component_paths_ms` from `9176` to `9632` and total phase time from `23835ms` to `24584ms`; keep the accepted intermediate-evidence-vector implementation.

The analogous final-record pair-evidence summary variant was also rejected. `work/rust-component-recordpairsummary-smoke-seed*/` preserves all principal outputs against `work/rust-component-pairevidence-smoke-seed*/` and lowers only the tiny summarize subphase (`14ms` to `9ms`), while aggregate `phase_write_component_paths_ms` worsens from `9176` to `9603` and total phase time from `23835ms` to `24847ms`; keep the original final-record summary calls.

The boundary-join component median variant was rejected too. `work/rust-boundary-medianpair-smoke-seed*/` preserves all principal outputs and boundary-join counters against `work/rust-component-pairevidence-smoke-seed*/`, but worsens aggregate boundary pair-scan time from `2937ms` to `3235ms`, boundary-join time from `3112ms` to `3400ms`, `phase_write_component_paths_ms` from `9176` to `9635`, and total phase time from `23835ms` to `26364ms`; keep the separate pair/long median scans.

`bench/rerun_mintx_matrix.py` and `bench/compare_mintx_runs.py` standardize these source-level MinTx A/B checks. The rerun helper reads the chosen `matrix.tsv` row's `command`, rewrites the existing run root to a new run root, can replace or append valued command flags with repeated `--set-arg=--flag=value`, can append valueless flags with repeated `--append-arg=--flag`, writes a per-seed `rerun.log`, and emits a small TSV summary. `--base-pattern` may be repeated, in which case the first pattern with a `matrix.tsv` for that seed is used, so split seed panels can be replayed as one command. With `--boundary-candidate-summary-out` and optional `--boundary-candidate-records-out` plus repeated `--boundary-candidate-per-record-pattern`, it can also summarize successful or skipped rerun boundary-join candidate FASTAs through `bench/summarize_boundary_join_candidates.py` while preserving seed labels for truth joins. Adding `--boundary-candidate-analysis-out` and optional `--boundary-candidate-gates-out`/`--boundary-candidate-recommend-out` then forwards the parsed records to `bench/analyze_boundary_join_candidate_records.py`, so effect/support rescue gates can be ranked in the same replay command. Add `--boundary-candidate-analysis-variant-plan-out PATH --boundary-candidate-analysis-base-compare-arg "..."` to have the same rerun emit runner-ready `compare_variant` / `compare_arg` rows for replayable record-level recommendations, and add `--boundary-candidate-analysis-require-variant-plan` when an unsupported or empty replay plan should fail immediately. This replaces the ad hoc Python snippets previously used to replay six-seed smoke commands:

```bash
python3 bench/rerun_mintx_matrix.py \
  --base-pattern 'work/rust-component-pairevidence-smoke-seed{seed}' \
  --new-pattern 'work/rust-next-probe-smoke-seed{seed}' \
  --seeds 31,37,43,47,53,59 \
  --set-arg=--component-boundary-join-rescue-min-bridge-support-sum=1000 \
  --out work/rust-next-probe-rerun.tsv
```

After rerunning, `bench/compare_mintx_runs.py` SHA-compares principal FASTA/TSV outputs, reports selected `mintx.report.tsv` counter mismatches, and sums selected phase timings across seeds. Principal files missing from both sides are ignored, so component-only reruns are not marked mismatched just because optional path/pair/component diagnostics were not requested. For example:

```bash
python3 bench/compare_mintx_runs.py \
  --base-pattern 'work/rust-component-pairevidence-smoke-seed{seed}' \
  --new-pattern 'work/rust-boundary-medianpair-smoke-seed{seed}' \
  --seeds 31,37,43,47,53,59 \
  --variant bucket \
  --out work/rust-boundary-medianpair-ab.tsv
```

The accepted pair-evidence cleanup is captured in `work/rust-component-pairevidence-ab.tsv`: no principal file or counter mismatches, with aggregate `phase_write_component_paths_ms` moving from `9491` to `9176` and `phase_total_ms` from `24624` to `23835`. The rejected boundary-median probe is captured in `work/rust-boundary-medianpair-ab.tsv`: again no output/counter mismatches, but `component_path_phase_boundary_join_pair_scan_ms` worsens from `2937` to `3235`, `component_path_phase_boundary_join_ms` from `3112` to `3400`, and `phase_total_ms` from `23835` to `26364`.

The rerun helper itself was checked in dry-run mode against seeds `31,37` in `work/rust-rerun-tool-dry.tsv`, and with `--skip-existing-report` against existing `work/rust-boundary-rateevidence-smoke-seed31/37` outputs in `work/rust-rerun-tool-skip.tsv`.

The same A/B harness rejected the boundary cross-pair support vector probe in `work/rust-boundary-crossvec-ab.tsv`. That probe replaced the right-window `HashMap` and unsorted adjacency used by `boundary_join_cross_pair_metrics` with sorted vectors and merge-style intersection. Principal outputs and selected counters stayed identical, but the six-seed aggregate worsened: boundary pair-scan `2937 -> 3031`, boundary-join `3112 -> 3201`, `phase_write_component_paths_ms` `9176 -> 9297`, and `phase_total_ms` `23835 -> 24465`. Do not repeat this direction unless a future profile shows much denser pair-link adjacency.

`work/rust-boundary-rateevidence-ab.tsv` captures the retained pair-gate cleanup. The Rust implementation now computes pair-consistency and long-pair cross-boundary evidence together for each boundary-join record pair, while keeping the existing `HashMap` right-window counts. The six-seed check preserves principal outputs and selected counters, and drops `component_path_phase_boundary_join_pair_gate_ms` from `89` to `32`; `phase_write_component_paths_ms` is flat/slightly lower (`9176 -> 9131`) and total phase time is flat/slightly lower (`23835 -> 23766`). Because boundary-join aggregate timing moves the other way in the same noisy run (`3112 -> 3260`), treat this as a local duplicate-scan cleanup only.

`bench/diagnose_path_records.py` writes per-record evidence diagnostics for MinTx path FASTA outputs. It parses MinTx path headers with start/whitespace-anchored field names, so suffixes inside names such as `bridge_edges` and `graph_fill_edges` are not misread as separate `edges` fields. It computes capped input-read canonical k-mer support per record, can optionally add per-record internal/external pair-link support from a MinTx `--pair-links` TSV, and can optionally run Bowtie2 to add primary/proper alignment counts per record. This is useful for public-data compactness work where short records look redundant but may still recruit reads:

```bash
python3 bench/diagnose_path_records.py \
  --assembly work/compare-public-drr016127-20k-mintx-k31-.../rep1/mintx.paths.fa \
  --left work/public-drr016127-20k/reads_1.fq.gz \
  --right work/public-drr016127-20k/reads_2.fq.gz \
  --pair-links work/probe-d16-density462300-pairlink-trace/mintx.pair_links.tsv \
  --out work/probe-d16-current-record-diagnostics.tsv \
  --kmer 31 \
  --read-kmer-weight-cap 20 \
  --remap \
  --bowtie2-index-prefix work/compare-public-drr016127-20k-mintx-k31-.../rep1/mintx.remap.bt2
```

`bench/proto_alignment_setcover.py` is an oracle-style post-output selector diagnostic. It aligns reads back to an already emitted FASTA with Bowtie2 `-k`, greedily selects records by marginal aligned read keys per emitted base, writes budgeted FASTA subsets, and can remap each subset. Use it only to test whether a final selector could plausibly close a compactness gap:

```bash
python3 bench/proto_alignment_setcover.py \
  --assembly work/probe-d16-density462300-pairlink-trace/mintx.paths.fa \
  --left work/public-drr016127-20k/reads_1.fq.gz \
  --right work/public-drr016127-20k/reads_2.fq.gz \
  --outdir work/probe-d16-density462300-alignment-setcover-script \
  --budgets 438900,450000,462300 \
  --penalties 0,100 \
  --alignments-per-read 5 \
  --threads 4 \
  --remap
```

For component-path crossover experiments, add `--component-crossover-paths-per-component N` and `--component-crossover-min-length-fraction F` to `bench/matrix.py`, or the corresponding `--mintx-*` options to `bench/compare.py`. The current defaults are `8` crossover paths per component and a `0.55` component-relative length floor, which add bounded selected-path prefix/suffix recombinations at shared unitigs, direct existing candidate edges between selected paths, direct shortcut edges within a selected path, and short support-gated connector walks while rejecting short redundant crossover records. Terminal extension is now on by default with `--component-terminal-extend-edges 2`; set it to `0` to disable the guarded extension of selected component paths along unique terminal candidate edges. `--component-crossover-connector-edges` now defaults to `2`, and `--component-crossover-connector-min-support` defaults to `5`; set connector edges below `2` to disable connector walks, or set min support to `0` to remove the support gate during diagnostics. Reports split connector-derived crossover attempts into raw, accepted, and rejected counts so connector scoring can be calibrated separately from direct crossovers.

SOTA claims require stronger evidence:

1. public datasets;
2. fixed versions and parameters for all tools;
3. repeated runs;
4. assembly-quality metrics in addition to time/RAM;
5. scripts and raw reports committed to the repository.

After collecting one or more `summary.tsv`, `summary.aggregate.tsv`,
`panel_summary.tsv`, or `real_read_summary.tsv` files, use
`bench/summarize_tool_leaderboard.py` to turn those raw reports into a compact
tool-level table:

```bash
python3 bench/summarize_tool_leaderboard.py \
  --summary work/compare-large192-skew64-seed37/summary.tsv \
  --summary work/compare-large192-skew64-seed53/summary.tsv \
  --out work/large192-tool-leaderboard.tsv
```

The leaderboard pairs tools within the same dataset/sample/seed/replicate,
auto-selects a truth-aware quality metric when present and otherwise falls back
to `remap_overall_alignment_rate`, then reports win counts and mean ranks for
quality, partial-inclusive interval recovery, mean transcript coverage,
transcript k-mer recovery, wall time, peak RSS, compactness, and remap density
whenever those columns exist in the input summaries. If full-recall and
mean-coverage columns are both available, it also derives full-recovery
coverage gaps and conversion rates. These columns separate "sequence is already
partly covered" from "one full transcript record was recovered", which is useful
when calibrating bridge, terminal-extension, and stitch candidates. Add
`--label-column compare_variant` when a panel intentionally treats MinTx
operating points such as `high` and `low` as separate contenders; otherwise
compare variants are averaged under the same tool label and should be inspected
with `bench/summarize_compare_variants.py`.

When multiple partial summary files cover the same panel rows, the default
leaderboard pairing uses panel/sample/species/scenario/seed metadata before
falling back to input path columns, so tools can be split across runs or
different output directories without losing pairwise ranks.

To calibrate native component weak-terminal trimming against the current
baseline on one prepared dataset, run:

```bash
python3 bench/probe_component_terminal_trim.py \
  --left work/degraded_1.fq \
  --right work/degraded_2.fq \
  --truth work/degraded.transcripts.fa \
  --outdir work/probe-component-terminal-trim \
  --mintx-bin target/release/mintx \
  --revcomp-right \
  --component-preset large-degraded \
  --scan-kmers 64 \
  --min-runs 2 \
  --count-slacks 0,1,2 \
  --max-bases 8,16,32 \
  --include-preset degraded-clean
```

The probe runs `bench/compare.py --tools mintx` for a no-trim baseline and each
requested `--component-terminal-trim-weak-kmers` setting, then writes
`summary.tsv` with recall/precision/chimeric-rate deltas when truth is present,
or read-remap deltas when `--read-remap` is used. The
`--include-preset degraded-clean` option adds the current named preset as a
separate row so the calibrated assembler option can be tracked beside the
manual grid. It is intended to decide whether a native single-pass setting can
replace or narrow the slower `mintx_multimin` degraded-RNA rescue path on
broader simulated and public-read panels.

Aggregate repeated seeds, species, or panels with:

```bash
python3 bench/summarize_component_terminal_trim.py \
  --summary seed7 work/probe-component-terminal-trim-degraded-seed7/summary.tsv \
  --summary seed13 work/probe-component-terminal-trim-degraded-seed13/summary.tsv \
  --summary seed17 work/probe-component-terminal-trim-degraded-seed17/summary.tsv \
  --out work/probe-component-terminal-trim-degraded-aggregate/summary.tsv
```

The aggregate ranks settings that pass all quality/resource thresholds first,
then favors smaller output. It also writes `selection_rank`, `recommended`,
`selection_status`, and `selection_reason`, excluding the no-trim baseline from
cleanup-candidate ranking and recording which threshold rejected a failed row.
On the current three degraded synthetic seeds, `trim_s64_r2_c0_b16` is the best
manual native cleanup candidate and is marked `recommended=true` in
`work/probe-component-terminal-trim-degraded-aggregate/summary.selection.tsv`:
full-interval recall, k-mer precision, uncontained records, and chimeric rate
match baseline, while mean component output bases fall to `0.9882` of baseline
and mean trimmed bases are `324.7`. The named `preset_degraded-clean` row in the
same aggregate passes all three seeds and matches that manual row on quality,
output-base ratio, and trimmed bases; its timing/RSS values are from separate
reuse-added runs and should be treated as ordinary run-to-run timing evidence.
This is cleanup evidence, not yet a replacement for the high-recall
`mintx_multimin` path. The same setting can now be invoked as
`--component-terminal-trim-preset degraded-clean` in `mintx assemble`, or as
`--mintx-component-terminal-trim-preset degraded-clean` in `bench/compare.py`
and the adaptive wrapper.

For simulated truth-aware comparisons across assemblers, `bench/compare.py` can now evaluate each successful tool output directly:

```bash
python3 bench/compare.py \
  --left work/isoform-smoke/iso_1.fq \
  --right work/isoform-smoke/iso_2.fq \
  --truth work/isoform-smoke/iso.transcripts.fa \
  --outdir work/bench-compare-tiebreak \
  --mintx-bin target/release/mintx \
  --tools mintx,rnaspades,trinity,rnabloom,translig \
  --threads 12 \
  --repeats 3 \
  --mintx-revcomp-right \
  --mintx-counter bucket \
  --mintx-buckets 64 \
  --mintx-minimizer-len 10 \
  --mintx-max-bucket-kmers 1000000 \
  --mintx-bucket-overflow chunk \
  --mintx-merge-fan-in 64 \
  --mintx-pair-links \
  --mintx-components \
  --mintx-paths \
  --mintx-component-paths \
  --mintx-path-fill-graph \
  --mintx-min-path-len 125 \
  --k 25 \
  --min-count 4 \
  --min-len 100
```

For public or otherwise truth-free RNA-seq inputs, omit `--truth` and add `--read-remap` so every successful assembly gets comparable FASTA size/N50 stats plus a Bowtie2 remapping summary:

Small public-data subsets can be prepared directly from ENA run accessions without installing SRA Toolkit:

```bash
python3 bench/prepare_public_reads.py \
  --accession DRR001237 \
  --outdir work/public-drr001237-20k \
  --max-pairs 20000
```

This queries the ENA Portal `read_run` file report, streams the paired `fastq_ftp` files over HTTPS, writes synchronized `reads_1.fq.gz` and `reads_2.fq.gz`, and records source URLs, run metadata, output byte counts, and SHA-256 checksums in `metadata.json`.

```bash
python3 bench/compare.py \
  --left reads_1.fq.gz \
  --right reads_2.fq.gz \
  --outdir work/compare-public-remap \
  --mintx-bin target/release/mintx \
  --tools mintx,rnaspades,trinity,rnabloom \
  --threads 12 \
  --repeats 3 \
  --read-remap \
  --mintx-revcomp-right \
  --mintx-counter bucket \
  --mintx-component-preset large-skew \
  --mintx-pair-links \
  --mintx-components \
  --mintx-paths \
  --mintx-component-paths \
  --mintx-path-fill-graph \
  --k 25 \
  --min-count 4 \
  --min-len 100
```

On the first public-data smoke subset, `work/public-drr001237-20k`, ENA run `DRR001237` is paired-end RNA-seq from *Fagopyrum esculentum*. The subset contains `20000` read pairs; `metadata.json` records left/right SHA-256 values `57e3c697dbe2d860e6f32dd459b74dd531c3ed6eda66ffbb6f43f4b3b723a393` and `b3eb5cadf198712f12224db06bc087afdd8fbed9285a710c870bb62540056cc2`. Because this is a shallow subset, the MinTx public-smoke setting lowers the solid k-mer threshold to `--min-count 2` and output length to `--min-len 50`, and does not reverse-complement right reads.

`work/compare-public-drr001237-20k-mintx-m2-fasttools-r3/summary.aggregate.tsv` compares MinTx, rnaSPAdes, and RNA-Bloom for three repeats with `--read-remap`. MinTx has mean wall time `0.445666666667s`, mean peak RSS `19,058,688` bytes, mean retained output `1,183,471.33333` bytes, `1441` assembly records, `81,102` assembly bases, N50 `51`, and Bowtie2 overall alignment rate `0.1307`. rnaSPAdes has mean wall time `1.915s`, mean peak RSS `145,499,477.333` bytes, mean retained output `1,012,725` bytes, `68` records, `20,968` bases, N50 `305`, and remap rate `0.0824`. RNA-Bloom has mean wall time `6.49933333333s`, mean peak RSS `927,544,661.333` bytes, mean retained output `1,215,865.66667` bytes, about `353.333333333` records, `27,318` bases, N50 `71`, and remap rate `0.0497666666667`.

Trinity was run once on the same subset in `work/compare-public-drr001237-20k-trinity/summary.tsv`: it finished in `170.095s`, used `660,267,008` bytes peak RSS, retained `45,299,292` bytes across `142` files, emitted `40` records and `12,838` bases with N50 `321`, and reached remap rate `0.0531`.

The second public-data smoke subset, `work/public-drr001624-20k`, uses ENA run `DRR001624`, paired-end human RNA-seq, also subsetted to `20000` read pairs. `metadata.json` records left/right SHA-256 values `b2338eb4579441309e5de77d3588b257ee78dd97219e57deff4e652ffe19c3da` and `73104310693c8c4453462b24222480dc314f2eb385ac8f9ab6eb53cfe84df8eb`.

`work/compare-public-drr001624-20k-mintx-m2-fasttools-r3/summary.aggregate.tsv` compares MinTx, rnaSPAdes, and RNA-Bloom for three repeats. MinTx has mean wall time `0.653666666667s`, mean peak RSS `21,883,562.6667` bytes, mean retained output `1,175,384` bytes, `1243` records, `99,889` bases, N50 `75`, and Bowtie2 remap rate `0.1186`. rnaSPAdes has mean wall time `3.91633333333s`, mean peak RSS `186,370,730.667` bytes, mean retained output `2,258,887.33333` bytes, `227` records, `67,885` bases, N50 `295`, and remap rate `0.1503`. RNA-Bloom has mean wall time `6.67533333333s`, mean peak RSS `938,045,440` bytes, mean retained output `1,253,205.66667` bytes, `42` records, `20,261` bases, N50 `923`, and remap rate `0.0951`. The single Trinity baseline in `work/compare-public-drr001624-20k-trinity/summary.tsv` finished in `437.672s`, used `660,299,776` bytes peak RSS, retained `75,718,170` bytes across `277` files, emitted `113` records and `44,559` bases with N50 `372`, and reached remap rate `0.1319`.

Two additional public subsets broaden the shallow panel beyond the first Fagopyrum/human pair. `work/public-drr016127-20k` uses ENA run `DRR016127`, paired-end *Arabidopsis thaliana* RNA-seq, and records left/right SHA-256 values `da4ec08a22331cf71dc05b7c06b59e5966371e06f92147d2c77fc63317db4351` and `d3926adc05c505ea0bee3200a040d5ee0e9835ab44d0abc18ad4338c68d9f34c`. `work/public-drr067136-20k` uses ENA run `DRR067136`, paired-end *Danio rerio* RNA-seq, and records left/right SHA-256 values `0f1aeb1dcbf6eccf295a1803f376061794bef9bc1b88867833f0c6be040b7430` and `94a4083c151d6bae483eb9c79b5139d112b35e8612b05a5572962ac6fe82a0b4`.

On `DRR016127`, `work/compare-public-drr016127-20k-lowdepth-r3/summary.aggregate.tsv` records low-depth MinTx at `2.28466666667s`, `56,020,992` bytes RSS, remap `0.4285`, rnaSPAdes at `5.62133333333s`, `188,183,893.333` bytes RSS, remap `0.5603`, and RNA-Bloom at `7.75066666667s`, `1,034,028,373.33` bytes RSS, remap `0.4123`. On `DRR067136`, `work/compare-public-drr067136-20k-lowdepth-r3/summary.aggregate.tsv` records low-depth MinTx at `2.80866666667s`, `54,132,736` bytes RSS, remap `0.1642`, rnaSPAdes at `5.75133333333s`, `180,183,040` bytes RSS, remap `0.2763`, and RNA-Bloom at `8.20766666667s`, `1,037,301,077.33` bytes RSS, remap `0.154`.

The follow-up public-remap MinTx setting uses `k=21`, `--min-count 1`, `--min-len 100`, `--paths`, and `--path-fill-graph` without `--component-paths`. On `DRR001624`, `work/compare-public-drr001624-20k-mintx-public-remap-r3/summary.aggregate.tsv` records mean wall time `3.31333333333s`, mean peak RSS `182,936,917.333` bytes, retained output `3,706,216.66667` bytes, `1046` records, `149,126` bases, N50 `125`, and Bowtie2 remap rate `0.1705`. This beats rnaSPAdes on remap rate for this shallow human subset while staying slightly faster and slightly lower-RSS, but emits more final output. The same setting does not generalize to `DRR001237`: `work/compare-public-drr001237-20k-mintx-public-remap-r3/summary.aggregate.tsv` records `1.768s`, `112,784,725.333` bytes RSS, `222` records, `28,603` bases, N50 `124`, and remap rate `0.0637`, below both the low-depth MinTx setting and rnaSPAdes on that subset.

`mintx assemble --profile-only` now supports cheap preflight profiling: it counts k-mers, writes the usual `--report`, and exits before unitig construction or graph evidence passes. `bench/run_mintx_adaptive.py` uses that preflight to choose among three lean public settings: short reads use `low_depth_m2_l50_component`; reads at least `70` bp use `public_remap_k21_m1_l100_paths_fill`; reads at least `95` bp use the longer-k `public_remap_k31_m1_l100_paths_fill`. The `k31` long-read branch was added after the first four-public-set pass showed that `k21,m1` improved remap on 100 bp reads but carried avoidable RSS and output overhead.

The path-threading bridge index was then changed from a large `HashMap<u64, usize>` to a sorted compact index with binary-search lookups. This lowers the `min_count=1` public-remap memory profile while preserving the same path output and remap rates.

`bench/compare.py --tools mintx_adaptive --repeats 3 --read-remap` validates the adaptive selector with preflight overhead included. In `work/compare-public-drr001237-20k-adaptive-compactindex-r3/summary.aggregate.tsv`, the selector chooses `low_depth_m2_l50_component` and records `0.712666666667s`, `21,113,514.6667` bytes RSS, retained output `838,469.333333` bytes, and remap `0.1307`. In `work/compare-public-drr001624-20k-adaptive-compactindex-r3/summary.aggregate.tsv`, it chooses `public_remap_k21_m1_l100_paths_fill` and records `3.727s`, `131,010,560` bytes RSS, retained output `445,355` bytes, and remap `0.1705`. In `work/compare-public-drr016127-20k-adaptive-compactindex-r3/summary.aggregate.tsv`, it chooses `public_remap_k31_m1_l100_paths_fill` and records `3.71s`, `125,367,637.333` bytes RSS, retained output `8,402,225` bytes, and remap `0.963`. In `work/compare-public-drr067136-20k-adaptive-compactindex-r3/summary.aggregate.tsv`, it also chooses `k31` and records `4.57233333333s`, `148,684,800` bytes RSS, retained output `8,927,379` bytes, and remap `0.7903`.

`bench/summarize_public_panel.py` merges repeated-run `summary.aggregate.tsv` files and single-tool `summary.tsv` baselines into one public panel table. It also accepts `--tool-variant SUMMARY_TSV TOOL VARIANT`, which adds `tool_variant` and `tool_label` columns so multiple MinTx settings can be compared without duplicating the external-tool names. Bowtie2 provenance columns from `--read-remap` (`remap_bowtie2`, `remap_bowtie2_build`, `remap_index_command`, and `remap_command`) are kept near the remap metrics, so merged public tables remain auditable after conda/PATH changes. The current four-run panel is in `work/public-panel-20k/summary.tsv`: `mintx_adaptive:adaptive_readlen_ratio_compact_index` is faster, lower-RSS, and higher-remap than rnaSPAdes on all four shallow subsets. This is useful early public evidence after the compact-index memory fix, not a broad public-dataset SOTA claim.

`bench/summarize_public_operating_points.py` turns those public-panel tables into a paired baseline view. It collapses duplicate `tool_label` rows per dataset, matches every non-baseline row to the same dataset's baseline label (default `rnaspades`), and writes remap, remap/Mbase, runtime, RSS, and assembly-size deltas/ratios plus boolean win flags. Candidate and baseline Bowtie2 provenance columns are both carried through, so a compactness win can be audited against the exact remap executables and commands used:

```bash
python3 bench/summarize_public_operating_points.py \
  --summary work/public-panel-20k/current-compact-r3-summary.tsv \
  --summary work/public-panel-20k/compact-rolling-summary.tsv \
  --summary work/public-panel-20k/d001237-component-readcover-operating-points-current.tsv \
  --summary work/public-panel-20k/d001624-compact-readcover-summary.tsv \
  --summary work/public-panel-20k/d001624-approx4-pathcompat-summary.tsv \
  --summary work/public-panel-20k/d001624-near90-summary.tsv \
  --candidate-tool mintx_adaptive \
  --out work/public-panel-20k/operating-point-deltas.tsv
```

The current `work/public-panel-20k/operating-point-deltas.tsv` has `45` candidate rows, and `work/public-panel-20k/operating-point-deltas.top3.tsv` is the same view with `--top-per-group 3`. In that paired view, the D16 `d16-density-aggressive` revprefix adaptive row and the D67 `d067136-density` preset row have `all_core_win=true` versus local rnaSPAdes, meaning they clear remap, remap/Mbase, wall time, and peak RSS together. The D001237 `d001237-density` component row and the updated D001624 `d001624-density` near90 path row have `core_win_count=3`: they preserve or exceed rnaSPAdes remap while staying faster and lower-RSS, but still trail rnaSPAdes by remap/Mbase.

The focused rerun in `work/public-panel-20k/redundancy-summary.tsv` compares only `mintx_adaptive` and rnaSPAdes with the new truth-free redundancy and compactness columns. Exact duplicate and strict longer-record containment fractions are `0` for both tools on these four outputs, so the remaining public-data concern is not literal duplicate FASTA records but output breadth. MinTx adaptive still wins wall time, peak RSS, and read remap on all four subsets, but rnaSPAdes is more compact by `remap_per_assembly_mbase`: `DRR001237` MinTx `1.61155088654` vs rnaSPAdes `3.9297977871`, `DRR001624` `1.1433284605` vs `2.21403844737`, `DRR016127` `0.420239575833` vs `1.27622839546`, and `DRR067136` `0.321752339045` vs `0.871202088615`. The next public-data SOTA criterion is therefore to keep the current speed/RSS/remap advantage while reducing long-read path-fill output breadth.

`--path-min-mean-cov` and `--path-min-bridge-support-sum` now provide explicit final-FASTA pruning gates for sparse `--paths` output. They do not change graph construction or component inference; they only suppress low-support path records after `--min-path-len` has passed. The first compact long-read probe uses `k=31,m=1,l=100,--paths,--path-fill-graph,--path-min-mean-cov 1.000001`. On `DRR016127`, `work/compare-public-drr016127-20k-mintx-k31-covgt1-compact-r3/summary.aggregate.tsv` records `3.386s`, `126,728,874.667` bytes RSS, `3,730` records, `570,677` assembly bases, N50 `152`, remap `0.5452`, and `17,023` filtered path records; the high-remap adaptive output had `2,291,550` bases and remap `0.963`, while rnaSPAdes had `439,028` bases and remap `0.5603`. On `DRR067136`, `work/compare-public-drr067136-20k-mintx-k31-covgt1-compact-r3/summary.aggregate.tsv` records `4.326s`, `153,194,496` bytes RSS, `3,943` records, `580,598` bases, N50 `145`, remap `0.3348`, and `18,556` filtered path records; this keeps remap above rnaSPAdes (`0.2763`) but remains less compact by `remap_per_assembly_mbase`. The pruning gate is therefore a useful diagnostic and compact-output knob, not yet the final public default.

`--path-max-output-bases` is the second compact-output knob: after the length/coverage/support filters pass, it ranks sparse path records by multi-read coverage, bridge support, direct bridge edges, and length, then emits only the highest-ranked records within a total base budget. `--path-max-output-read-base-fraction` derives that budget from input read bases, with an explicit base budget taking precedence. The `0.16` read-base-fraction long-read probe is about a 646k-base cap on these 20k-pair subsets and keeps rnaSPAdes-beating remap while cutting most of the singleton tail. `work/compare-public-drr016127-20k-mintx-k31-budget016-r3/summary.aggregate.tsv` records `3.31s`, `131,048,789.333` bytes RSS, `4,459` records, `646,363` bases, remap `0.5656`, and `16,294` budget-filtered path records, compared with rnaSPAdes remap `0.5603`. `work/compare-public-drr067136-20k-mintx-k31-budget016-r3/summary.aggregate.tsv` records `4.22833333333s`, `155,632,981.333` bytes RSS, `4,578` records, `646,331` bases, remap `0.354`, and `17,921` budget-filtered records, compared with rnaSPAdes remap `0.2763`. `bench/compare.py --tools mintx_adaptive --mintx-path-max-output-read-base-fraction 0.16` passes the same budget through the adaptive wrapper; the smoke run in `work/compare-public-drr067136-20k-adaptive-budget016-smoke/summary.tsv` confirmed the wrapper reports effective budget `646,400`, remap `0.354`, and adaptive variant `public_remap_k31_m1_l100_paths_fill`. This is a better compact public preset than pure coverage pruning, but rnaSPAdes still has higher `remap_per_assembly_mbase`, so the next target is smarter low-support clustering or evidence scoring rather than simply tightening the base budget.

`--path-min-novel-kmer-fraction` adds the first evidence-scored marginal-gain filter to that ranked budget. It greedily tracks canonical k-mers already emitted by higher-ranked path records and skips lower-ranked records whose novel k-mer fraction falls below the threshold. The `0.25` probe keeps the same `0.16` read-base-fraction budget but swaps redundant path-tail records for more novel records. `work/compare-public-drr016127-20k-mintx-k31-budget016-novel25-r3/summary.aggregate.tsv` records `3.673s`, `141,433,514.667` bytes RSS, `4,741` records, `646,370` bases, remap `0.57`, `0.881847858038` remap/Mbase, `440` novelty-filtered paths, and `15,572` budget-filtered paths. `work/compare-public-drr067136-20k-mintx-k31-budget016-novel25-r3/summary.aggregate.tsv` records `4.47233333333s`, `162,693,120` bytes RSS, `4,872` records, `646,396` bases, remap `0.3684`, `0.569929269364` remap/Mbase, `380` novelty-filtered paths, and `17,247` budget-filtered paths. The adaptive smoke run in `work/compare-public-drr067136-20k-adaptive-budget016-novel25-smoke/summary.tsv` confirmed the wrapper passes both `--mintx-path-max-output-read-base-fraction 0.16` and `--mintx-path-min-novel-kmer-fraction 0.25`, reporting remap `0.3684` and adaptive variant `public_remap_k31_m1_l100_paths_fill`. This improves remap and remap/Mbase over the previous compact MinTx preset on both long-read subsets, while rnaSPAdes remains more compact by remap/Mbase.

`--path-output-mode read-kmer-cover` is a heavier compactness probe based on a max-coverage objective from information retrieval: after the usual path ranking, it greedily chooses records that add the most capped input-read k-mer support per emitted base. `--path-read-kmer-cover-candidate-limit` keeps this tractable by applying the greedy cover only to a pre-ranked candidate pool. The unitig builder now uses a fixed four-slot neighbor list instead of allocating a small `Vec` for every neighbor lookup, which lowers the long-read `min_count=1` build phase. On `DRR067136`, `work/compare-public-drr067136-20k-mintx-k31-readcover317k-limit5900-neighborlist-r3/summary.aggregate.tsv` uses `--path-max-output-bases 317148 --path-output-mode read-kmer-cover --path-read-kmer-cover-candidate-limit 5900` and records `4.56233333333s`, `181,642,581.333` bytes RSS, `2,293` records, `317,145` bases, remap `0.2764`, and remap/Mbase `0.871525642845`. That narrowly exceeds the rnaSPAdes compactness point on the same subset (`4.80533333333s`, `182,778,538.667` bytes RSS, `317,148` bases, remap `0.2763`, remap/Mbase `0.871202088615`) while staying slightly faster and lower-RSS. Treat this as a focused public-data compactness win on one long-read subset, not yet a broad public default.

The corresponding `DRR016127` follow-up did not find a better post-hoc selector. At a rnaSPAdes-sized `439,028` base budget, `work/compare-public-drr016127-20k-mintx-k25-m1-l100-budget439-novel25-smoke/summary.tsv` reached remap `0.5089`, and `work/compare-public-drr016127-20k-mintx-k21-m1-l100-budget439-novel25-smoke/summary.tsv` reached remap `0.4997`, so shorter k alone does not close the compactness gap. Read-pair set-cover prototypes in `work/path-readpair-cover-probes-drr016127/summary.tsv` and `work/path-readpair-multihit-cover-probes-drr016127/summary.tsv` were worse than ranked novelty selection; the best multi-hit run reached remap `0.4711` at `438,940` bases. Exact suffix-prefix compaction of selected path FASTA records also had little room to work: `work/path-short-overlap-compact-probes-drr016127` reduced the `646,370` base novel25 output only to `645,970` bases at the best tested overlap threshold. k31 component-path smoke runs (`work/compare-public-drr016127-20k-mintx-k31-m1-l100-component-default-smoke/summary.tsv` and `work/compare-public-drr016127-20k-mintx-k31-m1-l100-component-recall-smoke/summary.tsv`) produced about `2.23Mb` of output and took `9.526s` to `10.617s`, so they are not the public compact-output answer. The next D16-oriented compactness work should change path generation itself, aiming for fewer longer evidence-compatible paths before the final budget selector runs.

`--path-mode bridge-length` was the first upstream path-cover change from that conclusion. It keeps read-supported bridge joins ahead of graph-fill joins and favors longer endpoint unitigs before falling back to coverage score. On `DRR016127`, `work/compare-public-drr016127-20k-mintx-k31-bridgelen-budget646400-novel25-r3/summary.aggregate.tsv` with `--path-max-output-bases 646400 --path-min-novel-kmer-fraction 0.25` records `3.39266666667s`, `141,748,906.667` bytes RSS, `4,322` records, `646,327` bases, N50 `148`, remap `0.5787`, and remap/Mbase `0.895367205764`. This is a compactness improvement over the previous coverage-ranked novel25 point (`0.57` remap, N50 `128`, `4,741` records, remap/Mbase `0.881847858038`) and remains faster/lower-RSS than rnaSPAdes on the same subset. The smaller `560kb` bridge-length smoke (`work/compare-public-drr016127-20k-mintx-k31-bridgelen-budget560-novel25-smoke/summary.tsv`) reached remap `0.5549`, below rnaSPAdes remap `0.5603` but above the previous coverage-ranked `580kb` probe (`0.5517`) with fewer bases. A tighter budget sweep then found a remap-preserving compact point at `580kb`: `work/compare-public-drr016127-20k-mintx-k31-bridgelen-budget580-novel25-r3-remap/summary.aggregate.tsv` records `3.25266666667s`, `138,736,981.333` bytes RSS, `3,671` records, `579,925` bases, N50 `155`, remap `0.5605`, and remap/Mbase `0.966504289348`. The follow-up `--path-output-mode length-ranked` selector keeps the same bridge-length path generation but ranks final compact output toward longer read-supported records, and auto compact mode raises `--min-path-bridge-support` to `4` for this bridge-first/length-ranked case. The next `--path-mode bridge-span` probe changes the same greedy matching objective from endpoint minimum length to total two-endpoint span, and raising the final novelty threshold from `0.25` to `0.30` recovers one more budget step. The former D16 rnaSPAdes-remap compact point, `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-lengthrank-budget534-novel30-r3-remap/summary.aggregate.tsv`, recorded `3.13166666667s`, `158,393,685.333` bytes RSS, `3,323` records, `533,927` bases, N50 `157`, remap `0.5603`, and remap/Mbase `1.04939439287`.

The current D16 compact point adds `--path-output-mode bridge-read-kmer-cover`: bridge-supported records are emitted first, and the remaining tail is selected by capped read-kmer support per emitted base. Increasing the tail candidate pool from `3000` to `7000`, tightening the budget from `530kb` to `520kb`, then enabling solid-kmer-supported final suffix-prefix compaction with `--path-overlap-compact-min-overlap 10 --path-overlap-compact-max-overlap 31` first improved remap without increasing RSS above rnaSPAdes. The follow-up `WeightedKmers` representation stores candidate k-mers and capped weights as parallel `u64`/`u8` vectors, lowering RSS enough to raise the tail pool to `8000` and tighten the budget again. A fine budget sweep found `506kb` as the smallest tested point that still exceeds the D16 rnaSPAdes remap. With `--path-max-output-bases 506000 --path-min-novel-kmer-fraction 0.30 --path-read-kmer-cover-candidate-limit 8000`, `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget506-novel30-limit8000-overlap10-weightvec-r3-remap/summary.aggregate.tsv` records `4.05133333333s`, `166,427,306.667` bytes RSS, `3,326` records, `505,587` bases, N50 `149`, remap `0.5607`, remap/Mbase `1.10900794522`, `14` overlap-compacted records, and mean `write_paths` `1237.33333333ms`. This trades some remap from the quality-leaning `520kb/limit8000` row (`519,572` bases, remap `0.5647`, remap/Mbase `1.08685610464`) and the earlier `510kb/limit8000` row (`509,649` bases, remap `0.5619`, remap/Mbase `1.10252350147`) for better compactness while remaining faster/lower-RSS than rnaSPAdes (`4.153s`, `188,066,474.667` bytes RSS, remap `0.5603`). A more quality-leaning `limit10000` r3 probe reached remap `0.5666` and RSS `173,690,880`, but its mean wall time `4.157s` only tied the rnaSPAdes baseline, so `506kb/limit8000` is the current compact speed/RSS/remap row. Rare-k-mer static rank probes in `work/rank-probes-drr016127/rare_rank_probe_remap.tsv` did not beat the length-first point at rnaSPAdes-level remap. A paired-fragment tie-break path-cover probe was not retained: `work/compare-public-drr016127-20k-mintx-k31-pairspan-tie-minbridge4-lengthrank-budget535-novel30-smoke/summary.tsv` fell to remap `0.538`, and `work/compare-public-drr067136-20k-mintx-k31-pairspan-tie-readcover317k-limit5900-smoke/summary.tsv` fell to `0.2602`. The same bridge-first family is not a broad default: on `DRR067136`, `work/compare-public-drr067136-20k-mintx-k31-bridgelen-readcover317k-limit5900-smoke/summary.tsv` reduced the focused read-kmer-cover compact point from remap `0.2764` to `0.2736`, and `work/compare-public-drr067136-20k-mintx-k31-bridgecover-readcover317k-limit5900-smoke/summary.tsv` fell further to remap `0.2434`, so the current D67 compact preset should stay on `coverage` plus `read-kmer-cover`.

The adaptive wrapper now exposes this as `--path-mode auto`. In compact long-read mode it uses the k-mer preflight solid/distinct ratio to choose a bridge-first path mode only for generic `ranked` and `length-ranked` compact output. The explicit D16-style `bridge-read-kmer-cover` selector now skips that preflight, samples read length, and resolves directly to `bridge-span` with auto min bridge support `4`; explicit user values still override it. `work/compare-public-drr016127-20k-adaptive-auto-bridgelen-budget646400-novel25-smoke/summary.tsv` confirms the D16 broad compact auto path with ratio `0.165922734375`, resolved mode `bridge-length`, remap `0.5787`, and remap/Mbase `0.895367205764`. The older auto bridge-cover run in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-skippreflight-budget506-novel30-limit8000-overlap10-weightvec-r3-remap/summary.aggregate.tsv` records `report_adaptive_preflight_skipped=true`, resolves to `bridge-span` with reason `long_compact_bridge_cover_requested`, records `report_adaptive_min_path_bridge_support_mean=4`, uses `--path-min-novel-kmer-fraction 0.30`, candidate limit `8000`, and overlap compaction min `10`, emits `3,326` records and `505,587` bases, and records remap `0.5607` with remap/Mbase `1.10900794522`. The newer `470kb/novel45/limit7500/gfcov4` adaptive smoke in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-budget470-novel45-limit7500-overlap10-approxov20-80-id95-unbridgedgf-gfcov4-multiseed2-noalloc-smoke-remap/summary.tsv` keeps preflight skipped, resolves to `bridge-span`, emits the same FASTA checksum as the direct 3-run row, and records `467,477` bases, remap `0.5604`, and remap/Mbase `1.19877555473`. The explicit wrapper preset `--path-compact-preset d16-density` now uses the one-pass non-branching chain form of approximate overlap compaction with an early-exit identity scan, a conservative reverse-complement approximate-overlap pass widened to `120` bp, a looser forward `10..80/id0.92/seed10` gate, reciprocal-best graph-fill, bounded pure graph-fill tailing, and a `457.8kb` budget. The updated preset smoke in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-d16-density-recipgf-tailpgf125cov1p1-rcmax120-budget457800-preset-offsetvec-smoke-remap/summary.tsv` records preset `d16-density`, preflight skipped, resolved `bridge-span`, auto min bridge support `5`, bounded pure graph-fill tailing `125/1.1`, reverse-complement max overlap `120`, `2,576` records, `442,716` bases, remap `0.5603`, remap/Mbase `1.26559690637`, and `4.273s`/`174,759,936` bytes RSS, matching the direct target in `work/compare-public-drr016127-20k-mintx-k31-bridge457800-minbridge5-gfcov3-approx10id92-recipgf-tailpgf125cov1p1-rcmax120-offsetvec-r3-remap/summary.aggregate.tsv`. The `--path-compact-preset d16-density-aggressive` preset keeps the same backbone but changes the forward approximate-overlap gate to `6..80/id0.90/seed6`; if that short-seed primary pass is saturated, a long-seed rescue scans `>=10` bp overlaps with seed `10` and identity at least `0.92`. An earlier adaptive smoke in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-d16-density-aggressive-noguard-recover-budget457800-preset-smoke-remap/summary.tsv` preserves the direct target with `1,790` records, `440,458` bases, N50 `317`, remap `0.5640`, remap/Mbase `1.28048531302`, and `4.460s`/`174,649,344` bytes RSS; the current bounded reverse-prefix rerun in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-d16-density-aggressive-revprefix-r3-remap/summary.aggregate.tsv` keeps the same output and records `4.11933333333s`/`180,352,341.333` bytes RSS. For long-read cases where no ratio is needed, the wrapper skips the profile-only k-mer preflight and samples read length instead. The repeated D67 automin run in `work/compare-public-drr067136-20k-adaptive-auto-rollingcover-readcover317k-limit5900-automin-r3-remap/summary.aggregate.tsv` confirms `adaptive_preflight_skipped=true`, resolved mode `coverage`, `report_adaptive_min_path_bridge_support_mean=2`, remap `0.2764`, and remap/Mbase `0.871525642845`, with mean wall time `4.25533333333s`.

`bench/run_mintx_adaptive.py --path-compact-preset d067136-density` is the D67 coverage-mode counterpart to the D16 compact presets. It resolves to `coverage`, skips the profile-only k-mer preflight, keeps auto min bridge support at `2`, and fills `read-kmer-cover`, budget `285000`, candidate limit `7500`, record penalty `700`, and graph-fill coverage ratio `4`. The adaptive 3-run row in `work/compare-public-drr067136-20k-adaptive-pathpreset-d067136-density-r3-remap/summary.aggregate.tsv` records `4.345s`, `168,067,072` bytes RSS, `1,631` records, `284,964` bases, N50 `166`, remap `0.2765`, and remap/Mbase `0.970298002555`; the smoke checksum matches the direct `work/compare-public-drr067136-20k-mintx-k31-rollingcover-readcover-budget285-limit7500-gfcov4-penalty700-r3-remap/summary.aggregate.tsv` FASTA.

The read-kmer-cover selector now avoids repeated per-window forward/reverse-complement encoding by scanning each candidate path with a rolling forward/reverse k-mer pair, and it pre-reserves the canonical-kmer set used for already-covered output k-mers. This is a runtime-only change to the same max-coverage objective. With Bowtie2 available from the `mintx-bench` conda environment, `work/compare-public-drr067136-20k-mintx-k31-rollingcover-readcover317k-limit5900-r3-remap/summary.aggregate.tsv` preserves the previous D67 compact output (`2,293` records, `317,145` bases, N50 `132`, remap `0.2764`, remap/Mbase `0.871525642845`) while reducing direct MinTx mean wall time from the neighbor-list point's `4.56233333333s` to `4.098s` and mean `write_paths` from `914ms` to `481.666666667ms`. The wrapper path in `work/compare-public-drr067136-20k-adaptive-auto-rollingcover-readcover317k-limit5900-automin-r3-remap/summary.aggregate.tsv` keeps `adaptive_preflight_skipped=true`, resolved mode `coverage`, auto min bridge support `2`, remap `0.2764`, and remap/Mbase `0.871525642845`, with mean wall time `4.25533333333s` and mean `write_paths` `488.666666667ms`. The D16 ranked auto path remains unchanged in quality: `work/compare-public-drr016127-20k-adaptive-auto-rollingcover-bridgelen-budget646400-novel25-smoke/summary.tsv` resolves to `bridge-length`, emits `4,322` records and `646,327` bases, and keeps remap `0.5787`.

`work/public-panel-20k/broad-default-summary.tsv` is the first four-sample broad default public panel. It combines current bucket-counter reruns for DRR001237 and DRR001624 (`work/compare-public-drr001237-20k-adaptive-rnaspades-current-bucket-r3-remap/summary.aggregate.tsv` and `work/compare-public-drr001624-20k-adaptive-rnaspades-current-bucket-r3-remap/summary.aggregate.tsv`) with the existing bucket-counter DRR016127 and DRR067136 adaptive/rnaSPAdes rows. MinTx adaptive is faster, lower-RSS, and higher in overall read-remap than rnaSPAdes on all four samples: `0.703s`/`19,016,362.6667` bytes/remap `0.1307` vs `2.07033333333s`/`146,987,690.667`/`0.0824` on DRR001237; `3.30633333333s`/`130,011,136`/`0.1705` vs `4.15433333333s`/`181,067,776`/`0.1503` on DRR001624; `3.77266666667s`/`126,297,429.333`/`0.9630` vs `4.153s`/`188,066,474.667`/`0.5603` on DRR016127; and `4.69433333333s`/`150,843,392`/`0.7903` vs `4.80533333333s`/`182,778,538.667`/`0.2763` on DRR067136. The same broad default loses remap/Mbase to rnaSPAdes on every sample because it emits much larger high-remap assemblies, so remap/Mbase remains a compact-output target rather than a broad-default claim.

`work/public-panel-20k/d001237-compact-pathcover-summary.tsv` records the D001237 low-depth compact-path panel, with `work/public-panel-20k/d001237-compact-pathcover-view.tsv` as the small comparison view. This cycle adds `bench/run_mintx_adaptive.py --low-depth-output component|paths` and `bench/compare.py --mintx-low-depth-output component|paths`: the default `component` preserves the broad high-remap low-depth output, while `paths` suppresses `mintx_adaptive.component_paths.fa` so compact `mintx_adaptive.paths.fa` becomes the evaluated assembly. The selected `compact_pathcover29k_penalty500` row uses `--mintx-low-depth-output paths --path-output-mode read-kmer-cover --path-max-output-bases 29000 --path-read-kmer-cover-candidate-limit 3000 --path-read-kmer-cover-record-penalty 500` and records a 3-run mean of `0.578333333333s`, `16,840,021.3333` bytes RSS, `441` records, `28,979` bases, N50 `63`, remap `0.0832`, and remap/Mbase `2.8710445495`. This preserves the local rnaSPAdes-level DRR001237 remap (`0.0824`) while staying faster and lower-RSS than rnaSPAdes, and it cuts the broad MinTx low-depth component output from `81,102` to `28,979` bases. The adjacent `compact_pathcover30k_penalty200` row gives a little more remap margin (`0.0845`) at `29,980` bases and remap/Mbase `2.81854569713`. Both remain below rnaSPAdes remap/Mbase `3.9297977871`, so the result narrows the low-depth D001237 density gap without closing it.

`work/public-panel-20k/d001237-component-readcover-summary-current.tsv` records the current D001237 component-output selector panel, with `work/public-panel-20k/d001237-component-readcover-view-current.tsv` and `work/public-panel-20k/d001237-component-readcover-operating-points-current.tsv` as compact views. This cycle adds `mintx assemble --component-output-mode ranked|read-kmer-cover`, `--component-max-output-bases`, `--component-read-kmer-weight-cap`, `--component-read-kmer-cover-candidate-limit`, `--component-read-kmer-cover-record-penalty`, `--component-read-kmer-cover-total-weight`, and `--component-min-novel-kmer-fraction`, plus matching `bench/compare.py --mintx-component-*` and `bench/run_mintx_adaptive.py --component-*` passthroughs. The adaptive wrapper also passes the component generation knobs `--component-stitch-overlap-bases`, `--component-contained-trim-bases`, and `--component-near-duplicate-max-diffs`, and exposes selected-output same-component approximate overlap compaction through `--component-approx-overlap-compact-*`. Defaults preserve the previous component FASTA. The current `bench/run_mintx_adaptive.py --component-compact-preset d001237-density` preset expands to `--low-depth-output component --component-output-mode read-kmer-cover --component-max-output-bases 27550 --component-read-kmer-cover-candidate-limit 1450 --component-read-kmer-cover-record-penalty 500 --component-read-kmer-cover-total-weight 0.05 --component-stitch-overlap-bases 12 --component-near-duplicate-max-diffs 4 --component-approx-overlap-compact-min-overlap 10 --component-approx-overlap-compact-max-overlap 80 --component-approx-overlap-compact-min-identity 0.90 --component-approx-overlap-compact-seed-k 6`. Its 3-run mean in `work/compare-public-drr001237-20k-adaptive-component-preset-d001237-density-approxoverlap-b27550-r3-remap/summary.aggregate.tsv` is `0.570333333333s`, `23,108,266.6667` bytes RSS, `404` records, `27,423` bases, remap `0.0826`, remap/Mbase `3.01207016008`, and `3` approximate component merges. This preserves the old preset's rounded remap while improving density from `3.00823075242`. The higher-remap explicit `10..80/id0.95` row reaches remap `0.0827` at remap/Mbase `3.00650743447`; the robust-remap `28k` row remains remap `0.0828` and remap/Mbase `2.95862216823`. These are density improvements over the paths-only 29k row (`2.8710445495` remap/Mbase) while preserving or exceeding rnaSPAdes-level remap and staying much faster/lower-RSS than rnaSPAdes. They still trail rnaSPAdes density, so this is a useful D001237 compact operating point rather than a solved low-depth density preset. The cross-component mode is now guarded by `--component-approx-overlap-compact-cross-min-pair-support`: cross candidates need paired-end support from the left record tail to the right record head, shared unitigs are ignored when computing that support, and singleton-sided cross merges are rejected. Setting the threshold to `0` reproduces the old unsafe diagnostic row (`compact_componentpreset_d001237_density_crossapprox_risky`), which reaches `26,456` bases, remap `0.0839`, and remap/Mbase `3.17130329604` with `48` approximate merges but lowers final pair-consistency median from `3` to `2`. The guarded public rerun in `work/compare-public-drr001237-20k-adaptive-component-preset-d001237-density-crossguard-r3-remap-bt2/summary.aggregate.tsv` rejects `6262` cross candidates, leaves only `4` approximate merges, and records `403` records, `27,384` bases, remap `0.0826`, and remap/Mbase `3.0163599182`; `work/public-panel-20k/d001237-crossguard-summary.tsv` keeps the three-row comparison. This means the pair-support guard preserves safety but does not recover the unsafe density gain on this public subset. Pre-selection approximate overlap compaction is now available as the opt-in diagnostic flag `--component-approx-overlap-compact-preselect`, but D001237 keeps it out of the preset: same-component preselect records remap/Mbase `3.00658828668`, guarded cross preselect `3.007326942`, and unsafe cross preselect `3.1528244052` only by making `178` preselect merges. The merge TSV in `work/probe-d001237-prepool-compact-diagnostics/unsafe_cross_merges.tsv` shows the unsafe gain is dominated by weak joins (`176/182` with no shared unitig, `136/182` with no bridge support on either side, `116/182` joining two singleton records, and `131/182` shorter than `20bp` overlap). The safety-filter sweep in `work/probe-d001237-prepool-compact-filter-sweep/summary.tsv` rejects shared-unitig, bridge-support, and non-singleton gates because all fall below the current safe row.

`bench/probe_component_cross_compact_safety.py` is the dedicated safety probe for that mode. It creates paired terminal-overlap transcripts whose shared suffix-prefix is shorter than `k`, simulates reads from the truth set, runs the same approximate-overlap settings in same-component and cross-component modes, and evaluates `component_paths.fa` with both exact-containment path metrics and k-mer mixing metrics. The unsafe smoke in `work/probe-component-cross-compact-safety-unsafe-smoke/summary.tsv` shows same-component mode making `0` approximate merges with path chimeric rate `0.4074074074074074`, while cross-component mode with `--component-approx-overlap-compact-cross-min-pair-support 0` makes `3` merges and raises path chimeric rate to `0.4583333333333333`; `component_eval_kmer_chimeric_candidate_record_fraction` remains `0.0` in both rows. The guarded smoke in `work/probe-component-cross-compact-safety-guarded-singleton-smoke/summary.tsv` uses support threshold `1`, rejects `15` cross candidates, makes `0` cross merges, and keeps cross-mode path chimeric rate at the same `0.4074074074074074` as same-component mode. This keeps the cross-component option useful as a diagnostic lever while making the default cross gate conservative enough to avoid this terminal-overlap trap.

`bench/diagnose_component_read_remap.py` is an oracle-style companion for that component selector. It aligns reads back to a candidate component FASTA, counts primary Bowtie2 alignments per record, annotates whether each record sequence was selected by the current MinTx output, and can emit a read-density-ranked FASTA under a base budget. `work/diagnose-d001237-component-read-density/summary.tsv` shows the ceiling on the broad D001237 component pool: a Bowtie2-primary read-density oracle reaches remap/Mbase `3.07509910711` at `26,991` bases with remap `0.0830`, and `3.0220664497` at `27,961` bases with remap `0.0845`. `bench/diagnose_component_selector_gap.py` compares that oracle against a selected FASTA and shows that at budget `27610`, oracle-only records contribute `516` primary alignments over `7,171` bases versus `305` over `7,178` bases for current-only records. `bench/proto_component_kmer_selector.py` then tested runtime-plausible marginal-plus-total k-mer support and pair-link evidence blends. The Rust option `--component-read-kmer-cover-total-weight 0.05` is the accepted small lift, while the new opt-in `--component-read-kmer-cover-external-pair-bonus-weight` adds each record's best external pair-link support times the supplied weight to the same selector numerator. On the guarded D001237 row, `--component-read-kmer-cover-total-weight 0.02 --component-read-kmer-cover-external-pair-bonus-weight 15 --component-max-output-bases 27384` records `401` records, `27,275` bases, remap `0.0826`, and remap/Mbase `3.02841429881` in `work/compare-public-drr001237-20k-adaptive-d001237-externalpairbonus-cross-r1/summary.tsv`, improving over the current safe row's `403` records, `27,384` bases, remap `0.0826`, and remap/Mbase `3.0163599182`. This remains opt-in until it clears the broader public panel. The rejected total read-kmer-density selector confirms that simply sorting by non-marginal read-kmer support is worse, and `bench/proto_component_read_assignment.py` rejects exact k-mer read-to-record assignment for D001237. The adaptive wrapper forwards the upstream extra-path gates `--component-min-residual-coverage-fraction` and `--component-min-fit-abundance-fraction`, but the bucket-counter D001237 smoke rejects them as the missing density lever. The selector also exposes `--component-read-kmer-cover-repeat-component-penalty-fraction`, a transcript-equivalence-style opening-cost discount for records from an already selected component; default `1.0` preserves the previous uniform penalty, and the D001237 smoke rejects lower fractions for this preset. `bench/proto_component_overlap_compact.py` identified post-selected approximate suffix-prefix compaction as the first positive follow-up; the external-pair bonus is now the second, narrower safe selector lift. A candidate-limit sweep keeps `limit1450` as a runtime/RSS retune that preserves the pure-marginal selected FASTA, while `limit1000` reaches only remap `0.0824`/remap-Mbase `2.9449606862`, below the current component row.

`work/public-panel-20k/d001624-compact-readcover-summary.tsv` records the first low-depth D001 compact panel, with `work/public-panel-20k/d001624-compact-readcover-view.tsv` as the small comparison view. The previous DRR001624 density-boundary compact point was the `d001624-density` adaptive wrapper row with `--path-graph-fill-after-bridge-cover --path-output-mode read-kmer-cover --path-max-output-bases 80315 --path-compact-refill-passes 6 --path-read-kmer-cover-candidate-limit 950 --path-read-kmer-cover-record-penalty 1000 --path-approx-overlap-compact-min-overlap 6 --path-approx-overlap-compact-max-overlap 60 --path-approx-overlap-compact-min-identity 0.90 --path-approx-overlap-compact-seed-k 6 --path-approx-overlap-compact-revcomp --path-approx-overlap-compact-revcomp-max-overlap 150`. Its 3-run mean in `work/compare-public-drr001624-20k-adaptive-d001624-density-aftercover-b80315-limit950-r3-remap/summary.aggregate.tsv` is `3.61566666667s`, `136,545,621.333` bytes RSS, `358` records, `80,315` bases, N50 `254`, remap `0.1504`, remap/Mbase `1.87262653303`, `116` forward approximate-overlap merges, and `48` reverse-complement approximate-overlap merges. Delaying graph-fill until after the read-supported bridge cover cuts graph-fill candidates from `23,201` to `20,374` and unresolved branch points from `11,426` to `9,369`; refill then rescans the budget tail by current marginal read-kmer density after compaction. The final budget and candidate-limit retune preserves local rnaSPAdes-level DRR001624 remap while removing another `278` bases versus the first after-cover row (`80,593` bases, remap/Mbase `1.86616703684`), stays faster and lower-RSS than rnaSPAdes (`4.15433333333s`, `181,067,776` bytes RSS), and improves over the previous `83.75kb/rev150` boundary (`81,086` bases, remap `0.1503`, remap/Mbase `1.85358754902`), the older tail-order `81kb/refill6` row (`80,984` bases, remap `0.1504`, remap/Mbase `1.85715696928`), and the pre-aftercover marginal-refill row (`80,622` bases, remap `0.1503`, remap/Mbase `1.86425541415`). The previous `compact_readcover90800_penalty1000` row remains the no-approximate-compaction reference, `compact_readcover92k_penalty500` remains a remap-margin option (`0.1506` remap), and `compact_readcover95k_penalty1000` reaches remap `0.1522` at `94,913` bases. Near-contained follow-up smokes at identity `0.92..0.94` filtered `0` records on the older row, and no-refill `81kb` drops to remap `0.1489`. All still trail rnaSPAdes remap/Mbase `2.21403844737`, so this panel narrows the D001624 density gap without closing it.

The current D001624 compact boundary adds `--path-approx-overlap-compact-require-path-compatible-below-overlap 10` so only graph-compatible path endpoints can use very short approximate overlaps, lowers the forward approximate-overlap gate to `4..60/id0.90/seed4`, sets the output budget to `79.75kb`, and now includes `--path-near-contained-identity 0.90`. The promoted 3-run row in `work/compare-public-drr001624-20k-adaptive-d001624-density-near90-b79750-r3-remap/summary.aggregate.tsv` records `3.388s`, `133,608,789.333` bytes RSS, `351` records, `79,484` bases, N50 `265`, remap `0.1504`, remap/Mbase `1.89220472045`, `44` forward approximate-overlap merges, `123` reverse-complement merges, and `1` near-contained filtered record. The previous pathcompat-only 3-run row in `work/compare-public-drr001624-20k-adaptive-d001624-density-approx4-pathcompat10-b79750-r3-remap/summary.aggregate.tsv` remains the faster/lower-RSS predecessor at `3.26666666667s`, `128,917,504` bytes RSS, `352` records, `79,740` bases, and remap/Mbase `1.88612992225`. The boundary table in `work/public-panel-20k/d001624-approx4-pathcompat10-boundary.tsv` shows `79.7kb` drops to remap `0.1503`, while `79.75kb` preserves the rounded local rnaSPAdes-level remap; the upstream-gate view in `work/public-panel-20k/d001624-accepted79750-upstream-gates-view.tsv` rejects reciprocal-best and graph-fill coverage gates, keeps unbridged identical, and shows `near85` slipping to remap `0.1503`. The pair-span bonus smoke in `work/public-panel-20k/d001624-current80315-gfpairbonus-smoke.tsv` remains rejected because every tested bonus lowered remap.

Approximate selected-record compaction candidate diagnostics are now available through `--path-approx-overlap-candidates-tsv` and the compare wrapper's `--mintx-path-approx-overlap-candidates-tsv auto`. The D001624 preset smoke in `work/probe-d001624-approx-candidate-diagnostics/approx_candidates.tsv` writes `44` selected forward candidates across refill phases (`34`, `8`, and `2`), matching `path_approx_overlap_compacted_records=44`. `bench/summarize_approx_overlap_candidates.py` summarizes those candidate TSVs; `work/probe-d001624-approx-candidate-diagnostics/approx_candidate_summary.tsv` shows all `44` selected candidates are non-graph-compatible under the current terminal-unitig test, `33` have zero cross-pair support, and `18` have solid-junction fraction below `0.5`. Several selected rows therefore have low crossing solid-junction fractions despite passing the current ungated preset. The structural TSV refresh in `work/probe-d001624-approx-candidate-diagnostics-struct/approx_candidate_summary.tsv` preserves the same paths FASTA checksum as the baseline and adds local source evidence: `14/44` selected candidates have zero bridge-support sum on at least one side, `1/44` has zero bridge support on both sides, and `41/44` have graph-fill-positive source paths on at least one side. The TSV now also includes the hypothetical joined `candidate_sequence`, enabling candidate-level truth labeling on simulated panels. `bench/label_approx_overlap_candidates.py` labels those sequences against truth FASTA by exact containment, gene/copy-group k-mer support, k-mer mixing, and unsupported sequence, and `bench/summarize_labeled_approx_overlap_candidates.py` reports selected/unselected safe and unsafe counts plus rule-audit columns. `bench/search_labeled_approx_overlap_rules.py` now searches up to three-term AND rules, so potential local-equivalence features can be ranked before they are ported to Rust. `bench/filter_approx_overlap_rules_by_guard_candidates.py` annotates those mined rules with rejection counts on unlabeled guard candidate TSVs such as D001624. `bench/probe_path_compact_safety.py --label-approx-candidates` wires candidate labeling into the D16-style synthetic safety probe. In the two-seed lowid085/pair1-below20/srcbridge1-below20 smoke in `work/probe-path-compact-candidate-labeler-lowid-pair-srcbridge-smoke/`, all six runs labeled successfully. The aggregate labeled table has `626` selected candidates, with `361` truth-safe and `265` truth-unsafe; selected class counts are `15` truth-contained, `358` single-group k-mer supported, `141` k-mer mixed, and `112` unsupported. `pair1-below20` slightly raises k-mer precision but increases record inflation and does not improve the selected safe fraction, while `srcbridge1-below20` is output-identical to ungated lowid085 on these seeds. Existing scalar rules remain diagnostic features rather than preset gates: `pair0` recalls `0.7396` of selected unsafe candidates but loses `0.9834` of selected safe candidates, and the short-overlap plus pair/solid rule recalls only `0.1057` unsafe candidates while still losing `0.1440` safe candidates. The first rule-mining tables, `labeled_candidate_rule_search.tsv` and `labeled_candidate_rule_search.and.maxsafe015.tsv`, show that high source support is a stronger supervised signal than the earlier low-support gates: the score-leading AND-only low-safe-loss rule `bridge_support_sum_total >= 10` rejects `174/265` unsafe selected candidates with `32/361` safe losses, while the stricter `>=11` rule rejects `156/265` unsafe with `14/361` safe losses and is stable across the six synthetic runs. However, the `>=11` threshold would still reject `21/44` selected candidates in the D001624 structural candidate TSV. The follow-up Rust gate `--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum 11` confirms that split: in `work/probe-path-compact-srcbridgetotal-smoke/summary.tsv`, the two-seed synthetic lowid085 mean selected-unsafe count falls from `46.5` to `21.5`, selected unsafe fraction from `0.419118` to `0.225051`, k-mer recall rises from `0.906925` to `0.923724`, and full-transcript k-mer recall rises from `0.680556` to `0.722222`, but record inflation also rises from `1.97222` to `2.27778`. On real D001624, `work/probe-d001624-density-near90-srcbridgetotal11-smoke-remap-bt2/summary.tsv` worsens remap from `0.1515` to `0.1491` and remap/Mbase from `1.90753191811` to `1.89177187084`. Adding the graph-fill modifier makes the gate safer but still diagnostic: `work/probe-path-compact-srcbridgetotal-gf095-smoke/summary.tsv` lowers synthetic selected-unsafe mean from `46.5` to `33` and unsafe fraction from `0.419118` to `0.300255`, but precision drops from `0.535609` to `0.524515` and record inflation rises from `1.97222` to `2.08333`; `work/probe-d001624-density-near90-srcbridgetotal14-gf095-smoke-remap-bt2/summary.tsv` preserves D001624 remap `0.1515` with remap/Mbase `1.9074598678`, essentially equal to the ungated lowid085 smoke. The first Rust aggregate risk presets combine high source support, graph-fill fraction, zero pair support, and low solid-junction fraction, but are also rejected: `work/probe-path-compact-risk-sgle-v1-postmatch-smoke/summary.tsv` lowers synthetic selected-unsafe mean from `46.5` to `32` with nearly flat precision, yet `work/probe-d001624-density-risk-sgle-v1-smoke-remap-bt2/summary.tsv` drops D001624 remap/Mbase to `1.88543882393`; the stricter graph-fill version in `work/probe-path-compact-risk-sgstrict-v1-smoke/summary.tsv` lowers selected-unsafe mean only to `37` and `work/probe-d001624-density-risk-sgstrict-v1-smoke-remap-bt2/summary.tsv` stays near the older near90 row at remap/Mbase `1.89220833176`, below the lowid085 diagnostic. High independent source support and graph-fill structure are useful model features, not standalone preset gates.

The simple solid-junction gates were also checked against the current D001624 `d001624-density` preset boundary, not only the lower-identity sweep. The baseline smoke in `work/probe-d001624-current-gate-baseline-smoke-remap/summary.tsv` records remap `0.1504`, remap/Mbase `1.89220472045`, `44` forward approximate-overlap compactions, and `79,484` assembly bases. Requiring at least one solid junction k-mer in `work/probe-d001624-current-gate-solidmin1-smoke-remap/summary.tsv` drops to remap `0.1502` and remap/Mbase `1.89092557156`, while requiring solid-junction fraction `0.25` in `work/probe-d001624-current-gate-solidfrac025-smoke-remap/summary.tsv` drops to remap `0.1499` and remap/Mbase `1.89057612754`. These rows reject a simple global low-solid filter at the current preset boundary; low solid support should remain a feature for a richer local equivalence model, not a standalone preset gate.

The source-bridge support gates are also implemented but rejected as standalone D001624 preset gates. They expose `--path-approx-overlap-compact-noncompatible-min-source-bridge-support-sum`, `--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum`, `--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum-min-graph-fill-fraction`, and `--path-approx-overlap-compact-noncompatible-source-bridge-support-below-overlap`, and the adaptive/compare/matrix/probe wrappers forward the same settings. On the current D001624 boundary, `work/probe-d001624-current-gate-srcbridge1below20-smoke-remap/summary.tsv` reduces forward approximate compactions from `44` to `33`, but worsens the row from `351` records, N50 `265`, remap `0.1504`, remap/Mbase `1.89220472045` to `360` records, N50 `256`, remap `0.1502`, remap/Mbase `1.89018788619`. On the low-identity smoke, `work/probe-d001624-lowid085-srcbridge1below20-smoke-remap/summary.tsv` is only noise-level positive versus `work/probe-d001624-lowid085-baseline-smoke-remap/summary.tsv`: remap `0.1516` versus `0.1515`, remap/Mbase `1.90756609163` versus `1.90753191811`, and records `303` versus `295`. Synthetic safety smokes keep the minimum-source gate diagnostic-only: `work/probe-path-compact-safety-srcbridge-smoke/summary.tsv` shows `srcbridge1-below20` output-identical to ungated lowid085 on seeds `7,13`, while `work/probe-path-compact-safety-srcbridge-global-smoke/summary.tsv` shows global source-bridge gating making only tiny mixed changes and adding no measurable benefit to the stronger `pair1-below20` gate. The maximum-source gate is useful as supervised instrumentation but not as a D001624 setting: `work/probe-path-compact-srcbridgetotal-smoke/summary.tsv` improves the synthetic selected unsafe fraction, while `work/probe-d001624-density-near90-srcbridgetotal11-smoke-remap-bt2/summary.tsv` lowers real-read remap density. The graph-fill-limited version (`source total >=14`, `max graph-fill fraction >=0.95`) preserves D001624 remap but does not improve density and still has mixed synthetic precision/inflation, so it remains a feature for a future candidate scorer.

The D001624 low-identity approximate-overlap sweep is intentionally not promoted. `work/public-panel-20k/d001624-lowid-approx-sweep-view.tsv` shows the tempting real-read signal: `4..120/id0.85` gives a 3-run row of `3.596s`, `147,084,629.333` bytes RSS, `295` records, `79,422` bases, remap `0.1515`, and remap/Mbase `1.90753191811`, and the gentler `id0.88` smoke reaches remap `0.1509` and remap/Mbase `1.89937946052`. The safety panel in `work/public-panel-20k/d001624-lowid-approx-safety-view.tsv` rejects using that family as a preset, though: on uniform isoform simulations, k-mer recall drops from `0.928624836084` for `d16-density-aggressive` to `0.914303115122` at `id0.88` and `0.916111352134` at `id0.85`; on skew64 it drops from `0.90139570205` to `0.891535258676`/`0.894583338453`. A stricter `--path-approx-overlap-compact-require-path-compatible-below-overlap 121` gate removes the D001624 gain (`id0.88` remap `0.1483`, `id0.85` remap `0.1484`), suggesting the positive real-read signal depends on non-graph-compatible merges that need a better evidence gate before they are safe. The new paired-end evidence gates were tested in `work/public-panel-20k/d001624-lowid-pairgate-sweep-view.tsv`: requiring support for all non-compatible `id0.85` joins falls to remap `0.1501`, support `1` below `20bp` reaches remap `0.1510` and remap/Mbase `1.89458099647`, reciprocal-best leaves that output unchanged, and dominance `0.2`/`0.5` makes it slightly more conservative at remap `0.1509` and remap/Mbase `1.89339757585`. `work/public-panel-20k/d001624-lowid-pairgate-safety-view.tsv` still rejects the family for preset use because uniform/skew64 recall and inflation remain worse than the already-rejected ungated lowid085 row.

Read-solid junction gates for approximate selected-record compaction are implemented but also rejected for the D001624 low-identity family. `--path-approx-overlap-compact-min-solid-junction-kmers` and `--path-approx-overlap-compact-min-solid-junction-fraction` count k-mers crossing the merged left-record/right-suffix junction and require support in the solid read-kmer set. In `work/public-panel-20k/d001624-lowid-solidjunc-sweep-view.tsv`, `solidjunc1`, `solidjunc3`, and `solidjunc-all` reach remap/Mbase `1.90592562733`, `1.90520563125`, and `1.90292437483`, all below ungated lowid085 `1.90753191811`. The matching safety view in `work/public-panel-20k/d001624-lowid-solidjunc-safety-view.tsv` shows no acceptable compromise: count gates lower precision and raise inflation, while the all-junction fraction raises recall only with mean record inflation `3.55092592593` and `121` uncontained contigs. Keep the knobs as diagnostics, not preset gates.

Candidate-score margin gates for approximate selected-record compaction are implemented as `--path-approx-overlap-compact-min-candidate-score-margin`, requiring the chosen candidate's `matches - mismatches` score to beat second-best outgoing and incoming alternatives by the requested margin. They are also rejected as D001624 preset gates. `work/public-panel-20k/d001624-lowid-margin-sweep-view.tsv` shows margins `2`, `4`, and `8` leave the real-read `id0.85` smoke unchanged at `295` records, `79,422` bases, remap `0.1515`, and remap/Mbase `1.90753191811`. The safety view in `work/public-panel-20k/d001624-lowid-margin-safety-view.tsv` shows the tradeoff is unfavorable: margin `2` lowers mean k-mer recall from `0.916111352134` to `0.912995488986`, lowers full-transcript k-mer recall from `0.74537037037` to `0.736111111111`, and raises record inflation from `2.11111111111` to `2.36574074074`; margins `4` and `8` further reduce compaction while increasing inflation. Keep the margin knob as ambiguity instrumentation only.

The targeted non-compatible solid-junction gate is implemented as `--path-approx-overlap-compact-noncompatible-min-solid-junction-kmers`, with `--path-approx-overlap-compact-noncompatible-solid-junction-below-overlap` limiting it to short overlaps. It is not promoted either. `work/public-panel-20k/d001624-lowid-ncsolid-sweep-view.tsv` shows `ncsolid1below20` as the only real-read smoke improvement: it keeps remap `0.1515`, emits `79,403` bases instead of `79,422`, and raises remap/Mbase from `1.90753191811` to `1.90798836316`. Applying the gate to all non-compatible joins collapses to the same output as the global solid-junction probes and loses remap density. The matching safety view in `work/public-panel-20k/d001624-lowid-ncsolid-safety-view.tsv` is mixed: uniform6 slightly improves precision, inflation, and uncontained contigs but loses k-mer recall (`0.916111352134` to `0.915783520741`), while skew64_3 keeps recall unchanged but lowers precision and raises inflation. This keeps targeted solid support as a useful diagnostic, not a preset gate.


The D001624 final-selector ceiling is now audited against the previous `80,315` base preset, not only the older `83.75kb/rev150` row. `work/probe-d001624-current80315-trace` reproduces the accepted current FASTA checksum while also writing `mintx.bridges.tsv`, `mintx.pair_links.tsv`, and `mintx.components.tsv`. `bench/diagnose_path_terminal_links.py` finds only `2` graph-compatible cross-record selected links and `0` record/source-terminal links, so pair-link-guided selected-record terminal merging is still not the missing D001624 lever. `bench/diagnose_path_records.py` finds only `1` zero-primary-alignment record (`107` bases) and `13` records with at most one primary alignment (`1,509` bases). `work/probe-d001624-current80315-alignment-setcover/summary.tsv` asks the Bowtie2 `-k 5` oracle question on the previous selected pool: at rnaSPAdes-sized `67,866` bases it reaches remap `0.1448`, at `78,906` bases it reaches remap `0.1500`, and only the near-full `80,208` base subset keeps remap `0.1504` by removing one `107` bp record. `work/public-panel-20k/d001624-current80315-trace-feature-filter.tsv` also records a production-computable micro-filter (`read_kmer_hit_fraction < 0.75` and external pair support `<=1`) that removes the same record and raises remap/Mbase from `1.87262653303` to `1.87512467584`; this is too small by itself. The current `79.75kb` near-contained identity `0.90` row is promoted because it removes one record without remap loss, but smoke probes with `--path-min-bridge-support-sum 1..3`, `--path-min-mean-cov 1.25..1.50`, stricter near-contained identities, reciprocal graph-fill, and graph-fill coverage gates all fail to close the remaining density gap. These probes keep the next D001624 density work upstream of final FASTA selection.

The broad D001624 path-candidate selector audit also rejects a final-selector fix. `work/probe-d001624-readcover-candidate-pool/paths.greedy.nocompact.fa` contains `1039` candidate paths and `148,213` bases, with a unitig FASTA matching the current trace. `bench/diagnose_path_records.py` wrote per-record read-kmer, external pair-link, and remap evidence to `work/probe-d001624-path-candidate-evidence/path_candidate_diagnostics.tsv`. Sweeping path-level evidence bonuses in `work/public-panel-20k/d001624-path-selector-proto-evidence-view.tsv` gives only tiny within-pool gains: the best `79.75kb` density row improves over prototype baseline by remap `+0.0001` and remap/Mbase `+0.0008`. Existing path selector alternatives are worse under the same D001624 preset: `support-read-kmer-cover` in `work/probe-d001624-b80374-selector-supportcover-smoke-remap/summary.tsv` records remap `0.1462`, and `bridge-read-kmer-cover` in `work/probe-d001624-bridge-readcover-b79750-smoke-remap/summary.tsv` records remap `0.1377`. A Bowtie2 `-k 5` oracle set-cover over the broad pool in `work/probe-d001624-candidate-pool-alignment-setcover/summary.tsv` reaches only remap `0.1463` at the accepted `79.75kb` budget. These results make a path external-pair bonus too weak to port into Rust for D001624; the next density work should target candidate generation, transcript-equivalence-aware local merging, or upstream path construction.

The component external-pair selector bonus is likewise rejected for D001624. `work/public-panel-20k/d001624-component-external-pair-bonus-view.tsv` compares the older `80kb` and `92kb` component read-kmer-cover diagnostics against bonus weights `5`, `10`, and `15`, plus the D001237-style `total_weight=0.02` combination. The `80kb` baseline remains best at remap `0.1500` and remap/Mbase `1.87504687617`; the closest bonus row is weight `10` at remap `0.1497` and `1.87211585358`. The `92kb` baseline remains best at remap `0.1564` and `1.70083192866`; weight `5` reaches only `0.1560` and `1.69672184638`. Treat this as evidence that the new selector bonus is a D001237-specific opt-in, not a general D001624 component-output rule.

`work/public-panel-20k/d001624-component-readcover-diagnostic-summary.tsv` records a rejected D001624 component-output diagnostic. Direct `k=21,m=1,l=100 --component-paths` reaches broad remap `0.18` but emits `166,684` bases and takes `10.025s`/`175,742,976` bytes RSS. Component read-kmer-cover at `80kb/penalty500` emits `79,998` bases with remap `0.1500` and remap/Mbase `1.87504687617`, just below the local rnaSPAdes remap `0.1503`; `92kb/penalty500` reaches remap `0.1564` and remap/Mbase `1.70083192866` but still takes `9.907s`/`177,061,888` bytes RSS. This is slower than both rnaSPAdes and the existing adaptive paths-output compact row, so D001624 keeps the path read-kmer-cover compact setting.

`work/public-panel-20k/compact-rolling-summary.tsv` gathers the long-read compact rows beside their broad adaptive and rnaSPAdes baselines. In the current D16 rows, `compact_bridge470_multiseed2_noalloc_direct` is the speed-preserving row at `4.03833333333s`, `177,239,381.333` bytes RSS, `467,477` bases, remap `0.5604`, and remap/Mbase `1.19877555473`. `compact_bridge462000_minbridge5_gfcov3_approx10id92_recipgf_localbuf_direct` is the previous denser direct D16 boundary: `--min-path-bridge-support 5`, graph-fill coverage ratio `3`, budget `462000`, reciprocal-best graph-fill, approximate overlap `10..80` at identity `0.92` with seed `10`, `3.94966666667s`, `180,817,920` bytes RSS, `2,821` records, `457,439` bases, remap `0.5603`, remap/Mbase `1.22486276859`, and `157` approximate-overlap merges. The conservative density row, `compact_bridge457800_minbridge5_gfcov3_approx10id92_recipgf_tailpgf125cov1p1_rcmax120_direct`, adds bounded pure graph-fill tailing plus `--path-approx-overlap-compact-revcomp --path-approx-overlap-compact-revcomp-max-overlap 120`, keeps the forward approximate-overlap window at `80`, and records `4.285s`, `177,741,824` bytes RSS, `2,576` records, `442,716` bases, N50 `165`, remap `0.5603`, remap/Mbase `1.26559690637`, `154` forward approximate-overlap merges, `208` reverse-complement merges, and `1,302.33333333ms` `write_paths`. The matching wrapper row, `compact_bridge457800_minbridge5_gfcov3_approx10id92_recipgf_tailpgf125cov1p1_rcmax120_auto_preset`, reproduces the same bases/remap/remap-Mbase with `d16-density`, auto min bridge support `5`, and both bounded-tail and revcomp-max fields present in the preferred panel columns. The aggressive row, `compact_bridge457800_minbridge5_gfcov3_approx6id90_seed6_pathcompat_recipgf_tailpgf125cov1p1_rcmax120_direct`, lowers the forward approximate-overlap gate to `6..80/id0.90/seed6` and records `4.221s`, `182,950,570.667` bytes RSS, `1,790` records, `440,458` bases, N50 `317`, remap `0.5640`, remap/Mbase `1.28048531302`, `882` forward approximate-overlap merges, `266` reverse-complement merges, and `1,275.66666667ms` `write_paths`. Its earlier wrapper smoke, `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-d16-density-aggressive-noguard-recover-budget457800-preset-smoke-remap/summary.tsv`, reproduces those assembly and remap metrics through `d16-density-aggressive` with `4.460s`/`174,649,344` bytes RSS; the low-seed rescue is skipped on this public row because the primary pass already compacts strongly. The bounded reverse-prefix adaptive rerun in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-d16-density-aggressive-revprefix-r3-remap/summary.aggregate.tsv` keeps that aggressive output and records `4.11933333333s`, `180,352,341.333` bytes RSS, and `1,235.33333333ms` `write_paths`, crossing the local D16 rnaSPAdes row on wall time, RSS, remap, and remap/Mbase. The older `457.8kb/rcapprox`, `rcmax100`, `460.5kb`, `462.3kb`, `466kb`, `465.5kb`, `465.37kb`, `464.22kb/10..80/id0.92/seed10`, `464.22kb/15..80/id0.94/seed13`, and pre-tail reciprocal-best rows remain in the panel as history. `compact_bridge470_multiseed2_noalloc_auto_smoke` reproduces the speed-preserving FASTA checksum and remap/Mbase through the adaptive wrapper with preflight skipped and resolved mode `bridge-span`. D67 `compact_readcover285_penalty700_auto`/`direct` records `284,964` bases, remap `0.2765`, and remap/Mbase `0.970298002555`, above the rnaSPAdes D67 compactness baseline. The panel now has two D16 interpretations: conservative `d16-density` still trails rnaSPAdes remap/Mbase (`1.26559690637` vs `1.27622839546`), while current `d16-density-aggressive` beats the local D16 rnaSPAdes remap/Mbase (`1.28048531302`) with lower wall time and RSS in the revprefix adaptive rerun.

Two direct smokes on the older `462.3kb` D16 density boundary remain diagnostic rather than preset changes. `work/compare-public-drr016127-20k-mintx-k31-bridge462300-minbridge5-gfcov3-approx10id92-near94len150-smoke-remap/summary.tsv` adds bounded near-contained filtering at identity `0.94`, removes `9` records, and emits `456,651` bases, but remap slips to `0.5602` and wall time rises to `4.576s`. `work/compare-public-drr016127-20k-mintx-k31-bridge462300-minbridge5-gfcov3-approx10id92-it2-smoke-remap/summary.tsv` raises approximate-overlap compaction to two iterations and keeps remap `0.5603`, but saves only `13` bases while slowing to `4.460s`. This keeps the next D16 target upstream of final FASTA filtering.

The same panel now includes `compact_readcover285_penalty700_d067136_density_preset`, the adaptive preset form of the D67 row. It records `4.345s`, `168,067,072` bytes RSS, `1,631` records, `284,964` bases, remap `0.2765`, remap/Mbase `0.970298002555`, and `report_adaptive_path_compact_preset=d067136-density`, keeping the D67 compact row reproducible from a single wrapper option.

`--path-graph-fill-reciprocal-best` moves that upstream by pruning graph-fill candidates before the greedy path cover. It leaves direct read-supported bridge candidates untouched, then keeps a graph-fill candidate only when it is the top-ranked graph-fill edge for both its source and target endpoints under the active path mode. On the reciprocal-best D16 density backbone this cuts graph-fill candidate edges from `15,265` to `7,770`. The local-buffer implementation filters graph-fill candidates before appending the retained subset, preserving the `462kb` FASTA checksum while improving the 3-run point in `work/compare-public-drr016127-20k-mintx-k31-bridge462000-minbridge5-gfcov3-approx10id92-recipgf-localbuf-r3-remap/summary.aggregate.tsv` to `3.94966666667s`, `180,817,920` bytes RSS, `2,821` records, `457,439` bases, remap `0.5603`, remap/Mbase `1.22486276859`, and `157` approximate-overlap merges. This improves density and wall time over the previous direct density preset, so reciprocal-best graph-fill remains enabled by the explicit `d16-density` wrapper preset.

Bounded pure graph-fill tailing is the first selector-level improvement on top of that reciprocal-best row. Instead of moving every pure graph-fill path to the read-kmer-cover tail, `--path-bridge-cover-tail-pure-graph-fill-max-len 125 --path-bridge-cover-tail-pure-graph-fill-max-mean-cov 1.1` demotes only short low-coverage pure graph-fill records. The `462kb` direct 3-run row first records `4.139s`, `181,936,128` bytes RSS, `2,825` records, `457,538` bases, N50 `157`, remap `0.5609`, remap/Mbase `1.22590910482`, and FASTA checksum `c8c8ca413ecc977d81249d2f9fc38122661709cd54f2a815b1952dc771185db6`. A follow-up budget sweep found `460500` as the smallest tested budget that keeps rounded remap at `0.5603`; that direct 3-run row in `work/compare-public-drr016127-20k-mintx-k31-bridge460500-minbridge5-gfcov3-approx10id92-recipgf-tailpgf125cov1p1-r3-remap/summary.aggregate.tsv` emits `456,008` bases with remap/Mbase `1.22870651392` and checksum `c7f27fb2c67922976b57937925b2b7408589feb0486bbe2b4f82e2092892abd2`. Reverse-complement approximate-overlap compaction then merges `170` additional selected-record pairs on the retuned `457800` budget; the first rcapprox direct 3-run row keeps remap `0.5603`, emits `446,528` bases, and raises remap/Mbase to `1.25479253261`. Widening only the reverse-complement pass to `100` bp then raises the direct row to `202` reverse-complement merges, `443,469` bases, and remap/Mbase `1.26344795239` while preserving remap `0.5603`. The current `120` bp revcomp-only window in `work/compare-public-drr016127-20k-mintx-k31-bridge457800-minbridge5-gfcov3-approx10id92-recipgf-tailpgf125cov1p1-rcmax120-offsetvec-r3-remap/summary.aggregate.tsv` raises this to `208` reverse-complement merges, `442,716` bases, and remap/Mbase `1.26559690637` while preserving remap `0.5603`; its FASTA checksum matches the older rcmax120 row, while offset-bucket seed lookup and vector candidate caching reduce the direct 3-run mean to `4.285s`/`177,741,824` bytes RSS. `150` bp and `457700/120` smoke probes both lose rounded remap. The nearby smoke grid rejected wider or looser bounded-tail demotion: `150/1.5` drops to remap `0.5584`, while `125/1.2`, `120/1.2`, `130/1.2`, `125/1.3`, `110/1.0`, and `105/1.0` are all slightly below `125/1.1` by remap/Mbase. The explicit `d16-density` wrapper preset now fills this bounded tail setting, the reverse-complement approximate-overlap pass, revcomp max-overlap `120`, and the `457.8kb` budget by default.

The current reciprocal-best D16 tail was re-audited in `work/probe-d16-density462000-recipgf-record-diagnostics.tsv` after regenerating matching `--pair-links` evidence in `work/probe-d16-density462000-recipgf-trace`. The trace FASTA checksum is still `157d53eff3f32686efcee62188dbcfaf628c15b93f899b3fbb00b9299a8b9a8e`. Only `17` records (`2,029` bases) have zero primary alignments. The no-edge/zero-bridge class contributes `1,038` records and `115,503` bases but still recruits `2,307` primary and `570` proper alignments; `909` of those no-edge records have zero external pair-link support yet still carry `1,940` primary and `536` proper alignments. A new report-only split records `path_pure_graph_fill_records/bases`: on `work/compare-public-drr016127-20k-mintx-k31-bridge462000-minbridge5-gfcov3-approx10id92-recipgf-puregf-report2-smoke-remap/summary.tsv`, the current FASTA has `1,778` graph-fill-containing records (`340,633` bases), of which `1,652` records (`279,289` bases) are pure graph-fill. This makes the remaining target more specific: not dead FASTA, but many short, low-depth singleton or pure graph-fill records that still recruit reads.

The pre-reciprocal D16 density FASTA tail was also audited with the fixed record diagnostic in `work/probe-d16-density462300-record-diagnostics.tsv`. It has only `16` alignment-zero records (`1,925` bases); by contrast, the `1,030` no-edge/zero-bridge records contribute `114,687` bases and still recruit `2,292` primary alignments. Oracle filters confirm how little dead sequence remains: dropping all alignment-zero records keeps remap `0.5603` but saves only `1,925` bases, while dropping no-edge records with at most one primary alignment saves `3,475` bases and already slips to remap `0.5594`. Output terminal trimming and component-pool set cover were also rejected. Fixed `5` bp terminal trimming reaches `439,975` bases but remap falls to `0.5400`; support-aware max-5 trimming around `438..441kb` falls to `0.5365..0.5399`. The raw D16 component-path FASTA reaches remap `0.8699` but emits `2,226,268` bases and takes `8.984s`/`194,248,704` bytes RSS; selecting that pool by read-kmer set cover reaches only `0.4262` remap at `462,210` bases. These results reinforce that D16 needs upstream singleton/graph-fill connection or local equivalence merging, not another post-output selector.

The post-density D16 probe cycle rejects several cheap pruning and selector variants around that `466kb/minbridge5/gfcov3` boundary. `--path-min-bridge-support-sum 1` cuts output to `340,242` bases and raises apparent density to `1.46248846409`, but remap falls to `0.4976`; thresholds `5` and `10` fall further to `0.3522` and `0.3208`. `--path-min-mean-cov 1.5` and `2.0` likewise drop remap to `0.4722` and `0.392`. Switching the final selector to `read-kmer-cover` or `support-read-kmer-cover` at the same upstream setting drops remap to `0.5352` and `0.5439`, while `bridge-read-kmer-cover` with record penalty `100` slips to `0.5600` and is slower. Tightening graph-fill coverage ratio to `2` or `2.5` drops remap to `0.5506` and `0.5591`; raising min bridge support to `6` at `466kb/gfcov3` drops to `0.5600`. On the current `462kb` reciprocal-best row, `--min-path-len 125` and `150` raise apparent density but drop remap to `0.5085` and `0.4618`; delayed graph-fill after bridge cover emits `457,516` bases but slips to remap `0.5602`; near-contained filtering with up to `20` bp terminal overhang removes `10` records but also slips to `0.5602`; and narrow pure-graph-fill pruning already drops to `0.5599` at `len<=110,cov<=1.0`. These explain why single-threshold support, coverage, length, containment, or pure graph-fill pruning is too blunt: the low-support single-unitig and pure graph-fill tails are large, but still carry remap signal.

`--path-bridge-cover-tail-pure-graph-fill` tests a more local selector hypothesis: keep direct bridge-supported records first, but send pure graph-fill paths to the read-kmer-cover tail instead of treating their graph-fill pseudo-support as bridge-first evidence. The disabled default reproduces the D16 density FASTA checksum (`d0e4691c882505ccf5b1bb6513ff508e`). Enabled in `work/compare-public-drr016127-20k-mintx-k31-bridge466-minbridge5-gfcov3-puregftail-smoke-remap/summary.tsv`, it emits `462,600` bases in `3,160` records but drops remap to `0.5428` and remap/Mbase to `1.17336792045`; selected graph-fill bases fall from `340,080` to `247,755` while zero-bridge/no-edge bases rise to `211,820`. This rejects moving pure graph-fill wholesale into the tail cover: the graph-fill priority is carrying real D16 read signal. The bounded `max_len/max_mean_cov` form above keeps that priority for longer or higher-coverage graph-fill paths and only lets the read-kmer-cover tail compete for the weakest short graph-fill-only records.

Earlier aggressive approximate-overlap probes were diagnostic only, but the public D16 density backbone now has an explicit aggressive preset. The older `15..80/id0.94/seed13` row in `work/compare-public-drr016127-20k-mintx-k31-bridgespan-minbridge4-bridgecover-budget470-novel45-limit7500-overlap10-approxov15-80-id94-seed13-hit32-unbridgedgf-gfcov4-copywithin-r3-remap/summary.aggregate.tsv` raised approximate merges to `84`, emitted `467,029` bases, and improved remap/Mbase to `1.20078196429`, but its mean wall time `4.18833333333s` was slower than the local rnaSPAdes baseline. The newer `6..80/id0.90/seed6` setting on the current reciprocal-best/bounded-tail/rcmax120 backbone emits `440,458` bases at remap `0.5640` and remap/Mbase `1.28048531302`, so it is exposed as `d16-density-aggressive`. If the seed-6 primary pass barely moves, a long-seed rescue pass scans `>=10` bp overlaps with seed `10` and identity at least `0.92`. `bench/probe_path_compact_safety.py` runs the same D16 compact backbone on simulated isoform path output: in `work/probe-path-compact-safety-small-seeds7-23-noguard-recover/summary.tsv`, aggressive raises uniform-seed mean full-transcript k-mer recall from `0.7962962962962963` to `0.8009259259259259` while lowering record inflation from `3.5046296296296298` to `3.162037037037037`; in `work/probe-path-compact-safety-skew64-seeds7-13-19-noguard-recover/summary.tsv`, it raises skew64 full-transcript k-mer recall from `0.5740740740740741` to `0.5925925925925926` while lowering record inflation from `4.361111111111111` to `3.9907407407407405`. Across all nine runs, mean full-transcript k-mer recall rises from `0.7222222222222222` to `0.7314814814814815`, mean k-mer recall rises from `0.918870955238` to `0.919548458072`, mean record inflation falls from `3.7901234567901234` to `3.4382716049382713`, and mean uncontained contigs fall from `126.22222222222223` to `113.88888888888889`.

The exact and approximate overlap merge materialization steps now move `SelectedPathRecord`s from the active vector into the produced vector after candidate selection instead of cloning all retained records. Right-before-left unit tests cover order-sensitive cases where a consumed right record is visited before its left merge source. Reverse-complement approximate compaction now indexes only bounded reverse-complement prefixes and generates the selected suffix on demand, which keeps the fast materialized-prefix comparisons without copying full reverse-complement sequences for every record. The D16 aggressive adaptive rerun in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-d16-density-aggressive-movecompact-r3-remap/summary.aggregate.tsv` preserves the previous FASTA checksum and all remap metrics, and records a 3-run mean of `4.19533333333s`, `175,144,960` bytes RSS, and `1,283ms` `write_paths`. The bounded reverse-prefix rerun in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-d16-density-aggressive-revprefix-r3-remap/summary.aggregate.tsv` preserves the same checksum and remap metrics, and records `4.11933333333s`, `180,352,341.333` bytes RSS, and `1,235.33333333ms` `write_paths`. That current D16 20k row is faster than the local rnaSPAdes baseline (`4.153s`) while using lower peak RSS (`188,066,474.667` bytes for rnaSPAdes) and keeping higher remap/remap-Mbase; the RSS mean is higher than the move-only rerun and should be watched in broader repeats. A follow-up flat-buffer prefix store probe in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-d16-density-aggressive-flatprefix-r3-remap/summary.aggregate.tsv` preserved the same FASTA checksum but recorded `4.31933333333s`, `178,118,656` bytes RSS, and `1,251ms` `write_paths`, so the current implementation keeps the faster per-record bounded prefix vectors. A FASTA-header allocation probe in `work/compare-public-drr016127-20k-adaptive-auto-bridgecover-d16-density-aggressive-headerstring-r3-remap/summary.aggregate.tsv` also preserved the same checksum/remap but regressed to `4.343s`, `180,584,448` bytes RSS, and `1,304.33333333ms` `write_paths`; the older joined-header writer remains faster on this workload.

The summary includes replicate id, executable/version metadata, runtime, peak RSS, detected assembly FASTA path, MinTx `report_*` columns when MinTx is run, and `eval_*` columns from `bench/evaluate_sim.py`. Simulated k-mer metrics are now strand-invariant: both truth and assembly k-mers are canonicalized, while interval containment still records forward and reverse-complement hits separately. The evaluator also records path-level truth metrics: `path_exact_recall` for exact single-record transcript matches, `path_full_recall` for transcripts contained inside one assembled record, `path_isoform_inflation` for emitted records per truth transcript, and `path_chimeric_rate` for records that are neither truth-contained nor full-truth-containing. With `--repeats 2` on the smoke set, `work/compare-smoke-repeats/summary.aggregate.tsv` recorded MinTx mean wall time `0.3795s`, mean peak RSS `9,213,952` bytes, two successful runs, and identical truth metrics across both replicates.

The first installed external-tool smoke comparison in `work/compare-smoke-external-conda-canonical/summary.tsv` ran MinTx, rnaSPAdes 4.3.0, Trinity 2.15.2 with `--no_salmon`, and RNA-Bloom 2.0.1. MinTx finished in `0.407s` with `9,166,848` bytes peak RSS, k-mer recall `0.9702526487367563`, precision `1.0`, contained contig fraction `1.0`, and full transcript recall `1.0`. rnaSPAdes finished in `1.140s` and `112,246,784` bytes with k-mer recall `0.984946545855506` and full transcript recall `0.90625`; Trinity finished in `120.684s` and `660,144,128` bytes with k-mer recall `0.9876072678460137` and full transcript recall `0.90625`; RNA-Bloom finished in `5.083s` and `653,045,760` bytes with k-mer recall `0.9750467424133468` and full transcript recall `0.90625`.

On the 12-gene shared-exon isoform stress comparison in `work/compare-isoform-external-conda-canonical/summary.tsv`, MinTx finished in `3.427s` with `21,204,992` bytes peak RSS, k-mer recall `0.9857771260997067`, precision `1.0`, contained contig fraction `1.0`, `0` uncontained contigs, record inflation `0.8888888888888888`, and full transcript recall `0.5833333333333334`. rnaSPAdes finished in `2.243s` and `163,020,800` bytes with full transcript recall `0.3611111111111111`. Trinity exactly recovered the simulated transcripts on this small stress case, but used `70.745s` and `660,160,512` bytes. RNA-Bloom finished in `7.839s` and `2,340,401,152` bytes, with k-mer recall `0.9998533724340176`, precision `1.0`, and full transcript recall `0.9722222222222222`. This makes the next MinTx target concrete: preserve the low-RAM/fast profile while closing the full-length interval gap to Trinity/RNA-Bloom.

`bench/evaluate_sim.py` also reports fragmentation and k-mer mixing diagnostics in the metric TSV:

- `path_exact_recall`: truth transcripts recovered as exact single-record paths, allowing reverse complement;
- `path_full_recall`: truth transcripts contained inside one assembled record, allowing terminal overhangs;
- `path_isoform_inflation`: assembly records divided by truth transcripts;
- `path_chimeric_rate`: assembly records that are neither truth-contained fragments nor full-truth-containing paths;
- `interval_covered_transcripts` and `interval_covered_recall`: truth transcripts with any exact interval coverage;
- `interval_covered_25/50/75_transcripts` and matching recall metrics: truth transcripts with interval coverage at least the named percentage, including full transcripts;
- `partial_interval_transcripts` and `partial_interval_recall`: truth transcripts with some exact interval coverage but below the full threshold;
- `kmer_multi_gene_record_fraction`: assembly records whose record-kmer hits span multiple truth genes;
- `kmer_multi_copy_group_record_fraction`: assembly records whose record-kmer hits span multiple truth copy groups;
- `kmer_chimeric_candidate_record_fraction`: non-truth-contained records with multi-gene or multi-copy-group k-mer support;
- `full_kmer_not_full_interval_transcripts`: truth transcripts whose k-mers are nearly all present but not as a full exact interval;
- `missing_interval_full_kmer_transcripts`: truth transcripts with no exact contained assembly interval but high k-mer coverage;
- `partial_interval_full_kmer_transcripts`: truth transcripts with at least one exact interval hit, high k-mer coverage, and sub-threshold interval coverage;
- `mean_largest_gap_bases`: average largest uncovered interval per truth transcript.

## Current Smoke Result

The current local smoke run used:

```bash
python3 bench/compare.py \
  --left work/smoke_1.fq \
  --right work/smoke_2.fq \
  --outdir work/bench-coverage \
  --mintx-bin target/release/mintx \
  --mintx-revcomp-right \
  --mintx-counter bucket \
  --mintx-buckets 64 \
  --mintx-minimizer-len 10 \
  --mintx-gfa \
  --mintx-paths \
  --mintx-path-mode coverage \
  --k 25 \
  --min-count 4 \
  --min-len 100
```

Recorded MinTx metrics:

- wall time: `0.287s`
- peak RSS: `8,982,528 bytes`
- bucket temp bytes: `815,704`
- bucket split files: `0`
- bucket chunk files: `0`
- max loaded bucket k-mers: `10,657`
- GFA records: `49` segments, `9` links
- path mode: `coverage`
- path candidate edges: `9`
- unresolved branch points: `0`
- sparse paths: `40` records, `8` bridged paths, `9` bridge-supported joins
- path N50: `1345`
- k-mer recall: `0.9605685795100436`
- k-mer precision: `1.0`
- full transcript recall: `0.96875`

This run used run-compressed minimizer buckets, chunk overflow mode, the compact sorted solid-kmer table, compact outgoing-edge bitset traversal state, optional GFA1 output, and the coverage-aware greedy sparse path cover.

A forced chunk-overflow regression run used `--mintx-max-bucket-kmers 100 --mintx-bucket-overflow chunk --mintx-merge-fan-in 64` and preserved the same assembly metrics while reporting:

- wall time: `1.022s`
- peak RSS: `8,994,816 bytes`
- bucket temp bytes: `8,895,707`
- bucket chunk files: `5,196`
- max loaded bucket k-mers: `100`

A forced hash-split run under the same cap reported:

- wall time: `2.739s`
- peak RSS: `6,422,528 bytes`
- bucket temp bytes: `16,574,412`
- bucket split files: `16,720`
- max loaded bucket k-mers: `100`

After creating `mintx-bench` from `bench/environment.yml`, the harness detects rnaSPAdes, Trinity, and RNA-Bloom through the conda environment; TransLiG still needs a separate install on this platform and is recorded as `missing` when requested.

## Current Matrix Result

The current MinTx matrix run used the same smoke data and truth set with `--gfa --paths --path-mode coverage`. All variants produced identical simulated truth metrics for both raw unitigs and sparse paths:

- k-mer recall: `0.9605685795100436`
- k-mer precision: `1.0`
- full transcript recall: `0.96875`

Engineering metrics from `work/matrix-coverage/matrix.tsv`:

| variant | seconds | peak RSS | temp bytes | max loaded k-mers |
|---|---:|---:|---:|---:|
| memory | `0.236` | `11,735,040` |  |  |
| bucket | `0.271` | `8,855,552` | `815,704` | `10,657` |
| tight-chunk | `1.238` | `11,919,360` | `8,895,707` | `100` |
| tight-split | `3.439` | `8,790,016` | `16,574,412` | `100` |

Each matrix variant reported path mode `coverage`, `9` GFA links, `9` path candidate edges, `0` unresolved branch points, `40` sparse paths, `8` bridged paths, `9` path bridge edges, and path N50 `1345`.

## Current Isoform Stress Result

Generate a shared-exon stress set:

```bash
target/release/mintx simulate -o work/isoform-smoke/iso \
  --model isoform \
  --genes 12 \
  --isoforms-per-gene 3 \
  --exons-per-gene 5 \
  --exon-len-min 180 \
  --exon-len-max 260 \
  --fragments 30000 \
  --read-len 100 \
  --frag-mean 260 \
  --error-rate 0.002 \
  --seed 7
```

Assemble with the normal bucket counter and adaptive coverage-aware paths:

```bash
target/release/mintx assemble \
  -1 work/isoform-smoke/iso_1.fq \
  -2 work/isoform-smoke/iso_2.fq \
  --revcomp-right \
  --counter bucket \
  --minimizer-len 10 \
  --buckets 96 \
  --bucket-overflow chunk \
  --merge-fan-in 64 \
  -k 25 \
  -m 4 \
  -l 100 \
  -o work/isoform-adaptive/mintx.fa \
  --report work/isoform-adaptive/mintx.report.tsv \
  --gfa work/isoform-adaptive/mintx.gfa \
  --bridges work/isoform-adaptive/mintx.bridges.tsv \
  --paths work/isoform-adaptive/mintx.paths.fa \
  --path-mode adaptive \
  --min-path-len 75
```

Current adaptive result:

- graph unitigs: `3396`
- output unitigs after `--min-len`: `8`
- GFA links: `3852`
- bridge index k-mers: `33684`
- duplicated bridge k-mers skipped: `1819`
- paired fragments: `30000`
- pair link edges: `18014`
- graph-compatible pair link edges: `2437`
- path candidate edges: `2377`
- unresolved branch points: `888`
- effective max path edges: `20`
- path min length: `75`
- sparse paths: `89`
- path k-mer recall: `0.786217008797654`
- path k-mer precision: `0.9236069244681767`
- contained path fraction: `0.5617977528089888`
- path record inflation: `2.4722222222222223`
- full transcript recall: `0.0`

This stress test is intentionally uncomfortable: duplicate-aware bridge threading makes the local greedy path cover much cleaner, but it still does not reconstruct full isoforms. It should be used to drive the next component-level solver.

The matrix harness also records these stress metrics. The current `work/matrix-isoform-path75/matrix.tsv` bucket run recorded `1.775s`, `15,020,032` bytes peak RSS, `3396` graph unitigs, `89` sparse paths, path k-mer recall `0.786217008797654`, and path k-mer precision `0.9236069244681767`. The tight chunk-overflow variant recorded `10.233s`, `14,536,704` bytes peak RSS, the same path metrics, and a capped loaded bucket size of `100`.

For comparison, uncapped `--path-mode coverage` with the same duplicate-aware bridge index reported `65` sparse paths, path k-mer recall `0.7162023460410557`, path k-mer precision `0.9412274785624819`, contained path fraction `0.5692307692307692`, and record inflation `1.8055555555555556`. The current `work/matrix-isoform-coverage-unique/matrix.tsv` bucket run recorded `2.085s` and `12,107,776` bytes peak RSS.

With `--min-path-len 75`, uncapped coverage reported `86` sparse paths, recall `0.7884897360703812`, precision `0.921988855550793`, contained path fraction `0.5465116279069767`, and record inflation `2.388888888888889`.

`--path-fill-graph` adds low-priority graph-compatible joins without read bridge support. With `--path-mode coverage --path-fill-graph --min-path-len 125`, the same stress set reported:

- path candidate edges: `3858`
- graph-fill candidate edges: `1481`
- sparse paths: `29`
- selected graph-fill joins: `522`
- path N50: `498`
- path max length: `721`
- path k-mer recall: `0.9775659824046921`
- path k-mer precision: `0.9947776783049835`
- contained path fraction: `0.6896551724137931`
- path record inflation: `0.8055555555555556`
- exact full transcript recall: `0.0`
- full transcript k-mer recall: `1.0`
- mean transcript k-mer coverage: `0.9903984343307002`

This is the strongest current k-mer-level result: every truth transcript reaches the 90% k-mer coverage threshold, while exact full-length contig recall is still `0.0`. It should be treated as a high-recall graph-fill baseline rather than an isoform-resolved solution. The current `work/matrix-isoform-pairlinks/matrix.tsv` bucket run recorded `3.069s`, `13,443,072` bytes peak RSS, `30000` paired fragments, `18014` distinct pair links, and `2437` graph-compatible pair links. The tight chunk-overflow variant recorded `11.015s`, `16,613,376` bytes peak RSS, the same path metrics, and a capped loaded bucket size of `100`.

Component diagnostics are now available with `--components`. On the same 12-gene isoform stress input, the orientation-correct bucket run
`--revcomp-right --pair-links --components --paths --path-mode coverage --path-fill-graph --min-path-len 125`
recorded `2.843s`, `18,452,480` bytes peak RSS, `174` weak candidate components, and exactly `12` multi-unitig branchy components. Those 12 components match the simulated gene count and are the natural unit for the next solver. Pair evidence is also strongly component-local: `15926` pair-link edges and `453391` support are internal to candidate components, while only `507` pair-link edges with `511` total support cross components. The path FASTA from this run reported k-mer recall `0.9674008168028004`, precision `0.9874934861907243`, full transcript k-mer recall `0.9722222222222222`, and exact full transcript recall `0.027777777777777776`.

`--component-paths` is now a hybrid experimental component solver. It seeds each component from length-filtered greedy graph-fill paths, suppresses extra expansion on small local branches, adds residual edge-flow paths only for large branchy DAG components, splits residual extras at weak seed-novel edges, trims weak selected-path end edges when the base loss is small and clipped coverage drops, stitches overlapping same-component selected records, adds bounded selected-path crossovers at shared unitigs, direct existing candidate edges between selected paths, direct shortcut edges within a selected path, or short support-gated connector walks, removes final records fully contained in longer same-component records or made contained by trimming a tiny terminal overhang, removes same-component same-length near-duplicates and shorter near-contained records within `--component-near-duplicate-max-diffs`, and prunes residual extras whose long-range pair-link rate is too high. Residual extras are counted before/after splitting, trimming, stitching, crossover, contained filtering, near-duplicate filtering, and pruning, then ranked with seed-edge novelty plus path-level coverage dispersion. Low-novelty graph-fill-heavy extras must also pass a seed-relative pair-consistency guard. The CLI default now uses `k=25`, `min_count=4`, and `--junction-min-bridge-support 3`, derives `--component-max-long-pair-rate` from k when the option is left at `-1.0` (`8.5` for `k<=25`, otherwise `9.5`), splits seed-novel edges below `--component-min-novel-edge-support 5`, permits weak-end trimming only up to `--component-trim-weak-end-bases 32` when at least one clipped unitig is at or below `--component-trim-weak-end-max-cov-ratio 0.55` of the retained neighbor coverage, allows `10` paths per branchy component, stitches unique same-component suffix-prefix overlaps of at least `--component-stitch-overlap-bases 16`, resolves junction-prefix same-overlap ties toward longer component-anchored records, adds deletion-only junction patches with `--component-junction-delete-min-anchor-bases 80 --component-junction-delete-min-bases 40 --component-junction-delete-max-bases 360 --component-junction-delete-max-patches 8`, adds graph-kmer deletion patches with `--component-graph-delete-min-novel-kmers 20 --component-graph-delete-min-bases 40 --component-graph-delete-max-bases 360 --component-graph-delete-max-patches 8`, adds internal-merge patches with `--component-internal-merge-min-overlap-bases 0 --component-internal-merge-max-overlap-bases 160 --component-internal-merge-min-added-bases 100 --component-internal-merge-max-patches 8`, adds graph-fill-free prefix-graft patches with `--component-prefix-graft-min-anchor-bases 80 --component-prefix-graft-min-added-bases 80 --component-prefix-graft-max-patches 8`, adds reciprocal shared-anchor bubble-merge patches with `--component-bubble-merge-min-anchor-bases 80 --component-bubble-merge-min-gap-bases 40 --component-bubble-merge-max-gap-bases 360 --component-bubble-merge-min-novel-kmers 20 --component-bubble-merge-max-patches 8`, permits same-component contained filtering after up to `--component-contained-trim-bases 4` terminal bases are removed, keeps up to `8` selected-path crossover recombinations per component, rejects crossover candidates shorter than `0.55` of the longest selected path in that component, enables connector walks of up to `2` non-graph-fill edges when every connector edge has direct support of at least `5`, and filters near-duplicates with `--component-near-duplicate-max-diffs 1`. When same-overlap stitch candidates compete for an endpoint, the matcher now preserves chain-forming overlaps first and then prefers the longer merged record. Crossover candidates must use existing graph-compatible edges, cannot repeat unitigs, must be novel relative to already selected paths, pass the component-relative length floor, and receive the same coverage-dispersion penalty before top-k selection. Long-anchor junction patches require a junction contig prefix and suffix to anchor inside one component record and strictly shorten the internal segment. Graph-kmer deletion patches require all crossing k-mers across the new deletion junction to be present in the graph, with at least `20` novel crossing k-mers. Internal-merge patches require two component-anchored records from the same component, an exact left-suffix/right-internal overlap, and at least `100` added right-suffix bases; they introduce no new k-mers. Prefix-graft patches require two graph-fill-free component records from the same component, an exact internal anchor at the suffix record start, and at least `80` added 5' bases; the final contained-record filter removes the shorter suffix fragment when the graft is retained. Bubble-merge patches require two same-component records with shared upstream and downstream exact anchors, bounded alternative gaps, and a novel graph-supported join; they target reciprocal cassette combinations without enabling broad internal replacement. Reports include selected-path pair-consistency, long-pair-rate, graph-fill-fraction min/median/max diagnostics, crossover counts, length-floor and connector-support settings, junction-delete, graph-delete, internal-merge, prefix-graft, and bubble-merge patch counts/settings, contained-filtered, terminal-overhang-filtered, and near-duplicate-filtered path counts, plus source-to-sink candidate counts split into selected-similar, pair-consistent, pair-rejected, selected-envelope-consistent, terminal-supported, strict-edge-supported, terminal-rejected, terminal-graph-fill, and missing-baseline buckets. `--component-source-sink-candidates` can write the terminal-supported candidates to FASTA for diagnostics and benchmark evaluation.

The first degraded/transcript-decay follow-up adds symmetric suffix-graft reporting and a `large-degraded` component preset. Exact suffix-graft is deliberately conservative: it requires two graph-fill-free same-component records, a long exact anchor at the prefix record's end inside the suffix donor, and at least `80` added 3' bases; on `work/probe-suffix-graft-degraded-smoke` it emitted `0` patches and matched the k25 baseline exactly, confirming safety but not solving the right-gap cases. A follow-up k/min-count sweep on the same 3' biased, degraded, skew64 smoke showed that stricter solid-kmer selection mattered more than approximate terminal grafting. The accepted `k=31,min_count=6` setting raises mean full transcript recall from the k25 baseline `0.537037037037` to `0.777777777778`, minimum full recall from `0.472222222222` to `0.75`, mean full-transcript k-mer recall from `0.675925925926` to `0.972222222222`, and minimum k-mer precision from `0.987771532736` to `1.0`, while lowering mean uncontained contigs from `9` to `0` and mean record inflation from `1.05555555556` to `0.814814814815`. The new `--component-preset large-degraded` applies the large-clean component gates and switches assembly to `k=31,min_count=6`; `work/probe-large-degraded-preset-smoke-m6` confirms `report_k=31` and `report_min_count=6` on all seeds and reproduces the recall/precision lift.

The degraded seed7 external-tool rerun in `work/compare-degraded-seed7-large-degraded-m6-external-conda/summary.tsv` compares MinTx `large-degraded` against rnaSPAdes 4.3.0, Trinity 2.15.2, and RNA-Bloom 2.0.1 from the `mintx-bench` conda environment. MinTx finishes in `0.328s` with `25,718,784` bytes peak RSS, full transcript recall `0.7777777777777778`, full-transcript k-mer recall `1.0`, k-mer precision `1.0`, `0` uncontained contigs, and record inflation `0.8055555555555556`. rnaSPAdes reaches full recall `0.5277777777777778` in `2.793s` and `246,239,232` bytes; Trinity reaches full recall `0.8888888888888888` in `65.037s` and `662,233,088` bytes; RNA-Bloom matches MinTx full recall at `0.7777777777777778` in `9.157s` and `4,362,420,224` bytes but emits more records, with record inflation `0.9722222222222222`.

Historical large-degraded selector note: this paragraph describes the earlier auto-degraded implementation before `degraded-recall` became the current selected native degraded preset. The adaptive selector follow-up moved the degraded m6 setting from a manual preset to native `mintx assemble --component-preset auto-degraded`. The Rust selector ran an internal profile-only-style `k=25,min_count=2` preflight in a separate bucket directory, recorded `component_auto_degraded_*` report fields, and then selected `large-degraded` when read length was at least `95` and the solid/distinct ratio was at least `0.15`. The direct seed7 safety smokes in `work/compare-rust-auto-degraded-uniform-seed7/summary.tsv`, `work/compare-rust-auto-degraded-skew-seed7/summary.tsv`, and `work/compare-rust-auto-degraded-degraded-seed7/summary.tsv` selected `large-degraded` with preflight ratios `0.169219036725`, `0.212515690874`, and `0.283170018112`, respectively; the uniform and skew smokes kept full recall, full-kmer recall, precision, and record inflation at `1.0`, while the degraded smoke matched the accepted m6 quality. The native external comparison in `work/compare-degraded-seed7-rust-auto-degraded-external-conda/summary.tsv` records preflight ratio `0.283170018112`, `271ms` preflight time, selected `report_k=31`, `report_min_count=6`, and finishes in `0.728s` with `14,757,888` bytes peak RSS, full recall `0.7777777777777778`, full-kmer recall `1.0`, precision `1.0`, `0` uncontained contigs, and record inflation `0.8055555555555556`. In the same run rnaSPAdes records `3.418s`/`246,423,552` bytes/full recall `0.5277777777777778`, Trinity records `69.129s`/`662,253,568` bytes/full recall `0.8611111111111112`, and RNA-Bloom records `9.383s`/`3,809,153,024` bytes/full recall `0.7777777777777778`.

The compact multi-min-count rescue probe keeps this out of the native default path and measures it as `mintx_multimin`. Exact union of k31 `m3,m4,m5,m6` component FASTAs followed by contained-record cleanup raised degraded seed7 full recall from the accepted m6 `0.7777777777777778` to `0.9166666666666666`, but an unfiltered merge emitted `13` uncontained records. A simple `merge_min_len=500` kept the recall lift across seeds 7, 13, and 17 (`0.9166666666666666`, `0.9166666666666666`, `0.9722222222222222`) while leaving `4`, `8`, and `4` uncontained records, respectively. The accepted wrapper cleanup is a truth-free weak-terminal trim: it scans only merged-record k-mers in the input reads, finds terminal runs at the source min-count plus one, and trims at `run_start + k - 1`. On seeds 7, 13, and 17 this preserves full recall (`0.9166666666666666`, `0.9166666666666666`, `0.9722222222222222`) while raising k-mer precision to `1.0` and lowering uncontained records to `0` on all three seeds. The external seed7 rerun in `work/compare-degraded-seed7-multimin-tailtrim-external-conda/summary.tsv` records `mintx_multimin` at `2.942s`, `28,057,600` bytes RSS, full recall `0.9166666666666666`, precision `1.0`, and `0` uncontained records; rnaSPAdes records `3.463s`/`324,526,080` bytes/full recall `0.5277777777777778`, Trinity records `70.843s`/`664,199,168` bytes/full recall `0.8611111111111112`, and RNA-Bloom records `11.379s`/`5,358,428,160` bytes/full recall `0.7777777777777778`. The wrapper now supports `--jobs` for independent min-count runs: on the same seed7 smoke, current `jobs=1/2/4` keeps full recall `0.9166666666666666`, k-mer precision `1.0`, and `0` uncontained contigs while wall time changes `2.996s -> 2.219s -> 2.011s` and RSS changes `29,282,304 -> 29,356,032 -> 29,442,048` bytes. The contribution diagnostic in `work/compare-degraded-seed7-multimin-contribution-smoke` keeps those quality metrics at `1.961s` and `28,651,520` bytes RSS with output records by min-count `m3=21,m4=13,m5=7,m6=5`; contained filtering removes `3,17,22,24` records respectively, and weak-terminal trimming affects only `m3=1` and `m4=3` records. The new subset sweeps in `work/probe-degraded-seed7-multimin-subsets`, `work/probe-degraded-seed13-multimin-subset346`, and `work/probe-degraded-seed17-multimin-subset346` show that no strict non-full subset preserves full recall across all three seeds; `work/probe-degraded-multimin-subsets-aggregate/strict_summary.selection.tsv` keeps full `m3,m4,m5,m6` as `selection_status=full_reference` and marks every non-full row rejected by `full_recall_loss`. With a one-transcript-scale recall loss allowance (`--max-recall-loss 0.028`), `work/probe-degraded-multimin-subsets-aggregate/recall_loss_028_summary.selection.tsv` marks `m4,m5,m6` as `recommended=true`: mean full-recall delta `-0.0277777777778`, mean wall-time ratio `0.950519727932`, mean RSS ratio `0.858037153725`, k-mer precision `1.0`, and `0` uncontained contigs on all three seeds. This is now exposed as `--mintx-multimin-counts-preset low-resource`, while `high-recall` names the full `m3,m4,m5,m6` set. The preset seed7 smokes in `work/compare-degraded-seed7-multimin-preset-lowresource-smoke` and `work/compare-degraded-seed7-multimin-preset-highrecall-smoke` confirm that the reports resolve to `4,5,6` and `3,4,5,6`, respectively. The native `--component-terminal-trim-weak-kmers` path is now a more conservative solid-table cleanup for calibration; the target-only FASTQ recount remains in `mintx_multimin` until a native submode is justified.

`--component-confidence` and `--component-tier-prefix` add a non-mutating confidence layer on top of the final component records. The TSV records the exclusive `hard|normal|soft` tier, confidence score, graph-fill fraction, bridge-support density, final-record pair-consistency and long-pair support/rate, mean coverage, patch class, and original path string for each `MinTx_cpN` record. It now also runs a component-local NNLS coverage fit over the final records in each component and reports fitted abundance, fitted abundance fraction, fitted mean coverage, and residual fraction per record. The tier prefix writes `<prefix>.hard.fa`, `<prefix>.normal.fa`, and `<prefix>.soft.fa` with the original record IDs preserved and the same confidence/fit/pair-evidence fields in the headers. Reports now include final component-record pair-consistency and long-pair-rate min/median/max in addition to the earlier selected-path summaries, which makes it possible to calibrate cleanup on the exact records emitted to FASTA rather than on pre-output candidate paths. `--component-prune-low-fit-abundance-fraction` and `--component-prune-high-fit-residual-fraction` are the first optional mutating use of this fit layer: both default to `0`, run after final component output selection, keep at least one representative per component, recompute fits after removals, and report thresholds, low-abundance removals, high-residual removals, protected representatives, and tier-protected representatives. `--component-prune-fit-soft-only` makes this pruning conservative by allowing only `soft` tier records to be removed while protecting `hard` and `normal` records. This is the first output-side scaffold for the sparse-flow cycle: confidence tiers use existing coverage, bridge, graph-fill, patch, pair-link, and fit evidence without changing the primary FASTA, while fit pruning changes the primary FASTA only when explicitly enabled.

`bench/probe_component_fit_prune.py` sweeps that optional output-side fit pruning on simulated shared-exon isoform inputs. It generates per-seed reads, runs `mintx assemble --component-paths --component-confidence` for each low-abundance/high-residual threshold pair, evaluates component FASTAs with `bench/evaluate_sim.py`, and writes both per-run `summary.tsv` and threshold-level `summary.aggregate.tsv`, including scenario metadata such as expression model and degradation bias. `--per-record-details` also keeps the assembly-record truth-label TSVs needed by `bench/diagnose_component_confidence_truth.py`. This keeps the pruning search separate from the default assembler path: accepted thresholds should preserve full transcript recall, k-mer precision, uncontained-contig counts, and record inflation across uniform, skewed-expression, and degraded-RNA scenarios before becoming a preset.

The first pruning sweeps keep the default output unchanged. Low fitted-abundance pruning is currently unsafe: at the smallest tested threshold (`0.002`), mean full transcript recall dropped from `0.962963` to `0.898148` on uniform inputs, from `0.851852` to `0.601852` on 64-fold skewed-expression inputs, and from `0.555556` to `0.453704` on degraded 3' biased inputs. High residual-only pruning without a tier guard is also unsafe on degraded inputs: `--component-prune-high-fit-residual-fraction 1.0` reduced mean full transcript recall from `0.569444` to `0.564815` over six degraded seeds by deleting a `normal` confidence record on seed 17. The conservative mode `--component-prune-fit-soft-only --component-prune-high-fit-residual-fraction 1.0` preserved the same mean and minimum full transcript recall as baseline on those six degraded seeds, protected an average `0.5` hard/normal records per run, removed an average `0.166667` soft high-residual records, and lowered mean uncontained contigs from `7.666667` to `7.5`. This makes soft-only high-residual pruning useful as an explicit diagnostic/cleanup option, not a default preset yet.

The first confidence-truth join run (`work/probe-confidence-truth-degraded-kmer-s3`) shows why exact containment and confidence tier should not be used as a simple deletion rule. On degraded 64-fold skewed inputs over seeds `7,13,17`, the soft tier has mean exact truth-contained fraction `0.687229` and exact uncontained fraction `0.312771`, but its median truth k-mer precision averages `0.998855` and median best-transcript k-mer coverage averages `0.928667`. Hard and normal exact-uncontained records also often have truth k-mer precision near `1.0`. This points the next cleanup cycle toward endpoint/junction repair or stricter structural validation, not broad confidence-tier pruning.

The follow-up structural diagnostic on those same high-k-mer exact-uncontained records found `20` records at truth k-mer precision at least `0.95`: `14` are `truth_fragment` records whose sequence is almost entirely truth-derived but covers only part of the best transcript, and `6` are `near_full_internal_variant` records with median record-aligned fraction `0.998967`, truth-aligned fraction `0.992408`, and only about one internal unaligned base on each side. With a `25` bp terminal-gap threshold, `16` of the `20` have a dominant right-side truth gap and one more has both-side gaps; `truth_fragment` records are `13` right-side gaps plus one both-side gap. No high-k-mer exact-uncontained records fell into a low-structural-similarity class. This makes right-end terminal extension/prefix rescue and narrow internal-junction validation better next targets than confidence-tier deletion.

On the same orientation-correct stress input with the previous `min_count=2` default and component options `k=25 --component-paths-per-component 10 --component-beam 64 --component-max-long-pair-rate -1.0 --component-min-novel-edge-support 5 --component-trim-weak-end-bases 32 --component-trim-weak-end-max-cov-ratio 0.55 --component-stitch-overlap-bases 16 --component-contained-trim-bases 4 --component-terminal-extend-edges 2 --component-crossover-paths-per-component 8 --component-crossover-min-length-fraction 0.55 --component-crossover-connector-edges 2 --component-crossover-connector-min-support 5 --component-recycled-pair-fraction 0.95 --component-junction-delete-min-anchor-bases 80 --component-junction-delete-max-bases 360 --component-graph-delete-min-novel-kmers 20 --component-graph-delete-max-bases 360 --component-internal-merge-min-overlap-bases 0 --component-internal-merge-min-added-bases 100 --component-bubble-merge-min-anchor-bases 80 --component-bubble-merge-min-gap-bases 40 --component-bubble-merge-max-gap-bases 360 --component-bubble-merge-min-novel-kmers 20`, the bucket run in `work/matrix-bubble-merge-seed7-details` recorded `5.587s`, `41,299,968` bytes peak RSS, an effective max long-pair rate of `8.5`, `48` selected crossover paths, `4` accepted connector-derived paths, `28` terminal-extended paths, `1` accepted deletion-only junction patch from `3551` candidates, `4` graph-kmer deletion patches, `7` internal-merge patches from `12` candidates, `1` bubble-merge patch from `3` candidates, `36` emitted component paths, k-mer recall `0.9999266862170088`, k-mer precision `1.0`, contained contig fraction `1.0`, `0` uncontained contigs, record inflation `1.0`, mean transcript coverage `0.9999110398161926`, and full transcript recall `1.0` at 90% interval coverage. On seed 11, `work/matrix-bubble-merge-seed11-details` reached full transcript recall `1.0` and mean transcript coverage `0.9973966684314052` while preserving k-mer precision `1.0`, contained contig fraction `1.0`, and `0` uncontained contigs; record inflation was `1.0`, with `3` graph-kmer deletion patches, `8` internal-merge patches from `17` candidates, and `1` bubble-merge patch from `1` candidate. On the normal smoke set in `work/matrix-bubble-merge-smoke`, bubble-merge emitted no patches and full transcript recall and k-mer precision remain `1.0`.

The repeated-seed robustness sweep changed the default solid-kmer threshold to `min_count=4`. With `min_count=2`, `work/sweep-params-6seed/summary.tsv` over seeds `7,11,13,17,19,23` had average full transcript recall `0.9675925925925927`, minimum full recall `0.9166666666666666`, total uncontained contigs `9`, average k-mer precision `0.9981428276688918`, average record inflation `1.0277777777777777`, and only `2/6` seeds at full recall. The `work/sweep-mincount-6seed/summary.tsv` `m4` run reaches average and minimum full transcript recall `1.0`, total uncontained contigs `0`, average k-mer precision `1.0`, average record inflation `1.0`, and `6/6` full-recall seeds, with average k-mer recall `0.9990833249034984`. The same new default was rechecked through the harness in `work/matrix-default-mincount4-seed19` and `work/matrix-default-mincount4-smoke`.

The skewed-expression simulator extension adds `--expression-model geometric --expression-dynamic-range N` and writes `expression_weight` and `expression_fraction` in truth FASTA headers. With a 64-fold expression range and about `53` expected fragments for the weakest transcript, `work/sweep-skew64-neardup-contained-m4/summary.tsv` showed that same-component near-duplicate and near-contained filtering removed four low-count error variants and restored k-mer precision `1.0` with `0` uncontained contigs. Lowering `--junction-min-bridge-support` from `10` to `3` in `work/sweep-skew64-low-support/summary.tsv` recovered one low-expression prefix without precision loss, leaving seed 19 with one full-kmer/partial-interval transcript. Prefix-graft patching then targets that exact pattern: `work/sweep-skew64-prefixgraft-graphfillguard` reaches average and minimum full transcript recall `1.0` over seeds `7,13,19`, k-mer precision `1.0`, contained contig fraction `1.0`, total uncontained contigs `0`, and record inflation `1.0`. Prefix-graft emitted one patch on seed 7, none on seed 13 after the graph-fill guard, and one on seed 19. The repeated uniform-expression regression in `work/sweep-uniform-prefixgraft-guard` preserved full transcript recall `1.0`, k-mer precision `1.0`, contained fraction `1.0`, `0` uncontained contigs, and record inflation `1.0` across seeds `7,11,13,17,19,23`, with zero prefix-graft patches emitted.

`--junction-contigs` is now available as a supplemental diagnostic output. It emits only direct graph-compatible bridge walks with at least `--junction-min-bridge-support` support and filters records contained in longer junction contigs. On `work/matrix-junction-contigs-t10`, the seed-7 stress run with `--junction-contigs --junction-min-bridge-support 10 --junction-min-len 100` emitted `68` junction contigs, `14,025` junction bases, N50 `245`, and `930` direct bridge edges. Component paths alone retained the existing k-mer recall `0.9857771260997067`, precision `1.0`, full transcript recall `0.5833333333333334`, mean transcript coverage `0.6917443184264198`, record inflation `0.8888888888888888`, and `0` uncontained contigs. Unioning component paths with junction contigs raised k-mer recall to `0.9960410557184751` and mean transcript coverage to `0.7612019758728801` while preserving precision `1.0` and `0` uncontained contigs, but full transcript recall stayed `0.5833333333333334` and record inflation rose to `2.7777777777777777`. On `work/matrix-junction-smoke-t10`, the same option preserved smoke full transcript recall `1.0`, k-mer precision `1.0`, and `0` uncontained contigs, but raised record inflation from `1.15625` to `1.46875`. This makes junction contigs useful evidence for the next gap-repair cycle, not a default transcript output.

`--component-junction-stitch` is the first guarded promotion of junction evidence into the component output. It takes the filtered junction-contig set, suffix-prefix stitches it into already component-anchored records with `--component-junction-stitch-overlap-bases 16`, resolves junction-prefix same-overlap ties toward longer component-anchored records, discards unanchored junction-only records, then reruns the same contained-record filter. The follow-on long-anchor junction patcher emits only strict internal deletions. Graph-kmer deletion patching then scans component-anchored records for bounded internal deletions whose novel crossing k-mers are all already present in the graph. Internal-merge patching then extends component records from same-component records with an exact suffix/internal anchor. Prefix-graft patching then adds missing 5' prefixes only from graph-fill-free same-component records with a long exact internal anchor. Bubble-merge patching finally expands reciprocal shared-anchor gaps only when the new join is graph-kmer supported and novel. With the current default before prefix-graft, `work/matrix-bubble-merge-seed7-details` used the same `68` junction inputs, `1` long-anchor junction deletion patch, `4` graph-kmer deletion patches, `7` internal-merge patches from `12` candidates, and `1` bubble-merge patch from `3` candidates. Component output emitted `36` records with record inflation `1.0`, k-mer precision `1.0`, contained contig fraction `1.0`, and `0` uncontained contigs, while full transcript recall rose from the internal-merge value `0.9722222222222222` to `1.0`. On `work/matrix-bubble-merge-smoke`, the same logic emitted no bubble-merge patches and preserved full transcript recall `1.0`, k-mer precision `1.0`, record inflation `1.15625`, and `0` uncontained contigs. On seed 11, `work/matrix-bubble-merge-seed11-details` emitted `1` bubble-merge patch from `1` candidate and reached full transcript recall `1.0`, with k-mer precision `1.0`, record inflation `1.0`, and `0` uncontained contigs.

The skew seed-19 external-tool rerun in `work/compare-skew64-seed19-prefixgraft-external-conda/summary.tsv` used the prefix-graft-enabled default against rnaSPAdes, Trinity, and RNA-Bloom. MinTx finished in `6.234s` with `16,330,752` bytes peak RSS, full transcript recall `1.0`, mean transcript coverage `0.9973521649842826`, k-mer precision `1.0`, contained contig fraction `1.0`, `0` uncontained contigs, and record inflation `1.0`; it emitted one prefix-graft patch from two candidates. rnaSPAdes finished in `2.292s` and `162,893,824` bytes with full transcript recall `0.5833333333333334`; Trinity finished in `65.975s` and `660,152,320` bytes with full recall `0.9166666666666666`; RNA-Bloom finished in `8.008s` and `4,367,564,800` bytes with full recall `0.7777777777777778`, k-mer precision `0.9982687241249529`, and `2` uncontained contigs. Per-transcript details show MinTx had `0` non-full transcripts on this skewed-expression input, while Trinity missed or partially recovered three of the weakest transcripts.

The larger 192-transcript stress inputs scale the same shared-exon model to `48` genes, `4` isoforms per gene, `6` exons per gene, and `160000` fragments. Uniform expression remains easy for recall but exposes output redundancy: the older `work/matrix-large192-uniform-seed31-current` reached full transcript recall `1.0`, mean transcript coverage `0.9992696051148533`, k-mer precision `1.0`, but emitted `9` uncontained contigs with record inflation `1.046875` and peak RSS `220,520,448` bytes. The skewed 64-fold version remains the large-simulation pressure point. The older `work/matrix-large192-skew64-seed31-expand-threshold16` reached full transcript recall `0.8958333333333334`, mean coverage `0.9115992770970706`, k-mer precision `0.9996159105225153`, `31` uncontained contigs, and record inflation `1.0833333333333333`; the default-like rerun with `--component-min-extra-edges 5` in `work/matrix-large192-skew64-seed31-default-minextra5` preserved full recall `0.8958333333333334` and `31` uncontained contigs while restoring k-mer precision to `1.0`. Lowering `--component-expand-branch-points` to `1` raised full recall, but also over-enumerated isoforms. The skew-focused high-recall preset, `work/matrix-large192-skew64-seed31-expand1-minextra5-ppc4xo4-weakrel075-patchratio`, uses `--component-expand-branch-points 1 --component-paths-per-component 4 --component-crossover-paths-per-component 4 --component-min-extra-edges 5 --component-prune-weak-single-max-len-fraction 0.75 --component-prune-weak-single-min-adj-pair-fraction 0.75 --component-prune-delete-patch-min-bridge-cov-ratio 0.675 --component-prune-graph-delete-min-bridge-cov-ratio 0.1`; on seed31 it reaches skew64 full transcript recall `0.9635416666666666`, mean coverage `0.9680133861959087`, k-mer precision `1.0`, `12` uncontained contigs, and record inflation `1.0364583333333333`, while the matching large uniform run preserves full recall `1.0` and precision `1.0` with `8` uncontained contigs and inflation `1.0416666666666667`. The first length-only short-relative gate with `--component-prune-short-relative-min-longer-paths 3` was too aggressive on new large uniform seeds: it removed true short isoforms on seeds `37` and `43`. The robust clean gate now uses `--component-prune-short-relative-max-len-fraction 0.75 --component-prune-short-relative-min-longer-paths 4 --component-prune-short-relative-max-bridge-cov-ratio 1.1`, protecting short records whose bridge-support density is high relative to coverage. In `work/sweep-large192-shortrel075x4br11/summary.tsv` plus `work/sweep-large192-shortrel075x4br11-seeds47-53-59/summary.tsv` across uniform and skew64 seeds `31,37,43,47,53,59`, this p4x4 clean preset preserves the matching no-short-relative p4 full transcript recall on every run, while reducing total uncontained component records from `278` to `91`, lowering max record inflation from `1.1875` to `1.015625`, and reaching average full recall `0.91015625`. Raising only `--component-paths-per-component` and `--component-crossover-paths-per-component` to `6` gives the p6x6 recall preset in `work/sweep-large192-shortrel075x6br11-seeds31-59/summary.tsv`: across the same twelve large runs it reaches average full recall `0.9249131944444443`, minimum full recall `0.796875`, minimum k-mer precision `0.9988775815624065`, total uncontained contigs `97`, and max record inflation `1.0260416666666667`; skew64 average full recall improves from the p4x4 value `0.8342013888888888` to `0.8567708333333331`. The aggressive p6x6 patch24 preset in `work/sweep-large192-uniform-p6-patch24-seeds31-59/summary.tsv` and `work/sweep-large192-skew-p6-patch24-seeds31-59/summary.tsv` also raises junction-delete, graph-delete, and internal-merge patch caps to `24`; it keeps the uniform six-run metrics unchanged from p6x6, but raises skew64 average full recall to `0.8854166666666666` and twelve-run average full recall to `0.9392361111111112`, with minimum k-mer precision `0.9976713985043213`, total uncontained contigs `112`, and max record inflation `1.0260416666666667`. A corrected multi-hit re-evaluation of these existing FASTAs in `work/eval-multihit-large192/summary.tsv` leaves the full-recall, precision, uncontained, and inflation values unchanged, while updating diagnostic coverage/gap values; for `large-skew`, twelve-run mean transcript coverage is `0.9516281428251498`, full-kmer-not-full transcripts sum to `125`, and average largest gap is `53.43706597222222` bases. The p5x5 sweep was weaker, and the p6x6 `min-longer=3` bridge-guarded probe over-pruned uniform seed `59`, so `min-longer=4` remains the robust short-relative setting. The small regression sweeps in `work/sweep-small-expand1-ppc4xo4-weakrel075-patchratio-shortrel075x4br11` and `work/sweep-small-p6-patch24-regression` over uniform seeds `7,11,13,17,19,23` and skewed seeds `7,13,19` still reach full recall `1.0`, k-mer precision `1.0`, `0` uncontained contigs, and record inflation `1.0` for every run under the corrected evaluator; the short-relative gate removes `0` records on all nine small runs.

The current `large-skew` preset now uses a two-threshold recycled graph-delete mode, a small existing-record-kmer deletion repair, and two narrow exact-overlap segment-chain repairs. It sets `--component-graph-delete-min-novel-kmers 0 --component-graph-delete-allow-recycled --component-graph-delete-recycled-min-anchor-parts 1 --component-graph-delete-recycled-emit-min-anchor-parts 2`: one-anchor zero-novel candidates can participate in later internal-merge repair, but underanchored recycled graph-delete records cannot erase stronger records during containment and are filtered before final component FASTA emission. After bubble-merge, `--component-record-delete-max-patches 4` adds deletion variants when the new junction's k-mers already occur continuously in another component record and are novel relative to the source; `large-skew` also enables `--component-record-delete-allow-plain-source` after the guarded probe showed no change on uniform seeds and a small skew recall gain. The final reciprocal-chain pass uses `--component-reciprocal-chain-min-overlap-bases 200 --component-reciprocal-chain-max-patches 4`, emits only the shorter direction when same-component exact-overlap candidates are reciprocal, and keeps at most one ranked patch per component. The singleton-chain pass then uses `--component-singleton-chain-min-length 1050 --component-singleton-chain-min-bridge-support-sum 7500 --component-singleton-chain-max-patches 4` to emit only unique, long, high-support non-reciprocal candidates. On skew64 seeds `31,37,43,47,53,59`, `work/matrix-large192-skew64-seed*-large-skew-singleton-probe` raises average full recall from the reciprocal-chain value `0.907986111111111` to `0.9105902777777778`, raises mean transcript coverage from `0.9310390146309118` to `0.9336401540127586`, lowers full-kmer-not-full transcripts from `91` to `88`, emits `3` singleton-chain patches, and keeps minimum precision `0.9988669667945735` and total uncontained contigs `76`. On the matching uniform seeds, `work/matrix-large192-uniform-seed*-large-skew-singleton-probe` emits `0` singleton-chain patches and keeps average full recall `0.9956597222222222`, minimum precision `0.9996275105786996`, and total uncontained contigs `18`. Across all twelve current large runs, average full recall is `0.953125`, average transcript coverage is `0.9644103312385974`, minimum full recall is `0.8697916666666666`, minimum precision is `0.9988669667945735`, full-kmer-not-full transcripts sum to `93`, total uncontained contigs are `94`, and max record inflation is `1.03125`.

The installed external-tool comparisons on the same large 192-transcript inputs are recorded in `work/compare-large192-skew64-seed31-patchratio-external-conda/summary.tsv` and `work/compare-large192-uniform-seed31-patchratio-external-conda/summary.tsv`, using MinTx with the high-recall patch-ratio preset and rnaSPAdes 4.3.0, Trinity 2.15.2, and RNA-Bloom 2.0.1 from `mintx-bench`. The first MinTx run exposed a runtime hotspot in long-anchor junction-delete patch generation: on large skew64, `work/matrix-large192-skew64-seed31-patchratio-profile` spent `28,683ms` of `42,559ms` inside `write_component_paths`, and generated `18,683` junction-delete candidates to emit only `8` patches. Replacing the nested anchor-length scan with a min-anchor occurrence search plus longest-match best-candidate selection reduced the same skew run to `17.446s`, `27,074,560` bytes peak RSS, full recall `0.9635416666666666`, precision `1.0`, `12` uncontained contigs, and inflation `1.0364583333333333` in `work/matrix-large192-skew64-seed31-patchratio-profile-fastjunction`; `write_component_paths` fell to `2,409ms`, and junction-delete candidates fell to `13` while still emitting `8` patches. A second runtime pass merged paired-end bridge threading and pair-link threading into one paired FASTQ scan, cutting skew64 matrix wall time to `12.474s`. A third pass replaced per-window k-mer re-encoding with a rolling k-mer scanner for counting and bridge lookup. In `work/matrix-large192-skew64-seed31-patchratio-profile-rolling`, skew64 wall time fell to `7.138s`, with the same full recall, precision, uncontained count, inflation, distinct k-mers, solid k-mers, component FASTA, and pair-link TSV; `count_kmers` fell from `5,332ms` to `2,593ms`, and `thread_bridges` fell from `3,958ms` to `1,284ms`. On large uniform, `work/matrix-large192-uniform-seed31-patchratio-profile-rolling` finished in `6.313s`, with full recall `1.0`, precision `1.0`, `8` uncontained contigs, and inflation `1.0416666666666667`; `count_kmers` fell from `6,253ms` to `2,673ms`, and `thread_bridges` fell from `5,063ms` to `1,261ms`.

The current fast external-tool comparison reruns MinTx, rnaSPAdes, and RNA-Bloom with the robust short-relative gate in `work/compare-large192-skew64-seed31-rolling-shortrel075x4br11-fasttools-conda/summary.tsv` and `work/compare-large192-uniform-seed31-rolling-shortrel075x4br11-fasttools-conda/summary.tsv`; Trinity's earlier large 192 result is retained as the slow full-comparison baseline. On skew64, MinTx finishes in `6.158s` and `29,499,392` bytes peak RSS with full recall `0.9635416666666666`, precision `1.0`, `5` uncontained contigs, and inflation `1.0`; rnaSPAdes finishes in `8.100s` and `577,081,344` bytes with full recall `0.3854166666666667`; RNA-Bloom finishes in `28.687s` and `3,655,045,120` bytes with full recall `0.7760416666666666`, precision `0.997486512996567`, and `14` uncontained contigs. On uniform, MinTx finishes in `6.097s` and `37,302,272` bytes with full recall `1.0`, precision `1.0`, `0` uncontained contigs, and inflation `1.0`; rnaSPAdes finishes in `8.556s` and `577,175,552` bytes with full recall `0.25`; RNA-Bloom finishes in `28.979s` and `3,101,765,632` bytes with full recall `0.890625`, precision `0.9976735999510231`, and `12` uncontained contigs. This keeps the local synthetic result strong while avoiding the seed-specific over-pruning seen with the earlier length-only gate: MinTx remains faster and far lower-memory than rnaSPAdes and RNA-Bloom on the large shared-exon simulations while keeping higher full-length recall and low record inflation, and it remains far faster/lower-memory than Trinity on the earlier full comparison.

The current large-skew external-tool reruns in `work/compare-large192-skew64-seed37-large-skew-singleton-fasttools-conda/summary.tsv` and `work/compare-large192-skew64-seed53-large-skew-singleton-fasttools-conda/summary.tsv` use the singleton-enabled `--mintx-component-preset large-skew` and compare against rnaSPAdes 4.3.0 and RNA-Bloom 2.0.1 from `mintx-bench`. On seed37, MinTx emits one singleton-chain patch and finishes in `8.290s` and `30,093,312` bytes peak RSS with full recall `0.8958333333333334`, mean transcript coverage `0.9380985569571715`, k-mer precision `0.999057958704616`, `14` uncontained contigs, and record inflation `1.03125`; rnaSPAdes reaches full recall `0.4010416666666667` in `10.306s` and `605,200,384` bytes, while RNA-Bloom reaches `0.7916666666666666` in `30.081s` and `4,349,698,048` bytes. On seed53, MinTx emits one reciprocal-chain patch, no singleton candidate, and finishes in `8.765s` and `28,790,784` bytes with full recall `0.921875`, mean transcript coverage `0.939898979219682`, k-mer precision `0.9990437056406425`, `15` uncontained contigs, and record inflation `1.0208333333333333`; rnaSPAdes reaches `0.3854166666666667` in `11.052s` and `603,242,496` bytes, while RNA-Bloom reaches `0.8229166666666666` in `30.176s` and `4,284,329,984` bytes. These seeds are still not exact-recovery for MinTx, but they preserve the speed/RAM advantage and beat the compared tools on full-length recall.

The deletion-patch endpoint scan is now range-sliced without changing candidates: graph-delete and record-delete pre-index end positions by base, then use `partition_point` to iterate only deletion endpoints inside the configured `40..360` bp window, with the final crossing k-mer checked before allocating the full crossing-kmer vector. The local large-skew verification in `work/profile-large192-skew64-patch-range-lastcheck/summary.tsv` produced component FASTA SHA256 hashes identical to the prior seed37 and seed53 outputs, with unchanged truth metrics and unchanged graph-delete/record-delete candidate counts. Seed37 reported total `8529ms` and `write_component_paths=3493ms`; seed53 reported total `8591ms` and `write_component_paths=3709ms`. This is a candidate-preserving runtime cleanup, not a new recall setting.

The bucket counter now assigns minimizer buckets with a rolling monotonic minimizer deque instead of re-scanning all minimizer-length submers inside every k-mer. The verification in `work/profile-large192-skew64-rolling-minimizer-lastcheck/summary.tsv` again produced component FASTA SHA256 hashes identical to the previous seed37 and seed53 outputs, with unchanged truth metrics, distinct k-mers, solid k-mers, and bucket temp sizes. Seed37 lowered `count_kmers` from `2787ms` in the endpoint-range run to `2114ms`, and seed53 lowered it from `2727ms` to `2218ms`; total reports were `7570ms` and `8126ms`, respectively.

The follow-up runtime cleanup keeps that output identity while removing two more allocation-heavy paths: bridge threading now scans reverse-complemented paired reads without materializing a reverse-complement `Vec`, unitig k-mer indexing uses the same rolling scanner, and bucket run suffix packing writes through a fixed buffer instead of allocating one packed `Vec` per run. `work/profile-large192-skew64-fixed-pack-lastcheck/summary.tsv` again matches the previous seed37 and seed53 component FASTA SHA256 hashes and truth metrics. Seed37 reports total `7465ms`, `count_kmers=2030ms`, `thread_bridges=1320ms`, and `write_component_paths=3261ms`; seed53 reports total `7839ms`, `count_kmers=1988ms`, `thread_bridges=1397ms`, and `write_component_paths=3742ms`. The bucket temp byte counts remain unchanged (`41,858,930` and `41,853,206`).

The sorted unitig k-mer bridge index now adds a compact prefix-offset table before binary search, so read-thread lookup only searches the k-mers sharing the same high-order prefix. `work/profile-large192-skew64-prefixindex-lastcheck/summary.tsv` preserves the seed37 and seed53 component FASTA SHA256 hashes and all truth metrics from the fixed-pack profile. Seed37 improves to total `6942ms`, `count_kmers=1971ms`, `thread_bridges=1068ms`, and `write_component_paths=3175ms`; seed53 improves to total `7371ms`, `count_kmers=2001ms`, `thread_bridges=1089ms`, and `write_component_paths=3599ms`. The D67 public compact smoke in `work/compare-public-drr067136-20k-adaptive-pathpreset-d067136-density-prefixindex-smoke-remap/summary.tsv` preserves the previous `d067136-density` FASTA checksum and remap/Mbase while reporting `thread_bridges=420ms`.

The common subsequence search helper used by component containment filters and local patch searches now does a first/second-base prefilter before comparing candidate slices. `work/profile-large192-skew64-subseqscan-lastcheck/summary.tsv` keeps seed37 and seed53 component FASTA SHA256 hashes and truth metrics identical to the prefix-index profile, while reducing seed37 total runtime to `6219ms` and `write_component_paths` to `2602ms`, and seed53 total runtime to `6443ms` and `write_component_paths` to `2849ms`. The D67 `d067136-density` smoke in `work/compare-public-drr067136-20k-adaptive-pathpreset-d067136-density-subseqscan-smoke-remap/summary.tsv` keeps the same path FASTA checksum (`aedea71c381e7846872c77c11a630b76e6a4a2e3b651d755fcf2f7e4770e48e2`), remap `0.2765`, and remap/Mbase `0.970298002555`; its single-run wall/RSS remain treated as smoke-level evidence.

The exact-segment index used by reciprocal-chain and bubble-merge patch searches is now streamed per right record: each right-record seed index is reused for all candidate left records, then dropped before the next right record. This keeps the speed benefit without the high RSS seen when every record was pre-indexed at once. `work/profile-large192-skew64-exactsegment-stream-lastcheck/summary.tsv` preserves seed37 and seed53 component FASTA SHA256 hashes and all truth metrics from the subsequence-scan profile. Seed37 improves to total `5882ms`, `thread_bridges=1087ms`, and `write_component_paths=2213ms`; seed53 improves to total `6421ms`, `thread_bridges=1167ms`, and `write_component_paths=2691ms`. The D67 smoke in `work/compare-public-drr067136-20k-adaptive-pathpreset-d067136-density-exactsegment-smoke-remap/summary.tsv` keeps the same path FASTA checksum, remap `0.2765`, and remap/Mbase `0.970298002555`.

The exact-segment scan now also ignores anchor seeds that have an equal preceding base on both records, because those seeds are internal to a maximal exact run that will be emitted from its leftmost seed. With those duplicates skipped, the `seen` segment `HashSet` and the now-redundant left-extension loop were removed from the hot path, and the slow test oracle now compares against an exhaustive scanner. `work/profile-large192-skew64-exactsegment-no-left-expand-lastcheck/summary.tsv` preserves seed37 and seed53 component FASTA SHA256 hashes and all truth metrics from the streamed exact-index profile. Seed37 improves to total `5393ms` and `write_component_paths=1798ms`; seed53 improves to total `5555ms` while `write_component_paths=2008ms` remains far below the streamed exact-index baseline's `2691ms`. Peak RSS is single-run mixed (`33,734,656` and `31,232,000` bytes versus `29,761,536` and `29,925,376`), so the result is a runtime cleanup rather than a memory claim. The D67 smoke in `work/compare-public-drr067136-20k-adaptive-pathpreset-d067136-density-no-left-expand-smoke-remap/summary.tsv` keeps the same path FASTA checksum (`aedea71c381e7846872c77c11a630b76e6a4a2e3b651d755fcf2f7e4770e48e2`), remap `0.2765`, and remap/Mbase `0.970298002555`.

The component-path writer now reports subphase timings as `component_path_phase_*_ms`. The instrumented baseline in `work/profile-large192-skew64-component-subphase-final-lastcheck/summary.tsv` preserves the no-left-expand seed37/seed53 component FASTA SHA256 hashes and truth metrics, while showing graph-delete and record-delete as the largest residual write subphases at roughly `0.4..0.55s` each. The accepted cleanup replaces the temporary crossing-context/k-mer vector in graph-delete and record-delete patch searches with direct flank-slice k-mer counting. `work/profile-large192-skew64-crossing-count-lastcheck/summary.tsv` and `work/profile-large192-skew64-crossing-count-rerun-lastcheck/summary.tsv` preserve the same SHA256 hashes and truth metrics again; the rerun reports seed37 total `5166ms` and `write_component_paths=1612ms`, and seed53 total `5320ms` with `write_component_paths=1722ms`. The corresponding graph-delete/record-delete subphases are `387ms`/`453ms` on seed37 and `390ms`/`473ms` on seed53. RSS remains single-run mixed, so this is retained as a runtime-only cleanup.

Internal-merge patch search now reuses the exact-segment right-record index at the minimum overlap length instead of searching every left suffix length through the full right sequence. For each pair it still evaluates overlaps from longest to shortest and right offsets in ascending order, but it now reaches those candidates through the right record's seed positions. `work/profile-large192-skew64-internal-index-lastcheck/summary.tsv` and the confirmation rerun in `work/profile-large192-skew64-internal-index-rerun-lastcheck/summary.tsv` preserve seed37/seed53 component FASTA SHA256 hashes and truth metrics from the crossing-count baseline. The rerun reports seed37 total `5275ms` and `write_component_paths=1374ms`, and seed53 total `5043ms` with `write_component_paths=1428ms`; internal-merge drops from the crossing-count rerun's `342ms`/`390ms` to `67ms`/`70ms`.

Canonical k-mer set construction for graph/delete/bubble patch filters now reuses the rolling forward/reverse k-mer scanner instead of calling `canonical_kmer_code()` on every `k`-mer window. `work/profile-large192-skew64-rolling-canonical-kmers-lastcheck/summary.tsv` and `work/profile-large192-skew64-rolling-canonical-kmers-rerun-lastcheck/summary.tsv` preserve the internal-index seed37/seed53 component FASTA SHA256 hashes and truth metrics. The rerun reports seed37 total `4950ms` and `write_component_paths=1143ms`, and seed53 total `4925ms` with `write_component_paths=1297ms`. Rerun graph-delete/record-delete/bubble subphases are seed37 `381ms`/`314ms`/`167ms` and seed53 `373ms`/`390ms`/`209ms`, compared with the internal-index rerun's `417ms`/`435ms`/`231ms` and `413ms`/`463ms`/`247ms`. RSS is mixed, so this remains a runtime-only cleanup.

The next accepted deletion-patcher cleanup pre-encodes each deletion start's left flank once before testing possible replacement first bases. This removes repeated forward/reverse encoding from graph-delete and record-delete first-crossing k-mer filters without changing the later crossing-kmer order, candidate counts, or ranking. `work/profile-large192-skew64-fast-first-crossing-lastcheck/summary.tsv`, `work/profile-large192-skew64-fast-first-crossing-rerun-lastcheck/summary.tsv`, and the sequential check in `work/profile-large192-skew64-fast-first-crossing-seqcheck-lastcheck` preserve the rolling-canonical seed37/seed53 component FASTA SHA256 hashes and truth metrics. The confirmation rerun lowers seed37 total to `4476ms` and `write_component_paths=845ms`, with graph-delete/record-delete at `188ms`/`208ms`; seed53 lowers to total `4479ms` and `write_component_paths=914ms`, with graph-delete/record-delete at `199ms`/`223ms`. The sequential check remains below the rolling-canonical baseline at seed37 `4599ms`/`907ms` and seed53 `4599ms`/`933ms`. Peak RSS is higher/mixed in these small runs, so the accepted claim is runtime only.

The fast-first-crossing external reruns in `work/compare-large192-skew64-seed37-fastfirst-fasttools-conda/summary.tsv` and `work/compare-large192-skew64-seed53-fastfirst-fasttools-conda/summary.tsv` keep the MinTx component FASTA byte-identical to the earlier optimized external outputs while lowering MinTx wall time again. On seed37, MinTx reaches full recall `0.8958333333333334` in `4.827s` and `28,020,736` bytes peak RSS, with mean transcript coverage `0.9380985569571711`, k-mer precision `0.999057958704616`, `14` uncontained contigs, and record inflation `1.03125`; rnaSPAdes reaches `0.4010416666666667` full recall in `10.449s` and `603,795,456` bytes, while RNA-Bloom reaches `0.7760416666666666` full recall in `32.021s`. On seed53, MinTx reaches full recall `0.921875` in `4.509s` and `30,294,016` bytes, with mean transcript coverage `0.9398989792196821`, k-mer precision `0.9990437056406425`, `15` uncontained contigs, and record inflation `1.0208333333333333`; rnaSPAdes reaches `0.3854166666666667` full recall in `10.553s` and `603,324,416` bytes, while RNA-Bloom reaches `0.8229166666666666` in `31.267s`. Relative to the optimized external runs, MinTx wall time drops from `7.314s` to `4.827s` on seed37 and from `7.555s` to `4.509s` on seed53 with unchanged MinTx quality metrics.

The k-mer counter now also scans reverse-complemented inputs directly instead of materializing one reverse-complement `Record` per right read during `--revcomp-right` counting. This matches the bridge-threading orientation path and preserves bucket assignment order by feeding complemented bases into the same rolling minimizer scanner. `work/compare-large192-skew64-seed37-revcomp-count-scan-final-mintx/summary.tsv` and `work/compare-large192-skew64-seed53-revcomp-count-scan-final-mintx/summary.tsv` keep the seed37/seed53 component FASTA byte-identical to the fast-first external outputs and preserve all truth metrics. The final MinTx-only check reports seed37 total `4396ms`, wall `4.414s`, and `count_kmers=2001ms` versus the fast-first external row's `4786ms`, `4.827s`, and `2210ms`; seed53 reports total `4449ms`, wall `4.466s`, and `count_kmers=1926ms` versus `4480ms`, `4.509s`, and `1962ms`. Full external reruns in `work/compare-large192-skew64-seed37-revcomp-count-scan-fasttools-conda/summary.tsv` and `work/compare-large192-skew64-seed53-revcomp-count-scan-fasttools-conda/summary.tsv` keep the current comparison against rnaSPAdes 4.3.0 and RNA-Bloom 2.0.1: MinTx records `4.718s`/`30,437,376` bytes and full recall `0.8958333333333334` on seed37, versus rnaSPAdes `10.464s`/`602,472,448` bytes and RNA-Bloom `34.612s`; on seed53 MinTx records `4.675s`/`28,213,248` bytes and full recall `0.921875`, versus rnaSPAdes `10.415s`/`606,269,440` bytes and RNA-Bloom `32.512s`. RSS remains mixed across single runs, so keep the accepted claim as runtime-only.

FASTX parsing now reuses one internal line buffer per reader instead of allocating fresh `String`s for every FASTQ sequence, plus, and quality line, and it avoids per-line `String` allocation for FASTA sequence lines. Direct parser tests cover FASTQ first-token IDs, uppercasing, and FASTA pending-header handoff. `work/compare-large192-skew64-seed37-fastx-linebuf-mintx/summary.tsv`, `work/compare-large192-skew64-seed37-fastx-linebuf-rerun-mintx/summary.tsv`, `work/compare-large192-skew64-seed53-fastx-linebuf-mintx/summary.tsv`, and `work/compare-large192-skew64-seed53-fastx-linebuf-rerun-mintx/summary.tsv` keep component FASTA byte-identical to the revcomp-count baseline and preserve truth metrics. The rerun reports seed37 total `4347ms`, wall `4.364s`, `count_kmers=1890ms`, and `thread_bridges=1006ms`; seed53 reports total `4304ms`, wall `4.320s`, `count_kmers=1856ms`, and `thread_bridges=950ms`. Peak RSS is higher in these single runs, so this is another runtime-only cleanup.

The FASTX hot paths now read sequence-only records for k-mer counting and bridge threading, avoiding read-ID `String` allocation when IDs are not consumed. The record-producing parser path remains covered by tests, while new sequence-reader tests cover FASTQ ID skipping and FASTA pending-header handoff. `work/compare-large192-skew64-seed37-seqonly-mintx/summary.tsv` and `work/compare-large192-skew64-seed53-seqonly-mintx/summary.tsv` keep `mintx.component_paths.fa` byte-identical to the line-buffer rerun and preserve all truth metrics. Seed37 moves from wall `4.364s`, total `4347ms`, `count_kmers=1890ms`, `thread_bridges=1006ms`, and RSS `33,144,832` bytes to wall `4.168s`, total `4150ms`, `count_kmers=1830ms`, `thread_bridges=833ms`, and RSS `29,712,384` bytes. Seed53 moves from wall `4.320s`, total `4304ms`, `count_kmers=1856ms`, `thread_bridges=950ms`, and RSS `30,900,224` bytes to wall `4.125s`, total `4109ms`, `count_kmers=1806ms`, `thread_bridges=869ms`, and RSS `30,613,504` bytes. The two-run evidence supports keeping the change as a runtime cleanup with no quality change; broader RSS claims still need repeated runs.

The follow-up FASTX memory cleanup reuses caller-owned sequence buffers for count and paired-bridge reads and leaves those hot-path buffers in raw input case, relying on `dna::enc_base()` and `dna::revcomp()` to normalize bases while scanning. The test-only record and convenience sequence readers still uppercase returned sequences to preserve parser behavior. `work/compare-large192-skew64-seed37-seqbuf-raw-mintx/summary.tsv`, `work/compare-large192-skew64-seed37-seqbuf-raw-rerun-mintx/summary.tsv`, `work/compare-large192-skew64-seed53-seqbuf-raw-mintx/summary.tsv`, and `work/compare-large192-skew64-seed53-seqbuf-raw-rerun-mintx/summary.tsv` keep component FASTA byte-identical to the sequence-only baseline and preserve all truth metrics. Seed37 raw-buffer runs report wall `4.113s`/`4.126s` and RSS `27,623,424`/`28,307,456` bytes versus the sequence-only baseline's `4.168s` and `29,712,384` bytes. Seed53 raw-buffer runs report wall `4.212s`/`4.266s` and RSS `28,315,648`/`26,611,712` bytes versus the sequence-only baseline's `4.125s` and `30,613,504` bytes. Keep this as an allocation/RSS cleanup with mixed runtime evidence, not a speed claim.

Base encoding now matches upper/lowercase DNA and RNA `U` directly instead of calling `to_ascii_uppercase()` for every scanned base. The same direct match is used by `revcomp()`. Unit tests cover lowercase and `U`, and `work/compare-large192-skew64-seed37-encbase-direct-mintx/summary.tsv`, `work/compare-large192-skew64-seed37-encbase-direct-rerun-mintx/summary.tsv`, `work/compare-large192-skew64-seed53-encbase-direct-mintx/summary.tsv`, and `work/compare-large192-skew64-seed53-encbase-direct-rerun-mintx/summary.tsv` keep component FASTA byte-identical to the raw-buffer baseline and preserve all truth metrics. The two MinTx-only runs lower seed37 wall to `3.747s`/`3.696s`, with mean total `3705.5ms`, mean `count_kmers=1626.0ms`, and mean `thread_bridges=730.5ms`, from the raw-buffer baseline's `4.126s`, `4108ms`, `1754ms`, and `871ms`. Seed53 lowers wall to `3.788s`/`3.826s`, with mean total `3790.0ms`, mean `count_kmers=1680.0ms`, and mean `thread_bridges=708.0ms`, from `4.266s`, `4252ms`, `1883ms`, and `798ms`. Full external reruns in `work/compare-large192-skew64-seed37-encbase-direct-fasttools-conda-env/summary.tsv` and `work/compare-large192-skew64-seed53-encbase-direct-fasttools-conda-env/summary.tsv` use rnaSPAdes 4.3.0 and RNA-Bloom 2.0.1 from `mintx-bench`: on seed37 MinTx records `3.790s` and full recall `0.8958333333333334`, versus rnaSPAdes `10.919s`/`0.4010416666666667` and RNA-Bloom `33.124s`/`0.7864583333333334`; on seed53 MinTx records `3.859s` and full recall `0.921875`, versus rnaSPAdes `10.324s`/`0.3854166666666667` and RNA-Bloom `32.629s`/`0.8229166666666666`. MinTx keeps the same precision, uncontained-contig count, and record inflation as before; RSS is mixed on these single external rows, so the accepted claim is runtime plus unchanged quality.

The follow-up exact-segment hash-key probe was rejected. The full common-index variant in `work/compare-large192-skew64-seed37-exacthash-mintx/summary.tsv` and `work/compare-large192-skew64-seed53-exacthash-mintx/summary.tsv` kept seed37/seed53 component FASTA byte-identical and preserved truth metrics, but worsened `write_component_paths` to `902ms` and `1011ms` because bubble-merge slowed. The internal-merge-only variant in `work/compare-large192-skew64-seed37-internal-hash*-mintx/summary.tsv` and `work/compare-large192-skew64-seed53-internal-hash*-mintx/summary.tsv` also preserved byte-identical FASTA and reduced internal-merge means from `67ms`/`72.5ms` to `49ms`/`54.5ms`, but wall time was mixed and seed37 mean RSS rose from `27.3MB` to `31.5MB`. No exact-hash code is retained; the low-RAM streamed `Vec<u8>` exact index remains the baseline.

Bridge threading now streams unitig transitions directly into the packed bridge map instead of materializing a per-read `Vec<usize>` and then replaying adjacent windows. Paired reads still retain the first/last seen unitig summaries needed for boundary pair-links, so bridge and pair-link semantics are unchanged. `work/profile-large192-skew64-seed37-streambridges-current-mintx` and `work/profile-large192-skew64-seed53-streambridges-current-mintx` preserve the current seed37/seed53 component FASTA, primary FASTA, and pair-link TSV SHA256 hashes exactly. In those single-run MinTx-only checks, `phase_thread_bridges_ms` drops from `721` to `677` on seed37 and from `761` to `689` on seed53; total report time is also lower (`3761 -> 3530ms` and `3830 -> 3542ms`), while `write_component_paths` remains noisy. Treat this as an output-preserving allocation/runtime cleanup rather than a new quality setting.

A follow-up direct scanner probe was rejected. It removed the `scan_oriented_kmers` `Result` callback layer inside bridge threading and kept FASTA/pair-link checksums unchanged in `work/profile-large192-skew64-seed37-directscan-mintx`, `work/profile-large192-skew64-seed37-directscan-rerun-mintx`, `work/profile-large192-skew64-seed53-directscan-mintx`, and `work/profile-large192-skew64-seed53-directscan-rerun-mintx`, but the incremental bridge-threading result was mixed: seed37 improved from `705ms` to `665/683ms`, while seed53 worsened from `691ms` to `721/768ms`. No direct-scan code is retained; the safer streaming-summary cleanup remains the bridge-threading baseline.

Bucket `PendingRun` suffixes are now stored in the same 2-bit packed form that is written to disk, instead of collecting one byte per suffix base and packing again during each flush. This keeps the on-disk run-compressed bucket format unchanged. `work/profile-large192-skew64-seed37-packedsuffix-current-mintx`, `work/profile-large192-skew64-seed37-packedsuffix-rerun-mintx`, `work/profile-large192-skew64-seed53-packedsuffix-current-mintx`, and `work/profile-large192-skew64-seed53-packedsuffix-rerun-mintx` preserve seed37/seed53 component FASTA and pair-link TSV SHA256 hashes against the streaming-bridge baseline. Seed37 count time moves from `1359ms` to `1183/1251ms`; seed53 is flat at `1288ms` versus `1307/1270ms`. Treat this as a small count-side allocation/packing cleanup with unchanged bucket temp bytes and output, not a broad end-to-end speed claim.

The bridge k-mer lookup index now stores sorted k-mers and unitig owners in parallel arrays instead of a single tuple vector, so the hot read-threading binary search touches only the k-mer array until a hit is found. Duplicate-kmer exclusion and public lookup semantics are unchanged. `work/profile-large192-skew64-seed37-parallelidx-current-mintx`, `work/profile-large192-skew64-seed37-parallelidx-rerun-mintx`, `work/profile-large192-skew64-seed53-parallelidx-current-mintx`, and `work/profile-large192-skew64-seed53-parallelidx-rerun-mintx` preserve seed37/seed53 component FASTA, primary FASTA, and pair-link TSV SHA256 hashes against the packed-suffix baseline. Two-run mean `phase_thread_bridges_ms` improves from `694` to `637` on seed37 and from `693.5` to `647` on seed53, with mean total report time moving from `3420.5 -> 3308.5ms` and `3532.5 -> 3432ms`. Peak RSS is mixed, so keep the claim scoped to output-preserving bridge-index runtime cleanup.

Two bucket-side scanner probes were rejected. Precomputing a power-of-two bucket index mode in `work/profile-large192-skew64-seed37-bucketindexer-*` and `work/profile-large192-skew64-seed53-bucketindexer-*` preserved component FASTA and pair-link TSV SHA256 hashes, but worsened two-run mean `phase_count_kmers_ms` from `1230` to `1270.5` on seed37 and from `1278.5` to `1303.5` on seed53. Replacing the generic encoded-base iterator with a stateful direct byte scanner in `work/profile-large192-skew64-seed37-bucketdirect-*` and `work/profile-large192-skew64-seed53-bucketdirect-*` also preserved SHA256 outputs, but worsened count time to `1245` and `1359` respectively and worsened seed53 total time. Neither code path is retained; the existing rolling minimizer scanner remains the count baseline.

The current public-read compact refresh after the runtime cleanups is collected in `work/public-panel-20k/current-compact-r3-summary.tsv`, with a display-sized view in `work/public-panel-20k/current-compact-r3-view.tsv` and deltas in `work/public-panel-20k/current-compact-r3-deltas.tsv`. The refresh uses explicit Bowtie2 paths and sequential 3-run MinTx timings for DRR001237, DRR001624, DRR016127, and DRR067136. Each current MinTx row preserves the accepted compact FASTA SHA256 for its preset. Against rnaSPAdes, current MinTx is faster, lower-RSS, and equal-or-better on remap for all four species: speedups are `3.45x`, `1.33x`, `1.19x`, and `1.32x`, while RSS reductions are `86.4%`, `32.0%`, `19.6%`, and `14.7%` respectively. The D16 `d16-density-aggressive` and D67 `d067136-density` rows also clear rnaSPAdes on remap/Mbase (`1.003x` and `1.114x`). The DRR001237 and DRR001624 compact rows remain larger than rnaSPAdes and trail on remap/Mbase (`0.768x` and `0.846x`), so the next public compactness work should target those low-depth component/path selectors without sacrificing the current remap win.

`work/public-panel-20k/d001237-d001624-budget-squeeze-smoke.tsv` records a targeted negative budget-squeeze smoke for those two density gaps. On DRR001237, forcing the component preset down to `20..27kb` raises density only partly and drops remap from the current `0.0826` to `0.073..0.0819`; the `27kb` point still reaches only `0.776x` of rnaSPAdes remap/Mbase. On DRR001624, forcing the path preset down to `68..78kb` similarly drops remap to `0.1433..0.1492`, and the near-remap `78kb` point is still only `0.864x` of rnaSPAdes density. These rows should not be promoted as presets. The next implementation target is a better read-evidence selector, such as pair-aware residual/abundance-aware record choice, rather than blind `max_output_bases` reduction.

A 3-run confirmation of the external-pair bonus row is in `work/compare-public-drr001237-20k-adaptive-d001237-externalpairbonus-cross-r3/summary.aggregate.tsv`: mean wall time `0.573666666667s`, mean RSS `19,021,824` bytes, `401` records, `27,275` bases, remap `0.0826`, and remap/Mbase `3.02841429881`. The matched current safe aggregate remains `0.554666666667s`, `19,797,333.3333` bytes RSS, `403` records, `27,384` bases, remap `0.0826`, and remap/Mbase `3.0163599182`.

The first post-selection replacement-credit implementation is now available but rejected on DRR001237. `--component-read-kmer-cover-replacement-weight` credits a fraction of already-covered read-kmer support when scoring partially overlapping component records. The smoke sweep in `work/public-panel-20k/d001237-replacement-weight-smoke.tsv` uses the guarded `d001237-density` preset and explicit Bowtie2 remap: replacement weights `0.02`, `0.05`, `0.1`, `0.2`, `0.35`, `0.5`, and `1.0` all lose remap versus the `0` baseline (`0.0824..0.0792` versus `0.0826`) and reduce remap/Mbase (`3.0019..2.8937` versus `3.0164`). This rules out covered-shared-core credit as the missing oracle approximation for this sample; the remaining D001237 gap likely needs record-specific read assignment, pair placement, or local equivalence-class evidence rather than another global read-kmer support blend.

The direct read-assignment branch has now been checked more explicitly and remains rejected. `bench/proto_component_read_assignment.py` supports hard single-read assignment, pair-combined and pair-agreement assignment, plus fractional near-best assignment that splits one read or pair across up to `8` top k-mer-hit records. The DRR001237 table in `work/public-panel-20k/d001237-read-assignment-smoke.tsv` compares these probes against the current `d001237-density` baseline at the same `27,550` base budget. Hard independent assignment reaches remap `0.0792` and remap/Mbase `2.8785345642`; pair-combined and pair-agreement fall to `0.0699` and `0.0697`; the best fractional row is `independent, ratio=1.0` at remap `0.0798` and remap/Mbase `2.8977087040`. All are below the current `0.0826` and `3.0163599182`, so exact/fractional record-specific read assignment is not the missing D001237 density lever.

The seed-19 external-tool rerun in `work/compare-seed19-mincount4-external-conda/summary.tsv` used the support-gated connector, junction tie-break, long-anchor deletion patch, graph-kmer deletion patch, internal-merge patch, bubble-merge patch, and `min_count=4` MinTx default against rnaSPAdes, Trinity, and RNA-Bloom. MinTx finished in `6.765s` with `10,522,624` bytes peak RSS, k-mer recall `0.9987262101004046`, precision `1.0`, record inflation `1.0`, mean transcript coverage `0.9984963798292138`, and full transcript recall `1.0`. rnaSPAdes finished in `2.390s` and `163,090,432` bytes with full transcript recall `0.3611111111111111`; Trinity finished in `70.668s` and `660,168,704` bytes with full recall `1.0`; RNA-Bloom finished in `8.620s` and `3,451,813,888` bytes with full recall `0.8888888888888888`, k-mer precision `0.9921805183199285`, and `2` uncontained contigs. This confirms that the latest MinTx cycle preserves the intended low-RAM profile while matching Trinity's full-length recall on a seed that failed under the previous `min_count=2` default. The older seed-7 comparison in `work/compare-isoform-bubble-merge-external-conda-v2/summary.tsv` remains useful historical evidence: MinTx also matched Trinity's full recall there while using much less time and memory.

An internal junction replacement prototype was rejected after `work/proto-internal-junction-replace`. It tried replacing a component record's internal segment when a junction contig's prefix and suffix both anchored inside that same record. The baseline junction-stitch output had recall `0.986217008797654`, full transcript recall `0.6111111111111112`, mean transcript coverage `0.7001712847185546`, record inflation `0.8888888888888888`, and `0` uncontained contigs. With 16-base anchors and unrestricted replacement, the prototype patched `13` records but dropped k-mer recall to `0.9629765395894428`, full transcript recall to `0.5277777777777778`, and mean coverage to `0.606999054580522`; limiting replacement length change to `50` patched `3` records and preserved full recall but still reduced k-mer recall to `0.9846041055718475` and mean coverage to `0.6845663967407958`. The accepted Rust implementations are deliberately narrower: the long-anchor junction patcher allows only bounded deletion-only replacements, and the graph-kmer patcher requires a novel deletion junction whose crossing k-mers are all present in the graph. The `work/proto_graph_delete.py` sweep showed that `min_novel_crossing_kmers=20` recovered four additional seed-7 transcripts and three additional seed-11 transcripts while emitting no patches on the normal smoke set.

The support-gated connector plus junction tie-break plus long-anchor, graph-kmer deletion, internal-merge, prefix-graft, bubble-merge, existing-record-kmer deletion patches, reciprocal-chain and singleton-chain patching, bridge-density-guarded short-relative final pruning, and `min_count=4` solid-kmer threshold is now the strongest high-confidence component solver in this local cycle. It beats the strongest graph-fill path-cover baseline, the previous direct p8 crossover default, RNA-Bloom, and rnaSPAdes on the repeated shared-exon stress comparison's full transcript recall, reaches perfect simulated k-mer precision and contained contig fraction across uniform seeds `7,11,13,17,19,23` and skewed-expression seeds `7,13,19`, recovers all transcripts at the 90% interval-coverage threshold on those sweeps, and keeps record inflation at `1.0`. On the larger 192-transcript inputs, the p4x4 clean preset preserves the matching no-short-relative p4 full recall across twelve uniform/skew runs while lowering uncontained records by `67.3%` (`278` to `91`) and keeping max record inflation near `1.0` (`1.015625`); the p6x6 recall preset raises twelve-run average full recall to `0.9249131944444443` with max inflation `1.0260416666666667`; and the current singleton-chain `large-skew` preset raises twelve-run average full recall to `0.953125`, with skew64 average full recall `0.9105902777777778`, minimum precision `0.9988669667945735`, total uncontained contigs `94`, and max inflation `1.03125`. The next recall work should shift from cap sweeps to evidence scoring for the remaining large skew full-kmer-but-not-full-interval misses, then public datasets. The previous residual-coverage, abundance-fit, long-path seed-novelty, and weak-end-trim sweeps remain disabled by default because they reduced recall or precision on the shared-exon stress set.

`--path-mode safe` is a stricter comparison point that keeps only unambiguous candidate joins. On the same stress set it reported:

- retained candidate edges: `148` of `2377`
- sparse paths: `10`
- path bridge edges: `4`
- path k-mer recall: `0.06605571847507331`
- path k-mer precision: `0.9605543710021321`
- contained path fraction: `0.8`
- path record inflation: `0.2777777777777778`

This is very clean but far too sparse. The useful target for the next solver is to keep coverage/adaptive recall while reducing the remaining uncontained paths.

`--max-path-edges` is an additional stress-test control for the current greedy path cover. On the duplicate-aware isoform stress set, coverage mode with a cap of `20` bridge edges per path reported:

- sparse paths: `67`
- path bridge edges: `734`
- path k-mer recall: `0.7096774193548387`
- path k-mer precision: `0.9428265316061167`
- contained path fraction: `0.582089552238806`
- path record inflation: `1.8611111111111112`

This cap is not a final transcript solver, but it is currently a strong local-control point on the shared-exon stress benchmark. `--path-mode adaptive` now derives that effective cap automatically from the unresolved branch count.

Boundary-join candidate FASTA rows now include `boundary_join_effect` diagnostics for selected accepted/rescued/no-containment candidates. These report same-component records, maximum exact shared bases/fraction, longest prefix and suffix support, and the combined prefix/suffix span and overlap against the pre-patch component output. The behavior check in `work/boundary-effect-cycle-seed{43,47}` preserves `mintx.component_paths.fa` and report counters byte-identically versus the graph-fill-free rescue run while adding parsed effect columns to `candidate_records.tsv`. `bench/analyze_boundary_join_candidate_records.py` can now join separate truth records with `--truth-record` and evaluate upper-bound gates with `--max-gate`, so effect features that are safer when small can be ranked beside the existing `>=` gates. On the rescued rows, seed43's known truth-uncontained candidate has `effect_prefix_suffix_overlap_fraction=0.284603`, while seed47's two truth-contained candidates have `0.001297` and `0.228482`; `effect_prefix_suffix_overlap_fraction<=0.25` keeps `2/2` truth-supported candidates and drops `2/2` truth-uncontained candidates in `work/boundary-effect-cycle-recommendations.tsv`. Treat this as a promising diagnostic gate with a narrow margin, not as a broad rescue default until it survives more seeds.

The diagnostic gate has been ported into Rust as `--component-boundary-join-rescue-max-effect-prefix-suffix-overlap-fraction`; `0.0` disables it. When enabled, non-consolidating boundary-join rescue still requires the existing support/score/abundance rescue gates, then rejects candidates whose prefix/suffix overlap against pre-patch same-component records exceeds the configured fraction. Reports include `component_path_boundary_join_rescue_max_effect_prefix_suffix_overlap_fraction`, and both `bench/compare.py` and `bench/matrix.py` forward the knob. The validation replay in `work/boundary-effect-rescue025-cycle-rerun.tsv`, `work/boundary-effect-rescue025-cycle-ab.tsv`, and `work/boundary-effect-rescue025-cycle-candidate-records.tsv` uses `0.25` with graph-fill-free support rescue on seeds `31`, `43`, `47`, and `59`. Seeds `31`, `43`, and `59` remain byte-identical to the no-rescue baseline; seed43 records one rejected candidate with `rescue_reason=effect_prefix_suffix_overlap_fraction_above_max` (`effect_prefix_suffix_overlap_bases=183`, `len=643`). Seed47 rescues two candidates with overlap fractions `0.001297` and `0.228482`, changes component paths `349 -> 351`, raises mean transcript coverage from `0.9263962029390354` to `0.9306545539464585`, and leaves full transcript recall, k-mer precision, and uncontained contigs unchanged. The setting remains opt-in because the acceptance margin is narrow and only two positive rescued rows support the `0.25` cutoff so far.

`bench/analyze_boundary_join_candidate_records.py --compound-gate` now supports mixed lower and upper bounds inside one AND gate. Bare `FIELD=t` remains a lower-bound term, while `FIELD>=t` and `FIELD<=t` are explicit, so rescue hypotheses such as `bridge_support_sum=1000+effect_prefix_suffix_overlap_fraction<=0.25` can be ranked directly from candidate records. The unit smoke in `bench/test_analyze_boundary_join_candidate_records.py` covers that syntax, and the effect replay in `work/boundary-effect-mixed-compound-cycle-*` joins seed43/47 effect records to the earlier truth-labeled records. On the combined truth-labeled effect rows, the mixed gate keeps `2/2` truth-supported candidates and drops `2/2` truth-uncontained candidates, matching the max-effect gate while confirming that the support floor is not the differentiator in this tiny set. The broader `work/boundary-existing-mixed-compound-cycle-*` panel cannot evaluate effect gates because the older records lack effect fields, so more candidate replays with effect diagnostics are still needed before changing defaults.

`bench/summarize_boundary_join_candidates.py --per-record` now accepts repeated label-specific truth files, for example `--per-record seed43=... --per-record seed47=...`. This removes the previous manual truth-copy step when multiple candidate FASTAs reuse record ids such as `MinTx_bj1`. The validation in `work/boundary-effect-labeled-summary-cycle-*` summarizes seed43 and seed47 effect FASTAs in one command with their matching per-record truth TSVs; the output labels seed43 `MinTx_bj1` as `truth_uncontained` and seed47 `MinTx_bj2/3` as `truth_contained`. Feeding those records to the analyzer again recommends `effect_prefix_suffix_overlap_fraction<=0.25`, keeping `2` truth-supported records and dropping `2` truth-uncontained records. This makes the next broader effect-diagnostic replay less error-prone without changing MinTx output.

The rerun helper now closes the replay-to-records loop directly. `work/boundary-rerun-candidate-summary-cycle-*` reused the four existing `0.25` effect-rescue roots with `--skip-existing-report`, summarized their candidate FASTAs, joined label-specific per-record truth TSVs, and fed the resulting records back to the analyzer without a separate manual summarizer command. The rerun rows were all expected `skipped` rows; the parsed candidates still label seed43 `MinTx_bj1` as `truth_uncontained` and seed47 `MinTx_bj2/3` as `truth_contained`. The analyzer again recommends `effect_prefix_suffix_overlap_fraction<=0.25`, keeping the two truth-supported records and dropping the two truth-uncontained records in this small effect-diagnostic set.

The same rerun helper now also closes the records-to-recommendation step. `work/boundary-rerun-analysis-cycle-*` regenerates the rerun summary, abundance sweep, parsed records, analyzer strata, gate grid, and recommendation TSVs from one command over the same four existing effect-rescue roots. All four rerun rows are expected `skipped` rows, and the integrated analyzer again recommends `effect_prefix_suffix_overlap_fraction<=0.25`: it keeps `2/2` truth-supported candidates and drops `2/2` truth-uncontained candidates, while the support-only `bridge_support_sum>=1000` row drops none.

The broader six-seed effect replay in `work/boundary-effect-broad-cycle-*` uses repeated `--base-pattern` and repeated `--boundary-candidate-per-record-pattern` to combine the four `boundary-candidate-recommend-cycle` seeds with the seed37/53 `boundary-candidate-aggregate-cycle` roots. All six reruns complete, and only seed47 changes component output: mean transcript coverage rises `0.9263962029390354 -> 0.9306545539464585`, records `349 -> 351`, while full transcript recall, k-mer precision, and uncontained contigs are unchanged. The candidate records now contain `7` labeled rows: `2` rescued truth-supported seed47 candidates, `4` truth-uncontained rejected candidates, and one seed53 `truth_contained` no-containment candidate with `effect_prefix_suffix_overlap_bases=296` over `len=855` (`0.346199`). Therefore the simple `effect_prefix_suffix_overlap_fraction<=0.25` gate is no longer promotable: it would keep the two rescued seed47 positives but drop the seed53 truth-supported candidate. The analyzer now includes default upper-bound effect gates for both prefix/suffix overlap and the shorter end-support fraction; rerunning the integrated helper as `work/boundary-effect-minend-default-cycle-*` recommends `effect_min_end_fraction<=0.6`, which keeps all `3/3` truth-supported candidates and drops all `4/4` truth-uncontained candidates in this tiny labeled set. Treat that as the next effect/ambiguity hypothesis, not a Rust default, because the evidence still has only seven labeled candidates.

The shorter-end effect hypothesis is now available in Rust as opt-in `--component-boundary-join-rescue-max-effect-min-end-fraction`; `0.0` disables it and reports include `component_path_boundary_join_rescue_max_effect_min_end_fraction`. The six-seed replay in `work/boundary-effect-minend-rescue06-cycle-*` uses graph-fill-free support rescue plus `--component-boundary-join-rescue-max-effect-min-end-fraction 0.6` without the prefix/suffix overlap ceiling. The integrated analyzer again recommends `effect_min_end_fraction<=0.6`, keeping `3/3` truth-supported candidates and dropping `4/4` truth-uncontained candidates. In the actual component outputs, seed37 and seed43 no-containment rows are rejected with `rescue_reason=effect_min_end_fraction_above_max`, seed47 rescues two truth-contained rows, and seed53 rescues one truth-contained row. Component-path mean transcript coverage improves on seed47 (`0.9263962029390354 -> 0.9306545539464585`) and seed53 (`0.9351057758532795 -> 0.9394418274599007`), with records `349 -> 351` and `348 -> 349` respectively; full transcript recall, k-mer precision, and uncontained contigs are unchanged on all six seeds. The final `mintx.fa` truth metrics are unchanged versus the base roots, so this remains an explicit component-path rescue/evidence gate and the next work is to connect safe rescued component records into the final selector before considering any default.

`bench/analyze_boundary_join_candidate_records.py --variant-plan-out` now turns those record-level rescue recommendations into runner-ready replay rows. The command requires `--base-compare-arg "..."`, preserving the boundary-join patch/rescue settings that made the candidate records meaningful, then replaces supported gate knobs for abundance, score, bridge-support sum, low minimum bridge support, prefix/suffix effect overlap, and shorter-end effect fraction. The unit smoke converts the broad-effect fixture's `effect_min_end_fraction<=0.6` recommendation into `compare_variant=bjrec_smoke_effect_min_end_fraction_le0.6`, keeps the base boundary-join max-patches and score-rescue args, and replaces the old min-end ceiling with `--mintx-component-boundary-join-rescue-max-effect-min-end-fraction 0.6`. Rows whose recommended gate has no replay mapping remain in the plan with `replay_status=unsupported` and empty `compare_arg`; add `--require-variant-plan` to return nonzero after writing the TSV when no recommended row is replay-ready.

`--primary-output-mode component-paths` now makes that connection explicit for opt-in high-recall runs: the primary `-o/--output` FASTA is written from the final component-path records instead of the compact unitig records, while the default remains `unitigs`. The six-seed check in `work/primary-component-minend-rescue06-cycle-*` combines this primary mode with the `effect_min_end_fraction<=0.6` rescue replay. For every seed, `mintx.fa` and `mintx.component_paths.fa` have identical SHA256 values, the final `mintx.eval.tsv` and component-path evals are identical, and the report records `primary_output_mode=component-paths` with `phase_write_unitigs_ms=0`. Compared with the previous unitig-primary `mintx.fa` base roots, full transcript recall rises by `0.447917..0.531250` and mean transcript coverage by `0.125382..0.180894` across seeds `31,37,43,47,53,59`; k-mer precision remains at least `0.9988058708828997`, while component-level uncontained contigs (`1,14,11,17,8,3`) are now visible in the primary FASTA. Treat this as the correct final-output surface for explicit component high-recall comparisons, not a default precision preset.

`bench/diagnose_component_confidence_truth.py` now writes an optional `--filter-summary-out` TSV ranking simple truth-labeled confidence filter hypotheses by uncontained-drop rate minus truth-supported-drop rate. This was added after the first component-primary cleanup cycle found no safe scalar filter. The direct soft-fit residual prunes in `work/primary-component-minend-softresid035-cycle-*` and `work/primary-component-minend-softresid040-cycle-*` both remain rejected: residual `0.35` loses full recall on seeds `31` and `59`, residual `0.40` still loses full recall on seed `59`, and both lower mean transcript coverage on seeds `43`, `53`, or `59` without a robust uncontained reduction. The read-kmer-cover selector with a `330000` base budget in `work/primary-component-minend-readcover330k-cycle-*` is also rejected, collapsing full transcript recall to `0..0.0208333333333` across the six seeds. On the joined confidence/truth rows in `work/primary-component-minend-confidence-cycle-seed*/memory/mintx.confidence_truth.tsv`, the six-seed aggregate has `2080` component records and `54` uncontained records; tier counts are hard `1517/28`, normal `34/5`, and soft `529/21` for records/uncontained. The aggregate filter table at `work/primary-component-minend-confidence-cycle-filter-summary.tsv` shows weak separation: the top row, `any:fit_abundance_fraction<=0.2+fit_residual_fraction>=0.15`, drops `27/54` uncontained records but also drops `338/2026` truth-supported records, with drop precision only `0.0739726027397`. Therefore this cycle adds reusable diagnosis only; the next cleanup should use structural candidate effects or local equivalence evidence instead of promoting a confidence-only prune.

`bench/diagnose_record_truth_structure.py` now uses exact per-record truth-hit coordinates for `truth_contained` rows, avoiding the expensive difflib alignment path for records already proven exact-contained. Its summary TSV is also keyed by `truth_status`, so all high-kmer component records can be contrasted directly instead of running only `--only-uncontained`. The six-seed component-primary structural pass over `work/primary-component-minend-confidence-cycle-seed*/memory/mintx.record_truth_structure.all.tsv` completes in one short local run and includes `2077` records at the default `truth_kmer_precision>=0.95`: `2026` are `truth_contained/exact_truth_contained`, while the `51` high-kmer uncontained records are all `truth_fragment`. Missing-side counts are not a safe cleanup signal by themselves: exact truth-contained fragments are mostly right (`1063`) or left (`921`) terminal fragments too, while uncontained truth fragments are right `29`, both `12`, left `8`, and none `2`. This reinforces the previous confidence-filter rejection: the next component-primary cleanup should compare sequence/junction or local equivalence effects among truth fragments rather than pruning terminal-looking fragments wholesale.

The structural diagnostic now also exposes internal alignment gaps as `internal_record_gap_count`, `internal_truth_gap_count`, large-gap counts, maximum internal gap sizes, and an `internal_gap_class`. Re-running the six component-primary confidence roots shows a sharper truth-based contrast: all `2026` high-kmer truth-contained records are `no_internal_gap`, while the `51` high-kmer uncontained truth fragments split into `31` `truth_deletion_like` records and `20` `mixed_internal_gaps`. The deletion-like group has median maximum internal truth gap `183` bp and median one large truth gap per record; the mixed group has median maximum internal truth gap `1` bp with no large truth gaps, consistent with small mismatch/indel artifacts. These labels depend on simulated truth alignment and are not an assembler-side filter, but they identify the next truth-free proxy target: component records that join flanking truth-like segments while skipping a large unsupported internal interval.

The same structural diagnostic now writes `--filter-summary-out`, ranking simple truth-free filters with `uncontained + truth_deletion_like` as the target class while reporting truth-supported and other-uncontained losses separately. The six-seed aggregate in `work/primary-component-minend-structure-filter-summary.tsv` shows that existing fit/pair/patch evidence is still too blunt for a production prune: the top row, `any:fit_abundance_fraction<=0.2+fit_residual_fraction>=0.15`, drops `21/31` deletion-like targets but also drops `338/2026` truth-supported records and only reaches target drop precision `0.0575342465753`. No tested simple filter has zero truth-supported loss. This rejects another confidence-only cleanup path and points the next implementation toward a direct truth-free internal-skip proxy, such as read-pair support across the skipped interval or component-local replacement effects, rather than reusing scalar abundance/residual gates.

Component confidence rows now include a direct truth-free junction-support diagnostic for each final component record: `junction_edges`, direct adjacent-boundary pair-support sum/min/zero/low counts, and spanning pair-support sum/min/zero/low counts over up to `64` unitigs on each side of every boundary. The same fields are written through tier FASTA headers and passed into `bench/diagnose_record_truth_structure.py`; that script's filter audit also includes residual/abundance plus junction-support compound candidates. The six-seed validation in `work/primary-component-junctiondiag-cycle-*` rebuilt the release binary, replayed the same primary-component commands, and kept `mintx.fa` byte-identical to the previous confidence cycle on seeds `31,37,43,47,53,59`. The structural table remains `2077` high-kmer rows: `2026` truth-contained/no-internal-gap, `31` deletion-like uncontained, and `20` mixed-internal-gap uncontained. The aggregate filter audit at `work/primary-component-junctiondiag-cycle-filter-summary.tsv` shows the new adjacent-junction support is useful as diagnosis but still not promotable as pruning: the strongest junction-only score row, `any:min_direct_junction_pair_support<=10.0`, drops `12/31` deletion-like targets but also `319/2026` truth-supported rows; the sharper compound `any:fit_residual_fraction>=0.15+min_direct_junction_pair_support<=5.0` drops `6/31` targets with `31/2026` truth-supported losses; the zero-truth-supported spanning-support compound drops only `1/31` targets. Descriptively, low junction support is strongest on the `mixed_internal_gaps` class, whose median minimum direct and spanning supports are `4` and `5`, versus deletion-like medians `21` and `35`. Therefore the next cleanup should measure skipped-segment replacement effects or read/link support across the missing interval itself, not promote a minimum adjacent-junction support threshold.

The next replacement-effect diagnostic records whether each component output is an exact one-gap deletion of a longer same-component record, using `40` bp exact anchors on both sides, and writes source count, maximum deleted bases, anchor/source lengths, source fitted abundance, and target/source fitted-abundance ratios into `--component-confidence` and tier FASTA headers. `bench/diagnose_record_truth_structure.py` now passes these fields through and audits exact-delete filters. The six-seed replay in `work/primary-component-exactdelete-cycle-*` again keeps `mintx.fa` byte-identical to `work/primary-component-junctiondiag-cycle-*` and preserves the same `2077` high-kmer truth split. This diagnostic catches the structural shape but is even less safe as a prune: `26/31` deletion-like records have an exact internal-delete source, but so do `1426/2026` truth-contained records and `12/20` mixed-internal-gap records. The best exact-delete aggregate rows mostly reproduce low-abundance filters; for example `any:max_exact_internal_delete_bases>=120.0+fit_abundance_fraction<=0.2` drops `24/31` deletion-like targets but also `855/2026` truth-supported records, and the ratio-gated row `any:max_exact_internal_delete_bases>=120.0+exact_internal_delete_abundance_fraction_ratio<=0.005` still drops `499/2026` truth-supported records for `15/31` targets. This rejects exact same-component deletion relation as a cleanup criterion and reframes it as an isoform-alternative warning: the next useful signal has to score read evidence for the deleted segment versus the skip junction, or evaluate candidate replacement/retention effects under component-local abundance, instead of treating exact internal deletion as suspicious by itself.

The follow-up deleted-segment k-mer diagnostic keeps that exact-delete relation but scores the source-only interval itself. `--component-confidence` and tier FASTA headers now add the best deleted segment's distinct k-mer count, same-component unique/shared counts, target-shared count, and unique/target-shared fractions; `bench/diagnose_record_truth_structure.py` passes them through and adds segment-aware filter hypotheses. The six-seed replay in `work/primary-component-deletesegment-cycle-*` keeps `mintx.fa`, `mintx.eval.tsv`, and `mintx.per_record.tsv` byte-identical to `work/primary-component-exactdelete-cycle-*` on seeds `31,37,43,47,53,59`. With the current diagnostic script, the shared structural split is `2080` rows: `2026` truth-contained/no-internal-gap, `31` deletion-like uncontained, and `23` mixed-internal-gap uncontained. The new fields explain why sequence-only deleted-segment evidence is still not promotable: exact-delete segment evidence exists for all `1465` exact-delete rows, but target-shared fraction is `0` for every one, so target sharing adds no separation; component-unique fraction is `1.0` for only `25` rows total, split as `1/31` deletion-like and `24/2026` truth-contained. The best unique-segment filter only drops `1/31` targets with `1/2026` truth-supported loss, while target-shared filters collapse back to broad exact-delete filters such as `soft_or_normal:max_exact_internal_delete_bases>=120.0+deleted_segment_target_shared_fraction<=0.0`, which drops `16/31` targets but also `517/2026` truth-supported rows. Keep these fields as diagnostics; the next useful proxy needs read evidence into/through the retained source segment, read-kmer assignment to the longer source versus deletion record, or a component-local abundance refit after removing one alternative.

The next read-evidence proxy adds pair-link support for the exact-delete source-only segment. For the best longer same-component source, MinTx maps the deleted interval back to the source record's unitig coordinates and reports the number of segment unitigs, flank-to-segment left/right pair support, their min and sum, direct skip pair support from left flank to right flank, and the skip-to-segment support ratio. These fields are emitted in `--component-confidence`, tier FASTA headers, and `bench/diagnose_record_truth_structure.py` filter audits. The six-seed replay in `work/primary-component-deletepairs-cycle-*` again keeps `mintx.fa`, `mintx.eval.tsv`, and `mintx.per_record.tsv` byte-identical to `work/primary-component-deletesegment-cycle-*`. Pair evidence is measurable but not selective enough as a simple prune: all `1465` exact-delete rows map segment unitigs, `946` have nonzero segment min-pair support, and `337` also have nonzero skip support; among truth classes, `14/31` deletion-like records, `924/2026` truth-contained records, and `8/23` mixed records have nonzero segment min-pair support. Low skip-to-segment ratio also fails to separate artifacts from true alternatives: `14/31` deletion-like records and `921/2026` truth-contained records have segment support with ratio `<=0.05`. The best segment-pair filter rows land far below existing blunt fit filters, for example `soft_or_normal:max_exact_internal_delete_bases>=200.0+deleted_segment_min_pair_support>=1.0+skip_to_segment_pair_support_ratio<=0.01` drops `8/31` targets but also `231/2026` truth-supported rows. This rejects simple source-segment pair support as a cleanup criterion; the next evidence should compare record-specific read assignment or refit abundance between exact-delete alternatives rather than using pair-link support alone.

The component-local leave-one-out fit diagnostic now makes that refit comparison explicit. For each best exact-delete target/source pair, `--component-confidence` reports the full component NNLS fit error, the fit error after removing the target, the fit error after removing the source, and ratios against the full fit plus source-removal versus target-removal. Tier FASTA headers and `bench/diagnose_record_truth_structure.py` carry the same fields and filter hypotheses. The six-seed replay in `work/primary-component-refit-cycle-*` keeps `mintx.fa`, `mintx.eval.tsv`, and `mintx.per_record.tsv` byte-identical to `work/primary-component-deletepairs-cycle-*`. The signal is again diagnostic but not a safe prune: `source_to_target_fit_error_ratio>=2` occurs in `11/31` deletion-like records, `427/2026` truth-contained records, and `6/23` mixed records; even the strong `>=10` row catches only `1/31` deletion-like records while also hitting `12/2026` truth-contained records. The best refit compound rows remain weaker than the existing blunt fit/residual filters, for example `any:max_exact_internal_delete_bases>=120.0+source_to_target_fit_error_ratio>=2.0+without_target_fit_error_ratio<=1.1` drops `11/31` targets but also `329/2026` truth-supported rows. This rejects leave-one-out component coverage fit as the missing cleanup gate and points the next cycle toward record-specific read/read-pair assignment between exact-delete alternatives, where the evidence can distinguish a true skipped isoform from a contained fragment rather than asking component coverage alone to decide.

The first exact-delete source-group prune is intentionally opt-in and guarded. `--component-prune-exact-delete-min-deleted-bases`, `--component-prune-exact-delete-max-source-targets`, optional `--component-prune-exact-delete-max-abundance-fraction-ratio`, and `--component-prune-exact-delete-soft-normal-only` remove isolated exact-delete targets after fit pruning, then recompute component fits; the report records the active thresholds plus pruned, component-protected, and tier-protected path counts. The six-seed validation in `work/primary-component-exactprune-cycle-*` uses `min_deleted_bases=240`, `max_source_targets=1`, and soft/normal-only on top of the component-primary equivalence cycle. It removes `8` records total (`1,2,2,2,1,0` by seed) and hard-tier protects `12` candidates. The structural audit changes only the target class: truth-contained records remain `2026`, mixed-internal-gap uncontained records remain `23`, and deletion-like uncontained records drop from `31` to `23`. Final evals show full transcript recall, mean transcript coverage, and expression-weighted recall/coverage unchanged on every seed; uncontained contigs and path-chimeric records fall by the same `8`. K-mer precision changes by at worst `-4.695638808893676e-7`, and k-mer recall by at worst `-0.0007214231991281572`, so the preset is promising for optional component-primary cleanup but is not a new default until broader panels confirm the small k-mer loss is acceptable.

The same non-default preset is now reproducible through the ordinary benchmark wrappers. `bench/matrix.py`, `bench/compare.py`, `bench/run_mintx_adaptive.py`, `bench/run_real_panel.py`, and `bench/run_real_read_panel.py` forward the exact-delete prune flags, and matrix/compare/panel summaries include the corresponding report thresholds plus pruned/protected counters. The forwarding smoke in `work/primary-component-exactprune-forwarding-smoke-seed31` and `work/primary-component-exactprune-forwarding-smoke-seed37` uses `matrix.py` with the large-skew component-primary rescue settings and reproduces the earlier exact-prune FASTA and eval TSVs byte-for-byte; seed `31` reports `1` pruned and `1` tier-protected path, while seed `37` reports `2` pruned and `3` tier-protected paths. The `compare.py` smoke in `work/primary-component-exactprune-compare-forwarding-smoke-seed31` also reproduces the seed `31` exact-prune output and exposes the exact-delete prune report columns in `summary.tsv`. The panel-runner dry-run smokes now confirm both simulated and public-read command logs carry the named preset and soft/normal guard without using compare-variant extra strings. This is benchmark plumbing rather than a default-quality claim, but it removes the hand-edited rerun path for the next broader simulated/public validation.

The exact-delete prune now has a target-k-mer containment guard to remove that small k-mer loss. `--component-prune-exact-delete-max-target-unique-kmers` defaults to `0`; after source-group candidates are identified, MinTx protects any target with canonical k-mers absent from the non-candidate records, and reports `component_path_exact_delete_prune_unique_kmer_protected_paths`. The six-seed guarded replay in `work/primary-component-exactprune-kmersafe-cycle-*` keeps the same `min_deleted_bases=240`, `max_source_targets=1`, and soft/normal-only settings. It prunes `5` records total (`1,0,1,2,1,0` by seed), protects `4` candidates by target-unique k-mers, and hard-tier protects `11`; the structural audit changes only deletion-like uncontained records, from `31` to `26`, while truth-contained stays `2026` and mixed-internal-gap stays `23`. Unlike the previous unguarded `8`-record prune, final evals show zero delta on full transcript recall, mean transcript coverage, k-mer recall, k-mer precision, and expression-weighted metrics for every seed, with uncontained contigs and path-chimeric records reduced by `5`. `bench/matrix.py` and `bench/compare.py` smokes on seed `31` reproduce the guarded FASTA/eval byte-for-byte and expose the new max-target-unique and protected-count columns, so broader validation should use this guarded exact-prune preset rather than the earlier unguarded one.

The guarded exact-delete setting is now available as a named preset, `--component-prune-exact-delete-preset guarded-isolated`, so broader validation no longer needs five hand-entered exact-delete knobs. The assembler reports `component_prune_exact_delete_preset`, and `bench/matrix.py`, `bench/compare.py`, `bench/run_mintx_adaptive.py`, `bench/run_real_panel.py`, and `bench/run_real_read_panel.py` forward the preset while keeping the lower-level knobs available for calibration. The six-seed preset replay in `work/primary-component-exactprune-preset-cycle-seed*` reproduces the manual guarded `work/primary-component-exactprune-kmersafe-cycle-seed*` primary FASTA, component FASTA, and eval TSVs byte-for-byte on seeds `31,37,43,47,53,59`, while exposing `report_component_prune_exact_delete_preset=guarded-isolated`. The effective thresholds are `240/1/0.0/0` with soft-normal-only `true`; pruned paths remain `1,0,1,2,1,0`, tier-protected paths `1,2,3,1,4,0`, and target-unique-kmer protected paths `0,3,1,0,0,0`. The direct `compare.py` smoke in `work/primary-component-exactprune-preset-compare-smoke-seed31` also reproduces the previous manual guarded compare FASTA/eval byte-for-byte. Use this preset name for the next simulated/public panel replay.

`bench/summarize_mintx_run_deltas.py` now provides a reusable gate for paired MinTx run roots: it reads `mintx.eval.tsv` and `mintx.report.tsv`, writes per-seed plus aggregate mean/sum deltas, can require no recall/coverage/precision loss, can require non-increasing uncontained/chimeric counts, can require candidate report fields such as `component_prune_exact_delete_preset=guarded-isolated`, and can require aggregate candidate report counters with `--require-new-report-sum KEY>=VALUE`. The skew64 validation in `work/primary-component-exactprune-preset-vs-base-validation.tsv` compares the no-prune min-end rescue component-primary baseline against the guarded preset and passes all gates: mean full recall, mean transcript coverage, k-mer recall, and k-mer precision are unchanged, while uncontained and path-chimeric records drop `54 -> 49`, assembly records drop `2080 -> 2075`, and assembly bases drop by `2,833`. The exercised variant in `work/primary-component-exactprune-preset-vs-base-validation-exercised.tsv` additionally requires `--require-new-report-sum component_path_exact_delete_pruned_paths>=1` and passes with a candidate pruned sum of `5`, so it proves the quality-neutral cleanup actually fired. A fresh uniform six-seed validation in `work/primary-component-exactprune-preset-uniform-validation.tsv` also passes the same no-loss gates: the preset prunes `0` records, leaves mean full recall `0.876736111111`, k-mer recall `0.99903731809`, k-mer precision `1.0`, and uncontained records `6` unchanged. `work/primary-component-exactprune-preset-uniform-ab.tsv` confirms the uniform guarded FASTA/eval outputs are byte-identical to the no-prune baseline. This makes `guarded-isolated` a safer simulated-panel candidate, but it still needs public-read validation before default promotion.

The same delta gate now also reads wide `bench/compare.py`, `run_real_panel.py`, and `run_real_read_panel.py` summaries through `--base-summary` and `--new-summary`, including multi-row panel pairing with repeated `--summary-key` columns and shared or side-specific row filters. In summary mode it resolves unprefixed eval/report metric names to `eval_*` and `report_*` columns before applying the same recall, precision, uncontained, chimeric, and report-field gates. Unit tests cover single-row compare summaries and filtered multi-row panel summaries. A local-six semi-real smoke compares `work/primary-component-exactprune-summarymode-local-six-base/summary.tsv` with `work/primary-component-exactprune-summarymode-local-six-guarded/summary.tsv` and writes `work/primary-component-exactprune-summarymode-local-six-validation.tsv`: the guarded preset records `report_component_prune_exact_delete_preset=guarded-isolated`, prunes `0` paths, keeps component FASTA byte-identical to baseline, and leaves full recall, mean coverage, k-mer recall, k-mer precision, uncontained/path-chimeric records, assembly records, and assembly bases unchanged. A real-read synthetic smoke in `work/real-read-variant-delta-smoke/` verifies the same summary-mode gate with `sample_id,tool,replicate` keys and a candidate report-sum requirement. This makes public-read and larger semi-real panel validation mechanical from compare/panel summaries; it is still evidence plumbing plus small smokes, not a default-promotion result.

`bench/summarize_mintx_report_sum_groups.py` now provides the companion discovery step for those gates: it reads one or more wide summaries, resolves unprefixed report metrics to `report_*` columns, applies exact row filters, groups rows by requested identity columns, and writes report sums plus `--variant-delta-summary-filter` hints. It accepts repeated `--require-sum KEY>=VALUE`, and `--require-passing-group` exits nonzero unless at least one group satisfies every requested metric minimum while still writing the TSV. `bench/summarize_mintx_run_deltas.py --summary-filter-groups PATH` can consume that TSV and keep only rows matching any passing group, while still applying exact shared and side-specific filters; its output includes one `summary_filter_group` audit row per applied passing group, with the source TSV path and equivalent summary-filter hint. `run_real_panel.py --variant-delta-report-sum-groups-out PATH` and `run_real_read_panel.py --variant-delta-report-sum-groups-out PATH` forward the candidate variant, status/tool filters, grouping keys, and `--variant-delta-require-new-report-sum` requirements before running the strict delta gate; `--variant-delta-report-sum-require-passing-group` exposes the same fail-fast behavior from both runners, and `--variant-delta-filter-to-report-sum-passing-groups` forwards the discovery TSV into the delta gate automatically. Direct `--passing-only` output is now group-strict when repeated `--require-sum` metrics are present: it emits all rows for groups satisfying every requested minimum and emits no rows for partial-pass groups. The panel runners now request that passing-only discovery output automatically when `--variant-delta-filter-to-report-sum-passing-groups` is active, so the saved discovery TSV contains only groups that the following delta gate can use. Use `bench/summarize_compare_variant_delta_groups.py` when report activity and paired eval movement should be discovered together; the quick degraded read-terminal smoke in `work/compare-variant-delta-groups-readterm-smoke.tsv` finds both Arabidopsis and yeast groups for `prefix1` because read-terminal extended paths sum to `30` and `31`, while full-interval recall moves `0.32 -> 0.38` and `0.42 -> 0.44`. The positive compare smoke `work/primary-component-exactprune-preset-compare-smoke-seed31/report-sum-groups-require-recheck.tsv` passes `component_path_exact_delete_pruned_paths>=1` with sum `1`, while `work/primary-component-exactprune-summarymode-local-six-guarded/report-sum-groups.tsv` fails with sum `0`. The real-read smoke groups by `species,sample_id` and emits the matching filter hints. This keeps the next public or larger semi-real exact-prune replay honest: find a candidate-exercising group first, fail fast if none exists, then run the strict delta gate on that same subset.

`bench/summarize_read_terminal_candidates.py --gate-summary-out` now ranks simple numeric `>=` and `<=` gates over truth-joined read-terminal candidate rows, and `--compound-gate-summary-out` evaluates explicit AND gates such as `source_mean_cov>=44+candidate_terminal_same_component_shared_fraction<=0.2`. `--recommendation-out` picks the rank-1 replayable gate per label only when it preserves the configured truth-supported recall and drops truth-uncontained rows, while `--variant-plan-out` writes the same row with `compare_variant` / `compare_arg` fields accepted by `--compare-variant-plan`. Supported replay gates currently cover source mean coverage, source bridge-support sum, candidate exact same-component containment, terminal same-component sharing, and max same-component sharing, so already recovered partials can be extended under calibrated source, containment, and ambiguity guards before broader bridge/stitch probes. `bench/compare.py --mintx-component-read-terminal-candidate-summary auto` now enables the candidate TSV when needed, writes the candidate summary/records/FASTA/strata/gate/compound-gate/recommendation/variant-plan sidecar bundle, evaluates the candidate FASTA when `--truth` is present, and copies summary plus best compound-gate and rank-1 recommendation metrics into compare `summary.tsv`. `bench/summarize_read_terminal_candidate_recommendations.py --summary panel_summary.tsv --variant-plan-out PATH` aggregates those per-run sidecars by group, sums the labeled retention/drop counts for identical replay gates, and emits one rank-1 `compare_variant` plan per group; use `--min-runs`, `--min-input-rows`, `--min-truth-supported-total`, `--min-truth-supported-recall`, `--min-truth-uncontained-dropped`, and `--min-truth-uncontained-drop-rate` when a guarded extend replay needs repeated labeled evidence before promotion. Both `bench/run_real_panel.py` and `bench/run_real_read_panel.py` can run that post-processing stage directly with `--read-terminal-candidate-recommendations-out`, optional per-run/recommendation outputs, `--read-terminal-candidate-recommendations-variant-plan-out`, and `--read-terminal-candidate-recommendations-require-recommendation`, and they forward the same aggregate floors with the `--read-terminal-candidate-recommendations-*` prefix. Requesting the aggregate now auto-enables per-run `bench/compare.py --mintx-component-read-terminal-candidate-summary auto`, and `--variant-delta-filter-to-read-terminal-candidate-recommendations` forwards the rank-1 candidate-gate groups into strict delta validation, requiring a passing recommendation before the subset gate runs. The panel runners also forward the candidate-summary option plus repeated `--mintx-component-read-terminal-candidate-summary-gate-field` and `--mintx-component-read-terminal-candidate-summary-compound-gate`; dry-run tests cover auto sidecar collection, those command logs, the candidate-recommendation stage, and the strict-delta filter handoff. The focused unit fixture covers a same-component containment replay gate, a source-coverage gate, and a two-term source-plus-terminal-shared gate that keep the truth-supported candidate while dropping the truth-uncontained candidate. Replaying the quick degraded source-context rows in `work/readterm-candidate-gate-cycle/` over `source_mean_cov`, `source_bridge_support_sum`, and `source_min_bridge_support` shows the current Arabidopsis source-side split explicitly: `source_mean_cov>=44.304444`, `source_bridge_support_sum>=183`, and `source_min_bridge_support>=34` each keep `3/3` truth-supported candidates and drop `3/3` truth-uncontained candidates, while yeast has only truth-supported labeled candidates in this probe. The compound replay in `work/readterm-candidate-compound-gate-cycle/compound_gates.tsv` adds partial/shared context checks: `source_mean_cov>=44.304444+candidate_terminal_same_component_shared_fraction<=0.154739` keeps Arabidopsis `3/3` and yeast `2/2` truth-supported candidates while dropping Arabidopsis `3/3` truth-uncontained candidates; tightening the terminal-shared ceiling to `<=0.111789` drops one Arabidopsis truth-supported candidate, and `source_bridge_support_sum>=183+candidate_max_same_component_shared_fraction<=0.631692` drops the bridge-free yeast positives. The wrapper smoke in `work/readterm-candidate-summary-compare-smoke/summary.tsv` verifies candidate sidecar generation and truth join from `compare.py` (`read_terminal_candidate_summary_status=ok`, `truth_status=ok`, `2` candidate rows). Treat this as source-side ranking evidence and panel plumbing for the next replacement-aware terminal rescue, not as a standalone default-promotion result.

Read-terminal candidate gate summaries and aggregated recommendations now carry the partial-containing tie-break explicitly: `candidate_contains_same_component_records_kept` sums kept candidates' same-component containment counts, and `candidate_contains_same_component_rows_kept` counts kept rows with at least one contained same-component record. When truth-supported retention, truth-uncontained rejection, and accepted-kept counts tie, both per-run and panel-level rank-1 selection prefer the gate with more kept partial-containing evidence. The refreshed quick source-context smoke in `work/readterm-partial-containing-priority-cycle/` writes those columns into `gates.tsv`, `recommendations.tsv`, and `variant_plan.tsv`; its current Arabidopsis rank-1 gate still has zero kept partial-containing rows, so the selected replay is unchanged while richer panels can now promote the more partial-to-full-oriented gate.

Read-terminal candidate summaries can also consume exact existing-container boundary evidence. Pass repeated `--boundary-container-records LABEL=records.tsv` to `bench/summarize_read_terminal_candidates.py`; by default it keeps only `container_relation=exact` rows with `container_component_match=true`, then annotates read-terminal candidates whose `record_idx` matches `container_idx`. Add `--boundary-container-unmatched-out PATH` to write the filtered boundary rows whose container indexes are still absent from the read-terminal candidate TSV. `bench/compare.py --mintx-component-read-terminal-candidate-summary auto` forwards `mintx.component_boundary_join_candidate_records.tsv` automatically when the boundary sweep sidecar exists in the same run directory, writes the unmatched sidecar, and lifts `read_terminal_candidate_summary_boundary_container_*` counts into `summary.tsv`. The focused unit and compare smokes cover a positive join plus an unmatched row. The current Arabidopsis sidecar probe in `work/readterm-boundary-container-backlog-cycle/` joins the source-context read-terminal candidates against `work/boundary-existing-container-gate-cycle/probe-arabidopsis-precontainment-cross0/` and finds `6` terminal candidates, `3` exact-container input records over `1` unique container, `0` matched rows, and `3` unmatched truth-supported rows, confirming that the visible exact partial-container is not yet being candidate-generated by the current terminal extension family.

`bench/diagnose_boundary_container_terminal_reads.py` explains that absence by replaying the read-terminal preflight overlap scan on unmatched containers. It reads the unmatched TSV, component FASTA, and oriented reads, then reports terminal read matches and compatible overlap groups under a chosen `--min-support`. On the same Arabidopsis exact-container backlog, `work/readterm-boundary-terminal-read-diagnosis-cycle/terminal_read_diagnosis.tsv` shows every row has prefix matches `2`, suffix matches `3`, and max compatible support `1`, but `0` supported overlaps at the native support floor `2`; rerunning with `--min-support 1` produces prefix supported overlaps `2` and suffix supported overlaps `3`. This identifies a concrete next native experiment: allow singleton terminal evidence only when scoped by exact boundary-container backlog evidence, rather than lowering the global read-terminal support threshold.

Native read-terminal candidate TSVs now retain those diagnostic singleton groups without applying them. When `--component-read-terminal-candidates` is requested, compatible support-1 overlaps that fail the configured side support floor are emitted as `status=support_rejected`; accepted/raw/novelty preflight counters still describe only support-passing candidates. `bench/summarize_read_terminal_candidates.py` reports both total `support_rejected` and boundary-scoped `boundary_container_source_support_rejected`, and `bench/compare.py` lifts the same fields. The refreshed Arabidopsis boundary probe in `work/readterm-support-rejected-boundary-cycle/probe-arabidopsis-release/` produces `105` candidate rows, including `63` support-rejected singleton rows; the exact boundary container moves from `3` unmatched truth-supported records to `3/3` matched records, with `3` boundary-source support-rejected suffix candidates. This remains output-neutral and turns the next bridge/extend/stitch replay into a guarded application problem rather than a candidate-generation problem.

`bench/replay_read_terminal_support_rejected.py` provides that guarded application as a FASTA-level calibration replay before native promotion. It reads annotated candidate records, keeps support-rejected singleton rows only when they are boundary-container source rows with exact same-component boundary evidence and allowed novelty status, selects the longest candidate per record side, and writes a patched FASTA plus replay summary. On `work/readterm-support-rejected-replay-cycle/probe-arabidopsis/`, the replay selects one suffix extension (`arabidopsis_rt3`) for `MinTx_cp1`, adding `34` bp. The component-path evaluation stays safe (`k-mer precision 1.0`, `uncontained_contigs 0`) and slightly improves local sensitivity (`kmer_recall 0.020804 -> 0.020920`, `mean_transcript_coverage 0.049742 -> 0.049811`), but full recall remains `0.0`. Treat this as evidence that exact-container singleton replay is safe and directionally useful, not sufficient by itself; the next native experiment should combine it with another terminal iteration or a bridge/stitch pass.

`bench/summarize_support_rejected_replay_deltas.py` converts that replay into a next-stage target list by comparing baseline and replay per-transcript TSVs from `evaluate_sim.py`. The Arabidopsis delta sidecars in the same work directory show `5` changed transcripts, with `1` interval-coverage improvement and `5` k-mer-coverage improvements. The primary changed partial is `AT2G16970.2`, whose interval coverage improves `0.428049 -> 0.448780` and terminal gap shrinks by `34` bp; the four related isoforms only gain k-mer coverage. Full, interval-75, and interval-50 counts do not move, so this summary should be used to choose a follow-up terminal iteration or bridge/stitch candidate around `AT2G16970`, not to promote singleton replay alone.

Novelty replay gates are now included in that same recommendation path:
`novel_kmer_fraction>=X` forwards
`--mintx-component-read-terminal-extend-min-novel-kmer-fraction X`, and
`introduced_novel_kmer_fraction>=X` forwards
`--mintx-component-read-terminal-extend-min-local-novel-kmer-fraction X`.
The smoke in `work/readterm-candidate-novelty-replay-cycle/` confirms those
gates are replayable while still producing no recommendation on the quick
degraded source-context rows when they would drop truth-supported candidates.

`bench/compare.py --mintx-component-read-terminal-mate-union-summary auto` now
turns the source/mate stitch probe into a normal compare sidecar. The wrapper
auto-requests the read-terminal applied TSV, the applied summary, and
`mintx.component_paths.fa`; runs `bench/probe_read_terminal_mate_unions.py`;
evaluates the candidate FASTA when simulated truth is available; runs
`bench/summarize_read_terminal_mate_union_candidates.py`; and lifts aggregate
candidate/source closure counts, contained-partial maxima, and the rank-1 recommendation into
`summary.tsv`. The focused helper smoke creates a source partial
`AAAACCCC`, a mate `CCCCGGGG`, and truth `AAAACCCCGGGG`; the wrapper emits one
terminal union, evaluates it, reports one terminal-gap improvement, and writes a
passing recommendation. This is benchmark plumbing for the stitch stage of the
partial-completion queue: a native stitch rule should still require broader
panel evidence that the recommendation rows improve full/partial interval
metrics without increasing novel uncontained records.
The semi-real and real-read panel runners now forward the same
`--mintx-component-read-terminal-mate-union-*` controls and the focused dry-run
tests confirm the generated compare commands carry explicit mate kinds,
alignment mode, path-relation guard, FASTA inclusion, recommendation
requirement, and candidate/source truth-delta thresholds. They also auto-enable
`--mintx-component-read-terminal-mate-union-summary auto` when a strict delta
run requires an aggregate summary-column movement such as
`read_terminal_mate_union_summary_terminal_gap_improved>=1`, keeping stitch
evidence collection tied to the validation gate that consumes it.
`bench/summarize_read_terminal_mate_union_recommendations.py --variant-plan-out`
now emits rank-1 diagnostic replay plans with `compare_variant` / `compare_arg`
columns accepted by `--compare-variant-plan`; the replay turns on
`--mintx-component-read-terminal-mate-union-summary auto` with the recommended
mate-kind and alignment mode. Both panel runners forward this as
`--read-terminal-mate-union-recommendations-variant-plan-out`, so a stitch
evidence sweep can be regenerated from aggregate recommendations without
hand-copying probe settings while native assembler behavior remains unchanged.

Boundary-join abundance sweeps now have the same replay shape for the bridge/stitch half of the partial-completion queue. `bench/aggregate_boundary_join_candidate_sweeps.py --recommendation-out PATH` writes the rank-1 passing threshold per group, and `--variant-plan-out PATH --base-compare-arg "..."` rewrites that base compare argument's `--mintx-component-boundary-join-min-local-fit-abundance-fraction` value before emitting `compare_variant` / `compare_arg` rows accepted by `--compare-variant-plan`. The base argument is required for plan output so a calibrated boundary-join threshold cannot be replayed without the patch/rescue settings that made the candidate sweep meaningful. Both panel runners can run this as a post-processing stage with `--boundary-join-candidate-sweeps-out`, optional per-run/recommendation outputs, `--boundary-join-candidate-sweeps-variant-plan-out`, and `--boundary-join-candidate-sweeps-base-compare-arg`. Requesting the aggregate auto-enables per-run `bench/compare.py --mintx-component-boundary-join-candidate-sweep auto`, and the aggregate `--boundary-join-candidate-sweeps-thresholds` value is forwarded to compare generation unless `--mintx-component-boundary-join-candidate-sweep-thresholds` is set explicitly. Both runners also forward the recommendation safety floors, including minimum retained positive/truth-supported/truth-contained recall and minimum total/truth-supported/truth-uncontained record counts, so bridge/stitch replay plans can require enough labeled evidence before they pass. `--variant-delta-filter-to-boundary-join-candidate-sweep-recommendations` then forwards the rank-1 recommendation TSV to strict delta validation as another `--summary-filter-groups` source and requires a passing recommendation before the gate runs. Dry-run tests cover compare-side sweep auto-forwarding, the `boundary_join_candidate_sweeps` command-log row, and the strict-delta filter handoff for semi-real and real-read summaries. The unit smoke covers grouped summary input, strict recommendation requirement, threshold replacement, summary-filter hints, and the fail-fast guard when `--variant-plan-out` is requested without `--base-compare-arg`.

Boundary-join sweep summaries now also carry `*_consolidating_*` subset counts
for candidates that absorb at least one existing same-component record according
to their effect diagnostics. Compare, matrix, and aggregate summaries lift these
fields so a bridge/stitch replay can distinguish true partial consolidation
from generic accepted/rejected boundary movement. The aggregate recommendation
layer exposes `--min-consolidating-records`,
`--min-kept-consolidating-records`, and
`--min-truth-supported-consolidating-records`, and both panel runners forward
those as `--boundary-join-candidate-sweeps-min-consolidating-records`,
`--boundary-join-candidate-sweeps-min-kept-consolidating-records`, and
`--boundary-join-candidate-sweeps-min-truth-supported-consolidating-records`.
Ranking prefers consolidating truth-uncontained/rejected drops ahead of broad
drops.

Existing-container boundary evidence follows the same aggregate path. Compare
and matrix summaries now lift `existing_container_*` relation counts from the
active sweep threshold, and `bench/aggregate_boundary_join_candidate_sweeps.py`
adds `--min-existing-container-records`,
`--min-existing-container-same-component-records`, and
`--min-existing-container-exact-records`. The panel runners forward these as
`--boundary-join-candidate-sweeps-min-existing-container-*` options. When exact
evidence is required, rank-1 recommendation and variant-plan rows default their
activity proof to
`required_report_sum=boundary_join_candidate_sweep_gate_existing_container_exact_records>=1`
instead of the patch-emission gate, because exact rediscoveries should protect
or prioritize an existing partial container rather than inflate output with a
duplicate patch.

## Cycle 47 Performance Snapshot

Cycle 47 promotes the Cycle 46 selected-similar source-sink terminal-tail
calibration replay into native MinTx as
`--component-source-sink-selected-tail-replay`. The native guard runs after
read-terminal extension and post-prefix grafting, only patches same-component
records that are terminal-contained by a `selected_similar` source-to-sink
candidate, and defaults to a 60 bp maximum tail so long candidate suffixes stay
diagnostic-only.

Arabidopsis degraded three-seed focused panel:
`work/source-sink-selected-tail-native-cycle47/panel/panel_summary.tsv`.

| metric | Cycle 45 keepoverhang | Cycle 46 selected-similar calibration replay | Cycle 47 native selected-tail replay | delta Cycle 47 vs Cycle 46 | delta Cycle 47 vs Cycle 45 |
|---|---:|---:|---:|---:|---:|
| replay/restored rows | 0 | 6 | 6 | 0 | +6 |
| replay/restored bases | 0 | 65 | 65 | 0 | +65 |
| mean transcript coverage | 0.044019497 | 0.044103930 | 0.044103930 | 0 | +0.000084433 |
| mean transcript k-mer coverage | 0.056899288 | 0.057104566 | 0.057104566 | 0 | +0.000205278 |
| k-mer recall | 0.018506823 | 0.018580791 | 0.018580791 | 0 | +0.000073968 |
| interval-covered transcripts | 164 | 164 | 164 | 0 | 0 |
| interval-covered 75 transcripts | 1 | 1 | 1 | 0 | 0 |
| k-mer precision | 1.000000 | 1.000000 | 1.000000 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |

The strict variant delta in
`work/source-sink-selected-tail-native-cycle47/default_delta.tsv` passes with
no interval, precision, or uncontained regression. An unbounded native first
pass added `279` bp and dropped interval-covered transcripts from `164` to
`161`, so `--component-source-sink-selected-tail-replay-max-tail-bases 60` is
kept as the native default; `0` remains available only for calibration sweeps.

## Cycle 48 Performance Snapshot

Cycle 48 adds a maximum trimmed-extension guard to the calibration-only
support-rejected read-terminal replay path and forwards it through
`bench/compare.py`, `bench/run_real_panel.py`, and
`bench/run_real_read_panel.py` as
`--mintx-component-read-terminal-support-rejected-replay-max-trimmed-extension-bases`.
The default remains unbounded (`0`) for compatibility; the focused validation
uses `60` bp to match the native selected-tail safety lesson from Cycle 47.

Arabidopsis degraded three-seed focused panel:
`work/readterm-support-rejected-max-tail-cycle48/panel/panel_summary.tsv`.

| metric | Cycle 48 support-rejected unbounded baseline | Cycle 48 support-rejected max60 | delta Cycle 48 max60 vs unbounded |
|---|---:|---:|---:|
| replay selected rows | 0 | 0 | 0 |
| replay added bases | 0 | 0 | 0 |
| max trimmed extension bases | 0 | 60 | +60 |
| full transcript recall | 0 | 0 | 0 |
| full interval/truth-contained recall | 0 | 0 | 0 |
| partial interval recall | 0.178888888889 | 0.178888888889 | 0 |
| interval-covered transcripts | 161 | 161 | 0 |
| interval-covered 75 transcripts | 1 | 1 | 0 |
| mean transcript coverage | 0.0429739129933 | 0.0429739129933 | 0 |
| mean transcript k-mer coverage | 0.0568992876591 | 0.0568992876591 | 0 |
| k-mer recall | 0.0185068227053 | 0.0185068227053 | 0 |
| k-mer precision | 1.000000 | 1.000000 | 0 |
| uncontained contigs | 0 | 0 | 0 |
| assembly bases | 17439 | 17439 | 0 |

This panel was a behavior-compatible no-op because the replay sidecar selected
no rows in either variant. The stricter check is therefore the preserved
boundary-annotated singleton probe:
`work/readterm-support-rejected-max-tail-cycle48/probe-arabidopsis/`.

| metric | Cycle 44 support-rejected singleton replay | Cycle 48 max60 rerun on same probe |
|---|---:|---:|
| selected candidate | `arabidopsis_rt3` | `arabidopsis_rt3` |
| selected side | suffix | suffix |
| selected rows | 1 | 1 |
| added bases | 34 | 34 |
| max trimmed extension bases | 0 | 60 |
| patched FASTA vs Cycle 44 | baseline | byte-identical |
| full transcript recall after replay | 0 | 0 |
| interval-covered transcripts after replay | 57 | 57 |
| mean transcript coverage after replay | 0.0498107193735 | 0.0498107193735 |
| k-mer recall after replay | 0.0209204592396 | 0.0209204592396 |
| k-mer precision after replay | 1.000000 | 1.000000 |
| uncontained contigs after replay | 0 | 0 |

The Cycle 44 delta remains the interpretation for this exact patched FASTA:
one `34` bp suffix patch improved `5` transcripts by k-mer coverage and one by
interval coverage, with terminal gap reduced by `34` bp, while full recall and
interval-50/75 counts did not move. Cycle 48 therefore improves the calibration
control surface, not the headline recall: it keeps the known safe partial
extension and gives the next native support-rejected bridge/extend/stitch cycle
a bounded tail-length guard before promotion.

## Cycle 49 Performance Snapshot

Cycle 49 promotes the guarded support-rejected singleton read-terminal replay
path into native MinTx as
`--component-read-terminal-support-rejected-replay`. The native guard is opt-in:
it consumes exact same-component boundary-container diagnostics, reruns only
read-terminal candidates that would have been rejected solely by the configured
support floor, and keeps the Cycle 48 length guard through
`--component-read-terminal-support-rejected-replay-min-extension-bases` and
`--component-read-terminal-support-rejected-replay-max-extension-bases` (default
`1..60`, with max `0` disabling the ceiling). `bench/compare.py` forwards this
as `--mintx-component-read-terminal-support-rejected-native-replay`, and both
panel runners forward the same compare-level switch.

Arabidopsis degraded three-seed focused panel:
`work/readterm-support-rejected-native-cycle49/` compared against the Cycle 48
max60 snapshot in
`work/readterm-support-rejected-max-tail-cycle48/panel/panel_summary.tsv`.

| metric | Cycle 48 support-rejected max60 sidecar | Cycle 49 native support-rejected max60 | delta Cycle 49 vs Cycle 48 |
|---|---:|---:|---:|
| sidecar selected rows | 0 | 0 | 0 |
| sidecar added bases | 0 | 0 | 0 |
| native exact-boundary container records | 0 | 0 | 0 |
| native terminal-match candidates | 0 | 0 | 0 |
| native restored records | 0 | 0 | 0 |
| native restored bases | 0 | 0 | 0 |
| full transcript recall | 0 | 0 | 0 |
| full interval/truth-contained recall | 0 | 0 | 0 |
| partial interval recall | 0.178888888889 | 0.178888888889 | 0 |
| interval-covered transcripts | 161 | 161 | 0 |
| interval-covered 75 transcripts | 1 | 1 | 0 |
| mean transcript coverage | 0.0429739129933 | 0.0429739129933 | 0 |
| k-mer recall | 0.0185068227053 | 0.0185068227053 | 0 |
| k-mer precision | 1.000000 | 1.000000 | 0 |
| uncontained contigs | 0 | 0 | 0 |
| assembly records | 49 | 49 | 0 |
| assembly bases | 17439 | 17439 | 0 |
| mean wall time, seconds | 0.170 | 0.191667 | +0.021667 |
| max peak RSS, bytes | 21245952 | 21106688 | -139264 |

This focused panel is a safe no-op for the native replay: even with boundary
diagnostic collection enabled for the Cycle 49 probe, there were no exact
same-component boundary containers to replay (`native exact-boundary container
records=0`). The mutating logic is therefore covered by unit tests and report
counters, but the headline recall remains unchanged. The next performance
cycle should widen the bridge/stitch source that marks eligible exact partial
containers, then let this native replay apply only after those containers are
observed.

## Cycle 50 Performance Snapshot

Cycle 50 promotes the guarded source-sink selected-tail replay into the
`degraded-recall` component preset. This reuses the Cycle 47 native guard:
selected-similar source-sink candidates may patch only same-component final
records that are terminal-contained prefixes/suffixes of the candidate, with
the default `1..60` bp tail-length window and at least one bridge-supported
tail. The support-rejected native replay from Cycle 49 stays enabled in the
focused probe, but remains a no-op because exact boundary-container records are
still absent.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-selected-tail-cycle50/`, compared against the Cycle 49
native support-rejected snapshot and the Cycle 40 source-sink restore-sequence
calibration snapshot.

| metric | Cycle 40 source-sink restoreseq rejected | Cycle 49 native support-rejected max60 | Cycle 50 degraded-recall selected-tail preset | delta Cycle 50 vs Cycle 49 | delta Cycle 50 vs Cycle 40 |
|---|---:|---:|---:|---:|---:|
| selected-tail restored records | 0 | 0 | 6 | +6 | +6 |
| selected-tail restored bases | 0 | 0 | 65 | +65 | +65 |
| Cycle 40 source-sink restored records | 1 | 0 | 0 | 0 | -1 |
| Cycle 40 source-sink restored bases | 15 | 0 | 0 | 0 | -15 |
| support-rejected native restored records | 0 | 0 | 0 | 0 | 0 |
| support-rejected native restored bases | 0 | 0 | 0 | 0 | 0 |
| full transcript recall | 0 | 0 | 0 | 0 | 0 |
| full interval/truth-contained recall | 0 | 0 | 0 | 0 | 0 |
| partial interval recall | 0.181111111111 | 0.178888888889 | 0.178888888889 | 0 | -0.002222222222 |
| interval-covered transcripts | 163 | 161 | 161 | 0 | -2 |
| mean transcript coverage | 0.0436846178675 | 0.0429739129933 | 0.0430583463457 | +0.000084433352 | -0.000626271522 |
| k-mer recall | 0.0185102366183 | 0.0185068227053 | 0.0185807908216 | +0.000073968116 | +0.000070554203 |
| k-mer precision | 1.000000 | 1.000000 | 1.000000 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 50 | 49 | 49 | 0 | -1 |
| assembly bases | 17956 | 17439 | 17504 | +65 | -452 |
| mean wall time, seconds | 0.190333 | 0.191667 | 0.204667 | +0.013000 | +0.014333 |
| max peak RSS, bytes | 19832832 | 21106688 | 20733952 | -372736 | +901120 |

Cycle 50 recovers the Cycle 47 selected-tail positive signal inside the
`degraded-recall` preset: `6` short terminal-tail patches add `65` bp, improve
k-mer recall and mean transcript coverage relative to Cycle 49, and keep
k-mer precision at `1.0` with no uncontained contig increase. It does not yet
increase partial-interval or full recall, so the next cycle should consume
these now-native short-tail restorations as bridge/stitch seeds rather than
adding more singleton tail length.

## Cycle 51 Performance Snapshot

Cycle 51 moves the partial-to-full conversion work from passive short-tail
restoration into guarded candidate promotion. The implementation adds two
post-tail stages: exact same-component post-stitching after selected-tail
replay, and selected-similar source-sink promotion for candidates that contain
an already selected same-component partial record. The `degraded-recall` preset
now lowers the effective graph count to `min_count=2`, enables the selected-tail
post-stitch and selected-similar promote stages, and leaves the selected-similar
promotion capped at `360` added bases. The min-count change is the active lever
on this focused panel: at the previous `min_count=3`, the post-stitch,
selected-similar promotion, prefix/suffix graft, and suffix-cap-open probes
were all quality-neutral or no-op.

Arabidopsis degraded three-seed focused panel:
`work/mincount2-selected-tail-cycle51/`, compared against the Cycle 50
selected-tail preset, Cycle 49 support-rejected native replay, and the Cycle 40
source-sink restore-sequence calibration snapshot. The machine-readable table
is `work/mincount2-selected-tail-cycle51/cycle51_performance_summary.tsv`.

| metric | Cycle 40 source-sink restoreseq rejected | Cycle 49 native support-rejected max60 | Cycle 50 degraded-recall selected-tail preset | Cycle 51 mincount2 selected-similar promote | delta Cycle 51 vs Cycle 50 | delta Cycle 51 vs Cycle 40 |
|---|---:|---:|---:|---:|---:|---:|
| selected-tail restored records | 0 | 0 | 6 | 17 | +11 | +17 |
| selected-tail restored bases | 0 | 0 | 65 | 188 | +123 | +188 |
| selected-similar promote records | 0 | 0 | 0 | 6 | +6 | +6 |
| selected-similar promote added bases | 0 | 0 | 0 | 117 | +117 | +117 |
| selected-similar promote contained matches | 0 | 0 | 0 | 6 | +6 | +6 |
| post-stitch edges | 0 | 0 | 0 | 0 | 0 | 0 |
| prefix graft candidates | 0 | 0 | 0 | 0 | 0 | 0 |
| suffix graft candidates | 0 | 0 | 0 | 0 | 0 | 0 |
| full transcript recall | 0 | 0 | 0 | 0.001111111111 | +0.001111111111 | +0.001111111111 |
| full/contained recall | 0 | 0 | 0 | 0.001111111111 | +0.001111111111 | +0.001111111111 |
| partial interval recall | 0.181111111111 | 0.178888888889 | 0.178888888889 | 0.312222222222 | +0.133333333333 | +0.131111111111 |
| interval-covered transcripts | 163 | 161 | 161 | 282 | +121 | +119 |
| mean transcript coverage | 0.0436846178675 | 0.0429739129933 | 0.0430583463457 | 0.085409808972 | +0.042351462626 | +0.041725191105 |
| k-mer recall | 0.0185102366183 | 0.0185068227053 | 0.0185807908216 | 0.045115999076 | +0.026535208254 | +0.026605762458 |
| k-mer precision | 1 | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 | 0 |
| assembly records | 50 | 49 | 49 | 122 | +73 | +72 |
| assembly bases | 17956 | 17439 | 17504 | 43653 | +26149 | +25697 |
| mean wall time, seconds | 0.190333333333 | 0.191666666667 | 0.204666666667 | 0.229 | +0.024333333333 | +0.038666666667 |
| max peak RSS, bytes | 19832832 | 21106688 | 20733952 | 25956352 | +5222400 | +6123520 |

Cycle 51 is a real but still small partial-to-full step: the focused panel gets
the first nonzero full transcript and full/contained recall in this line, while
partial interval recall, interval-covered transcript count, mean transcript
coverage, and k-mer recall all jump with k-mer precision still `1.0` and
uncontained contigs still `0`. It is not yet a broad SOTA claim or an
external-tool rerun. The main remaining gap is that exact post-stitch and
prefix/suffix graft candidates are still inactive here, so the next conversion
cycle should turn the newly exposed `min_count=2` partial records into
multi-record bridge/stitch opportunities rather than just emitting more
standalone partials.

## Cycle 52 Performance Snapshot

Cycle 52 keeps pushing the partial-to-full conversion path, but the honest
headline is: full and full/contained recall did not improve in this cycle. The
implementation lowers the `degraded-recall` effective output floor to
`min_len=150` so already recovered sub-200 bp truth-supported fragments are no
longer hidden, then retunes the degraded read-terminal preset so singleton
prefix extension can advance only under a very short `3` bp prefix-add cap
with raw k-mer support floor `1`; suffix extension stays capped at `16` bp.
This produces a small native prefix-extension signal without adding
uncontained contigs. An aggressive `min_len=100` probe was rejected because it
added two truth-kmer-supported uncontained contigs.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-prefix3-minlen150-cycle52/`. The machine-readable table
is `work/degraded-recall-prefix3-minlen150-cycle52/cycle52_performance_summary.tsv`.

| metric | Cycle 42 focused default guard | Cycle 51 mincount2 selected-similar promote | Cycle 52 minlen150 prefix3 read-terminal | delta Cycle 52 vs Cycle 51 | delta Cycle 52 vs Cycle 42 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| full/contained recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| partial interval recall | 0.182222222222 | 0.312222222222 | 0.453333333333 | +0.141111111111 | +0.271111111111 |
| interval-covered transcripts | 164 | 282 | 409 | +127 | +245 |
| interval-covered 25 recall | 0.075555555556 | 0.143333333333 | 0.176666666667 | +0.033333333333 | +0.101111111111 |
| interval-covered 50 recall | 0.008888888889 | 0.028888888889 | 0.033333333333 | +0.004444444444 | +0.024444444444 |
| interval-covered 75 recall | 0.001111111111 | 0.003333333333 | 0.003333333333 | 0 | +0.002222222222 |
| mean transcript coverage | 0.044019496706 | 0.085409808972 | 0.113084872693 | +0.027675063720 | +0.069065375987 |
| k-mer recall | 0.018506822705 | 0.045115999076 | 0.060161113937 | +0.015045114861 | +0.041654291232 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 50 | 122 | 218 | +96 | +168 |
| assembly bases | 17941 | 43653 | 59384 | +15731 | +41443 |
| read-terminal prefix added bases | 0 | 0 | 22 | +22 | +22 |
| read-terminal suffix added bases | 77 | 63 | 132 | +69 | +55 |
| read-terminal extended paths | 8 | 10 | 26 | +16 | +18 |
| selected-tail restored records | 0 | 17 | 20 | +3 | +20 |
| selected-tail restored bases | 0 | 188 | 219 | +31 | +219 |
| selected-similar promote records | 0 | 6 | 6 | 0 | +6 |
| selected-similar promote added bases | 0 | 117 | 117 | 0 | +117 |
| post-stitch edges | 0 | 0 | 0 | 0 | 0 |
| mean wall time, seconds | 0.159333333333 | 0.229000000000 | 0.191333333333 | -0.037666666667 | +0.032000000000 |
| max peak RSS, bytes | 19750912 | 25956352 | 29241344 | +3284992 | +9490432 |

Rejected Cycle 52 probe:

| probe | full/contained recall | partial interval recall | mean transcript coverage | k-mer recall | uncontained contigs | novel-kmer uncontained | truth-kmer-supported uncontained |
|---|---:|---:|---:|---:|---:|---:|---:|
| Cycle 52 minlen100 rejected | 0.001111111111 | 0.742222222222 | 0.186552505146 | 0.101752816763 | 2 | 0 | 2 |

Cycle 52 is therefore a partial-inclusive recall improvement, not a solved
full-transcript recall improvement. The useful new signal is that native
read-terminal prefix extension is no longer completely inert (`22` prefix bp
across three seeds) while precision and all uncontained counters stay clean.
The next cycle should use these shorter emitted fragments and tiny safe prefix
extensions as bridge anchors for multi-record stitch/extend logic; simply
lowering `min_len` further is attractive on recall but currently fails the
uncontained gate.

## Cycle 53 Performance Snapshot

Cycle 53 pushes the same partial-to-full frontier by finding a cleaner safety
boundary for short emitted fragments and tiny read-terminal prefix extension.
The `degraded-recall` preset now uses `min_len=130`, and the degraded
read-terminal preset raises the prefix extension cap from `3` bp to `6` bp
while keeping the suffix cap at `16` bp. This is still not a solved full-recall
cycle: full and full/contained recall remain unchanged from Cycle 52. The gain
is in partial-inclusive recall and transcript coverage, with all uncontained
counters still zero.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-minlen130-prefix6-cycle53/`. The machine-readable table
is `work/degraded-recall-minlen130-prefix6-cycle53/cycle53_performance_summary.tsv`.

| metric | Cycle 43 terminal-tail diagnostics | Cycle 52 minlen150 prefix3 | Cycle 53 minlen130 prefix6 | delta Cycle 53 vs Cycle 52 | delta Cycle 53 vs Cycle 43 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| full/contained recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| partial interval recall | 0.182222222222 | 0.453333333333 | 0.537777777778 | +0.084444444444 | +0.355555555556 |
| interval-covered transcripts | 164 | 409 | 485 | +76 | +321 |
| interval-covered 25 recall | 0.075555555556 | 0.176666666667 | 0.235555555556 | +0.058888888889 | +0.160000000000 |
| interval-covered 50 recall | 0.008888888889 | 0.033333333333 | 0.046666666667 | +0.013333333333 | +0.037777777778 |
| interval-covered 75 recall | 0.001111111111 | 0.003333333333 | 0.004444444444 | +0.001111111111 | +0.003333333333 |
| mean transcript coverage | 0.044019496706 | 0.113084872693 | 0.140042011556 | +0.026957138863 | +0.096022514850 |
| k-mer recall | 0.018506822705 | 0.060161113937 | 0.073757591689 | +0.013596477752 | +0.055250768984 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 50 | 218 | 329 | +111 | +279 |
| assembly bases | 17941 | 59384 | 74001 | +14617 | +56060 |
| read-terminal prefix added bases | 0 | 22 | 112 | +90 | +112 |
| read-terminal suffix added bases | 77 | 132 | 180 | +48 | +103 |
| read-terminal extended paths | 8 | 26 | 53 | +27 | +45 |
| selected-tail restored records | 0 | 20 | 22 | +2 | +22 |
| selected-tail restored bases | 0 | 219 | 255 | +36 | +255 |
| selected-similar promote records | 0 | 6 | 6 | 0 | +6 |
| selected-similar promote added bases | 0 | 117 | 117 | 0 | +117 |
| post-stitch edges | 0 | 0 | 0 | 0 | 0 |
| mean wall time, seconds | 0.160000000000 | 0.191333333333 | 0.201000000000 | +0.009666666667 | +0.041000000000 |
| max peak RSS, bytes | 22765568 | 29241344 | 29618176 | +376832 | +6852608 |

Rejected Cycle 53 boundary probes:

| probe | full/contained recall | partial interval recall | mean transcript coverage | k-mer recall | k-mer precision | uncontained contigs | novel-kmer uncontained | truth-kmer-supported uncontained |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle 53 minlen128 prefix6 rejected | 0.001111111111 | 0.545555555556 | 0.143908946661 | 0.075778628221 | 1.000000000000 | 1 | 0 | 1 |
| Cycle 53 minlen125 prefix6 rejected | 0.001111111111 | 0.564444444444 | 0.148450368053 | 0.078575760990 | 1.000000000000 | 2 | 0 | 2 |
| Cycle 53 minlen150 prefix10 rejected | 0.001111111111 | 0.451111111111 | 0.113060792291 | 0.060378466402 | 0.999772162217 | 2 | 2 | 0 |
| Cycle 53 minlen150 prefix16 rejected | 0.001111111111 | 0.447777777778 | 0.111725777359 | 0.060692546404 | 0.999231062395 | 5 | 5 | 0 |

The safe boundary for this panel is therefore `min_len=130` plus a `6` bp
prefix cap. Lowering the length threshold further improves partial metrics but
starts emitting truth-kmer-supported uncontained records; widening prefix
extension beyond `6` bp creates novel-kmer uncontained contigs. The next cycle
should stop relying on shorter standalone output as the main lever and instead
convert the newly exposed 130-149 bp fragments into explicit multi-record
stitch or bridge candidates.

## Cycle 54 Performance Snapshot

Cycle 54 probes the bridge/stitch direction first: lower junction-stitch
overlap, post-read-terminal prefix graft, component prefix/suffix graft, and
wider selected-similar promotion were tested on the same Arabidopsis degraded
three-seed panel. Those bridge levers were either no-op or unsafe in this
panel. The adopted change is therefore a very narrow safety-boundary advance:
`degraded-recall` moves from `min_len=130` to `min_len=129` while keeping the
Cycle 53 `6` bp prefix cap and `16` bp suffix cap. Full and full/contained
recall remain unchanged; partial-inclusive recall and k-mer recall increase
slightly with all uncontained counters still zero.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-minlen129-prefix6-cycle54/`. The machine-readable table
is `work/degraded-recall-minlen129-prefix6-cycle54/cycle54_performance_summary.tsv`.

| metric | Cycle 44 short-tail handoff | Cycle 53 minlen130 prefix6 | Cycle 54 minlen129 prefix6 | delta Cycle 54 vs Cycle 53 | delta Cycle 54 vs Cycle 44 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| full/contained recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| partial interval recall | 0.182222222222 | 0.537777777778 | 0.542222222222 | +0.004444444444 | +0.360000000000 |
| interval-covered transcripts | 164 | 485 | 489 | +4 | +325 |
| interval-covered 25 recall | 0.075555555556 | 0.235555555556 | 0.238888888889 | +0.003333333333 | +0.163333333333 |
| interval-covered 50 recall | 0.008888888889 | 0.046666666667 | 0.047777777778 | +0.001111111111 | +0.038888888889 |
| interval-covered 75 recall | 0.001111111111 | 0.004444444444 | 0.004444444444 | 0 | +0.003333333333 |
| mean transcript coverage | 0.044019496706 | 0.140042011556 | 0.142150171530 | +0.002108159974 | +0.098130674824 |
| k-mer recall | 0.018506822705 | 0.073757591689 | 0.074905804449 | +0.001148212760 | +0.056398981744 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 50 | 329 | 339 | +10 | +289 |
| assembly bases | 17941 | 74001 | 75250 | +1249 | +57309 |
| read-terminal prefix added bases | 0 | 112 | 117 | +5 | +117 |
| read-terminal suffix added bases | 77 | 180 | 180 | 0 | +103 |
| read-terminal extended paths | 8 | 53 | 54 | +1 | +46 |
| junction-stitch edges | 1 | 1 | 1 | 0 | 0 |
| component prefix-graft paths | 0 | 0 | 0 | 0 | 0 |
| component suffix-graft paths | 0 | 0 | 0 | 0 | 0 |
| selected-tail restored records | 0 | 22 | 22 | 0 | +22 |
| selected-tail restored bases | 0 | 255 | 255 | 0 | +255 |
| selected-similar promote records | 0 | 6 | 6 | 0 | +6 |
| selected-similar promote added bases | 0 | 117 | 117 | 0 | +117 |
| post-stitch edges | 0 | 0 | 0 | 0 | 0 |
| mean wall time, seconds | 0.160666666667 | 0.201000000000 | 0.198333333333 | -0.002666666667 | +0.037666666667 |
| max peak RSS, bytes | 22347776 | 29618176 | 27414528 | -2203648 | +5066752 |

Cycle 54 rejected/no-op probes:

| probe | status | full/contained recall | partial interval recall | k-mer recall | k-mer precision | uncontained contigs | novel-kmer uncontained | truth-kmer-supported uncontained |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Cycle 54 junction stitch overlap 12 | no-op | 0.001111111111 | 0.537777777778 | 0.073757591689 | 1.000000000000 | 0 | 0 | 0 |
| Cycle 54 junction stitch overlap 8 | no-op | 0.001111111111 | 0.537777777778 | 0.073757591689 | 1.000000000000 | 0 | 0 | 0 |
| Cycle 54 post-read-terminal prefix graft | no-op | 0.001111111111 | 0.537777777778 | 0.073757591689 | 1.000000000000 | 0 | 0 | 0 |
| Cycle 54 component graft anchor40/added20 | rejected | 0.001111111111 | 0.537777777778 | 0.073943080966 | 1.000000000000 | 1 | 0 | 1 |
| Cycle 54 selected-similar cap 500/720/1000 | no-op | 0.001111111111 | 0.537777777778 | 0.073757591689 | 1.000000000000 | 0 | 0 | 0 |
| Cycle 54 minlen128 prefix6 | rejected | 0.001111111111 | 0.545555555556 | 0.075778628221 | 1.000000000000 | 1 | 0 | 1 |

The important negative result is that the obvious bridge levers did not yet
convert partials to full records. The adopted `min_len=129` boundary is safe
but incremental. The next useful implementation target is a guarded
truth-kmer-supported-uncontained avoidance signal for the minlen128 failure:
the unsafe record was not a 128 bp fragment but a 370 bp same-gene isoform-mix
record, so the guard needs to reason about local isoform path consistency, not
just short-record length.

## Cycle 55 Performance Snapshot

Cycle 55 implements that guard. `degraded-recall` now lowers the component
output boundary to `min_len=126`, but selected-similar source/sink tail replay
also carries a `min_bridge_sum=3` guard. Low-bridge-sum selected-tail matches
are not merely left unextended: if no accepted higher-support replay covers
that side, the matching component record is filtered from output. This targets
the Cycle 53/54 minlen128 failure mode where the unsafe record was a
same-gene isoform-mix path, not a short 128 bp fragment.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-minlen126-bridge-sum3-filter-cycle55/`. The
machine-readable table is
`work/degraded-recall-minlen126-bridge-sum3-filter-cycle55/cycle55_performance_summary.tsv`.
Cycle 45 is the 10-cycle comparison point; it was a diagnostic/plumbing cycle,
so the native focused assembly values are the tracked Cycle 44 values.

| metric | Cycle 45 baseline | Cycle 54 previous | Cycle 55 current | delta Cycle 55 vs Cycle 54 | delta Cycle 55 vs Cycle 45 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| full/contained recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| partial interval recall | 0.182222222222 | 0.542222222222 | 0.553333333333 | +0.011111111111 | +0.371111111111 |
| interval-covered transcripts | 164 | 489 | 499 | +10 | +335 |
| interval-covered 25 recall | 0.075555555556 | 0.238888888889 | 0.240000000000 | +0.001111111111 | +0.164444444444 |
| interval-covered 50 recall | 0.008888888889 | 0.047777777778 | 0.051111111111 | +0.003333333333 | +0.042222222222 |
| interval-covered 75 recall | 0.001111111111 | 0.004444444444 | 0.006666666667 | +0.002222222222 | +0.005555555556 |
| mean transcript coverage | 0.044019496706 | 0.142150171530 | 0.145389828689 | +0.003239657160 | +0.101370331984 |
| k-mer recall | 0.018506822705 | 0.074905804449 | 0.076315750543 | +0.001409946094 | +0.057808927838 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 50 | 339 | 355 | +16 | +305 |
| assembly bases | 17941 | 75250 | 76662 | +1412 | +58721 |
| read-terminal prefix added bases | 0 | 117 | 121 | +4 | +121 |
| read-terminal suffix added bases | 77 | 180 | 180 | 0 | +103 |
| read-terminal extended paths | 8 | 54 | 56 | +2 | +48 |
| selected-tail min bridge sum | 0 | 0 | 3 | +3 | +3 |
| selected-tail bridge-sum rejected candidates | 0 | 0 | 23 | +23 | +23 |
| selected-tail bridge-sum filtered records | 0 | 0 | 6 | +6 | +6 |
| selected-tail restored records | 0 | 22 | 17 | -5 | +17 |
| selected-tail restored bases | 0 | 255 | 202 | -53 | +202 |
| mean wall time, seconds | 0.160666666667 | 0.198333333333 | 0.163000000000 | -0.035333333333 | +0.002333333333 |
| max peak RSS, bytes | 22347776 | 27414528 | 33107968 | +5693440 | +10760192 |

Cycle 55 rejected/boundary probes:

| probe | status | full/contained recall | partial interval recall | mean transcript coverage | k-mer recall | k-mer precision | uncontained contigs | novel-kmer uncontained | truth-kmer-supported uncontained |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle 55 minlen127 bridge-sum3 filter | safe but dominated by Cycle 55 minlen126 | 0.001111111111 | 0.548888888889 | 0.143950398787 | 0.075434960973 | 1.000000000000 | 0 | 0 | 0 |
| Cycle 55 minlen125 bridge-sum3 filter | rejected | 0.001111111111 | 0.563333333333 | 0.147171249489 | 0.077537931419 | 1.000000000000 | 1 | 0 | 1 |

This is still not a full-recall breakthrough: full and full/contained recall
remain flat at `0.001111111111`. The useful change is that partial coverage
can now move again without reintroducing the truth-kmer-supported uncontained
record that blocked minlen128/minlen125 before. The next partial-to-full lever
should use the newly admitted 126-128 bp boundary fragments as guarded bridge
anchors, rather than lowering `min_len` further.

## Cycle 56 Performance Snapshot

Cycle 56 follows the Cycle 55 terminal-extension diagnosis. The remaining
high-coverage partial transcripts are dominated by left/source terminal gaps,
so the `degraded-prefix1-partial-shared-prefix-shared-increase-source`
read-terminal preset raises the prefix cap from `6` to `8` bases while keeping
the suffix cap at `16` and retaining the Cycle 55 selected-tail
`bridge_sum>=3` output guard. This is the safe edge of the current terminal
extension boundary: cap `9` and cap `10` both emitted novel-kmer uncontained
records.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-prefixcap8-cycle56/`. The machine-readable table is
`work/degraded-recall-prefixcap8-cycle56/cycle56_performance_summary.tsv`.
Cycle 46 is the 10-cycle comparison point; it used the older selected-similar
tail replay focused panel, so metrics that were not captured in that artifact
are left out of the comparison below.

| metric | Cycle 46 baseline | Cycle 55 previous | Cycle 56 current | delta Cycle 56 vs Cycle 55 | delta Cycle 56 vs Cycle 46 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| full/contained recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| partial interval recall | 0.182222222222 | 0.553333333333 | 0.553333333333 | 0 | +0.371111111111 |
| interval-covered transcripts | 164 | 499 | 499 | 0 | +335 |
| interval-covered 25 recall | n/a | 0.240000000000 | 0.240000000000 | 0 | n/a |
| interval-covered 50 recall | n/a | 0.051111111111 | 0.051111111111 | 0 | n/a |
| interval-covered 75 recall | 0.001111111111 | 0.006666666667 | 0.006666666667 | 0 | +0.005555555556 |
| mean transcript coverage | 0.044103930000 | 0.145389828689 | 0.145507803943 | +0.000117975254 | +0.101403873943 |
| k-mer recall | 0.018580791000 | 0.076315750543 | 0.076390856630 | +0.000075106087 | +0.057810065630 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| read-terminal prefix added bases | n/a | 121 | 187 | +66 | n/a |
| read-terminal suffix added bases | n/a | 180 | 180 | 0 | n/a |
| read-terminal extended paths | n/a | 56 | 65 | +9 | n/a |
| selected-tail min bridge sum | 0 | 3 | 3 | 0 | +3 |
| selected-tail bridge-sum filtered records | 0 | 6 | 6 | 0 | +6 |
| selected-tail restored records | 6 | 17 | 17 | 0 | +11 |
| selected-tail restored bases | 65 | 202 | 202 | 0 | +137 |
| mean wall time, seconds | n/a | 0.163000000000 | 0.171333333333 | +0.008333333333 | n/a |
| max peak RSS, bytes | n/a | 33107968 | 29650944 | -3457024 | n/a |

Cycle 56 rejected/no-op probes:

| probe | status | full/contained recall | partial interval recall | mean transcript coverage | k-mer recall | k-mer precision | uncontained contigs | novel-kmer uncontained | truth-kmer-supported uncontained |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle 56 boundary join max-patches 8 | no-op | 0.001111111111 | 0.553333333333 | 0.145389828689 | 0.076315750543 | 1.000000000000 | 0 | 0 | 0 |
| Cycle 56 read-terminal prefix cap 9 | rejected | 0.001111111111 | 0.553333333333 | 0.145321593607 | 0.076479618370 | 0.999819641730 | 2 | 2 | 0 |
| Cycle 56 read-terminal prefix cap 10 | rejected | 0.001111111111 | 0.553333333333 | 0.145425372866 | 0.076559276341 | 0.999819822484 | 2 | 2 | 0 |

Cycle 56 is a small terminal-extension improvement, not a full-recall
conversion. It confirms that the current source-terminal extension guard can
safely absorb two more prefix bases, but the next larger caps immediately
create novel sequence. The next bridge/stitch cycle should therefore add a
candidate-level guard for the cap9/10 rows rather than globally widening the
cap again.

## Cycle 57 Performance Snapshot

Cycle 57 attacks the cap9/10 terminal-extension boundary directly. The
`degraded-prefix1-partial-shared-prefix-shared-increase-source` preset now
opens the prefix cap to `10`, but read-terminal prefix extensions longer than
the previous safe cap of `8` are rejected unless all extension-introduced
k-mers have raw read count at least `2`. This is an apply-time safety guard for
the two novel-kmer uncontained records seen in Cycle 56 cap9/10 probes.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-prefixcap10-extra-raw-cycle57/`. The machine-readable
table is
`work/degraded-recall-prefixcap10-extra-raw-cycle57/cycle57_performance_summary.tsv`.
Cycle 47 is the 10-cycle comparison point.

| metric | Cycle 47 baseline | Cycle 56 previous | Cycle 57 current | delta Cycle 57 vs Cycle 56 | delta Cycle 57 vs Cycle 47 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| full/contained recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| partial interval recall | 0.182222222222 | 0.553333333333 | 0.553333333333 | 0 | +0.371111111111 |
| interval-covered transcripts | 164 | 499 | 499 | 0 | +335 |
| interval-covered 25 recall | n/a | 0.240000000000 | 0.240000000000 | 0 | n/a |
| interval-covered 50 recall | n/a | 0.051111111111 | 0.051111111111 | 0 | n/a |
| interval-covered 75 recall | 0.001111111111 | 0.006666666667 | 0.006666666667 | 0 | +0.005555555556 |
| mean transcript coverage | 0.044103930000 | 0.145507803943 | 0.145507803943 | 0 | +0.101403873943 |
| k-mer recall | 0.018580791000 | 0.076390856630 | 0.076390856630 | 0 | +0.057810065630 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| read-terminal prefix cap | n/a | 8 | 10 | +2 | n/a |
| read-terminal prefix extra-raw rejected extensions | n/a | n/a | 380 | n/a | n/a |
| read-terminal prefix added bases | n/a | 187 | 187 | 0 | n/a |
| read-terminal suffix added bases | n/a | 180 | 180 | 0 | n/a |
| read-terminal extended paths | n/a | 65 | 65 | 0 | n/a |
| selected-tail min bridge sum | 0 | 3 | 3 | 0 | +3 |
| selected-tail bridge-sum rejected candidates | 0 | 23 | 23 | 0 | +23 |
| selected-tail bridge-sum filtered records | 0 | 6 | 6 | 0 | +6 |
| selected-tail restored records | 6 | 17 | 17 | 0 | +11 |
| selected-tail restored bases | 65 | 202 | 202 | 0 | +137 |
| mean wall time, seconds | n/a | 0.171333333333 | 0.222666666667 | +0.051333333333 | n/a |
| max peak RSS, bytes | n/a | 29650944 | 28463104 | -1187840 | n/a |

Cycle 57 guard probes:

| probe | status | full/contained recall | partial interval recall | mean transcript coverage | k-mer recall | k-mer precision | uncontained contigs | novel-kmer uncontained | truth-kmer-supported uncontained |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle 57 cap10 open | rejected | 0.001111111111 | 0.553333333333 | 0.145425372866 | 0.076559276341 | 0.999819822484 | 2 | 2 | 0 |
| Cycle 57 cap10 relation guard | rejected | 0.001111111111 | 0.553333333333 | 0.145429656255 | 0.076564966197 | 0.999819822484 | 2 | 2 | 0 |
| Cycle 57 cap10 contained-record guard | safe but dominated | 0.001111111111 | 0.553333333333 | 0.145359209217 | 0.076201953441 | 1.000000000000 | 0 | 0 | 0 |
| Cycle 57 cap10 global raw2 | safe but dominated | 0.001111111111 | 0.552222222222 | 0.145155506375 | 0.075934530251 | 1.000000000000 | 0 | 0 | 0 |
| Cycle 57 cap10 extra-raw guard | accepted, no metric gain | 0.001111111111 | 0.553333333333 | 0.145507803943 | 0.076390856630 | 1.000000000000 | 0 | 0 | 0 |

Cycle 57 is not a performance gain over Cycle 56. Its value is diagnostic and
safety-oriented: it proves that the cap9/10 novel-kmer failures are singleton
terminal additions without enough independent raw support, and it records that
a raw-count guard prevents those failures but currently rejects all extra
prefix opportunities beyond 8 bp. The next partial-to-full step should not
make this raw guard looser blindly; it should add read-pair/mate-consistency
or bridge/stitch evidence so singleton terminal additions can be distinguished
from cross-transcript boundary sequence before they are promoted.

## Cycle 58 Performance Snapshot

Cycle 58 keeps the Cycle 57 cap10 extra-raw guard, but allows a very narrow
rescue: prefix extensions beyond the previous safe cap of `8` may bypass the
raw-count-2 requirement when the source path has `bridge_support_sum>=3`. The
diagnostic cap10-open rows showed two such extra prefix candidates across the
three Arabidopsis degraded seeds, both truth-contained, while the two
novel-kmer uncontained rows had bridge support `0`.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-prefixcap10-bridge-rescue-cycle58/`. The
machine-readable table is
`work/degraded-recall-prefixcap10-bridge-rescue-cycle58/cycle58_performance_summary.tsv`.
Cycle 48 is the 10-cycle comparison point.

| metric | Cycle 48 baseline | Cycle 57 previous | Cycle 58 current | delta Cycle 58 vs Cycle 57 | delta Cycle 58 vs Cycle 48 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| full/contained recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| partial interval recall | 0.178888888889 | 0.553333333333 | 0.553333333333 | 0 | +0.374444444444 |
| interval-covered transcripts | 161 | 499 | 499 | 0 | +338 |
| interval-covered 25 recall | n/a | 0.240000000000 | 0.240000000000 | 0 | n/a |
| interval-covered 50 recall | n/a | 0.051111111111 | 0.051111111111 | 0 | n/a |
| interval-covered 75 recall | n/a | 0.006666666667 | 0.006666666667 | 0 | n/a |
| mean transcript coverage | 0.042973912993 | 0.145507803943 | 0.145509579631 | +0.000001775688 | +0.102535666638 |
| k-mer recall | 0.018506822705 | 0.076390856630 | 0.076390856630 | 0 | +0.057884033925 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| read-terminal prefix cap | n/a | 10 | 10 | 0 | n/a |
| read-terminal prefix extra-raw rejected extensions | n/a | 380 | 340 | -40 | n/a |
| read-terminal prefix bridge-rescued extensions | n/a | n/a | 2 | n/a | n/a |
| read-terminal prefix added bases | n/a | 187 | 205 | +18 | n/a |
| read-terminal suffix added bases | n/a | 180 | 180 | 0 | n/a |
| read-terminal extended paths | n/a | 65 | 67 | +2 | n/a |
| selected-tail min bridge sum | n/a | 3 | 3 | 0 | n/a |
| selected-tail bridge-sum rejected candidates | n/a | 23 | 23 | 0 | n/a |
| selected-tail bridge-sum filtered records | n/a | 6 | 6 | 0 | n/a |
| selected-tail restored records | 0 | 17 | 15 | -2 | +15 |
| selected-tail restored bases | 0 | 202 | 184 | -18 | +184 |
| mean wall time, seconds | 0.170000000000 | 0.222666666667 | 0.195666666667 | -0.027000000000 | +0.025666666667 |
| max peak RSS, bytes | 21245952 | 28463104 | 30154752 | +1691648 | +8908800 |

Cycle 58 is still not a full-recall conversion. The accepted movement is tiny:
two bridge-supported cap10 prefix extensions add `18` prefix bases and raise
mean transcript coverage by `0.000001775688` while keeping precision and all
uncontained counts unchanged. The useful lesson is that bridge support can
select a safe subset of the cap10 opportunities that raw-count-2 alone
discarded. The next cycle should broaden this selector with mate/bridge
consistency so more singleton terminal extensions can be distinguished from
the two bridge-free novel-kmer failures without lowering the raw guard
globally.

## Cycle 59 Performance Snapshot

Cycle 59 broadens the Cycle 58 cap10 extra-prefix selector with paired-read
mate consistency. When a prefix extension is beyond the previous safe cap of
`8` and fails the raw-count-2 guard, it may now be rescued if the supporting
read's mate has an exact `60` bp match inside the source path. This remains a
de novo guard: it uses only read-pair consistency against the current source
sequence, not the truth reference. In the cap10-open diagnostic set, this
mate-60 guard covered eight truth-contained extra-prefix rows and neither of
the two novel-kmer uncontained rows; one of those rows overlapped the Cycle 58
bridge rescue, so the new run adds seven mate-specific rescued extensions.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-prefixcap10-mate-rescue-cycle59/`. The machine-readable
table is
`work/degraded-recall-prefixcap10-mate-rescue-cycle59/cycle59_performance_summary.tsv`.
Cycle 49 is the 10-cycle comparison point.

| metric | Cycle 49 baseline | Cycle 58 previous | Cycle 59 current | delta Cycle 59 vs Cycle 58 | delta Cycle 59 vs Cycle 49 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| full/contained recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| partial interval recall | 0.178888888889 | 0.553333333333 | 0.553333333333 | 0 | +0.374444444444 |
| interval-covered transcripts | 161 | 499 | 499 | 0 | +338 |
| interval-covered 25 recall | n/a | 0.240000000000 | 0.240000000000 | 0 | n/a |
| interval-covered 50 recall | n/a | 0.051111111111 | 0.051111111111 | 0 | n/a |
| interval-covered 75 recall | n/a | 0.006666666667 | 0.006666666667 | 0 | n/a |
| mean transcript coverage | 0.042973912993 | 0.145509579631 | 0.145644562132 | +0.000134982501 | +0.102670649139 |
| k-mer recall | 0.018506822705 | 0.076390856630 | 0.076467100689 | +0.000076244058 | +0.057960277984 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| read-terminal prefix cap | n/a | 10 | 10 | 0 | n/a |
| read-terminal prefix extra-raw rejected extensions | n/a | 340 | 200 | -140 | n/a |
| read-terminal prefix bridge-rescued extensions | n/a | 2 | 2 | 0 | n/a |
| read-terminal prefix mate-rescued extensions | n/a | n/a | 7 | n/a | n/a |
| read-terminal prefix added bases | n/a | 205 | 272 | +67 | n/a |
| read-terminal suffix added bases | n/a | 180 | 180 | 0 | n/a |
| read-terminal extended paths | n/a | 67 | 74 | +7 | n/a |
| selected-tail min bridge sum | n/a | 3 | 3 | 0 | n/a |
| selected-tail bridge-sum rejected candidates | n/a | 23 | 23 | 0 | n/a |
| selected-tail bridge-sum filtered records | n/a | 6 | 6 | 0 | n/a |
| selected-tail restored records | 0 | 15 | 15 | 0 | +15 |
| selected-tail restored bases | 0 | 184 | 184 | 0 | +184 |
| assembly bases | 17439 | 76728 | 76795 | +67 | +59356 |
| mean wall time, seconds | 0.191666666667 | 0.195666666667 | 0.203000000000 | +0.007333333333 | +0.011333333333 |
| max peak RSS, bytes | 21106688 | 30154752 | 28397568 | -1757184 | +7290880 |

Cycle 59 is a genuine small recall-signal improvement, but still not a
full-transcript breakthrough. It keeps full and partial interval recall flat,
while improving mean transcript coverage and k-mer recall without losing
precision or emitting uncontained records. The next bridge/extend/stitch step
should use the same mate-consistency primitive to test longer terminal rescue
or to stitch complementary partials, because this cycle shows that mate
evidence can safely admit a larger subset than bridge support alone.

## Cycle 60 Performance Snapshot

Cycle 60 returns to the source-sink selected-tail bridge threshold. A direct
`min_bridge_sum=2` replay probe improved partial-inclusive metrics but emitted
one truth-kmer-supported uncontained record in seed 3. The accepted
implementation therefore lowers the degraded-recall selected-tail replay
threshold from `bridge_sum>=3` to `bridge_sum>=2`, but adds a truth-free
bridge-density guard: low-support selected-tail candidates with
`bridge_sum <= 2` are rejected when
`bridge_sum / bridge_edges / mean_cov < 0.40`. This rejects the high-coverage,
under-bridged isoform-mix failure while keeping the safe low-coverage bridge2
tail patches.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-bridge2-density-cycle60/`. The machine-readable table is
`work/degraded-recall-bridge2-density-cycle60/cycle60_performance_summary.tsv`.
Cycle 50 is the 10-cycle comparison point.

| metric | Cycle 50 baseline | Cycle 59 previous | Cycle 60 current | delta Cycle 60 vs Cycle 59 | delta Cycle 60 vs Cycle 50 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| full/contained recall | 0 | 0.001111111111 | 0.001111111111 | 0 | +0.001111111111 |
| partial interval recall | 0.178888888889 | 0.553333333333 | 0.554444444444 | +0.001111111111 | +0.375555555556 |
| interval-covered transcripts | 161 | 499 | 500 | +1 | +339 |
| interval-covered 25 recall | n/a | 0.240000000000 | 0.243333333333 | +0.003333333333 | n/a |
| interval-covered 50 recall | n/a | 0.051111111111 | 0.051111111111 | 0 | n/a |
| interval-covered 75 recall | n/a | 0.006666666667 | 0.006666666667 | 0 | n/a |
| mean transcript coverage | 0.043058346346 | 0.145644562132 | 0.146192678669 | +0.000548116537 | +0.103134332324 |
| k-mer recall | 0.018580790822 | 0.076467100689 | 0.077318303012 | +0.000851202323 | +0.058737512190 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | n/a | 0 | 0 | 0 | n/a |
| truth-kmer-supported uncontained contigs | n/a | 0 | 0 | 0 | n/a |
| selected-tail min bridge sum | n/a | 3 | 2 | -1 | n/a |
| selected-tail bridge-sum rejected candidates | n/a | 23 | 0 | -23 | n/a |
| selected-tail bridge-sum filtered records | n/a | 6 | 0 | -6 | n/a |
| selected-tail bridge-density rejected candidates | n/a | n/a | 4 | n/a | n/a |
| selected-tail bridge-density filtered records | n/a | n/a | 1 | n/a | n/a |
| selected-tail restored records | 6 | 15 | 20 | +5 | +14 |
| selected-tail restored bases | 65 | 184 | 237 | +53 | +172 |
| read-terminal prefix added bases | n/a | 272 | 272 | 0 | n/a |
| read-terminal suffix added bases | n/a | 180 | 180 | 0 | n/a |
| read-terminal extended paths | n/a | 74 | 74 | 0 | n/a |
| assembly records | 49 | 355 | 360 | +5 | +311 |
| assembly bases | 17504 | 76795 | 77663 | +868 | +60159 |
| mean wall time, seconds | 0.204666666667 | 0.203000000000 | 0.211333333333 | +0.008333333333 | +0.006666666666 |
| max peak RSS, bytes | 20733952 | 28397568 | 25792512 | -2605056 | +5058560 |

Rejected Cycle 60 probe:

| probe | full/contained recall | partial interval recall | mean transcript coverage | k-mer recall | k-mer precision | uncontained contigs | novel-kmer uncontained | truth-kmer-supported uncontained |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle 60 bridge_sum=2 without density guard | 0.001111111111 | 0.554444444444 | 0.146192678669 | 0.077451445621 | 1.000000000000 | 1 | 0 | 1 |

Cycle 60 is a real but still incremental bridge/extend improvement. Full
recall remains flat, but one additional transcript becomes interval-covered,
25%-coverage recall rises, mean transcript coverage and k-mer recall improve,
and the old uncontained gate remains clean. The useful next target is to
turn the now-safe bridge2 tail patches into post-stitch or mate-supported
multi-record joins, because simply extending terminal tails still mostly
raises coverage rather than producing full transcript records.

## Cycle 61 Performance Snapshot

Cycle 61 moves the partial-to-full conversion work to the output boundary.
Lowering the degraded-recall component `min_len` from `126` to `125` exposes
additional already-supported partial intervals, but the direct probe also
emitted one short truth-kmer-supported uncontained bridged record. The accepted
implementation keeps `min_len=125` and adds a final short-low-bridge guard:
records of at most `125` bp with at least one bridge edge and
`bridge_support_sum <= 2` are filtered before FASTA/confidence output. This
keeps the safe 125 bp singleton partials while dropping the observed unsafe
125 bp bridged boundary record.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-minlen125-shortbridge-guard-cycle61/`. The
machine-readable table is
`work/degraded-recall-minlen125-shortbridge-guard-cycle61/cycle61_performance_summary.tsv`.
Cycle 51 is the 10-cycle comparison point.

| metric | Cycle 51 baseline | Cycle 60 previous | Cycle 61 current | delta Cycle 61 vs Cycle 60 | delta Cycle 61 vs Cycle 51 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.312222222222222 | 0.554444444444444 | 0.564444444444444 | +0.01 | +0.252222222222222 |
| interval-covered transcripts | 282 | 500 | 509 | +9 | +227 |
| interval-covered 25 recall | 0.143333333333333 | 0.243333333333333 | 0.244444444444444 | +0.00111111111111098 | +0.101111111111111 |
| interval-covered 50 recall | 0.0288888888888889 | 0.0511111111111111 | 0.0522222222222222 | +0.0011111111111111 | +0.0233333333333333 |
| interval-covered 75 recall | 0.00333333333333333 | 0.00666666666666667 | 0.00666666666666667 | 0 | +0.00333333333333334 |
| mean transcript coverage | 0.0854098089723334 | 0.146192678669473 | 0.14797409946886 | +0.00178142079938701 | +0.0625642904965266 |
| k-mer recall | 0.0451159990759675 | 0.0773183030120955 | 0.0784255488149739 | +0.00110724580287841 | +0.0333095497390064 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| selected-tail min bridge sum | n/a | 2 | 2 | 0 | n/a |
| selected-tail bridge-density rejected candidates | n/a | 4 | 4 | 0 | n/a |
| selected-tail bridge-density filtered records | n/a | 1 | 1 | 0 | n/a |
| short low-bridge filtered paths | n/a | n/a | 1 | n/a | n/a |
| short low-bridge max bases | n/a | n/a | 125 | n/a | n/a |
| short low-bridge max bridge-support sum | n/a | n/a | 2 | n/a | n/a |
| selected-tail restored records | 17 | 20 | 20 | 0 | +3 |
| selected-tail restored bases | 188 | 237 | 237 | 0 | +49 |
| read-terminal prefix added bases | 0 | 272 | 276 | +4 | +276 |
| read-terminal suffix added bases | 63 | 180 | 182 | +2 | +119 |
| read-terminal extended paths | 10 | 74 | 77 | +3 | +67 |
| assembly records | 122 | 360 | 370 | +10 | +248 |
| assembly bases | 43653 | 77663 | 78876 | +1213 | +35223 |
| mean wall time, seconds | 0.229 | 0.211333333333333 | 0.177333333333333 | -0.034 | -0.051666666666667 |
| max peak RSS, bytes | 25956352 | 25792512 | 35061760 | +9269248 | +9105408 |

Rejected Cycle 61 probes:

| probe | outcome |
|---|---|
| selected-tail post-stitch overlap `12` or `8` | Safe, but no metric movement versus Cycle 60. |
| selected-tail post-stitch overlap `4` | Rejected: introduced one novel-kmer uncontained record in seed 2 and reduced k-mer precision to `0.999761`. |
| `min_len=125` without the short-low-bridge guard | Rejected: partial interval recall rose to `0.564444444444`, but seed 1 emitted one 125 bp truth-kmer-supported uncontained bridged record. |

Cycle 61 is a partial-recall improvement, not yet a full-recall breakthrough.
The useful signal is that nine more transcripts become interval-covered and
mean transcript coverage rises without losing precision or uncontained safety.
The next cycle should use those newly retained 125 bp boundary partials as
explicit bridge/extend/stitch candidates, but the final selector must keep the
short-low-bridge guard in place so low-support boundary joins do not masquerade
as safe transcript completions.

## Cycle 62 Performance Snapshot

Cycle 62 continues the partial-to-full conversion work at the guarded output
boundary. A direct mate-union probe over the Cycle 61 read-terminal applied
sidecars produced no candidate FASTA records after the same-component mate and
terminal-extension/overlap filters, so the native change for this cycle is the
next safe boundary-retention step: `degraded-recall` lowers component `min_len`
from `125` to `124` while keeping the Cycle 61 short-low-bridge guard at
`max_bases=125` and `bridge_support_sum <= 2`. The newly retained `<=124` bp
records were truth-contained in all three seeds, and no uncontained records
were emitted.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-minlen124-readterm-cycle62/`. The machine-readable table
is
`work/degraded-recall-minlen124-readterm-cycle62/cycle62_performance_summary.tsv`.
Cycle 52 is the 10-cycle comparison point.

| metric | Cycle 52 baseline | Cycle 61 previous | Cycle 62 current | delta Cycle 62 vs Cycle 61 | delta Cycle 62 vs Cycle 52 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.453333333333333 | 0.564444444444444 | 0.582222222222222 | +0.017777777777778 | +0.128888888888889 |
| interval-covered transcripts | 409 | 509 | 525 | +16 | +116 |
| interval-covered 25 recall | 0.176666666666667 | 0.244444444444444 | 0.244444444444444 | 0 | +0.0677777777777773 |
| interval-covered 50 recall | 0.0333333333333333 | 0.0522222222222222 | 0.0533333333333333 | +0.0011111111111111 | +0.02 |
| interval-covered 75 recall | 0.00333333333333333 | 0.00666666666666667 | 0.00666666666666667 | 0 | +0.00333333333333334 |
| mean transcript coverage | 0.113084872692739 | 0.14797409946886 | 0.149673829018583 | +0.001699729549723 | +0.0365889563258443 |
| k-mer recall | 0.0601611139370725 | 0.0784255488149739 | 0.0794747580958103 | +0.00104920928083639 | +0.0193136441587378 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| report min_len | 150 | 125 | 124 | -1 | -26 |
| short low-bridge filtered paths | n/a | 1 | 1 | 0 | n/a |
| short low-bridge max bases | n/a | 125 | 125 | 0 | n/a |
| short low-bridge max bridge-support sum | n/a | 2 | 2 | 0 | n/a |
| selected-tail restored records | 20 | 20 | 21 | +1 | +1 |
| selected-tail restored bases | 219 | 237 | 240 | +3 | +21 |
| read-terminal prefix added bases | 22 | 276 | 288 | +12 | +266 |
| read-terminal suffix added bases | 132 | 182 | 182 | 0 | +50 |
| read-terminal extended paths | 26 | 77 | 80 | +3 | +54 |
| assembly records | 218 | 370 | 380 | +10 | +162 |
| assembly bases | 59384 | 78876 | 80038 | +1162 | +20654 |
| mean wall time, seconds | 0.191333333333333 | 0.177333333333333 | 0.182666666666667 | +0.00533333333333399 | -0.00866666666666635 |
| max peak RSS, bytes | 29241344 | 35061760 | 35078144 | +16384 | +5836800 |

Cycle 62 is still not the full-recall conversion breakthrough. It is, however,
a clean widening of the bridge/extend/stitch candidate frontier: 16 additional
truth transcripts become interval-covered, mean transcript coverage and k-mer
recall rise, 50%-interval recall moves by one transcript-equivalent step, and
precision/uncontained guards remain unchanged. The next cycle should stop
lowering the boundary blindly and instead stitch among these retained
124-125 bp islands with an explicit same-component, mate-supported, or
coverage-fit gate that can demonstrate conversion from partial coverage into
full/contained records.

## Cycle 63 Performance Snapshot

Cycle 63 first tried to turn the newly retained short partials into actual
bridge/stitch products. Boundary-join diagnostics with `max_patches=8`
produced zero raw candidates in all three seeds. Post-read-terminal prefix
graft at `40/40` also produced zero candidates. Lowering normal prefix/suffix
graft to `40/40` produced one suffix-graft patch in seed 2, but that patch was
truth-kmer-supported uncontained, so exact-graft broadening is rejected for now.
Selected-tail post-stitch at overlap `8` remained metric-neutral. The accepted
native change therefore keeps the Cycle 61 short-low-bridge guard and lowers
`degraded-recall` component `min_len` from `124` to `120`, exposing more safe
partial islands without admitting any uncontained records on the focused panel.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-minlen120-cycle63/`. The machine-readable table is
`work/degraded-recall-minlen120-cycle63/cycle63_performance_summary.tsv`.
Cycle 53 is the 10-cycle comparison point.

| metric | Cycle 53 baseline | Cycle 62 previous | Cycle 63 current | delta Cycle 63 vs Cycle 62 | delta Cycle 63 vs Cycle 53 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.537777777777778 | 0.582222222222222 | 0.613333333333333 | +0.031111111111111 | +0.0755555555555552 |
| interval-covered transcripts | 485 | 525 | 553 | +28 | +68 |
| interval-covered 25 recall | 0.235555555555556 | 0.244444444444444 | 0.253333333333333 | +0.00888888888888903 | +0.0177777777777774 |
| interval-covered 50 recall | 0.0466666666666667 | 0.0533333333333333 | 0.0555555555555556 | +0.0022222222222223 | +0.00888888888888893 |
| interval-covered 75 recall | 0.00444444444444444 | 0.00666666666666667 | 0.00777777777777778 | +0.00111111111111111 | +0.00333333333333334 |
| mean transcript coverage | 0.140042011555613 | 0.149673829018583 | 0.154345926203864 | +0.004672097185281 | +0.0143039146482507 |
| k-mer recall | 0.07375759168917 | 0.0794747580958103 | 0.0826701807211778 | +0.0031954226253675 | +0.00891258903200776 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| report min_len | 130 | 124 | 120 | -4 | -10 |
| short low-bridge filtered paths | n/a | 1 | 2 | +1 | n/a |
| short low-bridge max bases | n/a | 125 | 125 | 0 | n/a |
| short low-bridge max bridge-support sum | n/a | 2 | 2 | 0 | n/a |
| selected-tail restored records | 22 | 21 | 21 | 0 | -1 |
| selected-tail restored bases | 255 | 240 | 240 | 0 | -15 |
| read-terminal prefix added bases | 112 | 288 | 314 | +26 | +202 |
| read-terminal suffix added bases | 180 | 182 | 200 | +18 | +20 |
| read-terminal extended paths | 53 | 80 | 86 | +6 | +33 |
| assembly records | 329 | 380 | 412 | +32 | +83 |
| assembly bases | 74001 | 80038 | 83614 | +3576 | +9613 |
| mean wall time, seconds | 0.201 | 0.182666666666667 | 0.174333333333333 | -0.008333333333334 | -0.026666666666667 |
| max peak RSS, bytes | 29618176 | 35078144 | 41885696 | +6807552 | +12267520 |

Cycle 63 is a strong partial-inclusive recall step, but still not a full-recall
conversion. The short-record safety check found that all `<=120` bp emitted
records were truth-contained across the three seeds, while the existing
short-low-bridge guard filtered two risky bridged paths. The next cycle should
use the larger set of retained `120-125` bp islands to build a truth-free
mate/coverage-fit stitch selector; lowering `min_len` further should wait until
that selector can explain which island pairs consolidate rather than merely add
more isolated fragments.

## Cycle 64 Performance Snapshot

Cycle 64 focused on the partial-to-full conversion bottleneck, but the honest
result is still an input-side widening rather than a full-recall breakthrough.
Boundary-join replay with `max_patches=8` and `min_output_bases=280` produced
zero raw candidates and zero patch paths across all three seeds, so the current
boundary joiner is not yet discovering the visible short partial islands.
Opening the read-terminal suffix cap from `16` to `24` was also a no-op at the
Cycle 63 operating point, and a seed-1 reciprocal-chain probe with relaxed
`80/118/118/40` gates produced zero candidates. The accepted native change
therefore lowers the guarded `degraded-recall` component `min_len` from `120`
to `118`, keeping the Cycle 61 short-low-bridge guard in place. The newly
emitted `118-119` bp records were truth-contained on this focused panel, while
full/full-contained recall remains flat.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-minlen118-cycle64/`. The machine-readable table is
`work/degraded-recall-minlen118-cycle64/cycle64_performance_summary.tsv`.
Cycle 54 is the 10-cycle comparison point.

| metric | Cycle 54 baseline | Cycle 63 previous | Cycle 64 current | delta Cycle 64 vs Cycle 63 | delta Cycle 64 vs Cycle 54 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.542222222222222 | 0.613333333333333 | 0.623333333333333 | +0.01 | +0.0811111111111107 |
| interval-covered transcripts | 489 | 553 | 562 | +9 | +73 |
| interval-covered 25 recall | 0.238888888888889 | 0.253333333333333 | 0.254444444444444 | +0.00111111111111095 | +0.0155555555555551 |
| interval-covered 50 recall | 0.0477777777777778 | 0.0555555555555556 | 0.0555555555555556 | 0 | +0.00777777777777782 |
| interval-covered 75 recall | 0.00444444444444444 | 0.00777777777777778 | 0.00777777777777778 | 0 | +0.00333333333333334 |
| mean transcript coverage | 0.142150171529632 | 0.154345926203864 | 0.156710002281452 | +0.00236407607758798 | +0.0145598307518202 |
| k-mer recall | 0.0749058044487839 | 0.0826701807211778 | 0.0841506810187572 | +0.0014805002975794 | +0.00924487656997329 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| report min_len | 129 | 120 | 118 | -2 | -11 |
| short low-bridge filtered paths | n/a | 2 | 2 | 0 | n/a |
| short low-bridge max bases | n/a | 125 | 125 | 0 | n/a |
| short low-bridge max bridge-support sum | n/a | 2 | 2 | 0 | n/a |
| selected-tail restored records | 22 | 21 | 21 | 0 | -1 |
| selected-tail restored bases | 255 | 240 | 240 | 0 | -15 |
| read-terminal prefix added bases | 117 | 314 | 333 | +19 | +216 |
| read-terminal suffix added bases | 180 | 200 | 215 | +15 | +35 |
| read-terminal extended paths | 54 | 86 | 92 | +6 | +38 |
| assembly records | 339 | 412 | 427 | +15 | +88 |
| assembly bases | 75250 | 83614 | 85275 | +1661 | +10025 |
| mean wall time, seconds | 0.198333333333333 | 0.174333333333333 | 0.184 | +0.00966666666666699 | -0.0143333333333333 |
| max peak RSS, bytes | 27414528 | 41885696 | 33771520 | -8114176 | +6356992 |

Cycle 64 improves partial-inclusive recovery again: `9` more transcripts have
some interval coverage than Cycle 63, mean transcript coverage rises by
`0.00236407607758798`, and k-mer recall rises by `0.0014805002975794` with
precision still at `1.0` and no uncontained contigs. It does not improve
full/full-contained recall. The next real conversion step should add a
truth-free discovery stage for adjacent or nearly adjacent same-component
partial islands before boundary join selection, because the existing boundary
join and reciprocal-chain stages cannot see those pairs even when their
downstream patch gates are relaxed.

## Cycle 65 Performance Snapshot

Cycle 65 continued the partial-to-full work by probing the missing discovery
stage directly. Opening boundary join pair/long gates and then shortening
boundary-join prefix/suffix requirements still produced zero raw candidates:
there are only `0-2` pairable components per seed, and the visible adjacent
partial islands mostly live as separate singleton or terminal records outside
the same-component boundary-join search space. Cross-component approximate
overlap compaction with pair-support gating was also a no-op. A fully opened
support-rejected read-terminal replay did fire, but it emitted `4` novel-kmer
uncontained contigs and reduced partial interval recall; a `max20` length-only
variant still emitted `2` novel-kmer uncontained contigs. Those replay modes are
therefore rejected as native defaults until a stronger truth-free selector is
available.

The accepted native change keeps the Cycle 61 short-low-bridge guard and lowers
`degraded-recall` component `min_len` from `118` to `116`. This is still not the
full conversion breakthrough: it safely retains more short boundary islands so
the next bridge/extend/stitch selector has more material to consolidate. All
new `116-117` bp component-path records were truth-contained across the three
focused seeds.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-minlen116-cycle65/`. The machine-readable table is
`work/degraded-recall-minlen116-cycle65/cycle65_performance_summary.tsv`.
Cycle 55 is the 10-cycle comparison point.

| metric | Cycle 55 baseline | Cycle 64 previous | Cycle 65 current | delta Cycle 65 vs Cycle 64 | delta Cycle 65 vs Cycle 55 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.553333333333333 | 0.623333333333333 | 0.637777777777778 | +0.014444444444445 | +0.0844444444444447 |
| interval-covered transcripts | 499 | 562 | 575 | +13 | +76 |
| interval-covered 25 recall | 0.24 | 0.254444444444444 | 0.255555555555556 | +0.00111111111111201 | +0.015555555555556 |
| interval-covered 50 recall | 0.0511111111111111 | 0.0555555555555556 | 0.0566666666666667 | +0.0011111111111111 | +0.00555555555555558 |
| interval-covered 75 recall | 0.00666666666666667 | 0.00777777777777778 | 0.00777777777777778 | 0 | +0.00111111111111111 |
| mean transcript coverage | 0.145389828689278 | 0.156710002281452 | 0.159887634075608 | +0.00317763179415601 | +0.0144978053863299 |
| k-mer recall | 0.0763157505430967 | 0.0841506810187572 | 0.0862980323343086 | +0.00214735131555141 | +0.00998228179121194 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| report min_len | 126 | 118 | 116 | -2 | -10 |
| short low-bridge filtered paths | n/a | 2 | 2 | 0 | n/a |
| short low-bridge max bases | n/a | 125 | 125 | 0 | n/a |
| short low-bridge max bridge-support sum | n/a | 2 | 2 | 0 | n/a |
| selected-tail restored records | 17 | 21 | 23 | +2 | +6 |
| selected-tail restored bases | 202 | 240 | 269 | +29 | +67 |
| read-terminal prefix added bases | 121 | 333 | 352 | +19 | +231 |
| read-terminal suffix added bases | 180 | 215 | 237 | +22 | +57 |
| read-terminal extended paths | 56 | 92 | 99 | +7 | +43 |
| assembly records | 355 | 427 | 449 | +22 | +94 |
| assembly bases | 76662 | 85275 | 87690 | +2415 | +11028 |
| mean wall time, seconds | 0.163 | 0.184 | 0.173666666666667 | -0.010333333333333 | +0.010666666666667 |
| max peak RSS, bytes | 33107968 | 33771520 | 40710144 | +6938624 | +7602176 |

Cycle 65 is another safe partial-inclusive recall gain, not a full/contained
gain. The important negative result is sharper now: simple boundary-join
relaxation, cross-component overlap compaction, and unguarded support-rejected
terminal replay do not solve partial-to-full conversion on this panel. The next
cycle should make the discovery stage explicit: build a truth-free terminal
adjacency/extension selector that can retain the k-mer gains seen in the open
support-rejected replay while dropping the novel-kmer uncontained rows before
they enter the assembly.

## Cycle 66 Performance Snapshot

Cycle 66 attacks that support-rejected terminal boundary directly. The new
calibration selector adds truth-free `source_mean_cov` and
`component_introduced_novel_kmers` gates to
`bench/replay_read_terminal_support_rejected.py`, forwards them through
`bench/compare.py` and both panel runners, and records the selected-row source
coverage, bridge, and novel-k-mer evidence in the replay sidecar. The promoted
probe is deliberately narrow: suffix-only support-rejected replay with
`source_mean_cov>=4.5`, `max_trimmed_extension_bases=10`, and
`max_component_introduced_novel_kmers=10`.

The selector grid shows why the ceiling is tight. On the same three seed
Arabidopsis degraded panel, `source_mean_cov>=4.5` plus the `10` bp/k-mer
ceiling keeps k-mer precision at `1.0` with zero uncontained contigs. Widening
the same selector to `15` or `20` bp introduces a seed-level novel-kmer
uncontained contig, so those wider settings remain rejected. The accepted
Cycle 66 compare applies `8` suffix replay rows totaling `44` bases, improves
k-mer coverage for `45` transcripts and interval coverage for `39`, and
worsens no interval coverage records. Full/full-contained recall and the
partial interval counts remain flat, so this is a safe terminal-extension
selector step rather than the full conversion breakthrough.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-supportrejected-cov45b10-cycle66/`. The machine-readable
table is
`work/degraded-recall-supportrejected-cov45b10-cycle66/cycle66_performance_summary.tsv`.
Cycle 56 is the 10-cycle comparison point and Cycle 65 is the previous cycle.

| metric | Cycle 56 baseline | Cycle 65 previous | Cycle 66 current | delta Cycle 66 vs Cycle 65 | delta Cycle 66 vs Cycle 56 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.553333333333333 | 0.637777777777778 | 0.637777777777778 | 0 | +0.0844444444444447 |
| interval-covered transcripts | 499 | 575 | 575 | 0 | +76 |
| interval-covered 25 recall | 0.24 | 0.255555555555556 | 0.255555555555556 | 0 | +0.015555555555556 |
| interval-covered 50 recall | 0.0511111111111111 | 0.0566666666666667 | 0.0566666666666667 | 0 | +0.00555555555555558 |
| interval-covered 75 recall | 0.00666666666666667 | 0.00777777777777778 | 0.00777777777777778 | 0 | +0.00111111111111111 |
| mean transcript coverage | 0.145507803943254 | 0.159887634075608 | 0.159992708082545 | +0.000105074006937017 | +0.0144849041392911 |
| k-mer recall | 0.076390856630445 | 0.0862980323343086 | 0.0863481030592075 | +5.00707248988902e-05 | +0.00995724642876246 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 355 | 449 | 449 | 0 | +94 |
| assembly bases | 76728 | 87690 | 87734 | +44 | +11006 |
| support-rejected replay selected rows | n/a | n/a | 8 | n/a | n/a |
| support-rejected replay added bases | n/a | n/a | 44 | n/a | n/a |
| replay k-mer improved transcripts | n/a | n/a | 45 | n/a | n/a |
| replay interval improved transcripts | n/a | n/a | 39 | n/a | n/a |
| replay interval worsened transcripts | n/a | n/a | 0 | n/a | n/a |
| support-rejected min source mean cov | n/a | n/a | 4.5 | n/a | n/a |
| support-rejected max extension bases | n/a | n/a | 10 | n/a | n/a |
| support-rejected max component novel k-mers | n/a | n/a | 10 | n/a | n/a |
| report min_len | 126 | 116 | 116 | 0 | -10 |
| mean wall time, seconds | 0.171333333333333 | 0.173666666666667 | 0.200666666666667 | +0.027 | +0.0293333333333337 |
| max peak RSS, bytes | 29650944 | 40710144 | 38092800 | -2617344 | +8441856 |

The next partial-to-full cycle should stop treating these suffix additions as
standalone terminal padding. The promising records now need a replacement-aware
bridge/stitch pass: pair the accepted support-rejected suffix with neighboring
partial records, require source coverage plus a short novel-kmer ceiling, and
promote only when the patched sequence either increases interval coverage
without novel uncontained evidence or becomes contained by a same-component
partial island.

## Cycle 67 Performance Snapshot

Cycle 67 adds that first bridge/stitch calibration layer. The new
`bench/stitch_support_rejected_replay.py` consumes the Cycle 66
support-rejected replay FASTA plus its selected TSV, searches only selected
suffix rows for exact suffix-prefix overlap into another component record, and
emits a stitched FASTA sidecar. `bench/compare.py`, `bench/run_real_panel.py`,
and `bench/run_real_read_panel.py` forward the stitch controls, so the same
probe can run as a normal compare variant. The accepted setting is
`--mintx-component-read-terminal-support-rejected-stitch-min-overlap-bases 8`
on top of the Cycle 66 suffix selector.

This is still a tiny step: the three-seed panel has only one safe stitchable
row, in seed 1, adding `110` target-only bases after a `10` bp exact overlap.
That row improves k-mer recall without changing partial interval counts or
mean transcript coverage. The key guardrail is now explicit: lowering the
stitch overlap threshold to `6` applies three stitches / `343` bases but emits
`2` novel-kmer uncontained contigs and drops k-mer precision below `1.0`; the
`8` bp threshold keeps precision `1.0` and uncontained contigs at `0`. Full and
full/contained recall remain flat.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-supportrejected-stitch8-cycle67/`. The machine-readable
table is
`work/degraded-recall-supportrejected-stitch8-cycle67/cycle67_performance_summary.tsv`.
Cycle 57 is the 10-cycle comparison point and Cycle 66 is the previous cycle.

| metric | Cycle 57 baseline | Cycle 66 previous | Cycle 67 current | delta Cycle 67 vs Cycle 66 | delta Cycle 67 vs Cycle 57 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.553333333333333 | 0.637777777777778 | 0.637777777777778 | 0 | +0.0844444444444447 |
| interval-covered transcripts | 499 | 575 | 575 | 0 | +76 |
| interval-covered 25 recall | 0.24 | 0.255555555555556 | 0.255555555555556 | 0 | +0.015555555555556 |
| interval-covered 50 recall | 0.0511111111111111 | 0.0566666666666667 | 0.0566666666666667 | 0 | +0.00555555555555558 |
| interval-covered 75 recall | 0.00666666666666667 | 0.00777777777777778 | 0.00777777777777778 | 0 | +0.00111111111111111 |
| mean transcript coverage | 0.145507803943254 | 0.159992708082545 | 0.159992708082545 | 0 | +0.0144849041392911 |
| k-mer recall | 0.076390856630445 | 0.0863481030592075 | 0.0863640346534935 | +1.59315942860061e-05 | +0.00997317802304847 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 355 | 449 | 449 | 0 | +94 |
| assembly bases | 76728 | 87734 | 87844 | +110 | +11116 |
| support-rejected replay selected rows | n/a | 8 | 8 | 0 | n/a |
| support-rejected replay added bases | n/a | 44 | 44 | 0 | n/a |
| support-rejected stitch rows | n/a | n/a | 1 | n/a | n/a |
| support-rejected stitch added bases | n/a | n/a | 110 | n/a | n/a |
| support-rejected stitch min overlap | n/a | n/a | 8 | n/a | n/a |
| report min_len | 126 | 116 | 116 | 0 | -10 |
| mean wall time, seconds | 0.222666666666667 | 0.200666666666667 | 0.201666666666667 | +0.001 | -0.0209999999999997 |
| max peak RSS, bytes | 28463104 | 38092800 | 37761024 | -331776 | +9297920 |

The next cycle should make the stitch selector less sequence-only. The current
exact-overlap stitch can safely keep the one `10` bp overlap, but short `6-7`
bp overlaps need another independent signal before promotion: read-pair
support across the stitched junction, same-transcript interval delta from the
candidate FASTA, or a same-component partial-container relation. Without that
extra signal, widening the overlap threshold immediately reintroduces the
novel-uncontained failure mode.

## Cycle 68 Performance Snapshot

Cycle 68 adds the first independent read-evidence gate for that short-overlap
stitch band. `bench/stitch_support_rejected_replay.py` can now read FASTA/FASTQ
inputs, orient left/right reads with the compare-time reverse-complement flags,
and require reads that contain a source-terminal anchor plus target-post-overlap
anchor before a support-rejected stitch is accepted. `bench/compare.py` and both
panel runners forward the new junction-support controls, so the guarded stitch
probe is available through the normal benchmark path.

The accepted Cycle 68 setting lowers the stitch overlap threshold from `8` to
`6`, but requires `min_junction_read_support=1` over anchors `10..60`. On the
Arabidopsis degraded three-seed panel this keeps the same one seed 1 stitch from
Cycle 67: a `10` bp exact overlap with `3` supporting junction reads and `110`
target-only bases. The unsafe short candidates are now rejected by a truth-free
signal instead of by a hard overlap cutoff: two rows fail junction read support
across the three seeds. As expected, the headline recall metrics are unchanged
from Cycle 67, but the selector can now explore `6-7` bp overlaps without
reintroducing novel-kmer uncontained contigs.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-supportrejected-stitch6-readsupport-cycle68/`. The
machine-readable table is
`work/degraded-recall-supportrejected-stitch6-readsupport-cycle68/cycle68_performance_summary.tsv`.
Cycle 58 is the comparison point and Cycle 67 is the previous cycle.

| metric | Cycle 58 baseline | Cycle 67 previous | Cycle 68 current | delta Cycle 68 vs Cycle 67 | delta Cycle 68 vs Cycle 58 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.553333333333333 | 0.637777777777778 | 0.637777777777778 | 0 | +0.0844444444444447 |
| interval-covered transcripts | 499 | 575 | 575 | 0 | +76 |
| interval-covered 25 recall | 0.24 | 0.255555555555556 | 0.255555555555556 | 0 | +0.015555555555556 |
| interval-covered 50 recall | 0.0511111111111111 | 0.0566666666666667 | 0.0566666666666667 | 0 | +0.00555555555555558 |
| interval-covered 75 recall | 0.00666666666666667 | 0.00777777777777778 | 0.00777777777777778 | 0 | +0.00111111111111111 |
| mean transcript coverage | 0.145509579631476 | 0.159992708082545 | 0.159992708082545 | 0 | +0.0144831284510689 |
| k-mer recall | 0.076390856630445 | 0.0863640346534935 | 0.0863640346534935 | 0 | +0.00997317802304847 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 355 | 449 | 449 | 0 | +94 |
| assembly bases | 76728 | 87844 | 87844 | 0 | +11116 |
| support-rejected replay selected rows | n/a | 8 | 8 | 0 | n/a |
| support-rejected replay added bases | n/a | 44 | 44 | 0 | n/a |
| support-rejected stitch rows | n/a | 1 | 1 | 0 | n/a |
| support-rejected stitch added bases | n/a | 110 | 110 | 0 | n/a |
| support-rejected stitch min overlap | n/a | 8 | 6 | -2 | n/a |
| stitch min junction read support | n/a | n/a | 1 | n/a | n/a |
| stitch junction-supported rows | n/a | n/a | 1 | n/a | n/a |
| stitch selected junction support sum | n/a | n/a | 3 | n/a | n/a |
| stitch rejected junction support | n/a | n/a | 2 | n/a | n/a |
| stitch rejected overlap | n/a | n/a | 5 | n/a | n/a |
| report min_len | 126 | 116 | 116 | 0 | -10 |
| mean wall time, seconds | 0.195666666666667 | 0.201666666666667 | 0.209333333333333 | +0.00766666666666602 | +0.0136666666666664 |
| max peak RSS, bytes | 30154752 | 37761024 | 38215680 | +454656 | +8060928 |

This is a guard/instrumentation cycle, not a recall-gain cycle. The useful
advance is that the selector now distinguishes the one supported `10` bp stitch
from unsupported `6-7` bp overlaps using read evidence. The next partial-to-full
cycle should consume the newly rejected rows directly: add a candidate report for
unsupported short-overlap stitches, then test whether pair placement, local
partial-container relation, or multi-read junction consensus can rescue any of
them while preserving zero novel-uncontained contigs.

## Cycle 69 Performance Snapshot

Cycle 69 turns the Cycle 68 short-overlap probe into an inspectable selector.
`bench/stitch_support_rejected_replay.py` now accepts `--candidates-out` and
writes every overlap-eligible support-rejected stitch candidate with its status
(`selected`, `rejected_junction_read_support`, or conflict/length rejection),
junction read support, anchor, source/target indexes, and carried source
evidence. `bench/compare.py`, `bench/run_real_panel.py`, and
`bench/run_real_read_panel.py` forward this as
`--mintx-component-read-terminal-support-rejected-stitch-candidates auto`, so
the same diagnostics are emitted in normal panel runs.

The accepted Cycle 69 setting lowers the read-supported stitch overlap threshold
again, from `6` to `4`, while keeping `min_junction_read_support=1` over anchors
`10..60`. This safely promotes one extra seed 3 stitch: `mintx_rt268` stitches
record `82` into target `81` through a `4` bp exact overlap, with one
`16` bp-anchor junction read and `129` target-only bases. Across the three
focused seeds the selector now reports `10` candidate rows, selects `2`, rejects
`8` for missing junction support, keeps k-mer precision at `1.0`, and keeps both
uncontained and novel-kmer uncontained contigs at `0`. Full/full-contained and
partial interval recall remain flat, but k-mer recall improves slightly over
Cycle 68.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-supportrejected-stitch4-readsupport-cycle69/`. The
machine-readable table is
`work/degraded-recall-supportrejected-stitch4-readsupport-cycle69/cycle69_performance_summary.tsv`.
Cycle 59 is the comparison point and Cycle 68 is the previous cycle.

| metric | Cycle 59 baseline | Cycle 68 previous | Cycle 69 current | delta Cycle 69 vs Cycle 68 | delta Cycle 69 vs Cycle 59 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.553333333333333 | 0.637777777777778 | 0.637777777777778 | 0 | +0.0844444444444447 |
| interval-covered transcripts | 499 | 575 | 575 | 0 | +76 |
| interval-covered 25 recall | 0.24 | 0.255555555555556 | 0.255555555555556 | 0 | +0.015555555555556 |
| interval-covered 50 recall | 0.0511111111111111 | 0.0566666666666667 | 0.0566666666666667 | 0 | +0.00555555555555558 |
| interval-covered 75 recall | 0.00666666666666667 | 0.00777777777777778 | 0.00777777777777778 | 0 | +0.00111111111111111 |
| mean transcript coverage | 0.145644562132154 | 0.159992708082545 | 0.159992708082545 | 0 | +0.0143481459503911 |
| k-mer recall | 0.0764671006888139 | 0.0863640346534935 | 0.0863867940739021 | +2.2759420408594e-05 | +0.00991969338508823 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 355 | 449 | 449 | 0 | +94 |
| assembly bases | 76795 | 87844 | 87973 | +129 | +11178 |
| support-rejected replay selected rows | n/a | 8 | 8 | 0 | n/a |
| support-rejected replay added bases | n/a | 44 | 44 | 0 | n/a |
| support-rejected stitch rows | n/a | 1 | 2 | +1 | n/a |
| support-rejected stitch added bases | n/a | 110 | 239 | +129 | n/a |
| support-rejected stitch min overlap | n/a | 6 | 4 | -2 | n/a |
| stitch min junction read support | n/a | 1 | 1 | 0 | n/a |
| stitch junction-supported rows | n/a | 1 | 2 | +1 | n/a |
| stitch selected junction support sum | n/a | 3 | 4 | +1 | n/a |
| stitch rejected junction support | n/a | 2 | 8 | +6 | n/a |
| stitch candidate report rows | n/a | n/a | 10 | n/a | n/a |
| stitch candidate report selected rows | n/a | n/a | 2 | n/a | n/a |
| report min_len | 126 | 116 | 116 | 0 | -10 |
| mean wall time, seconds | 0.203 | 0.209333333333333 | 0.210333333333333 | +0.001 | +0.00733333333333303 |
| max peak RSS, bytes | 28397568 | 38215680 | 37015552 | -1200128 | +8617984 |

This is a small but real safety-preserving stitch gain. It still does not move
full or partial interval recall, so the bottleneck remains converting these
localized k-mer gains into longer transcript intervals. The new candidate TSVs
are the next work surface: use them to compare selected versus rejected
short-overlap candidates, then add either multi-read consensus, pair-placement
support, or local partial-container evidence before lowering the overlap
threshold further or promoting more target-only bases.

## Cycle 70 Performance Snapshot

Cycle 70 adds a junction-support profile guard to the short-overlap stitch
selector. `bench/stitch_support_rejected_replay.py` now records the full
supported-anchor profile for each candidate (`junction_support_profile`,
supported anchor count, min supported anchor, and max supported anchor) and
exposes `--min-junction-supported-max-anchor`. `bench/compare.py` and both panel
runners forward the guard as
`--mintx-component-read-terminal-support-rejected-stitch-min-junction-supported-max-anchor`.

The motivating probe was the Cycle 69 candidate TSV. Dropping the anchor floor
from `10` to `6` or `4` does find many more short-overlap rows, but those
short-anchor-only rows immediately introduce novel-kmer uncontained contigs. The
new Cycle 70 setting deliberately widens discovery while retaining the safe
selection boundary: `min_overlap_bases=2`, `min_junction_anchor=4`, and
`min_junction_supported_max_anchor=10`. This reports `92` overlap/read-supported
candidate rows, rejects `84` because their support never reaches a `10` bp
anchor, and still selects only the two Cycle 69 stitches. Precision remains
`1.0`, uncontained and novel-kmer uncontained contigs remain `0`, and the
headline recall metrics are flat versus Cycle 69.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-supportrejected-stitch2-anchorprofile-cycle70/`. The
machine-readable table is
`work/degraded-recall-supportrejected-stitch2-anchorprofile-cycle70/cycle70_performance_summary.tsv`.
Cycle 60 is the comparison point and Cycle 69 is the previous cycle.

| metric | Cycle 60 baseline | Cycle 69 previous | Cycle 70 current | delta Cycle 70 vs Cycle 69 | delta Cycle 70 vs Cycle 60 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.554444444444444 | 0.637777777777778 | 0.637777777777778 | 0 | +0.0833333333333336 |
| interval-covered transcripts | 500 | 575 | 575 | 0 | +75 |
| interval-covered 25 recall | 0.243333333333333 | 0.255555555555556 | 0.255555555555556 | 0 | +0.0122222222222227 |
| interval-covered 50 recall | 0.0511111111111111 | 0.0566666666666667 | 0.0566666666666667 | 0 | +0.00555555555555558 |
| interval-covered 75 recall | 0.00666666666666667 | 0.00777777777777778 | 0.00777777777777778 | 0 | +0.00111111111111111 |
| mean transcript coverage | 0.146192678669473 | 0.159992708082545 | 0.159992708082545 | 0 | +0.0138000294130719 |
| k-mer recall | 0.0773183030120955 | 0.0863867940739021 | 0.0863867940739021 | 0 | +0.00906849106180661 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 360 | 449 | 449 | 0 | +89 |
| assembly bases | 77663 | 87973 | 87973 | 0 | +10310 |
| support-rejected replay selected rows | n/a | 8 | 8 | 0 | n/a |
| support-rejected replay added bases | n/a | 44 | 44 | 0 | n/a |
| support-rejected stitch rows | n/a | 2 | 2 | 0 | n/a |
| support-rejected stitch added bases | n/a | 239 | 239 | 0 | n/a |
| support-rejected stitch min overlap | n/a | 4 | 2 | -2 | n/a |
| stitch min junction anchor | n/a | 10 | 4 | -6 | n/a |
| stitch min supported max anchor | n/a | n/a | 10 | n/a | n/a |
| stitch rejected supported max anchor | n/a | n/a | 84 | n/a | n/a |
| stitch candidate report rows | n/a | 10 | 92 | +82 | n/a |
| stitch candidate report selected rows | n/a | 2 | 2 | 0 | n/a |
| stitch candidate report short-anchor rejected rows | n/a | n/a | 84 | n/a | n/a |
| report min_len | 126 | 116 | 116 | 0 | -10 |
| mean wall time, seconds | 0.211333333333333 | 0.210333333333333 | 0.201 | -0.009333333333333 | -0.0103333333333333 |
| max peak RSS, bytes | 25792512 | 37015552 | 35987456 | -1028096 | +10194944 |

This is a selector-stabilization cycle rather than a recall-gain cycle. The
important result is negative but useful: short anchors create many false-positive
bridges, and requiring the same read evidence to extend to at least a `10` bp
anchor removes them without sacrificing the two known safe stitches. The next
cycle should keep this profile guard and look for a new positive signal among
the `84` rejected rows: pair placement, same-component partial-container
relations, or multiple independent long-anchor reads.

## Cycle 71 Performance Snapshot

Cycle 71 adds oriented read-pair placement diagnostics to the support-rejected
stitch selector without changing the accepted Cycle 70 gate. The stitch helper
now records, for every accepted or rejected exact-overlap candidate, whether one
oriented mate contains the source terminal anchor and the other contains the
target post-overlap anchor. The new diagnostic fields include
`junction_pair_support`, `junction_pair_support_profile`, pair-supported anchor
count, min/max pair-supported anchor, and optional pair gates
`--min-junction-pair-support` and
`--min-junction-pair-supported-max-anchor`. `bench/compare.py` and both panel
runners forward the same knobs under
`--mintx-component-read-terminal-support-rejected-stitch-*`.

The pair probe is intentionally diagnostic-only in this accepted run:
`min_overlap_bases=2`, `min_junction_anchor=4`, and
`min_junction_supported_max_anchor=10` are unchanged from Cycle 70, while
`min_junction_pair_support=0`. On the three-seed panel, all `92` candidate rows
have short-anchor pair support, including all `84` rows rejected by the
supported-max-anchor guard. The selected stitches have strong pair counts
(`599` and `484`) but only reach pair-supported anchors up to `6` bp; rejected
rows also show short pair support. That means short pair placement is not a safe
positive selector by itself. It is useful evidence to keep, but it does not yet
bridge partials into full transcripts.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-supportrejected-stitch2-pairprofile-cycle71/`. The
machine-readable table is
`work/degraded-recall-supportrejected-stitch2-pairprofile-cycle71/cycle71_performance_summary.tsv`.
Cycle 61 is the 10-cycle baseline and Cycle 70 is the previous cycle.

| metric | Cycle 61 baseline | Cycle 70 previous | Cycle 71 current | delta Cycle 71 vs Cycle 70 | delta Cycle 71 vs Cycle 61 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.564444444444444 | 0.637777777777778 | 0.637777777777778 | 0 | +0.073333333333334 |
| interval-covered transcripts | 509 | 575 | 575 | 0 | +66 |
| interval-covered 25 recall | 0.244444444444444 | 0.255555555555556 | 0.255555555555556 | 0 | +0.011111111111112 |
| interval-covered 50 recall | 0.0522222222222222 | 0.0566666666666667 | 0.0566666666666667 | 0 | +0.0044444444444445 |
| interval-covered 75 recall | 0.00666666666666667 | 0.00777777777777778 | 0.00777777777777778 | 0 | +0.00111111111111111 |
| mean transcript coverage | 0.14797409946886 | 0.159992708082545 | 0.159992708082545 | 0 | +0.012018608613685 |
| k-mer recall | 0.0784255488149739 | 0.0863867940739021 | 0.0863867940739021 | 0 | +0.00796124525892819 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 370 | 449 | 449 | 0 | +79 |
| assembly bases | 78876 | 87973 | 87973 | 0 | +9097 |
| support-rejected replay selected rows | n/a | 8 | 8 | 0 | n/a |
| support-rejected replay added bases | n/a | 44 | 44 | 0 | n/a |
| support-rejected stitch rows | n/a | 2 | 2 | 0 | n/a |
| support-rejected stitch added bases | n/a | 239 | 239 | 0 | n/a |
| support-rejected stitch min overlap | n/a | 2 | 2 | 0 | n/a |
| stitch min junction anchor | n/a | 4 | 4 | 0 | n/a |
| stitch min supported max anchor | n/a | 10 | 10 | 0 | n/a |
| stitch rejected supported max anchor | n/a | 84 | 84 | 0 | n/a |
| stitch candidate report rows | n/a | 92 | 92 | 0 | n/a |
| stitch candidate report selected rows | n/a | 2 | 2 | 0 | n/a |
| stitch candidate report pair-supported rows | n/a | n/a | 92 | n/a | n/a |
| stitch candidate report pair max anchor | n/a | n/a | 8 | n/a | n/a |
| selected stitch pair support sum | n/a | n/a | 1083 | n/a | n/a |
| selected stitch pair max anchor | n/a | n/a | 6 | n/a | n/a |
| report min_len | 125 | 116 | 116 | 0 | -9 |
| mean wall time, seconds | 0.177333333333333 | 0.201 | 0.194666666666667 | -0.00633333333333302 | +0.017333333333334 |
| max peak RSS, bytes | 35061760 | 35987456 | 39268352 | +3280896 | +4206592 |

This is another evidence cycle, not a recall-gain cycle. The main result is a
negative discriminator: pair placement at `4..8` bp anchors is widespread across
both selected and rejected rows, so using it directly would likely admit the
same short-anchor artifacts that Cycle 70 removed. The next cycle should pivot
from generic pair support to a stronger partial-to-full signal: same-component
partial-container relation, multiple independent long-anchor pair/read support,
or a stitch/extend step that requires measurable conversion of a known partial
container toward a specific transcript end.

## Cycle 72 Performance Snapshot

Cycle 72 joins source read-terminal context into the support-rejected stitch
diagnostics. `bench/stitch_support_rejected_replay.py` now accepts
`--source-context` and annotates each stitch candidate by `candidate_id` with
the source candidate's truth/debug class, boundary-container counts,
same-component containment/shared fractions, and path-relation labels.
`bench/compare.py` exposes
`--mintx-component-read-terminal-support-rejected-stitch-source-context auto`,
and both panel runners forward the same option. This is deliberately a
diagnostic cycle: the accepted stitch selection remains the Cycle 71 gate.

The key result is a useful narrowing of the partial-to-full search space. All
`92` Cycle 72 stitch candidate rows join to truth-supported source candidates,
and the two selected stitches remain truth-supported, but none of those rows
has boundary-container evidence or same-component shared/contained evidence.
So the current safe support-rejected stitch path is not yet the desired
partial-container completion mechanism. A broader source-context probe that
lowered source coverage and allowed more source novel k-mers selected `9`
stitches and raised aggregate k-mer recall by `+0.000658885220829`, but it also
dropped partial interval recall by `-0.00111111111111106`, reduced mean
transcript coverage by `-0.00080065832504`, lowered k-mer precision to
`0.999173075363071`, and introduced `3` novel-kmer uncontained contigs. That
probe is rejected and should not be promoted.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-supportrejected-stitch2-sourcecontext-cycle72/`. The
machine-readable table is
`work/degraded-recall-supportrejected-stitch2-sourcecontext-cycle72/cycle72_performance_summary.tsv`.
Cycle 62 is the 10-cycle baseline and Cycle 71 is the previous cycle.

| metric | Cycle 62 baseline | Cycle 71 previous | Cycle 72 current | delta Cycle 72 vs Cycle 71 | delta Cycle 72 vs Cycle 62 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.582222222222222 | 0.637777777777778 | 0.637777777777778 | 0 | +0.055555555555556 |
| interval-covered transcripts | 525 | 575 | 575 | 0 | +50 |
| interval-covered 25 recall | 0.244444444444444 | 0.255555555555556 | 0.255555555555556 | 0 | +0.011111111111112 |
| interval-covered 50 recall | 0.0533333333333333 | 0.0566666666666667 | 0.0566666666666667 | 0 | +0.0033333333333334 |
| interval-covered 75 recall | 0.00666666666666667 | 0.00777777777777778 | 0.00777777777777778 | 0 | +0.00111111111111111 |
| mean transcript coverage | 0.149673829018583 | 0.159992708082545 | 0.159992708082545 | 0 | +0.010318879063962 |
| k-mer recall | 0.0794747580958103 | 0.0863867940739021 | 0.0863867940739021 | 0 | +0.0069120359780918 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 380 | 449 | 449 | 0 | +69 |
| assembly bases | 80038 | 87973 | 87973 | 0 | +7935 |
| support-rejected replay selected rows | n/a | 8 | 8 | 0 | n/a |
| support-rejected replay added bases | n/a | 44 | 44 | 0 | n/a |
| support-rejected stitch rows | n/a | 2 | 2 | 0 | n/a |
| support-rejected stitch added bases | n/a | 239 | 239 | 0 | n/a |
| stitch candidate report rows | n/a | 92 | 92 | 0 | n/a |
| stitch candidate report selected rows | n/a | 2 | 2 | 0 | n/a |
| selected source-context truth-supported rows | n/a | n/a | 2 | n/a | n/a |
| selected source-context truth-uncontained rows | n/a | n/a | 0 | n/a | n/a |
| selected source-context boundary rows | n/a | n/a | 0 | n/a | n/a |
| selected source-context same-component shared rows | n/a | n/a | 0 | n/a | n/a |
| candidate source-context truth-supported rows | n/a | n/a | 92 | n/a | n/a |
| candidate source-context truth-uncontained rows | n/a | n/a | 0 | n/a | n/a |
| candidate source-context boundary rows | n/a | n/a | 0 | n/a | n/a |
| candidate source-context same-component shared rows | n/a | n/a | 0 | n/a | n/a |
| report min_len | 124 | 116 | 116 | 0 | -8 |
| mean wall time, seconds | 0.182666666666667 | 0.194666666666667 | 0.189666666666667 | -0.00499999999999998 | +0.00700000000000001 |
| max peak RSS, bytes | 35078144 | 39268352 | 33075200 | -6193152 | -2002944 |

This cycle confirms that the remaining high-confidence stitch candidates are
not enough for the full-recall jump. The next cycle should move earlier than
the exact-overlap stitch selector: generate or replay candidates specifically
from same-component shared partials, then require source-context evidence before
any low-coverage/longer-extension support-rejected replay is allowed to reach
the stitch stage.

## Cycle 73 Performance Snapshot

Cycle 73 adds source-context gates to the support-rejected replay path without
changing the accepted default. `bench/replay_read_terminal_support_rejected.py`
can now require same-component contains/contained counts or same-component
shared-fraction evidence before a replay candidate is eligible, and
`bench/compare.py`, `bench/run_real_panel.py`, and
`bench/run_real_read_panel.py` forward those gates. The default values are zero,
so the accepted Cycle 73 run is an intentional no-regression baseline for the
new partial-to-full controls.

The strict same-component probe is useful but not promotable. With a broader
low-coverage replay ceiling plus `min max same-component shared fraction=0.45`
and `min terminal same-component shared fraction=0.005`, the panel selected
`0` replay rows and `0` stitches. It stayed safe (`k-mer precision=1`,
`novel-kmer uncontained contigs=0`) but removed the two Cycle 72 safe stitches,
lowering aggregate k-mer recall by `-0.0000887617395935` and mean transcript
coverage by `-0.000105074006937`. In other words, a simple shared-fraction gate
is too narrow; the next conversion step needs to target known partial containers
and preserve the existing safe stitch fallback.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-sharedcontext-gates-default-cycle73/`. The
machine-readable table is
`work/degraded-recall-sharedcontext-gates-default-cycle73/cycle73_performance_summary.tsv`.
Cycle 63 is the 10-cycle baseline and Cycle 72 is the previous cycle.

| metric | Cycle 63 baseline | Cycle 72 previous | Cycle 73 current | delta Cycle 73 vs Cycle 72 | delta Cycle 73 vs Cycle 63 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.613333333333333 | 0.637777777777778 | 0.637777777777778 | 0 | +0.024444444444445 |
| interval-covered transcripts | 553 | 575 | 575 | 0 | +22 |
| interval-covered 25 recall | 0.253333333333333 | 0.255555555555556 | 0.255555555555556 | 0 | +0.002222222222223 |
| interval-covered 50 recall | 0.0555555555555556 | 0.0566666666666667 | 0.0566666666666667 | 0 | +0.0011111111111111 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.154345926203864 | 0.159992708082545 | 0.159992708082545 | 0 | +0.005646781878681 |
| k-mer recall | 0.0826701807211778 | 0.0863867940739021 | 0.0863867940739021 | 0 | +0.0037166133527243 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 412 | 449 | 449 | 0 | +37 |
| assembly bases | 83614 | 87973 | 87973 | 0 | +4359 |
| support-rejected replay selected rows | n/a | 8 | 8 | 0 | n/a |
| support-rejected replay added bases | n/a | 44 | 44 | 0 | n/a |
| replay selected same-component shared rows | n/a | n/a | 0 | n/a | n/a |
| support-rejected stitch rows | n/a | 2 | 2 | 0 | n/a |
| support-rejected stitch added bases | n/a | 239 | 239 | 0 | n/a |
| stitch candidate report rows | n/a | 92 | 92 | 0 | n/a |
| stitch candidate report selected rows | n/a | 2 | 2 | 0 | n/a |
| candidate source-context truth-supported rows | n/a | 92 | 92 | 0 | n/a |
| candidate source-context boundary rows | n/a | 0 | 0 | 0 | n/a |
| candidate source-context same-component shared rows | n/a | 0 | 0 | 0 | n/a |
| report min_len | 120 | 116 | 116 | 0 | -4 |
| mean wall time, seconds | 0.174333333333333 | 0.189666666666667 | 0.196666666666667 | +0.007 | +0.022333333333334 |
| max peak RSS, bytes | 41885696 | 33075200 | 38105088 | +5029888 | -3780608 |

Cycle 73 does not improve headline recall, and that is the point of recording
it plainly. It establishes the controllable gate needed for the real
partial-to-full conversion work: join partial containers to candidate terminal
extensions before replay, require the candidate to reduce a known terminal or
internal gap, then let strict delta decide whether the resulting stitch is a
true promotion instead of another short safe extension.

## Cycle 74 Performance Snapshot

Cycle 74 makes the support-rejected replay gate more target-aware while keeping
the accepted assembly setting unchanged. The replayer now has a secondary
same-component rescue class: primary safe rows still use the exact Cycle 73
filters, while rows that fail those filters can be admitted only through a
separate same-component shared/terminal-shared gate. Shorter
`candidate_sequence`-derived added bases are allowed only for those rescue rows,
so the existing high-confidence fallback path is not silently broadened.
`bench/compare.py` and both panel runners forward the new rescue knobs.

The rescue probe selected one new same-component rescue row on seed 3
(`mintx_rt10`, `14` actual added bases from a `26` bp trimmed extension). It
preserved k-mer precision `1` and novel-kmer uncontained contigs `0`, and raised
aggregate k-mer recall by only `+0.0000022759420409` versus Cycle 73. However,
it lowered mean transcript coverage by `-0.001270530009205`, worsened the
replay delta's interval-50 count on seed 3, and increased terminal/largest gap
summaries for affected transcripts. That probe is rejected. The accepted Cycle
74 row leaves rescue disabled and is a no-regression baseline for the new gate.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-samecomponent-rescue-default-cycle74/`. The
machine-readable table is
`work/degraded-recall-samecomponent-rescue-default-cycle74/cycle74_performance_summary.tsv`.
Cycle 64 is the 10-cycle baseline and Cycle 73 is the previous cycle.

| metric | Cycle 64 baseline | Cycle 73 previous | Cycle 74 current | delta Cycle 74 vs Cycle 73 | delta Cycle 74 vs Cycle 64 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.623333333333333 | 0.637777777777778 | 0.637777777777778 | 0 | +0.014444444444445 |
| interval-covered transcripts | 562 | 575 | 575 | 0 | +13 |
| interval-covered 25 recall | 0.254444444444444 | 0.255555555555556 | 0.255555555555556 | 0 | +0.001111111111112 |
| interval-covered 50 recall | 0.0555555555555556 | 0.0566666666666667 | 0.0566666666666667 | 0 | +0.0011111111111111 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.156710002281452 | 0.159992708082545 | 0.159992708082545 | 0 | +0.003282705801093 |
| k-mer recall | 0.0841506810187572 | 0.0863867940739021 | 0.0863867940739021 | 0 | +0.0022361130551449 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 427 | 449 | 449 | 0 | +22 |
| assembly bases | 85275 | 87973 | 87973 | 0 | +2698 |
| support-rejected replay selected rows | n/a | 8 | 8 | 0 | n/a |
| support-rejected replay added bases | n/a | 44 | 44 | 0 | n/a |
| rescue replay selected rows | n/a | n/a | 0 | n/a | n/a |
| shorter-added rescue rows | n/a | n/a | 0 | n/a | n/a |
| support-rejected stitch rows | n/a | 2 | 2 | 0 | n/a |
| support-rejected stitch added bases | n/a | 239 | 239 | 0 | n/a |
| stitch candidate report rows | n/a | 92 | 92 | 0 | n/a |
| stitch candidate report selected rows | n/a | 2 | 2 | 0 | n/a |
| candidate source-context truth-supported rows | n/a | 92 | 92 | 0 | n/a |
| candidate source-context boundary rows | n/a | 0 | 0 | 0 | n/a |
| candidate source-context same-component shared rows | n/a | 0 | 0 | 0 | n/a |
| report min_len | 118 | 116 | 116 | 0 | -2 |
| mean wall time, seconds | 0.184 | 0.196666666666667 | 0.190666666666667 | -0.006 | +0.006666666666667 |
| max peak RSS, bytes | 33771520 | 38105088 | 34660352 | -3444736 | +888832 |

The important result is that same-component terminal sharing alone is still not
enough to promote a partial-to-full conversion. The next cycle should join the
rescue candidate to replay-delta or recall-failure opportunity evidence before
promotion: require nonnegative interval-50/75 movement, no terminal/largest-gap
worsening, and preferably a measured reduction in a known terminal/internal gap
instead of accepting a row just because it shares same-component sequence.

## Cycle 75 Performance Snapshot

Cycle 75 moves the support-rejected replay path closer to the actual
partial-to-full conversion problem without changing the accepted assembly
behavior. `bench/summarize_support_rejected_replay_deltas.py` now classifies
baseline hit-partial transcripts into completion buckets and reports
target-specific interval, k-mer, terminal-gap, recovered/full, bucket, and
uncovered-base deltas. `bench/summarize_support_rejected_replay_panel.py` carries
those fields through per-run and aggregate recommendation TSVs, with optional
target-aware gates such as minimum target terminal-gap improvements and maximum
target terminal-gap worsenings.

The accepted Cycle 75 row keeps the Cycle 74 default/replay/stitch setting. As
expected for a diagnostic-only implementation, headline metrics are flat versus
Cycle 74. The new evidence is that the current safe replay/stitch fallback is
not random noise: across the three Arabidopsis degraded seeds it improves
interval/k-mer coverage on `39` known hit-partial targets, reduces terminal gap
on `28`, worsens terminal gap on `0`, and reduces target uncovered bases by
`250`. However, it resolves `0` completion buckets, so it is still not
converting partials into full/contained transcripts. The next mutating cycle
should use these target columns to accept broader bridge/extend/stitch rescue
rows only when they reduce a measured target gap and ideally shrink a completion
bucket.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-target-delta-cycle75/`. The machine-readable table is
`work/degraded-recall-target-delta-cycle75/cycle75_performance_summary.tsv`.
Cycle 65 is the 10-cycle baseline and Cycle 74 is the previous cycle.

| metric | Cycle 65 baseline | Cycle 74 previous | Cycle 75 current | delta Cycle 75 vs Cycle 74 | delta Cycle 75 vs Cycle 65 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.255555555555556 | 0.255555555555556 | 0 | 0 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0566666666666667 | 0.0566666666666667 | 0 | 0 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.159887634075608 | 0.159992708082545 | 0.159992708082545 | 0 | +0.000105074006937 |
| k-mer recall | 0.0862980323343086 | 0.0863867940739021 | 0.0863867940739021 | 0 | +0.0000887617395935 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-kmer-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 449 | 449 | 449 | 0 | 0 |
| assembly bases | 87690 | 87973 | 87973 | 0 | +283 |
| support-rejected replay selected rows | n/a | 8 | 8 | 0 | n/a |
| support-rejected replay added bases | n/a | 44 | 44 | 0 | n/a |
| replay k-mer-improved transcripts | n/a | 45 | 45 | 0 | n/a |
| replay interval-improved transcripts | n/a | 39 | 39 | 0 | n/a |
| replay interval-worsened transcripts | n/a | 0 | 0 | 0 | n/a |
| target hit-partial transcripts | n/a | 574 | 574 | 0 | n/a |
| target changed transcripts | n/a | 44 | 44 | 0 | n/a |
| target interval-improved transcripts | n/a | 39 | 39 | 0 | n/a |
| target interval-worsened transcripts | n/a | 0 | 0 | 0 | n/a |
| target terminal-gap-improved transcripts | n/a | 28 | 28 | 0 | n/a |
| target terminal-gap-worsened transcripts | n/a | 0 | 0 | 0 | n/a |
| target completion buckets resolved | n/a | 0 | 0 | 0 | n/a |
| target uncovered-bases delta | n/a | -250 | -250 | 0 | n/a |
| completion extend transcripts delta | n/a | 0 | 0 | 0 | n/a |
| completion stitch/bridge transcripts delta | n/a | 0 | 0 | 0 | n/a |
| completion terminal-gap bases delta | n/a | -184 | -184 | 0 | n/a |
| completion uncovered-bases delta | n/a | -250 | -250 | 0 | n/a |
| support-rejected stitch rows | n/a | 2 | 2 | 0 | n/a |
| support-rejected stitch added bases | n/a | 239 | 239 | 0 | n/a |
| stitch candidate report rows | n/a | 92 | 92 | 0 | n/a |
| candidate source-context truth-supported rows | n/a | 92 | 92 | 0 | n/a |
| candidate source-context boundary rows | n/a | 0 | 0 | 0 | n/a |
| candidate source-context same-component shared rows | n/a | 0 | 0 | 0 | n/a |
| report min_len | 116 | 116 | 116 | 0 | 0 |
| mean wall time, seconds | 0.173666666666667 | 0.190666666666667 | 0.2 | +0.009333333333333 | +0.026333333333333 |
| max peak RSS, bytes | 40710144 | 34660352 | 36089856 | +1429504 | -4620288 |

The target-aware aggregate replay recommendation in
`work/degraded-recall-target-delta-cycle75/readterm_support_rejected_replay_target_aggregate.tsv`
passes the new target gate (`28` target terminal-gap improvements and `0`
worsenings). That should not be interpreted as a full-recall improvement; it is
the worklist for the next cycle. The missing piece is a promotion rule that
turns those safe gap reductions into bucket resolution or full/contained
recovery.

## Cycle 76 Performance Snapshot

Cycle 76 connects the target-aware partial-completion signal to the standard
replay recommendation path. `bench/summarize_support_rejected_replay_panel.py`
now includes target terminal-gap improvement, target terminal-gap non-worsening,
and target interval non-worsening in its default `candidate_delta_gate` and
`required_summary_sum_delta`, so emitted variant plans carry those conditions
into strict-delta replay without hand-copying extra gates. Both
`bench/run_real_panel.py` and `bench/run_real_read_panel.py` now forward explicit
target thresholds for the same support-rejected replay recommendation step.

The target-gated aggregate in
`work/degraded-recall-target-gates-cycle76/` recommends the existing safe suffix
replay only after requiring `28` target terminal-gap improvements and `0`
worsenings. Because this is a handoff/gating cycle rather than an assembler
mutation, headline assembly metrics are intentionally flat versus Cycle 75. The
important change is that the next broader rescue replay will be filtered by
measured target-gap movement by default.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-target-gates-cycle76/`. The machine-readable table is
`work/degraded-recall-target-gates-cycle76/cycle76_performance_summary.tsv`.
Cycle 66 is the 10-cycle baseline and Cycle 75 is the previous cycle.

| metric | Cycle 66 baseline | Cycle 75 previous | Cycle 76 current | delta Cycle 76 vs Cycle 75 | delta Cycle 76 vs Cycle 66 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.255555555555556 | 0.255555555555556 | 0 | 0 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0566666666666667 | 0.0566666666666667 | 0 | 0 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.159992708082545 | 0.159992708082545 | 0.159992708082545 | 0 | 0 |
| k-mer recall | 0.0863481030592075 | 0.0863867940739021 | 0.0863867940739021 | 0 | +0.0000386910146946 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 449 | 449 | 449 | 0 | 0 |
| assembly bases | 87734 | 87973 | 87973 | 0 | +239 |
| support-rejected replay selected rows | 8 | 8 | 8 | 0 | 0 |
| support-rejected replay added bases | 44 | 44 | 44 | 0 | 0 |
| replay k-mer-improved transcripts | 45 | 45 | 45 | 0 | 0 |
| replay interval-improved transcripts | 39 | 39 | 39 | 0 | 0 |
| replay interval-worsened transcripts | 0 | 0 | 0 | 0 | 0 |
| target terminal-gap-improved transcripts | n/a | 28 | 28 | 0 | n/a |
| target terminal-gap-worsened transcripts | n/a | 0 | 0 | 0 | n/a |
| target uncovered-bases delta | n/a | -250 | -250 | 0 | n/a |
| target completion buckets resolved | n/a | 0 | 0 | 0 | n/a |
| target-gated recommendation | n/a | n/a | true | n/a | n/a |
| support-rejected stitch rows | n/a | 2 | 2 | 0 | n/a |
| support-rejected stitch added bases | n/a | 239 | 239 | 0 | n/a |
| stitch candidate report rows | n/a | 92 | 92 | 0 | n/a |
| candidate source-context truth-supported rows | n/a | 92 | 92 | 0 | n/a |
| candidate source-context boundary rows | n/a | 0 | 0 | 0 | n/a |
| candidate source-context same-component shared rows | n/a | 0 | 0 | 0 | n/a |
| report min_len | 116 | 116 | 116 | 0 | 0 |
| mean wall time, seconds | 0.200666666666667 | 0.2 | 0.2 | 0 | -0.000666666666667 |
| max peak RSS, bytes | 38092800 | 36089856 | 36089856 | 0 | -2002944 |

The gate handoff is now ready for the next actual mutating cycle: broaden the
rescue/stitch candidate class, then require the emitted strict-delta row to
retain precision/uncontained safety while reducing a target gap and, preferably,
moving at least one transcript out of a completion bucket.

## Cycle 77 Performance Snapshot

Cycle 77 keeps the accepted assembly behavior unchanged, but advances the
partial-to-full conversion path by making target-gated same-component rescue
probes reproducible and auditable. `bench/summarize_support_rejected_replay_panel.py`
now preserves replay calibration knobs in emitted compare args and can append
probe-only compare suffixes to variant-plan rows. Both real-panel runners
forward the new suffix option, so a broader rescue can be handed off without
rewriting the recommendation evidence.

The broad same-component probe (`terminal_same_component_shared_fraction >=
0.005`) selected one additional rescue row across the three Arabidopsis degraded
seeds, but the target gate rejected it: target interval-worsened transcripts
rose to `3`, target terminal-gap-worsened transcripts rose to `1`, target
uncovered bases worsened by `+1580`, and mean transcript coverage delta was
`-0.00349636800681`. A tighter terminal02 probe (`>= 0.02`) passed the target
gate, but selected no extra same-component rescue rows, so it is safe but not a
recall gain.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-target-rescue-plan-cycle77/`. The machine-readable table
is `work/degraded-recall-target-rescue-plan-cycle77/cycle77_performance_summary.tsv`.
Cycle 67 is the 10-cycle baseline and Cycle 76 is the previous cycle.

| metric | Cycle 67 baseline | Cycle 76 previous | Cycle 77 current | delta Cycle 77 vs Cycle 76 | delta Cycle 77 vs Cycle 67 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.255555555555556 | 0.255555555555556 | 0 | 0 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0566666666666667 | 0.0566666666666667 | 0 | 0 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.159992708082545 | 0.159992708082545 | 0.159992708082545 | 0 | 0 |
| k-mer recall | 0.0863640346534935 | 0.0863867940739021 | 0.0863867940739021 | 0 | +0.0000227594204086 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 449 | 449 | 449 | 0 | 0 |
| assembly bases | 87844 | 87973 | 87973 | 0 | +129 |
| support-rejected replay selected rows | 8 | 8 | 8 | 0 | 0 |
| support-rejected replay added bases | 44 | 44 | 44 | 0 | 0 |
| replay k-mer-improved transcripts | 45 | 45 | 45 | 0 | 0 |
| replay interval-improved transcripts | 39 | 39 | 39 | 0 | 0 |
| replay interval-worsened transcripts | 0 | 0 | 0 | 0 | 0 |
| target terminal-gap-improved transcripts | n/a | 28 | 28 | 0 | n/a |
| target terminal-gap-worsened transcripts | n/a | 0 | 0 | 0 | n/a |
| target uncovered-bases delta | n/a | -250 | -250 | 0 | n/a |
| target completion buckets resolved | n/a | 0 | 0 | 0 | n/a |
| broad same-component probe recommended | n/a | n/a | false | n/a | n/a |
| broad probe selected rows | n/a | n/a | 9 | n/a | n/a |
| broad probe same-component rescue rows | n/a | n/a | 1 | n/a | n/a |
| broad probe target interval-worsened transcripts | n/a | n/a | 3 | n/a | n/a |
| broad probe target terminal-gap-worsened transcripts | n/a | n/a | 1 | n/a | n/a |
| broad probe target uncovered-bases delta | n/a | n/a | +1580 | n/a | n/a |
| terminal02 probe recommended | n/a | n/a | true | n/a | n/a |
| terminal02 same-component rescue rows | n/a | n/a | 0 | n/a | n/a |
| mean wall time, seconds | 0.201666666666667 | 0.2 | 0.2 | 0 | -0.001666666666667 |
| max peak RSS, bytes | 37761024 | 36089856 | 36089856 | 0 | -1671168 |

## Cycle 78 Performance Snapshot

Cycle 78 adds explicit path-relation evidence gates for secondary
same-component support-rejected replay rescue. The new replayer controls require
candidate max-shared and/or terminal-shared same-component relations to fall in
an allowed relation set, and the compare/panel/variant-plan handoff preserves
those controls. This is a safety mutation rather than a recall-improving
promotion: the gate prevents the Cycle 77 unsafe rescue row from entering the
probe, but it does not yet identify a new full/contained conversion.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-pathrelation-rescue-cycle78/`. The machine-readable table
is `work/degraded-recall-pathrelation-rescue-cycle78/cycle78_performance_summary.tsv`.
Cycle 68 is the 10-cycle baseline and Cycle 77 is the previous cycle.

| metric | Cycle 68 baseline | Cycle 77 previous | Cycle 78 current | delta Cycle 78 vs Cycle 77 | delta Cycle 78 vs Cycle 68 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.255555555555556 | 0.255555555555556 | 0 | 0 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0566666666666667 | 0.0566666666666667 | 0 | 0 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.159992708082545 | 0.159992708082545 | 0.159992708082545 | 0 | 0 |
| k-mer recall | 0.0863640346534935 | 0.0863867940739021 | 0.0863867940739021 | 0 | +0.0000227594204086 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 449 | 449 | 449 | 0 | 0 |
| assembly bases | 87844 | 87973 | 87973 | 0 | +129 |
| support-rejected replay selected rows | 8 | 8 | 8 | 0 | 0 |
| support-rejected replay added bases | 44 | 44 | 44 | 0 | 0 |
| replay k-mer-improved transcripts | 45 | 45 | 45 | 0 | 0 |
| replay interval-improved transcripts | 39 | 39 | 39 | 0 | 0 |
| replay interval-worsened transcripts | 0 | 0 | 0 | 0 | 0 |
| target terminal-gap-improved transcripts | n/a | 28 | 28 | 0 | n/a |
| target terminal-gap-worsened transcripts | n/a | 0 | 0 | 0 | n/a |
| target uncovered-bases delta | n/a | -250 | -250 | 0 | n/a |
| target completion buckets resolved | n/a | 0 | 0 | 0 | n/a |
| Cycle 77 broad probe recommended | n/a | false | false | 0 | n/a |
| Cycle 77 broad probe same-component rows | n/a | 1 | 1 | 0 | n/a |
| Cycle 77 broad probe target interval-worsened | n/a | 3 | 3 | 0 | n/a |
| Cycle 77 broad probe target terminal-gap-worsened | n/a | 1 | 1 | 0 | n/a |
| Cycle 78 path-relation probe recommended | n/a | n/a | true | n/a | n/a |
| path-relation probe selected rows | n/a | n/a | 8 | n/a | n/a |
| path-relation probe same-component rescue rows | n/a | n/a | 0 | n/a | n/a |
| path-relation probe target interval-worsened | n/a | n/a | 0 | n/a | n/a |
| path-relation probe target terminal-gap-worsened | n/a | n/a | 0 | n/a | n/a |
| path-relation probe rejected max-path rows | n/a | n/a | 6 | n/a | n/a |
| mean wall time, seconds | 0.209333333333333 | 0.2 | 0.2 | 0 | -0.009333333333333 |
| max peak RSS, bytes | 38215680 | 36089856 | 36089856 | 0 | -2125824 |

## Cycle 79 Performance Snapshot

Cycle 79 adds the rejected-candidate worklist needed for the next real
partial-to-full conversion primitive. The accepted assembly behavior is
unchanged from Cycle 78, but every support-rejected replay run can now emit a
`.rejected.tsv` sidecar through
`bench/replay_read_terminal_support_rejected.py --rejected-out`;
`bench/compare.py` writes that sidecar automatically and keeps the path in its
result row. The sidecar records the first rejection reason,
source/candidate sequence relation, path-relation evidence, coverage/support,
and truth-support diagnostics when available.

The Cycle 79 diagnostic reruns the Cycle 78 path-relation probe and then audits
the rejected sidecars. It finds `83` `sequence_relation` rejects, including
`80` truth-supported/contained rows and `73` truth-supported
`no_source_subsequence` rows. A direct terminal-overlap audit found `0`
truth-supported rows with >=20 bp exact source/candidate overlap, so the next
mutating step should be graph-path-anchor stitch/replace rather than a simple
prefix/suffix overlap merge.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-rejected-worklist-cycle79/`. The machine-readable table is
`work/degraded-recall-rejected-worklist-cycle79/cycle79_performance_summary.tsv`.
Cycle 69 is the 10-cycle baseline and Cycle 78 is the previous cycle.

| metric | Cycle 69 baseline | Cycle 78 previous | Cycle 79 current | delta Cycle 79 vs Cycle 78 | delta Cycle 79 vs Cycle 69 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.255555555555556 | 0.255555555555556 | 0 | 0 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0566666666666667 | 0.0566666666666667 | 0 | 0 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.159992708082545 | 0.159992708082545 | 0.159992708082545 | 0 | 0 |
| k-mer recall | 0.0863867940739021 | 0.0863867940739021 | 0.0863867940739021 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 449 | 449 | 449 | 0 | 0 |
| assembly bases | 87973 | 87973 | 87973 | 0 | 0 |
| support-rejected replay selected rows | 8 | 8 | 8 | 0 | 0 |
| support-rejected replay added bases | 44 | 44 | 44 | 0 | 0 |
| replay k-mer-improved transcripts | 45 | 45 | 45 | 0 | 0 |
| replay interval-improved transcripts | 39 | 39 | 39 | 0 | 0 |
| replay interval-worsened transcripts | 0 | 0 | 0 | 0 | 0 |
| target terminal-gap-improved transcripts | n/a | 28 | 28 | 0 | n/a |
| target terminal-gap-worsened transcripts | n/a | 0 | 0 | 0 | n/a |
| target interval-worsened transcripts | n/a | 0 | 0 | 0 | n/a |
| target uncovered-bases delta | n/a | -250 | -250 | 0 | n/a |
| target completion buckets resolved | n/a | 0 | 0 | 0 | n/a |
| path-relation probe recommended | n/a | true | true | 0 | n/a |
| path-relation probe selected rows | n/a | 8 | 8 | 0 | n/a |
| path-relation probe same-component rescue rows | n/a | 0 | 0 | 0 | n/a |
| path-relation probe rejected max-path rows | n/a | 6 | 6 | 0 | n/a |
| rejected worklist rows | n/a | n/a | 1342 | n/a | n/a |
| rejected `sequence_relation` rows | n/a | n/a | 83 | n/a | n/a |
| rejected truth-supported `sequence_relation` rows | n/a | n/a | 80 | n/a | n/a |
| rejected truth-contained `sequence_relation` rows | n/a | n/a | 80 | n/a | n/a |
| rejected no-source-subsequence rows | n/a | n/a | 76 | n/a | n/a |
| rejected truth-supported no-source-subsequence rows | n/a | n/a | 73 | n/a | n/a |
| path-relation-safe truth-supported reject rows | n/a | n/a | 5 | n/a | n/a |
| terminal-overlap >=20 bp truth-supported rows | n/a | n/a | 0 | n/a | n/a |
| mean wall time, seconds | 0.210333333333333 | 0.2 | 0.2 | 0 | -0.010333333333333 |
| max peak RSS, bytes | 37015552 | 36089856 | 36089856 | 0 | -925696 |

## Cycle 80 Performance Snapshot

Cycle 80 adds a conservative graph-path-anchor append primitive for the Cycle 79
no-source-subsequence worklist. `bench/replay_read_terminal_support_rejected.py`
now supports `--same-component-rescue-append-no-source-subsequence`: when a row
passes the secondary same-component rescue gates but its candidate sequence does
not contain the source sequence, the replayer can append that candidate as an
extra path-anchor contig instead of modifying the source. `bench/compare.py`
forwards the option, and both real-panel runners plus the replay recommendation
aggregator preserve it in emitted compare args.

The first loose append probe increased k-mer recall but admitted one
truth-supported uncontained contig. The accepted Cycle 80 probe therefore keeps
the path-relation gates from Cycle 78 and adds
`--min-source-bridge-support-sum 4`. This selects two append candidates
(`679` bases) across the three degraded Arabidopsis seeds, keeps precision and
uncontained safety, and moves k-mer/coverage plus target-gap deltas. It is still
not a full/contained recall gain; the next step is to convert these safe
appended fragments into true graph-path-anchor stitches.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-pathanchor-append-cycle80/`. The machine-readable table is
`work/degraded-recall-pathanchor-append-cycle80/cycle80_performance_summary.tsv`.
Cycle 70 is the 10-cycle baseline and Cycle 79 is the previous cycle.

| metric | Cycle 70 baseline | Cycle 79 previous | Cycle 80 current | delta Cycle 80 vs Cycle 79 | delta Cycle 80 vs Cycle 70 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.255555555555556 | 0.255555555555556 | 0 | 0 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0566666666666667 | 0.0566666666666667 | 0 | 0 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.159992708082545 | 0.159992708082545 | 0.160010698316418 | +0.000017990233873 | +0.000017990233873 |
| k-mer recall | 0.0863867940739021 | 0.0863867940739021 | 0.0864106914653311 | +0.000023897391429 | +0.000023897391429 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 449 | 449 | 451 | +2 | +2 |
| assembly bases | 87973 | 87973 | 88652 | +679 | +679 |
| support-rejected replay selected rows | 8 | 8 | 8 | 0 | 0 |
| support-rejected replay added bases | 44 | 44 | 44 | 0 | 0 |
| path-anchor append selected rows | n/a | n/a | 2 | n/a | n/a |
| path-anchor append bases | n/a | n/a | 679 | n/a | n/a |
| path-anchor append min source bridge support sum | n/a | n/a | 4 | n/a | n/a |
| target terminal-gap-improved transcripts | n/a | 28 | 29 | +1 | n/a |
| target terminal-gap-worsened transcripts | n/a | 0 | 0 | 0 | n/a |
| target interval-worsened transcripts | n/a | 0 | 0 | 0 | n/a |
| target uncovered-bases delta | n/a | -250 | -271 | -21 | n/a |
| target completion buckets resolved | n/a | 0 | 0 | 0 | n/a |
| completion internal-gap bases delta | n/a | n/a | -66 | n/a | n/a |
| completion uncovered-bases delta | n/a | n/a | -271 | n/a | n/a |
| mean wall time, seconds | 0.201 | 0.2 | 0.2 | 0 | -0.001 |
| max peak RSS, bytes | 35987456 | 36089856 | 36089856 | 0 | +102400 |

## Cycle 81 Performance Snapshot

Cycle 81 keeps the Cycle 80 path-anchor append direction, but replaces the
coarse `--min-source-bridge-support-sum 4` filter with a more selective
same-component rescue OR gate. `bench/replay_read_terminal_support_rejected.py`
now supports
`--same-component-rescue-novel-kmer-bypass-min-source-bridge-support-sum`:
rows above the secondary rescue component-novel ceiling can still pass when
their source bridge support is strong enough. `bench/compare.py`, both real
panel runners, and `bench/summarize_support_rejected_replay_panel.py` preserve
the new option in compare args and variant-plan handoffs.

The direct partial-to-full stitch probes were not accepted. Exact source-target
overlap was zero for the Cycle 80 append rows; direct zero-overlap replacement
lost existing source hits, and joined-copy / N-gap joined-copy probes introduced
uncontained records. The accepted Cycle 81 probe therefore keeps source records
unchanged and appends only candidates passing
`same_component_rescue_max_component_introduced_novel_kmers <= 10` or
`source_bridge_support_sum >= 4`. This recovers the safe low-novel seed2
candidate filtered out by Cycle 80 while still rejecting the unsafe high-novel,
low-bridge seed3 candidate.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-pathanchor-or-bypass-cycle81/`. The machine-readable table
is
`work/degraded-recall-pathanchor-or-bypass-cycle81/cycle81_performance_summary.tsv`.
Cycle 71 is the 10-cycle baseline and Cycle 80 is the previous cycle.

| metric | Cycle 71 baseline | Cycle 80 previous | Cycle 81 current | delta Cycle 81 vs Cycle 80 | delta Cycle 81 vs Cycle 71 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.255555555555556 | 0.255555555555556 | 0 | 0 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0566666666666667 | 0.0566666666666667 | 0 | 0 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.159992708082545 | 0.160010698316418 | 0.160081878871973 | +0.000071180555555 | +0.000089170789428 |
| k-mer recall | 0.0863867940739021 | 0.0864106914653311 | 0.0864550723351279 | +0.000044380869797 | +0.000068278261226 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 449 | 451 | 452 | +1 | +3 |
| assembly bases | 87973 | 88652 | 88775 | +123 | +802 |
| support-rejected replay selected rows | 8 | 8 | 8 | 0 | 0 |
| support-rejected replay added bases | 44 | 44 | 44 | 0 | 0 |
| path-anchor append selected rows | n/a | 2 | 3 | +1 | n/a |
| path-anchor append bases | n/a | 679 | 802 | +123 | n/a |
| path-anchor append max component novel k-mers | n/a | n/a | 10 | n/a | n/a |
| path-anchor append novel bypass min source bridge sum | n/a | n/a | 4 | n/a | n/a |
| path-anchor append component-novel rejected rows | n/a | n/a | 2 | n/a | n/a |
| target interval-improved transcripts | n/a | 40 | 41 | +1 | n/a |
| target terminal-gap-improved transcripts | n/a | 29 | 29 | 0 | n/a |
| target terminal-gap-worsened transcripts | n/a | 0 | 0 | 0 | n/a |
| target interval-worsened transcripts | n/a | 0 | 0 | 0 | n/a |
| target uncovered-bases delta | n/a | -271 | -394 | -123 | n/a |
| target completion buckets resolved | n/a | 0 | 0 | 0 | n/a |
| completion internal-gap bases delta | n/a | -66 | -189 | -123 | n/a |
| completion uncovered-bases delta | n/a | -271 | -394 | -123 | n/a |
| mean wall time, seconds | 0.194666666666667 | 0.2 | 0.2 | 0 | +0.005333333333333 |
| max peak RSS, bytes | 39268352 | 36089856 | 36089856 | 0 | -3178496 |

## Cycle 82 Performance Snapshot

Cycle 82 moves the partial-to-full work from append-only diagnostics toward
true source extension by fixing stale replay source resolution. Post-stitch
component FASTAs can reorder or replace records, so candidate `record_idx`
values from the original component path table may point at the wrong source.
`bench/replay_read_terminal_support_rejected.py` now accepts
`--resolve-record-idx-by-path`, building a unique index from FASTA `path=`
headers and resolving replay sources from each row's `record_path` before
falling back to `record_idx`. The selected/rejected sidecars and summary now
report `original_record_idx`, `source_resolution`, and path-resolution counts.
`bench/compare.py`, both real panel runners, and
`bench/summarize_support_rejected_replay_panel.py` forward and preserve the new
flag.

The broad path-resolved source-extension probe improved aggregate k-mer recall
and mean transcript coverage, but it was not accepted because one seed1
isoform-specific target interval and terminal gap worsened. The accepted Cycle
82 gate therefore runs on top of the Cycle 81 `stitch_base` FASTA, resolves
sources by path, and tightens primary source-extension rows to
`--max-component-introduced-novel-kmers 5` while keeping the Cycle 81
same-component append bypass. This keeps path-resolved source patches that add
low-novel terminal sequence, preserves the three path-anchor append candidates,
and holds target interval/terminal-gap worsenings at zero.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-pathresolve-novel5-on-cycle81-stitchbase-cycle82/`. The
machine-readable table is
`work/degraded-recall-pathresolve-novel5-on-cycle81-stitchbase-cycle82/cycle82_performance_summary.tsv`.
Cycle 72 is the 10-cycle baseline and Cycle 81 is the previous cycle.

| metric | Cycle 72 baseline | Cycle 81 previous | Cycle 82 current | delta Cycle 82 vs Cycle 81 | delta Cycle 82 vs Cycle 72 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.255555555555556 | 0.255555555555556 | 0 | 0 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0566666666666667 | 0.0566666666666667 | 0 | 0 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.159992708082545 | 0.160081878871973 | 0.160186949893896 | +0.000105071021923 | +0.000194241811351 |
| k-mer recall | 0.0863867940739021 | 0.0864550723351279 | 0.0864994532049247 | +0.000044380869797 | +0.000112659131023 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 449 | 452 | 452 | 0 | +3 |
| assembly bases | 87973 | 88775 | 88814 | +39 | +841 |
| path-resolve selected rows | n/a | n/a | 17 | n/a | n/a |
| path-resolve applied source patches | n/a | n/a | 14 | n/a | n/a |
| path-resolve added bases | n/a | n/a | 841 | n/a | n/a |
| path-resolved selected rows | n/a | n/a | 15 | n/a | n/a |
| path-resolved changed-index rows | n/a | n/a | 15 | n/a | n/a |
| path-unresolved selected rows | n/a | n/a | 2 | n/a | n/a |
| path-anchor append selected rows | n/a | 3 | 3 | 0 | n/a |
| path-anchor append bases | n/a | 802 | 802 | 0 | n/a |
| incremental k-mer-improved transcripts | n/a | n/a | 42 | n/a | n/a |
| incremental interval-improved transcripts | n/a | n/a | 38 | n/a | n/a |
| incremental interval-worsened transcripts | n/a | n/a | 0 | n/a | n/a |
| incremental target terminal-gap-improved transcripts | n/a | n/a | 22 | n/a | n/a |
| incremental target terminal-gap-worsened transcripts | n/a | n/a | 0 | n/a | n/a |
| incremental target interval-worsened transcripts | n/a | n/a | 0 | n/a | n/a |
| incremental target uncovered-bases delta | n/a | n/a | -127 | n/a | n/a |
| incremental completion internal-gap bases delta | n/a | n/a | -65 | n/a | n/a |
| incremental completion uncovered-bases delta | n/a | n/a | -127 | n/a | n/a |

## Cycle 83 Performance Snapshot

Cycle 83 keeps the Cycle 82 path-resolved source lookup, but changes the next
partial-to-full primitive from source replacement to source-preserving extension
copies. The broad Cycle 82 path-resolved probe showed why this matters: a
suffix extension can be truth-supported for one isoform while making the
original shared fragment no longer contained in another isoform. The new
`--copy-source-extension-rows` mode in
`bench/replay_read_terminal_support_rejected.py` emits selected prefix/suffix
source-extension candidates as additional records instead of modifying the
source record. The summary reports copy rows, copied candidate bases, and
copy-added bases separately from true source patches. `bench/compare.py`, both
real panel runners, and `bench/summarize_support_rejected_replay_panel.py`
preserve the option in replay commands and recommendation handoffs.

The accepted Cycle 83 probe starts from the accepted Cycle 82 FASTA, widens the
primary component-novel ceiling back to `10`, and enables source-extension copy
mode. This recovers eight higher-novel terminal extension candidates as copies,
preserves the original partial fragments, and keeps target interval/terminal-gap
worsening at zero.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-sourcecopy-cycle83/`. The machine-readable table is
`work/degraded-recall-sourcecopy-cycle83/cycle83_performance_summary.tsv`.
Cycle 73 is the 10-cycle baseline and Cycle 82 is the previous cycle.

| metric | Cycle 73 baseline | Cycle 82 previous | Cycle 83 current | delta Cycle 83 vs Cycle 82 | delta Cycle 83 vs Cycle 73 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.255555555555556 | 0.256666666666667 | +0.001111111111111 | +0.001111111111111 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0566666666666667 | 0.0577777777777778 | +0.001111111111111 | +0.001111111111111 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.159992708082545 | 0.160186949893896 | 0.160279639499264 | +0.000092689605368 | +0.000286931416719 |
| k-mer recall | 0.0863867940739021 | 0.0864994532049247 | 0.0865654555241096 | +0.000066002319185 | +0.000178661450208 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 449 | 452 | 460 | +8 | +11 |
| assembly bases | 87973 | 88814 | 90940 | +2126 | +2967 |
| source-copy selected rows | n/a | n/a | 8 | n/a | n/a |
| source-copy emitted rows | n/a | n/a | 8 | n/a | n/a |
| source-copy emitted bases | n/a | n/a | 2126 | n/a | n/a |
| source-copy added bases | n/a | n/a | 66 | n/a | n/a |
| source-copy path-resolved rows | n/a | n/a | 8 | n/a | n/a |
| source-copy changed-index rows | n/a | n/a | 8 | n/a | n/a |
| incremental k-mer-improved transcripts | n/a | n/a | 18 | n/a | n/a |
| incremental interval-improved transcripts | n/a | n/a | 12 | n/a | n/a |
| incremental interval-worsened transcripts | n/a | n/a | 0 | n/a | n/a |
| incremental target interval-worsened transcripts | n/a | n/a | 0 | n/a | n/a |
| incremental target terminal-gap-worsened transcripts | n/a | n/a | 0 | n/a | n/a |
| incremental target uncovered-bases delta | n/a | n/a | -87 | n/a | n/a |

## Cycle 84 Performance Snapshot

Cycle 84 starts from the Cycle 83 source-preserving extension-copy FASTA and
uses those copy records as the source side of exact-overlap stitches. The new
`bench/stitch_support_rejected_replay.py --source-extension-copy-sources`
option resolves selected `copy_source_extension` rows to their emitted
`source_extension_copy_*` FASTA records, leaving the original source partial
unchanged. Stitch selected/candidate TSVs now include `source_record_kind`, and
the summary reports how many source-extension-copy rows were eligible,
candidate-producing, and stitched. `bench/compare.py`, `bench/run_real_panel.py`,
and `bench/run_real_read_panel.py` forward the new flag.

The accepted Cycle 84 probe uses `min_overlap=8` plus existing junction
read-support and oriented read-pair support guards. It selects two source-copy
stitches across the three Arabidopsis degraded seeds, both with read and pair
support, and adds 245 bases. This is an honest incremental bridge step rather
than the full/contained jump: full transcript recall, full/contained recall,
partial interval recall, and mean transcript coverage stay flat versus Cycle
83, while aggregate k-mer recall rises by `0.000018207536327`. The looser
`min_overlap=4` probe is rejected because it creates four uncontained contigs
and target interval/terminal-gap regressions.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-copy-source-stitch-cycle84/`. The machine-readable table
is
`work/degraded-recall-copy-source-stitch-cycle84/cycle84_performance_summary.tsv`.
Cycle 74 is the 10-cycle baseline and Cycle 83 is the previous cycle.

| metric | Cycle 74 baseline | Cycle 83 previous | Cycle 84 current | delta Cycle 84 vs Cycle 83 | delta Cycle 84 vs Cycle 74 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.256666666666667 | 0.256666666666667 | 0 | +0.001111111111111 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0577777777777778 | 0.0577777777777778 | 0 | +0.001111111111111 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.159992708082545 | 0.160279639499264 | 0.160279639499264 | 0 | +0.000286931416719 |
| k-mer recall | 0.0863867940739021 | 0.0865654555241096 | 0.0865836630604365 | +0.000018207536327 | +0.000196868986534 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 449 | 460 | 460 | 0 | +11 |
| assembly bases | 87973 | 90940 | 91185 | +245 | +3212 |
| source-copy selected rows | n/a | 8 | 8 | 0 | n/a |
| source-copy emitted rows | n/a | 8 | 8 | 0 | n/a |
| source-copy emitted bases | n/a | 2126 | 2126 | 0 | n/a |
| source-copy added bases | n/a | 66 | 66 | 0 | n/a |
| copy-source stitch candidate rows | n/a | n/a | 2 | n/a | n/a |
| copy-source stitched rows | n/a | n/a | 2 | n/a | n/a |
| copy-source stitch added bases | n/a | n/a | 245 | n/a | n/a |
| read-supported stitched rows | n/a | n/a | 2 | n/a | n/a |
| pair-supported stitched rows | n/a | n/a | 2 | n/a | n/a |
| stitch k-mer-improved transcripts | n/a | n/a | 6 | n/a | n/a |
| stitch interval-improved transcripts | n/a | n/a | 0 | n/a | n/a |
| stitch interval-worsened transcripts | n/a | n/a | 0 | n/a | n/a |
| stitch target interval-worsened transcripts | n/a | n/a | 0 | n/a | n/a |
| stitch target terminal-gap-worsened transcripts | n/a | n/a | 0 | n/a | n/a |
| stitch target uncovered-bases delta | n/a | n/a | 0 | n/a | n/a |

## Cycle 85 Performance Snapshot

Cycle 85 turns the rejected Cycle 84 loose short-overlap probe into a
truth-free safety guard for source-extension-copy stitches. The new
`bench/stitch_support_rejected_replay.py
--require-overlap-covers-source-extension` option applies only when
`--source-extension-copy-sources` resolves a selected replay row to an emitted
`source_extension_copy_*` record. It requires the exact target overlap to cover
the copied terminal extension length, so a stitch cannot be admitted just
because the original partial and a neighbor share a very short suffix. The
guard is forwarded by `bench/compare.py`, `bench/run_real_panel.py`, and
`bench/run_real_read_panel.py`.

The accepted Cycle 85 probe deliberately broadens the source-copy stitch search
to `min_overlap=4`, then lets the new guard reject the known unsafe cases. It
keeps the same two safe source-copy stitches and 245 added bases as Cycle 84,
while rejecting seven source-extension-overlap candidate report rows. Headline
full transcript recall, full/contained recall, partial interval recall, mean
transcript coverage, and k-mer recall are flat versus Cycle 84. This cycle is
therefore a selector/safety improvement rather than a measured recall gain:
the short-overlap search can now be widened without reopening the four unsafe
joins that produced uncontained contigs and target regressions.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-overlap-cover-cycle85/`. The machine-readable table is
`work/degraded-recall-overlap-cover-cycle85/cycle85_performance_summary.tsv`.
Cycle 75 is the 10-cycle baseline and Cycle 84 is the previous cycle.

| metric | Cycle 75 baseline | Cycle 84 previous | Cycle 85 current | delta Cycle 85 vs Cycle 84 | delta Cycle 85 vs Cycle 75 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.256666666666667 | 0.256666666666667 | 0 | +0.001111111111111 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0577777777777778 | 0.0577777777777778 | 0 | +0.001111111111111 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.159992708082545 | 0.160279639499264 | 0.160279639499264 | 0 | +0.000286931416719 |
| k-mer recall | 0.0863867940739021 | 0.0865836630604365 | 0.0865836630604365 | 0 | +0.000196868986534 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 449 | 460 | 460 | 0 | +11 |
| assembly bases | 87973 | 91185 | 91185 | 0 | +3212 |
| source-copy selected rows | n/a | 8 | 8 | 0 | n/a |
| copy-source stitch candidate rows | n/a | 2 | 2 | 0 | n/a |
| copy-source stitched rows | n/a | 2 | 2 | 0 | n/a |
| copy-source stitch added bases | n/a | 245 | 245 | 0 | n/a |
| source-extension-overlap rejected report rows | n/a | n/a | 7 | n/a | n/a |
| unsafe min_overlap=4 selected short-overlap rows rejected by guard | n/a | n/a | 4 | n/a | n/a |
| unsafe min_overlap=4 uncontained contigs avoided | n/a | n/a | 4 | n/a | n/a |
| unsafe min_overlap=4 target interval worsenings avoided | n/a | n/a | 8 | n/a | n/a |
| unsafe min_overlap=4 target terminal-gap worsenings avoided | n/a | n/a | 7 | n/a | n/a |
| stitch target interval-worsened transcripts | n/a | 0 | 0 | 0 | n/a |
| stitch target terminal-gap-worsened transcripts | n/a | 0 | 0 | 0 | n/a |

## Cycle 86 Performance Snapshot

Cycle 86 adds a truth-free consolidation/read-pair bridge score to the
source-extension-copy stitch selector. `bench/stitch_support_rejected_replay.py`
now reports whether a stitch newly contains its target partial, how many input
records are newly contained by the stitched sequence, how many of those are
extra non-target records, and a read/pair anchored bridge score:
`consolidated_records * min(junction_read_support, junction_pair_support)`.
The new opt-in gates are `--min-consolidated-records`,
`--min-consolidated-extra-records`, and
`--min-consolidated-read-pair-bridge-score`; `bench/compare.py`,
`bench/run_real_panel.py`, and `bench/run_real_read_panel.py` forward all three
options. Candidate reports now retain junction support even for rows rejected
by the Cycle 85 source-extension overlap-cover guard.

The accepted Cycle 86 probe keeps the Cycle 85 guard, broadens exact-overlap
search to `min_overlap=4`, requires each accepted stitch to consolidate at
least one existing record, and requires bridge score `>=12`. It keeps the same
two safe source-copy stitches and 245 added bases as Cycle 85. The two selected
joins consolidate their target partial records with bridge scores `26` and
`15`, but no candidate in this focused Arabidopsis panel consolidates an extra
non-target partial. Headline full transcript recall, full/contained recall,
partial interval recall, mean transcript coverage, and k-mer recall are
therefore flat versus Cycle 85. The value of this cycle is not a recall jump;
it gives the next broader mate-union/boundary-join replay a measurable
truth-free bridge/consolidation gate instead of relying only on short exact
overlap plus read-pair support.

Arabidopsis degraded three-seed focused panel:
`work/degraded-recall-consolidated-bridge-cycle86/`. The machine-readable table
is
`work/degraded-recall-consolidated-bridge-cycle86/cycle86_performance_summary.tsv`.
Cycle 76 is the 10-cycle baseline and Cycle 85 is the previous cycle.

| metric | Cycle 76 baseline | Cycle 85 previous | Cycle 86 current | delta Cycle 86 vs Cycle 85 | delta Cycle 86 vs Cycle 76 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.256666666666667 | 0.256666666666667 | 0 | +0.001111111111111 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0577777777777778 | 0.0577777777777778 | 0 | +0.001111111111111 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.159992708082545 | 0.160279639499264 | 0.160279639499264 | 0 | +0.000286931416719 |
| k-mer recall | 0.0863867940739021 | 0.0865836630604365 | 0.0865836630604365 | 0 | +0.000196868986534 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 449 | 460 | 460 | 0 | +11 |
| assembly bases | 87973 | 91185 | 91185 | 0 | +3212 |
| copy-source stitched rows | 0 | 2 | 2 | 0 | +2 |
| copy-source stitch added bases | n/a | 245 | 245 | 0 | n/a |
| source-extension-overlap rejected report rows | n/a | 7 | 7 | 0 | n/a |
| min consolidated records | n/a | n/a | 1 | n/a | n/a |
| min consolidated read-pair bridge score | n/a | n/a | 12 | n/a | n/a |
| selected consolidated record rows | n/a | n/a | 2 | n/a | n/a |
| selected consolidated records sum | n/a | n/a | 2 | n/a | n/a |
| selected extra consolidated records sum | n/a | n/a | 0 | n/a | n/a |
| selected consolidated bridge score sum | n/a | n/a | 41 | n/a | n/a |
| selected consolidated bridge score max | n/a | n/a | 26 | n/a | n/a |
| rejected consolidated-record rows | n/a | n/a | 0 | n/a | n/a |
| rejected consolidated bridge-score rows | n/a | n/a | 0 | n/a | n/a |
| target interval-worsened transcripts vs previous | n/a | 0 | 0 | 0 | n/a |
| target terminal-gap-worsened transcripts vs previous | n/a | 0 | 0 | 0 | n/a |
| unsafe min_overlap=4 uncontained contigs avoided | n/a | 4 | 4 | 0 | n/a |
| unsafe min_overlap=4 target interval worsenings avoided | n/a | 8 | 8 | 0 | n/a |
| unsafe min_overlap=4 target terminal-gap worsenings avoided | n/a | 7 | 7 | 0 | n/a |

## Cycle 87 Performance Snapshot

Cycle 87 moves the partial-to-full work from exact-overlap source-copy stitching
into read-terminal mate-union candidate selection. The mate-union probe now
reports bridge evidence bases and containment-weighted anchor scores:
`candidate_bridge_evidence_bases`,
`candidate_contains_component_anchor_score`, and
`candidate_contains_extra_anchor_score`. The candidate summarizer,
recommendation summarizer, `bench/compare.py`, `bench/run_real_panel.py`, and
`bench/run_real_read_panel.py` all forward a new
`--min-candidate-contains-extra-anchor-score` gate so candidate ranking can
prefer unions that absorb an additional existing partial with a longer
read/mate-supported bridge.

The three-seed native Cycle 60-style input still produces no useful mate-union
candidate FASTA records, so headline assembly metrics are flat versus Cycle 86.
The component-level Arabidopsis diagnostic does produce a useful score
distribution: `192` rows / `144` candidate FASTA records, maximum bridge
evidence `1153` bases, and maximum extra-anchor score `722`. However, the
current loose-threshold rank-1 recommendation is diagnostic only, not safe for
native promotion: it has `17` truth-uncontained candidate rows, `2`
truth-class worsenings, and `0` terminal-gap improvements. The next mutating
cycle should combine the new extra-anchor score with terminal-path and
terminal-gap or full-containing guards before replaying mate-union candidates
into the assembly.

Arabidopsis degraded three-seed focused panel plus component mate-union
diagnostic: `work/readterm-mate-union-anchor-score-cycle87/`. The
machine-readable table is
`work/readterm-mate-union-anchor-score-cycle87/cycle87_performance_summary.tsv`.
Cycle 77 is the 10-cycle baseline and Cycle 86 is the previous cycle.

| metric | Cycle 77 baseline | Cycle 86 previous | Cycle 87 current | delta Cycle 87 vs Cycle 86 | delta Cycle 87 vs Cycle 77 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.256666666666667 | 0.256666666666667 | 0 | +0.001111111111111 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0577777777777778 | 0.0577777777777778 | 0 | +0.001111111111111 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.159992708082545 | 0.160279639499264 | 0.160279639499264 | 0 | +0.000286931416719 |
| k-mer recall | 0.0863867940739021 | 0.0865836630604365 | 0.0865836630604365 | 0 | +0.000196868986534 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 449 | 460 | 460 | 0 | +11 |
| assembly bases | 87973 | 91185 | 91185 | 0 | +3212 |
| mate-union probe rows | n/a | n/a | 192 | n/a | n/a |
| mate-union FASTA records | n/a | n/a | 144 | n/a | n/a |
| mate-union extra component records max | n/a | n/a | 1 | n/a | n/a |
| mate-union bridge evidence bases max | n/a | n/a | 1153 | n/a | n/a |
| mate-union extra anchor score max | n/a | n/a | 722 | n/a | n/a |
| mate-union rank-1 candidate truth-supported rows | n/a | n/a | 8 | n/a | n/a |
| mate-union rank-1 candidate truth-uncontained rows | n/a | n/a | 17 | n/a | n/a |
| mate-union rank-1 truth-class improved rows | n/a | n/a | 1 | n/a | n/a |
| mate-union rank-1 truth-class worsened rows | n/a | n/a | 2 | n/a | n/a |
| mate-union rank-1 terminal-gap improved rows | n/a | n/a | 0 | n/a | n/a |
| mate-union rank-1 terminal-gap worsened rows | n/a | n/a | 0 | n/a | n/a |

## Cycle 88 Performance Snapshot

Cycle 88 makes the Cycle 87 mate-union extra-anchor score harder to promote by
requiring evidence on the subset that both contains an extra component record
and has a terminal-path relation. The candidate and aggregate mate-union
summarizers now expose
`--min-extra-terminal-path-candidate-truth-supported`,
`--min-extra-terminal-path-truth-class-improved`,
`--min-extra-terminal-path-terminal-gap-improved`, and matching
`--max-extra-terminal-path-*` safety ceilings. `bench/compare.py`,
`bench/run_real_panel.py`, and `bench/run_real_read_panel.py` forward those
gates, so compare/panel dry-runs can distinguish high-anchor internal unions
from terminal-path partial-to-full candidates.

The stricter gate rejects the Cycle 87 loose mate-union recommendation. It had
the highest extra-anchor score (`722`), but `0` extra-terminal-path
truth-supported rows, `0` extra-terminal-path truth-class improvements, `0`
extra-terminal-path terminal-gap improvements, and `2` truth-class worsenings.
A record-level audit shows the root cause: all `6` rows that contain an extra
component record are internal relations (`internal_shared` or
`internal_variant_same_ends`), so `mate_union_extra_terminal_path_rows=0`.
Headline full, full/contained, partial, mean-coverage, and k-mer metrics are
therefore flat versus Cycle 87. This cycle is a safety/selector correction, not
a recall gain; the next mutating step needs a mate-union worklist that actually
contains terminal-path extra-partial bridge rows.

Arabidopsis degraded three-seed focused panel plus component mate-union
diagnostic: `work/readterm-mate-union-terminal-safe-cycle88/`. The
machine-readable table is
`work/readterm-mate-union-terminal-safe-cycle88/cycle88_performance_summary.tsv`.
Cycle 78 is the 10-cycle baseline and Cycle 87 is the previous cycle.

| metric | Cycle 78 baseline | Cycle 87 previous | Cycle 88 current | delta Cycle 88 vs Cycle 87 | delta Cycle 88 vs Cycle 78 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.256666666666667 | 0.256666666666667 | 0 | +0.001111111111111 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0577777777777778 | 0.0577777777777778 | 0 | +0.001111111111111 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.159992708082545 | 0.160279639499264 | 0.160279639499264 | 0 | +0.000286931416719 |
| k-mer recall | 0.0863867940739021 | 0.0865836630604365 | 0.0865836630604365 | 0 | +0.000196868986534 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 449 | 460 | 460 | 0 | +11 |
| assembly bases | 87973 | 91185 | 91185 | 0 | +3212 |
| mate-union probe rows | n/a | 192 | 192 | 0 | n/a |
| mate-union FASTA records | n/a | 144 | 144 | 0 | n/a |
| mate-union extra component records max | n/a | 1 | 1 | 0 | n/a |
| mate-union bridge evidence bases max | n/a | 1153 | 1153 | 0 | n/a |
| mate-union extra anchor score max | n/a | 722 | 722 | 0 | n/a |
| mate-union extra rows | n/a | n/a | 6 | n/a | n/a |
| mate-union extra terminal-path rows | n/a | n/a | 0 | n/a | n/a |
| terminal-safe mate-union recommended | n/a | not evaluated | false | n/a | n/a |
| terminal-safe extra-terminal-path truth-supported rows | n/a | n/a | 0 | n/a | n/a |
| terminal-safe extra-terminal-path truth-class improved rows | n/a | n/a | 0 | n/a | n/a |
| terminal-safe extra-terminal-path terminal-gap improved rows | n/a | n/a | 0 | n/a | n/a |
| terminal-safe truth-class worsened rows | n/a | n/a | 2 | n/a | n/a |

## Cycle 89 Performance Snapshot

Cycle 89 broadens read-terminal mate-union discovery from the precomputed best
mates to a component-wide one-ended terminal scan. `bench/probe_read_terminal_mate_unions.py`
now parses `path=` from component FASTA headers and accepts
`--component-mate-scan one_ended_terminal`, which scans all component records
whose paths are terminal-related or share exactly one terminal side
(`shared_prefix`/`shared_suffix`). The candidate and aggregate mate-union
summarizers now expose `extra_one_ended_path_*` truth/gap counters and matching
min/max safety gates. The aggregate replay also maps
`component_one_ended_terminal_scan` back to
`--mintx-component-read-terminal-mate-union-component-mate-scan` with
`one_ended_terminal`, avoiding an invalid normal mate-kind replay.

The broadened scan finds the missing class of candidate rows but rejects it as
unsafe for native promotion. On the Arabidopsis component diagnostic it emits
`248` probe rows / `200` FASTA records, including `100` one-ended path rows and
`4` extra one-ended rows that contain another component record. All `4` are
truth-uncontained, `0` are truth-supported, `0` improve truth class, and `2`
worsen truth class. The rank-1 aggregate therefore reports no passing
recommendation. Headline full, full/contained, partial, mean-coverage, and
k-mer metrics remain flat versus Cycle 88; the useful outcome is a sharper
negative result for naive shared-prefix/suffix stitching.

Arabidopsis degraded three-seed focused panel plus component mate-union
diagnostic: `work/readterm-mate-union-one-ended-scan-cycle89/`. The
machine-readable table is
`work/readterm-mate-union-one-ended-scan-cycle89/cycle89_performance_summary.tsv`.
Cycle 79 is the 10-cycle baseline and Cycle 88 is the previous cycle.

| metric | Cycle 79 baseline | Cycle 88 previous | Cycle 89 current | delta Cycle 89 vs Cycle 88 | delta Cycle 89 vs Cycle 79 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.256666666666667 | 0.256666666666667 | 0 | +0.001111111111111 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0577777777777778 | 0.0577777777777778 | 0 | +0.001111111111111 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.159992708082545 | 0.160279639499264 | 0.160279639499264 | 0 | +0.000286931416719 |
| k-mer recall | 0.0863867940739021 | 0.0865836630604365 | 0.0865836630604365 | 0 | +0.000196868986534 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 449 | 460 | 460 | 0 | +11 |
| assembly bases | 87973 | 91185 | 91185 | 0 | +3212 |
| mate-union probe rows | n/a | 192 | 248 | +56 | n/a |
| mate-union FASTA records | n/a | 144 | 200 | +56 | n/a |
| mate-union one-ended path rows | n/a | not scanned | 100 | n/a | n/a |
| mate-union extra one-ended rows | n/a | not scanned | 4 | n/a | n/a |
| mate-union extra one-ended truth-supported rows | n/a | not scanned | 0 | n/a | n/a |
| mate-union extra one-ended truth-uncontained rows | n/a | not scanned | 4 | n/a | n/a |
| mate-union extra one-ended truth-class improved rows | n/a | not scanned | 0 | n/a | n/a |
| mate-union extra one-ended truth-class worsened rows | n/a | not scanned | 2 | n/a | n/a |
| one-ended mate-union recommended | n/a | not evaluated | false | n/a | n/a |

## Cycle 90 Performance Snapshot

Cycle 90 adds a coverage-retention layer to the one-ended mate-union worklist
from Cycle 89. The candidate and aggregate mate-union summarizers now count
`extra_one_ended_path_coverage_improved`,
`extra_one_ended_path_coverage_worsened`,
`extra_one_ended_path_same_truth_hit`, and
`extra_one_ended_path_changed_truth_hit`, with matching min/max gates.
`bench/compare.py`, `bench/run_real_panel.py`, and
`bench/run_real_read_panel.py` forward the new gates for both per-run
candidate summaries and panel-level mate-union recommendation aggregation.

Replaying the Cycle 89 Arabidopsis one-ended component candidates under the
new gate gives a sharper rejection. The `4` extra one-ended rows are all
truth-uncontained, none are truth-supported, and all `4/4` have negative
coverage delta (`coverage_improved=0`, `coverage_worsened=4`). No row retains
an evaluable source/candidate truth hit pair. The rank-1 aggregate remains
`false/no_recommendation`. Headline full, full/contained, partial,
mean-coverage, and k-mer metrics are flat versus Cycle 89; this cycle is a
safety/diagnostic layer that rules out coverage-regressing one-ended
shared-prefix/suffix stitching.

Arabidopsis degraded three-seed focused panel plus component mate-union
diagnostic: `work/readterm-mate-union-coverage-retention-cycle90/`. The
machine-readable table is
`work/readterm-mate-union-coverage-retention-cycle90/cycle90_performance_summary.tsv`.
Cycle 80 is the 10-cycle baseline and Cycle 89 is the previous cycle.

| metric | Cycle 80 baseline | Cycle 89 previous | Cycle 90 current | delta Cycle 90 vs Cycle 89 | delta Cycle 90 vs Cycle 80 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.256666666666667 | 0.256666666666667 | 0 | +0.001111111111111 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0577777777777778 | 0.0577777777777778 | 0 | +0.001111111111111 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.160010698316418 | 0.160279639499264 | 0.160279639499264 | 0 | +0.000268941182846 |
| k-mer recall | 0.0864106914653311 | 0.0865836630604365 | 0.0865836630604365 | 0 | +0.000172971595105 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 451 | 460 | 460 | 0 | +9 |
| assembly bases | 88652 | 91185 | 91185 | 0 | +2533 |
| mate-union probe rows | n/a | 248 | 248 | 0 | n/a |
| mate-union FASTA records | n/a | 200 | 200 | 0 | n/a |
| mate-union extra one-ended rows | n/a | 4 | 4 | 0 | n/a |
| mate-union extra one-ended truth-supported rows | n/a | 0 | 0 | 0 | n/a |
| mate-union extra one-ended truth-uncontained rows | n/a | 4 | 4 | 0 | n/a |
| mate-union extra one-ended coverage-improved rows | n/a | not evaluated | 0 | n/a | n/a |
| mate-union extra one-ended coverage-worsened rows | n/a | not evaluated | 4 | n/a | n/a |
| mate-union extra one-ended same-truth-hit rows | n/a | not evaluated | 0 | n/a | n/a |
| one-ended coverage-retention recommended | n/a | not evaluated | false | n/a | n/a |

## Cycle 91 Performance Snapshot

Cycle 91 adds a path-divergence branch-risk gate to the one-ended mate-union
worklist. `bench/probe_read_terminal_mate_unions.py` now marks
`shared_prefix`/`shared_suffix` candidates as
`path_one_ended_branch_risk=1` when both source and mate keep unique path units,
and records `path_one_ended_divergence_units`. The candidate and aggregate
mate-union summarizers expose `extra_one_ended_path_branch_risk_*` counters and
`--max-extra-one-ended-path-branch-risk-rows`; `bench/compare.py`,
`bench/run_real_panel.py`, and `bench/run_real_read_panel.py` forward that
gate.

Replaying the Cycle 90 Arabidopsis one-ended component scan under the new gate
keeps the same `248` probe rows / `200` FASTA records, but explains the unsafe
subset more directly. The `4` extra one-ended rows are all branch-risk rows,
all `4` are truth-uncontained, `2` worsen truth class, and all `4` worsen
coverage. The aggregate remains `false/no_recommendation`, and headline full,
full/contained, partial, mean-coverage, and k-mer metrics are flat versus Cycle
90. This cycle is therefore a selector/safety step for partial-to-full
conversion: shared-prefix/suffix one-ended joins need paired-read bridge or
consolidation evidence that resolves the divergent unique path side before
they can be used as mutating stitches.

Arabidopsis degraded three-seed focused panel plus component mate-union
diagnostic: `work/readterm-mate-union-branch-risk-cycle91/`. The
machine-readable table is
`work/readterm-mate-union-branch-risk-cycle91/cycle91_performance_summary.tsv`.
Cycle 81 is the 10-cycle baseline and Cycle 90 is the previous cycle.

| metric | Cycle 81 baseline | Cycle 90 previous | Cycle 91 current | delta Cycle 91 vs Cycle 90 | delta Cycle 91 vs Cycle 81 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.256666666666667 | 0.256666666666667 | 0 | +0.001111111111111 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0577777777777778 | 0.0577777777777778 | 0 | +0.001111111111111 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.160081878871973 | 0.160279639499264 | 0.160279639499264 | 0 | +0.000197760627291 |
| k-mer recall | 0.0864550723351279 | 0.0865836630604365 | 0.0865836630604365 | 0 | +0.000128590725309 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 452 | 460 | 460 | 0 | +8 |
| assembly bases | 88775 | 91185 | 91185 | 0 | +2410 |
| mate-union probe rows | n/a | 248 | 248 | 0 | n/a |
| mate-union FASTA records | n/a | 200 | 200 | 0 | n/a |
| probe one-ended branch-risk rows | n/a | not evaluated | 100 | n/a | n/a |
| component-scan branch-risk candidate rows | n/a | not evaluated | 14 | n/a | n/a |
| max one-ended divergence units | n/a | not evaluated | 8 | n/a | n/a |
| mate-union extra one-ended rows | n/a | 4 | 4 | 0 | n/a |
| extra one-ended branch-risk rows | n/a | not evaluated | 4 | n/a | n/a |
| branch-risk truth-uncontained rows | n/a | not evaluated | 4 | n/a | n/a |
| branch-risk truth-class worsened rows | n/a | not evaluated | 2 | n/a | n/a |
| branch-risk coverage-worsened rows | n/a | not evaluated | 4 | n/a | n/a |
| one-ended branch-risk recommended | n/a | not evaluated | false | n/a | n/a |

## Cycle 92 Performance Snapshot

Cycle 92 refines the one-ended branch-risk selector from Cycle 91. Instead of
only counting branch-risk rows, the candidate and aggregate mate-union
summarizers now report branch-risk divergence units, source/mate unique-unit
maxima, and branch-risk extra-anchor score. They also expose
`--max-extra-one-ended-path-branch-risk-divergence-units`, with forwarding from
`bench/compare.py`, `bench/run_real_panel.py`, and
`bench/run_real_read_panel.py`.

Replaying the Arabidopsis one-ended component scan shows that the current
unsafe extra one-ended subset is not merely branch-risk; it is high-divergence
branch-risk. The same `4` extra one-ended rows are all branch-risk rows, all
truth-uncontained, `2` truth-class worsened, and all `4` coverage worsened.
Their divergence units are at least `6` and max `8`, with source/mate unique
unit maxima `5/5` and extra-anchor score max `664`. A conservative
`max divergence units=5` gate rejects this worklist, and the aggregate remains
`false/no_recommendation`. Headline full, full/contained, partial,
mean-coverage, and k-mer metrics are flat versus Cycle 91; this cycle narrows
the next mutating bridge search to low-divergence branch-risk rows or rows
with additional read-pair/consolidation evidence that resolves the divergent
unique path side.

Arabidopsis degraded three-seed focused panel plus component mate-union
diagnostic: `work/readterm-mate-union-branch-divergence-cycle92/`. The
machine-readable table is
`work/readterm-mate-union-branch-divergence-cycle92/cycle92_performance_summary.tsv`.
Cycle 82 is the 10-cycle baseline and Cycle 91 is the previous cycle.

| metric | Cycle 82 baseline | Cycle 91 previous | Cycle 92 current | delta Cycle 92 vs Cycle 91 | delta Cycle 92 vs Cycle 82 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.255555555555556 | 0.256666666666667 | 0.256666666666667 | 0 | +0.001111111111111 |
| interval-covered 50 recall | 0.0566666666666667 | 0.0577777777777778 | 0.0577777777777778 | 0 | +0.001111111111111 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.160186949893896 | 0.160279639499264 | 0.160279639499264 | 0 | +0.000092689605368 |
| k-mer recall | 0.0864994532049247 | 0.0865836630604365 | 0.0865836630604365 | 0 | +0.000084209855512 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 452 | 460 | 460 | 0 | +8 |
| assembly bases | 88814 | 91185 | 91185 | 0 | +2371 |
| mate-union probe rows | n/a | 248 | 248 | 0 | n/a |
| mate-union FASTA records | n/a | 200 | 200 | 0 | n/a |
| mate-union extra one-ended rows | n/a | 4 | 4 | 0 | n/a |
| extra one-ended branch-risk rows | n/a | 4 | 4 | 0 | n/a |
| branch-risk divergence max | n/a | not evaluated | 8 | n/a | n/a |
| branch-risk source unique units max | n/a | not evaluated | 5 | n/a | n/a |
| branch-risk mate unique units max | n/a | not evaluated | 5 | n/a | n/a |
| branch-risk extra anchor score max | n/a | not evaluated | 664 | n/a | n/a |
| branch-risk divergence max gate | n/a | not evaluated | 5 | n/a | n/a |
| one-ended branch-divergence recommended | n/a | not evaluated | false | n/a | n/a |

## Cycle 93 Performance Snapshot

Cycle 93 moves the branch-divergence filter toward a mutating
partial-to-full replay input. The candidate and aggregate mate-union
summarizers now count `one_ended_branch_risk_rescue_*` rows: one-ended
branch-risk union candidates with divergence units at most `4`, improved
coverage, and no truth-class worsening. They also add min/max gates for rescue
row count, rescue truth-class improvements, rescue truth-class worsening,
rescue coverage worsening, and rescue divergence max; `bench/compare.py`,
`bench/run_real_panel.py`, and `bench/run_real_read_panel.py` forward those
options.

The Arabidopsis component scan finds a narrow rescue subset inside the broader
unsafe branch-risk space. The rank-1 aggregate recommendation is
`component_one_ended_terminal_scan` / `anchor_union_candidate`, with `3`
rescue rows, `1` truth-class improved row, `3` coverage-improved rows, `0`
rescue truth-class worsened rows, `0` rescue coverage-worsened rows, and
divergence max `4`. Headline full, full/contained, partial, mean-coverage,
and k-mer metrics are flat versus Cycle 92 because this cycle deliberately
builds the row-level replay worklist rather than applying the mutation. The
next cycle should materialize and replay only these rescue rows; the enclosing
candidate group still has unsafe rows and should not be promoted wholesale.

Arabidopsis degraded three-seed focused panel plus component mate-union
diagnostic: `work/readterm-mate-union-branch-rescue-cycle93/`. The
machine-readable table is
`work/readterm-mate-union-branch-rescue-cycle93/cycle93_performance_summary.tsv`.
Cycle 83 is the 10-cycle baseline and Cycle 92 is the previous cycle.

| metric | Cycle 83 baseline | Cycle 92 previous | Cycle 93 current | delta Cycle 93 vs Cycle 92 | delta Cycle 93 vs Cycle 83 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| interval-covered transcripts | 575 | 575 | 575 | 0 | 0 |
| interval-covered 25 recall | 0.256666666666667 | 0.256666666666667 | 0.256666666666667 | 0 | 0 |
| interval-covered 50 recall | 0.0577777777777778 | 0.0577777777777778 | 0.0577777777777778 | 0 | 0 |
| interval-covered 75 recall | 0.00777777777777778 | 0.00777777777777778 | 0.00777777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865654555241096 | 0.0865836630604365 | 0.0865836630604365 | 0 | +0.000018207536327 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| novel-kmer uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| truth-supported uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 90940 | 91185 | 91185 | 0 | +245 |
| mate-union probe rows | n/a | 248 | 248 | 0 | n/a |
| mate-union FASTA records | n/a | 200 | 200 | 0 | n/a |
| branch-risk rescue rows | n/a | not evaluated | 3 | n/a | n/a |
| branch-risk rescue candidate truth-supported rows | n/a | not evaluated | 1 | n/a | n/a |
| branch-risk rescue truth-class improved rows | n/a | not evaluated | 1 | n/a | n/a |
| branch-risk rescue truth-class worsened rows | n/a | not evaluated | 0 | n/a | n/a |
| branch-risk rescue coverage-improved rows | n/a | not evaluated | 3 | n/a | n/a |
| branch-risk rescue coverage-worsened rows | n/a | not evaluated | 0 | n/a | n/a |
| branch-risk rescue divergence max | n/a | not evaluated | 4 | n/a | n/a |
| branch-risk rescue worklist recommended | n/a | not evaluated | true | n/a | n/a |

## Cycle 94 Performance Snapshot

Cycle 94 tests whether the Cycle 93 rescue worklist is actually
materializable. The new
`bench/materialize_read_terminal_mate_union_rescue.py` reads the annotated
mate-union `records.tsv`, joins selected rows back to the probe candidate TSV,
optionally follows a rank-1 recommendation group, skips exact sequence
duplicates already present in an assembly FASTA, and writes a replay FASTA
plus selected record/candidate sidecars and selected/appended counters.

The result is a useful rejection, not a recall gain. The Cycle 93 rank-1 group
selects `3` rescue rows, but `2` are exact duplicates of existing assembly
records. The only non-duplicate candidate adds `822` bases and is
truth-uncontained; focused replay on the Arabidopsis component smoke leaves
full transcript recall, full/contained recall, partial interval recall, mean
transcript coverage, and k-mer recall unchanged while increasing uncontained
contigs from `13` to `14`. This means the row-level rescue worklist is not a
safe mutation surface yet. The next bridge/extend/stitch cycle needs a
truth-free materialized-safety proxy, not another broad one-ended append.

Cycle 94 materialization diagnostic:
`work/readterm-mate-union-rescue-replay-cycle94/`. The machine-readable table
is
`work/readterm-mate-union-rescue-replay-cycle94/cycle94_performance_summary.tsv`.
Cycle 84 is the 10-cycle baseline and Cycle 93 is the previous cycle.

| metric | Cycle 84 baseline | Cycle 93 previous | Cycle 94 current | delta Cycle 94 vs Cycle 93 | delta Cycle 94 vs Cycle 84 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| rescue rows selected for materialization | n/a | 3 | 3 | 0 | n/a |
| exact-duplicate rescue candidates skipped | n/a | not evaluated | 2 | n/a | n/a |
| rescue candidates appended | n/a | not evaluated | 1 | n/a | n/a |
| rescue appended bases | n/a | not evaluated | 822 | n/a | n/a |
| appended truth-supported rescue rows | n/a | not evaluated | 0 | n/a | n/a |
| appended truth-uncontained rescue rows | n/a | not evaluated | 1 | n/a | n/a |

Focused Arabidopsis component replay:

| metric | focused baseline | Cycle 94 rescue replay | delta |
|---|---:|---:|---:|
| full transcript recall | 0.36 | 0.36 | 0 |
| full/contained recall | 0.36 | 0.36 | 0 |
| partial interval recall | 0.38 | 0.38 | 0 |
| mean transcript coverage | 0.6075083347347516 | 0.6075083347347516 | 0 |
| k-mer recall | 0.8001958310580526 | 0.8001958310580526 | 0 |
| uncontained contigs | 13 | 14 | +1 |
| assembly records | 51 | 52 | +1 |

## Cycle 95 Performance Snapshot

Cycle 95 adds a materialization safety floor to the Cycle 94 rescue replay.
`bench/materialize_read_terminal_mate_union_rescue.py` now accepts
`--min-materialize-candidate-contains-extra-component-records` and
`--min-materialize-candidate-contains-extra-anchor-score`. These gates run
after exact duplicate detection but before a non-duplicate rescue candidate is
appended, so a candidate must show truth-free evidence of consolidating an
extra existing component partial before it can change the replay FASTA.

On the same Arabidopsis component smoke, the Cycle 93 rank-1 group still
selects `3` rescue rows. Two are exact duplicates, and the only non-duplicate
row is now blocked by
`candidate_contains_extra_component_records_below_min` because it contains no
extra component record and has no extra-anchor score. The Cycle 94 focused
uncontained regression is therefore removed: replay uncontained contigs return
from `14` to the baseline `13`, with zero appended rescue records. This is a
safety win, not a recall win; it says the current branch-risk rescue worklist
does not yet contain a materializable non-duplicate partial-to-full bridge.

Cycle 95 materialization-gated diagnostic:
`work/readterm-mate-union-rescue-gate-cycle95/`. The machine-readable table is
`work/readterm-mate-union-rescue-gate-cycle95/cycle95_performance_summary.tsv`.
Cycle 85 is the 10-cycle baseline and Cycle 94 is the previous cycle.

| metric | Cycle 85 baseline | Cycle 94 previous | Cycle 95 current | delta Cycle 95 vs Cycle 94 | delta Cycle 95 vs Cycle 85 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| rescue rows selected for materialization | n/a | 3 | 3 | 0 | n/a |
| exact-duplicate rescue candidates skipped | n/a | 2 | 2 | 0 | n/a |
| materialization-gate rescue candidates skipped | n/a | not evaluated | 1 | n/a | n/a |
| rescue candidates appended | n/a | 1 | 0 | -1 | n/a |
| rescue appended bases | n/a | 822 | 0 | -822 | n/a |
| appended truth-supported rescue rows | n/a | 0 | 0 | 0 | n/a |
| appended truth-uncontained rescue rows | n/a | 1 | 0 | -1 | n/a |

Focused Arabidopsis component replay:

| metric | focused baseline | Cycle 94 rescue replay | Cycle 95 gated replay | delta Cycle 95 vs Cycle 94 |
|---|---:|---:|---:|---:|
| full transcript recall | 0.36 | 0.36 | 0.36 | 0 |
| full/contained recall | 0.36 | 0.36 | 0.36 | 0 |
| partial interval recall | 0.38 | 0.38 | 0.38 | 0 |
| mean transcript coverage | 0.6075083347347516 | 0.6075083347347516 | 0.6075083347347516 | 0 |
| k-mer recall | 0.8001958310580526 | 0.8001958310580526 | 0.8001958310580526 | 0 |
| uncontained contigs | 13 | 14 | 13 | -1 |
| assembly records | 51 | 52 | 51 | -1 |

## Cycle 96 Performance Snapshot

Cycle 96 turns the Cycle 95 materialization floor into a broader audit tool.
`bench/materialize_read_terminal_mate_union_rescue.py` now accepts
`--select-all-union-candidates`, which selects all `union_candidate` and
`anchor_union_candidate` rows after any explicit mate/alignment/status/id
filters. The materializer also reports `materialize_status_counts` and
`materialize_reason_counts`, making it possible to distinguish duplicate-only
worklists from non-duplicate candidates blocked by a truth-free safety gate.

Using this mode on an Arabidopsis `any_shared` component mate scan expands the
audit beyond the Cycle 93 rank-1 one-ended group. The broader scan selects
`66` union rows and `16` unique candidate sequences. None are materializable:
`57` are exact duplicates of existing assembly records, and the remaining `9`
non-duplicate candidates all fail
`candidate_contains_extra_component_records_below_min`. No candidate is
appended, focused uncontained contigs stay at the baseline `13`, and focused
full/contained/partial/coverage/k-mer metrics remain unchanged. This rules out
the current mate-union candidate space as an immediate partial-to-full mutation
source; the next step needs upstream candidate generation that actually
consolidates an extra existing partial, not just broader materialization.

Cycle 96 any-shared materialization audit:
`work/readterm-mate-union-materializable-scan-cycle96/`. The
machine-readable table is
`work/readterm-mate-union-materializable-scan-cycle96/cycle96_performance_summary.tsv`.
Cycle 86 is the 10-cycle baseline and Cycle 95 is the previous cycle.

| metric | Cycle 86 baseline | Cycle 95 previous | Cycle 96 current | delta Cycle 96 vs Cycle 95 | delta Cycle 96 vs Cycle 86 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| mate-union rows selected for materialization | n/a | 3 | 66 | +63 | n/a |
| selected unique candidate sequences | n/a | not evaluated | 16 | n/a | n/a |
| materialize status counts | n/a | not evaluated | skipped:66 | n/a | n/a |
| materialize reason counts | n/a | not evaluated | candidate_contains_extra_component_records_below_min:9; exact_duplicate:57 | n/a | n/a |
| exact-duplicate candidates skipped | n/a | 2 | 57 | +55 | n/a |
| materialization-gate candidates skipped | n/a | 1 | 9 | +8 | n/a |
| candidates appended | n/a | 0 | 0 | 0 | n/a |
| appended bases | n/a | 0 | 0 | 0 | n/a |

Focused Arabidopsis component replay:

| metric | focused baseline | Cycle 95 gated replay | Cycle 96 any-shared audit | delta Cycle 96 vs Cycle 95 |
|---|---:|---:|---:|---:|
| full transcript recall | 0.36 | 0.36 | 0.36 | 0 |
| full/contained recall | 0.36 | 0.36 | 0.36 | 0 |
| partial interval recall | 0.38 | 0.38 | 0.38 | 0 |
| mean transcript coverage | 0.6075083347347516 | 0.6075083347347516 | 0.6075083347347516 | 0 |
| k-mer recall | 0.8001958310580526 | 0.8001958310580526 | 0.8001958310580526 | 0 |
| uncontained contigs | 13 | 13 | 13 | 0 |
| assembly records | 51 | 51 | 51 | 0 |

## Cycle 97 Performance Snapshot

Cycle 97 moves the partial-to-full conversion work upstream from
mate-union materialization into boundary-join candidate generation. The
boundary candidate analyzer now reports `effect_component_*` rows, meaning
candidates that actually absorb at least one existing same-component partial,
and `materializable_effect_*` rows, meaning the truth-free subset that is also
rescue-eligible and has bridge or pair support.

The result is a sharper diagnosis, not a headline recall gain. The old small
`boundary-effect` seed files still contain `3` materializable effect
candidates, so this evidence shape can exist. The current larger boundary
comparison paths do not yet produce it: across `588` current boundary rows
(`294` boundary compare plus `294` rescue-abundance compare), there are `10`
positive/accepted rows, all `588` are truth-uncontained, and `0` have
`effect_same_component_records > 0`. Therefore there is still no current
materializable boundary-effect mutation to replay. The next cycle should
change the boundary candidate generator so the main search path emits
effect-bearing paired-span/boundary-extension candidates, then materialize only
rows that pass this effect floor.

Cycle 97 boundary materializable-effect audit:
`work/boundary-materializable-effect-cycle97/`. The machine-readable table is
`work/boundary-materializable-effect-cycle97/cycle97_performance_summary.tsv`.
Cycle 87 is the 10-cycle baseline and Cycle 96 is the previous cycle.

| metric | Cycle 87 baseline | Cycle 96 previous | Cycle 97 current | delta Cycle 97 vs Cycle 96 | delta Cycle 97 vs Cycle 87 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| current boundary rows audited | n/a | not evaluated | 588 | n/a | n/a |
| current boundary positive rows | n/a | not evaluated | 10 | n/a | n/a |
| current boundary truth-uncontained rows | n/a | not evaluated | 588 | n/a | n/a |
| current boundary effect-component rows | n/a | not evaluated | 0 | n/a | n/a |
| current boundary materializable-effect rows | n/a | not evaluated | 0 | n/a | n/a |
| old boundary-effect seed records | n/a | not evaluated | 4 | n/a | n/a |
| old boundary-effect materializable rows | n/a | not evaluated | 3 | n/a | n/a |
| all audited boundary records | n/a | not evaluated | 592 | n/a | n/a |
| all audited materializable-effect rows | n/a | not evaluated | 3 | n/a | n/a |

Focused Arabidopsis component replay:

| metric | Cycle 96 focused previous | Cycle 97 focused current | delta Cycle 97 vs Cycle 96 |
|---|---:|---:|---:|
| full transcript recall | 0.36 | 0.36 | 0 |
| full/contained recall | 0.36 | 0.36 | 0 |
| partial interval recall | 0.38 | 0.38 | 0 |
| mean transcript coverage | 0.6075083347347516 | 0.6075083347347516 | 0 |
| k-mer recall | 0.8001958310580526 | 0.8001958310580526 | 0 |
| uncontained contigs | 13 | 13 | 0 |
| assembly records | 51 | 51 | 0 |

## Cycle 99 Performance Snapshot

Cycle 99 makes the Cycle 98 boundary diagnosis part of the normal
machine-readable sweep path. `bench/summarize_boundary_join_candidates.py`
now reports `non_existing_container_*` counters for candidate rows that are
not existing-container rediscoveries, including truth-supported and
truth-uncontained retention/drop rates. `bench/aggregate_boundary_join_candidate_sweeps.py`
propagates those counts and can require
`--min-kept-truth-supported-non-existing-container-records` before writing a
boundary replay recommendation. `bench/compare.py` and `bench/matrix.py` also
forward the active threshold-row counters into their summary outputs.

On the Cycle 98 all-status boundary diagnostic, the new counters confirm the
same negative result in a reusable gate: `428` non-existing-container rows,
`0` truth-supported non-existing-container rows, and `428`
truth-uncontained non-existing-container rows. Requiring even one retained
truth-supported non-existing-container row produces `no_recommendation`. The
`0.01` abundance threshold can drop `228/428` truth-uncontained
non-existing-container rows, but it still retains `0` truth-supported
non-existing-container rows, so it is not a partial-to-full replay source.

Cycle 99 non-existing-container boundary surface audit:
`work/boundary-noncontainer-surface-cycle99/`. The machine-readable table is
`work/boundary-noncontainer-surface-cycle99/cycle99_performance_summary.tsv`.
Cycle 89 is the 10-cycle baseline and Cycle 98 is the previous cycle.

| metric | Cycle 89 baseline | Cycle 98 previous | Cycle 99 current | delta Cycle 99 vs Cycle 98 | delta Cycle 99 vs Cycle 89 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| all-status boundary candidate rows | n/a | 956 | 956 | 0 | n/a |
| all-status effect-annotated rows | n/a | 956 | 956 | 0 | n/a |
| existing-contained truth-supported rows | n/a | 526 | 526 | 0 | n/a |
| non-existing-container rows | n/a | not evaluated | 428 | n/a | n/a |
| truth-supported non-existing-container rows | n/a | not evaluated | 0 | n/a | n/a |
| truth-uncontained non-existing-container rows | n/a | not evaluated | 428 | n/a | n/a |
| retained truth-supported non-existing-container rows | n/a | not evaluated | 0 | n/a | n/a |
| boundary replay recommendation | n/a | not evaluated | no_recommendation | n/a | n/a |
| threshold 0.01 kept non-existing-container rows | n/a | not evaluated | 200 | n/a | n/a |
| threshold 0.01 dropped truth-uncontained non-existing-container rows | n/a | not evaluated | 228 | n/a | n/a |
| threshold 0.01 truth-uncontained non-existing-container drop rate | n/a | not evaluated | 0.532710280374 | n/a | n/a |

Focused Arabidopsis component replay:

| metric | Cycle 98 focused previous | Cycle 99 focused current | delta Cycle 99 vs Cycle 98 |
|---|---:|---:|---:|
| full transcript recall | 0.36 | 0.36 | 0 |
| full/contained recall | 0.36 | 0.36 | 0 |
| partial interval recall | 0.38 | 0.38 | 0 |
| mean transcript coverage | 0.6075083347347516 | 0.6075083347347516 | 0 |
| k-mer recall | 0.8001958310580526 | 0.8001958310580526 | 0 |
| uncontained contigs | 13 | 13 | 0 |
| assembly records | 51 | 51 | 0 |

## Cycle 184 Performance Snapshot

Cycle 184 turns the Cycle183 carrier-copy rejection into a bounded
branch-aware path search. `bench/probe_partial_terminal_mate_chain_bridges.py`
now has `--avoid-selected-terminal-extension-carrier-duplicate`: when the first
local walk only copies an existing carrier extension, the probe enumerates
alternate local walks, rejects carrier-copy selected terminal extensions, and
keeps a unique non-carrier path only if it still passes the selected-read,
terminal-extension, and component filters. The traversal keeps a bounded number
of alternate prefixes per graph node, borrowing the branch-pruning idea used by
mature assemblers while preserving MinTx's strict unsupported-tail and
carrier-copy guards.

On the Cycle174-compatible surface, the probe still sees `2524` candidate
pairs. The six Cycle183 carrier-copy rows are now blocked during path
selection, so ready rows drop from `231` to `225`, selected rows remain `0`,
and `selected_terminal_extension_carrier_duplicate_filtered_rows` drops from
`6` to `0`. The avoidance audit attempted `6` carrier-copy rows, enumerated
`18` rejected carrier paths under `carrier_avoidance_max_paths=24` and
`carrier_avoidance_max_node_visits=4`, and found `0` accepted non-carrier
paths. The focused AT1G30814.2 source branch therefore has `88` surface rows
but `0` ready rows after avoidance. This is useful negative evidence: the
current terminal-mate local-walk window does not contain a supported
source-signature continuation once exact carrier copies are blacklisted.
The accepted assembly remains Cycle183-flat.

Cycle 184 carrier-avoiding path search:
`work/readterm-partial-to-full-cycle184/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle184/cycle184_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle184/cycle184_performance_details.tsv`.
Cycle 174 is the 10-cycle baseline and Cycle 183 is the previous cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 174 | baseline_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 183 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 184 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |

| metric | Cycle 184 current | delta Cycle 184 vs Cycle 183 | delta Cycle 184 vs Cycle 174 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.1928668651461143 | 0 | 0 |
| seed3 replay k-mer recall | 0.09923562486557717 | 0 | 0 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 241 | 0 | 0 |
| seed3 replay assembly bases | 58846 | 0 | 0 |
| probe ready rows | 225 | n/a | n/a |
| probe selected rows | 0 | n/a | n/a |
| carrier avoidance candidate rows | 6 | n/a | n/a |
| carrier avoidance rejected paths | 18 | n/a | n/a |
| carrier avoidance accepted path rows | 0 | n/a | n/a |
| carrier avoidance no-accepted-path rows | 6 | n/a | n/a |
| AT1G30814.2 selected-extension surface rows | 88 | n/a | n/a |
| AT1G30814.2 ready rows after avoidance | 0 | n/a | n/a |
| accepted guard status vs Cycle183 | pass | n/a | n/a |
| accepted guard status vs Cycle174 | pass | n/a | n/a |

## Cycle 183 Performance Snapshot

Cycle 183 moves the Cycle182 selected-extension carrier audit into
`bench/probe_partial_terminal_mate_chain_bridges.py` itself. The probe now
annotates every candidate with the best existing carrier extension match for
the newly added terminal-extension segment and exposes
`--reject-selected-terminal-extension-carrier-duplicate`, so carrier-copy
terminal extensions can be rejected before component-contained materialization
logic. This keeps the generation surface honest: a row that only copies an
already emitted branch is no longer counted as a possible fullification row.

On the Cycle174-compatible terminal-mate surface, the probe again sees `2524`
candidate pairs and `231` ready rows. With the new gate enabled, selected rows
remain `0`, but the six rows that previously appeared as
`selected_component_contained_filtered_rows=6` now move to
`selected_terminal_extension_carrier_duplicate_filtered_rows=6`, with
`selected_component_contained_filtered_rows=0`. The focused AT1G30814.2 branch
audit is unchanged biologically: `88` surface rows, `6` ready rows, and `6 / 6`
ready rows have carrier-duplicate selected extensions matching the
`partial_internal_bridge_10` carrier extension with mean match fraction `1.0`.
This cycle therefore improves the generation gate and accounting, not recall.
The accepted assembly remains Cycle182-flat.

Cycle 183 carrier-duplicate probe gate:
`work/readterm-partial-to-full-cycle183/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle183/cycle183_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle183/cycle183_performance_details.tsv`.
Cycle 173 is the baseline row and Cycle 182 is the previous cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 173 | baseline_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 182 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 183 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |

| metric | Cycle 183 current | delta Cycle 183 vs Cycle 182 | delta Cycle 183 vs Cycle 173 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.1928668651461143 | 0 | 0 |
| seed3 replay k-mer recall | 0.09923562486557717 | 0 | 0 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 241 | 0 | 0 |
| seed3 replay assembly bases | 58846 | 0 | 0 |
| probe ready rows | 231 | n/a | n/a |
| probe selected rows | 0 | n/a | n/a |
| carrier-duplicate terminal-extension filtered rows | 6 | n/a | n/a |
| component-contained filtered rows after carrier gate | 0 | n/a | n/a |
| AT1G30814.2 selected-extension surface rows | 88 | n/a | n/a |
| AT1G30814.2 ready rows | 6 | n/a | n/a |
| AT1G30814.2 carrier-duplicate selected extensions | 6 | n/a | n/a |
| AT1G30814.2 mean carrier match fraction | 1.0 | n/a | n/a |
| accepted guard status vs Cycle182 | pass | n/a | n/a |
| accepted guard status vs Cycle173 | pass | n/a | n/a |

## Cycle 182 Performance Snapshot

Cycle 182 adds a direct selected-extension carrier-signature surface for the
AT1G30814.2 branch bottleneck. The new
`bench/summarize_terminal_selected_extension_carriers.py` reads terminal bridge
candidates directly, cuts out the `selected_terminal_extension_bases` segment,
and compares that selected extension against the already-emitted carrier
branches listed in `selected_component_containing_records`. This catches
carrier-copy rows even when materializer duplicate filtering prevents them from
appearing in a branch replay proxy.

On the focused AT1G30814.2 source branch `partial_terminal_mate_bridge_5`, the
surface again has `88` rows and `6` ready rows, but all `6 / 6` ready rows are
`carrier_duplicate_selected_extension`: the selected terminal extension matches
the `partial_internal_bridge_10` carrier extension with fraction `1.0`. There
are `0` source-signature candidates, `0` extension-support review rows, and `0`
component-review rows. This is the key candidate-generation result: the current
ready surface does not contain any AT1G30814.2-specific continuation before the
unsafe full-bridge tail, so the next implementation must generate a new source-
signature extension rather than replaying or trimming the existing ready rows.
The accepted assembly remains Cycle181-flat.

Cycle 182 selected-extension carrier surface:
`work/readterm-partial-to-full-cycle182/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle182/cycle182_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle182/cycle182_performance_details.tsv`.
Cycle 172 is the explicit 10-cycle baseline and Cycle 181 is the previous
cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 172 | 10_cycle_baseline | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 181 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 182 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |

| metric | Cycle 182 current | delta Cycle 182 vs Cycle 181 | delta Cycle 182 vs Cycle 172 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.1928668651461143 | 0 | 0 |
| seed3 replay k-mer recall | 0.09923562486557717 | 0 | 0 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 241 | 0 | 0 |
| seed3 replay assembly bases | 58846 | 0 | 0 |
| AT1G30814.2 selected-extension surface rows | 88 | n/a | n/a |
| AT1G30814.2 ready rows | 6 | n/a | n/a |
| AT1G30814.2 carrier-duplicate selected extensions | 6 | n/a | n/a |
| AT1G30814.2 source-signature candidates | 0 | n/a | n/a |
| AT1G30814.2 mean carrier match fraction | 1.0 | n/a | n/a |
| accepted guard status vs Cycle181 | pass | n/a | n/a |
| accepted guard status vs Cycle172 | pass | n/a | n/a |

## Cycle 181 Performance Snapshot

Cycle 181 converts the AT1G30814.2 branch-preserving follow-up into an explicit
truth-free worklist. The new `bench/summarize_terminal_branch_worklist.py`
joins terminal bridge candidates with the selected-terminal carrier proxy and
full-bridge validation tables, then assigns each candidate a next action such
as `drop_unsupported_novel_tail`, `drop_existing_carrier_branch`,
`replay_validated_branch`, or an audit action for missing proxy/validation
coverage. This closes the bookkeeping gap around candidates that were not in
the full-bridge validation replay because they duplicated an earlier branch.

For the focused AT1G30814.2 source branch
`partial_terminal_mate_bridge_5`, the worklist has `88` rows and `6` ready
rows. None are replayable: `5 / 6` ready rows are rejected as unsupported novel
tails by the full-bridge validation, and the remaining ready row,
`terminal_mate_bridge_candidate_7`, is rejected as an existing-carrier branch
by the selected-terminal proxy. There are `0` validated branches, `0`
full-bridge-validation audit rows, and `0` missing-proxy audit rows. The current
candidate surface is therefore exhausted for this source; the next recall work
has to generate a new AT1G30814.2-preserving continuation rather than re-rank
these six ready rows. The accepted assembly remains Cycle180-flat.

Cycle 181 AT1G30814.2 branch worklist:
`work/readterm-partial-to-full-cycle181/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle181/cycle181_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle181/cycle181_performance_details.tsv`.
Cycle 171 is the explicit 10-cycle baseline and Cycle 180 is the previous
cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 171 | 10_cycle_baseline | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 180 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 181 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |

| metric | Cycle 181 current | delta Cycle 181 vs Cycle 180 | delta Cycle 181 vs Cycle 171 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.1928668651461143 | 0 | 0 |
| seed3 replay k-mer recall | 0.09923562486557717 | 0 | 0 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 241 | 0 | 0 |
| seed3 replay assembly bases | 58846 | 0 | 0 |
| AT1G30814.2 worklist rows | 88 | n/a | n/a |
| AT1G30814.2 ready rows | 6 | n/a | n/a |
| AT1G30814.2 validated branch rows | 0 | n/a | n/a |
| AT1G30814.2 unsupported novel-tail drops | 5 | n/a | n/a |
| AT1G30814.2 existing-carrier drops | 1 | n/a | n/a |
| accepted guard status vs Cycle180 | pass | n/a | n/a |
| accepted guard status vs Cycle171 | pass | n/a | n/a |

## Cycle 180 Performance Snapshot

Cycle 180 moves the Cycle179 branch-validation audit into the branch
materialization path. `bench/materialize_terminal_branch_preserving_bridges.py`
now accepts `--validation` plus `--validation-accept-recommendation` and only
materializes candidates whose `validation_recommendation` passes the configured
gate, defaulting to `validated_branch`. This makes the branch-aware,
read-supported fullification rule executable rather than merely diagnostic:
future terminal bridge candidates can be appended only after they avoid
existing-carrier duplication and unsupported novel-tail evidence.

Replaying the five Cycle179 full-bridge candidates through the new gate selects
no rows: `5 / 5` are filtered by validation as
`reject_unsupported_novel_tail`, with `0` added records and `0` added bases.
The gate therefore preserves the Cycle179 accepted assembly exactly, while
recording the rejection at materialization time instead of relying on an
external audit. Candidate-id filtering is now also reported separately as
`filtered_candidate_id_rows`, so focused branch worklists are easier to read.

Cycle 180 validation-gated materialization:
`work/readterm-partial-to-full-cycle180/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle180/cycle180_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle180/cycle180_performance_details.tsv`.
Cycle 170 is the explicit 10-cycle baseline and Cycle 179 is the previous
cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 170 | 10_cycle_baseline | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 179 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 180 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |

| metric | Cycle 180 current | delta Cycle 180 vs Cycle 179 | delta Cycle 180 vs Cycle 170 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.1928668651461143 | 0 | 0 |
| seed3 replay k-mer recall | 0.09923562486557717 | 0 | 0 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 241 | 0 | 0 |
| seed3 replay assembly bases | 58846 | 0 | 0 |
| materializer validation rows | 5 | n/a | n/a |
| materializer accepted recommendation | validated_branch | n/a | n/a |
| materializer applied rows | 0 | n/a | n/a |
| materializer filtered validation rows | 5 | n/a | n/a |
| materializer filtered candidate-id rows | 2519 | n/a | n/a |
| accepted guard status vs Cycle179 | pass | n/a | n/a |
| accepted guard status vs Cycle170 | pass | n/a | n/a |

## Cycle 179 Performance Snapshot

Cycle 179 adds the second truth-free validation layer for terminal
branch-preserving fullification. The new
`bench/summarize_terminal_branch_validation.py` consumes the Cycle178
carrier-branch proxy rows plus the original terminal bridge read-support TSV
and classifies each candidate before replay. The borrowed graph/path assembler
principle is deliberately conservative: a branch extension should not be
stitched just because sequence overlaps; it must avoid replaying an existing
carrier branch and the novel tail must be supported by the selected read/k-mer
evidence, mirroring the branch-aware, read-supported path-extension discipline
used by mature transcript assemblers.

On the selected-terminal replay, all `4 / 4` rows are still rejected as
`reject_existing_carrier_branch`, so the Cycle177 truth-assisted
AT1G30814.2 branch-loss result is now caught without truth. On the broader
full-bridge replay, all `5 / 5` rows require branch validation and all `5 / 5`
are rejected as `reject_unsupported_novel_tail`: max unvalidated tail is
`127` bases, max branch-novel k-mers is `50`, and max selected-read
unsupported k-mers is `92`. No branch is validated for promotion, so the
Cycle179 accepted assembly intentionally remains Cycle178-flat.

Cycle 179 branch-validation audit:
`work/readterm-partial-to-full-cycle179/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle179/cycle179_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle179/cycle179_performance_details.tsv`.
Cycle 169 is the explicit 10-cycle baseline and Cycle 178 is the previous
cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 169 | 10_cycle_baseline | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 178 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 179 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |

| metric | Cycle 179 current | delta Cycle 179 vs Cycle 178 | delta Cycle 179 vs Cycle 169 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.1928668651461143 | 0 | 0 |
| seed3 replay k-mer recall | 0.09923562486557717 | 0 | 0 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 241 | 0 | 0 |
| seed3 replay assembly bases | 58846 | 0 | 0 |
| selected-terminal existing-carrier rejects | 4 | n/a | n/a |
| selected-terminal validated branches | 0 | n/a | n/a |
| full-bridge unsupported-novel-tail rejects | 5 | n/a | n/a |
| full-bridge validated branches | 0 | n/a | n/a |
| full-bridge max unvalidated tail bases | 127 | n/a | n/a |
| full-bridge max branch novel k-mers | 50 | n/a | n/a |
| full-bridge max selected-read unsupported k-mers | 92 | n/a | n/a |
| accepted guard status vs Cycle178 | pass | n/a | n/a |
| accepted guard status vs Cycle169 | pass | n/a | n/a |

## Cycle 178 Performance Snapshot

Cycle 178 converts the Cycle177 truth-assisted isoform-retention failure into a
truth-free carrier-branch duplicate proxy. The new
`bench/summarize_terminal_branch_carrier_proxy.py` joins branch replay applied
rows with the source assembly FASTA and branch replay FASTA, then checks
whether each branch extension is already covered by the suffix or prefix of an
existing `selected_component_containing_records` carrier. It also reports
branch k-mers absent from the input assembly, so a candidate that is not an
existing-carrier duplicate can be sent to stricter validation rather than
blindly promoted.

On the Cycle176 selected-terminal replay, the proxy catches all of the
Cycle177 rejected rows without using truth: `4 / 4` branches are
`reject_existing_carrier_branch`, each has carrier extension match fraction
`1.0`, and each has `0` branch novel k-mers. This exactly matches the
truth-assisted `4 / 4` `reject_loses_source_branch` calls from Cycle177,
because the added AT1G30814 branches merely replay the already-emitted
`partial_internal_bridge_10` carrier suffix. On the full-bridge replay, the
proxy does not call a carrier duplicate: `0 / 5` are carrier duplicates,
`5 / 5` require branch validation, mean carrier match fraction is
`0.740540419865708`, and max branch novel k-mers is `50`. Those rows are still
rejected by truth-assisted retention as uncontained, so the next selector needs
an additional read/novel-kmer validation layer for non-carrier-duplicate
branches. Cycle178 keeps the Cycle177 accepted assembly unchanged.

Cycle 178 carrier-branch proxy audit:
`work/readterm-partial-to-full-cycle178/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle178/cycle178_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle178/cycle178_performance_details.tsv`.
The selected-terminal proxy table is
`work/readterm-partial-to-full-cycle178/cycle178_selected_terminal_carrier_proxy.tsv`.
Cycle 168 is the explicit 10-cycle baseline and Cycle 177 is the previous
cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 168 | 10_cycle_baseline | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.19248554027303905 | 0.09905468747332881 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58793 | 1410.8433333333332 |
| 177 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 178 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |

| metric | Cycle 178 current | delta Cycle 178 vs Cycle 177 | delta Cycle 178 vs Cycle 168 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.1928668651461143 | 0 | +0.000381324873075267 |
| seed3 replay k-mer recall | 0.09923562486557717 | 0 | +0.000180937392248365 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 241 | 0 | 0 |
| seed3 replay assembly bases | 58846 | 0 | +53 |
| selected-terminal carrier-duplicate rows | 4 | n/a | n/a |
| selected-terminal proxy vs retention reject rows | proxy 4 / retention 4 | n/a | n/a |
| full-bridge proxy requires-validation rows | 5 | n/a | n/a |
| full-bridge proxy max branch novel k-mers | 50 | n/a | n/a |
| accepted guard status vs Cycle177 | pass | n/a | n/a |
| accepted guard status vs Cycle168 | pass | n/a | n/a |

## Cycle 177 Performance Snapshot

Cycle 177 adds an isoform-retention audit for branch-preserving terminal
replays. The new `bench/summarize_terminal_branch_retention.py` joins a
branch replay's applied TSV with `evaluate_sim.py --per-record-out` tables for
the source assembly and replay assembly, then compares the exact truth-hit
transcript set of each terminal source against the materialized branch record.
It reports retained, lost, and gained source-hit transcripts plus terminal-side
gap deltas for the retained hits. This is a truth-assisted calibration tool for
designing the de novo selector, not a truth-dependent assembler step.

The Cycle176 selected-terminal replay is now classified mechanically: all `4`
materialized rows improve the retained AT1G30814.1/AT1G30814.3 right gap, but
all `4` also lose the source's AT1G30814.2 exact hit. In aggregate, the
selected-terminal branches retain `8` source hits and lose `4`; the unique lost
transcript is `AT1G30814.2`, while the retained transcripts are
`AT1G30814.1;AT1G30814.3`. Therefore every selected-terminal row receives
`reject_loses_source_branch`. The full-bridge replay is worse: `5 / 5` rows
are `reject_uncontained_branch`, retaining `0` and losing `15` source hits.
Cycle177 keeps the Cycle176 accepted assembly unchanged.

Cycle 177 branch-retention audit:
`work/readterm-partial-to-full-cycle177/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle177/cycle177_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle177/cycle177_performance_details.tsv`.
The selected-terminal retention table is
`work/readterm-partial-to-full-cycle177/cycle177_selected_terminal_branch_retention.tsv`.
Cycle 167 is the explicit 10-cycle baseline and Cycle 176 is the previous
cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 167 | 10_cycle_baseline | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.19217995873265864 | 0.09905468747332881 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58597 | 1410.8433333333332 |
| 176 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 177 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |

| metric | Cycle 177 current | delta Cycle 177 vs Cycle 176 | delta Cycle 177 vs Cycle 167 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.1928668651461143 | 0 | +0.000686906413455673 |
| seed3 replay k-mer recall | 0.09923562486557717 | 0 | +0.000180937392248365 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 241 | 0 | 0 |
| seed3 replay assembly bases | 58846 | 0 | +249 |
| selected-terminal retention compared rows | 4 | n/a | n/a |
| selected-terminal rows retaining all source hits | 0 | n/a | n/a |
| selected-terminal rows losing source hits | 4 | n/a | n/a |
| selected-terminal retained/lost source hits | 8 / 4 | n/a | n/a |
| selected-terminal unique lost transcripts | AT1G30814.2 | n/a | n/a |
| selected-terminal reject_loses_source_branch rows | 4 | n/a | n/a |
| full-bridge reject_uncontained_branch rows | 5 | n/a | n/a |
| accepted guard status vs Cycle176 | pass | n/a | n/a |
| accepted guard status vs Cycle167 | pass | n/a | n/a |

## Cycle 176 Performance Snapshot

Cycle 176 tests the branch-preserving alternative to the rejected Cycle175
source suppression. The new
`bench/materialize_terminal_branch_preserving_bridges.py` appends selected
terminal bridge candidates as separate branch records while keeping the
terminal source record. This mirrors the assembler principle used by
path-based transcript reconstruction: do not collapse a shorter isoform branch
into a longer carrier; materialize a distinct branch only when it adds
supported transcript evidence.

Two diagnostics were replayed for the AT1G30814
`partial_terminal_mate_bridge_5` surface. Replaying the full component-contained
bridge sequences adds `5` records and `3392` bases, but they are all
truth-uncontained/path-chimeric (`5 / 5`) and reduce k-mer precision by
`0.0048613488531325`, so the full-bridge form is rejected. Replaying only the
read-supported `selected_terminal_extension_bases` segment is much cleaner:
it adds `4` branch records and `2381` bases, skips `2` exact duplicate
candidate sequences, and all `4` added branch records are truth-contained.
However, the all-transcript delta guard shows `0` interval improvements and
`0` k-mer improvements versus Cycle175; the added branches hit AT1G30814.1
and AT1G30814.3 only, where coverage is already provided by existing carriers.
They do not recover the AT1G30814.2 interval lost by the Cycle175 suppression
diagnostic. Cycle176 therefore keeps the Cycle175 accepted assembly instead of
promoting redundant branches.

Cycle 176 branch-preserving audit:
`work/readterm-partial-to-full-cycle176/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle176/cycle176_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle176/cycle176_performance_details.tsv`.
The selected-terminal branch replay is
`work/readterm-partial-to-full-cycle176/replay_cycle176_branch_preserving_selected_terminal.fa`.
Cycle 166 is the explicit 10-cycle baseline and Cycle 175 is the previous
cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 166 | 10_cycle_baseline | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.19184282353654203 | 0.09905468747332881 | 1.0 | 0 | 0 | 0.7966666666666666 | 239 | 57761 | 1410.8433333333332 |
| 175 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 176 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |

| metric | Cycle 176 current | delta Cycle 176 vs Cycle 175 | delta Cycle 176 vs Cycle 166 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.1928668651461143 | 0 | +0.00102404160957228 |
| seed3 replay k-mer recall | 0.09923562486557717 | 0 | +0.000180937392248365 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 241 | 0 | +2 |
| seed3 replay assembly bases | 58846 | 0 | +1085 |
| full-bridge diagnostic applied rows | 5 | n/a | n/a |
| full-bridge diagnostic uncontained/path-chimeric | 5 / 5 | n/a | n/a |
| selected-terminal branch applied rows | 4 | n/a | n/a |
| selected-terminal branch record statuses | truth_contained:4 | n/a | n/a |
| selected-terminal branch interval/kmer changes vs Cycle175 | 0 improved / 0 worsened; 0 kmer improved / 0 worsened | n/a | n/a |
| selected-terminal branch records/bases inflation vs Cycle175 | records +4; bases +2381 | n/a | n/a |
| accepted guard status vs Cycle175 | pass | n/a | n/a |
| accepted guard status vs Cycle166 | pass | n/a | n/a |

## Cycle 175 Performance Snapshot

Cycle 175 turns the Cycle174 contained-carrier audit into an explicit
source-suppression/replacement diagnostic. The new
`bench/summarize_terminal_source_suppression_candidates.py` converts
terminal-extension contained-carrier rows into the existing
`bench/apply_partial_internal_bridge_replacements.py` candidate schema,
requiring every carrier row for a terminal source to be same-transcript
compared, recommended, and non-worsening before emitting
`guarded_suppression_candidate`.

On the Cycle174 k13 terminal/mate-chain surface this identifies one guarded
candidate: `partial_terminal_mate_bridge_5`, carried by
`partial_internal_bridge_10` and `partial_terminal_mate_bridge_1`. All `12`
carrier rows improve the right terminal gap (`-244..-120`) and none worsens.
Applying that suppression diagnostically removes one `511` bp source record,
but the all-transcript delta guard fails: AT1G30814.2 loses `47` covered bases
and interval coverage drops by `0.0295783511642542`. Mean transcript coverage
falls by `9.85945038808334e-05` while full/contained recall remains unchanged.
Cycle175 therefore rejects the suppression and keeps the Cycle174 accepted
assembly. The result matches a key isoform-assembler rule: a longer contained
carrier is not a safe replacement when its extra branch makes it stop being an
exact-contained path for a different isoform; fullification must stitch or
extend the isoform-specific branch rather than collapse it into the longest
carrier.

Cycle 175 source-suppression audit:
`work/readterm-partial-to-full-cycle175/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle175/cycle175_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle175/cycle175_performance_details.tsv`.
The source-suppression candidates are in
`work/readterm-partial-to-full-cycle175/cycle175_terminal_source_suppression_candidates.tsv`.
Cycle 165 is the explicit 10-cycle baseline and Cycle 174 is the previous
cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 165 | 10_cycle_baseline | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.05333333333333334 | 0.19151186232594844 | 0.09889764747250947 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 57251 | 1411.3033333333333 |
| 174 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 175 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |

| metric | Cycle 175 current | delta Cycle 175 vs Cycle 174 | delta Cycle 175 vs Cycle 165 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | +0.00333333333333333 |
| seed3 replay mean transcript coverage | 0.1928668651461143 | 0 | +0.00135500282016587 |
| seed3 replay k-mer recall | 0.09923562486557717 | 0 | +0.000337977393067707 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 241 | 0 | +3 |
| seed3 replay assembly bases | 58846 | 0 | +1595 |
| source suppression candidate records | 1 | n/a | n/a |
| source suppression carrier rows | 12 | n/a | n/a |
| source suppression improved / worsened carrier rows | 12 / 0 | n/a | n/a |
| diagnostic suppressed records / bases | 1 / 511 | n/a | n/a |
| diagnostic source suppression guard vs Cycle174 | fail | n/a | n/a |
| diagnostic interval worsened rows vs Cycle174 | 1 | n/a | n/a |
| diagnostic affected transcript | AT1G30814.2 interval -47 bp | n/a | n/a |
| accepted guard status vs Cycle174 | pass | n/a | n/a |
| accepted guard status vs Cycle165 | pass | n/a | n/a |

## Cycle 174 Performance Snapshot

Cycle 174 explains the component-contained clipped terminal extensions found in
Cycle173. `bench/probe_partial_terminal_mate_chain_bridges.py` now reports
which component record contains each trimmed selected bridge through
`selected_component_containing_record_count` and
`selected_component_containing_records`, with entries formatted as
`record:orientation:offset`. The new
`bench/summarize_terminal_extension_contained_carriers.py` joins those
containing records to `evaluate_sim.py --per-record-out` and
`--per-transcript-out`, then compares terminal-source and carrier exact-hit
gaps on the same truth transcript.

On the same Cycle170 k13 terminal/mate-chain surface, the accepted guard still
selects `0` bridges. The `6` read-supported terminal-extension bridge rows
that passed the extension support gate are all contained by the same two
existing records: `partial_internal_bridge_10` and
`partial_terminal_mate_bridge_1`. Across the `12` bridge/carrier hit rows,
every carrier has a same-transcript comparison and improves the right-side
terminal gap relative to `partial_terminal_mate_bridge_5` (`terminal_side_gap_delta`
range `-244..-120`). None of the carriers contains a full truth transcript.
This moves the target from "materialize another terminal bridge" to "decide
whether the shorter source record should be suppressed or replaced by an
already-emitted better carrier without losing isoform-specific coverage".

Cycle174 is therefore a carrier-diagnostic cycle, not a recall gain. Full
recall, truth-contained recall, full/contained recall, partial recall, mean
transcript coverage, k-mer recall, precision, uncontained, and path-chimeric
are unchanged from Cycle173. The no-regression guard passes versus Cycle173
with `0 / 300` interval changes and `0 / 300` k-mer changes. Versus the
explicit Cycle164 10-cycle baseline, Cycle174 keeps `6 / 300` interval
improvements and `7 / 300` k-mer improvements with no regressions.

Cycle 174 contained-carrier audit:
`work/readterm-partial-to-full-cycle174/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle174/cycle174_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle174/cycle174_performance_details.tsv`.
The carrier table is
`work/readterm-partial-to-full-cycle174/cycle174_terminal_extension_contained_carriers.tsv`.
Cycle 164 is the explicit 10-cycle baseline and Cycle 173 is the previous
cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 164 | 10_cycle_baseline | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.05333333333333334 | 0.19143596448748604 | 0.09884302486352882 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 57235 | 1411.4633333333334 |
| 173 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 174 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |

| metric | Cycle 174 current | delta Cycle 174 vs Cycle 173 | delta Cycle 174 vs Cycle 164 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | +0.00333333333333333 |
| seed3 replay mean transcript coverage | 0.1928668651461143 | 0 | +0.00143090065862828 |
| seed3 replay k-mer recall | 0.09923562486557717 | 0 | +0.000392600002048354 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 241 | 0 | +3 |
| seed3 replay assembly bases | 58846 | 0 | +1611 |
| carrier ready / selection-pass / selected bridges | 231 / 0 / 0 | n/a | n/a |
| contained carrier candidate bridge rows | 6 | n/a | n/a |
| contained carrier hit rows | 12 | n/a | n/a |
| unique containing records | 2 | n/a | n/a |
| terminal-gap improved / unchanged / worsened carrier rows | 12 / 0 / 0 | n/a | n/a |
| terminal-side gap delta min/max | -244 / -120 | n/a | n/a |
| guard status vs Cycle173 | pass | n/a | n/a |
| guard status vs Cycle164 | pass | n/a | n/a |

## Cycle 173 Performance Snapshot

Cycle 173 moves the Cycle172 unsupported-island diagnostic into a
terminal-extension-specific bridge operation. Instead of requiring read-kmer
support across the whole selected bridge, which also scores older component
sequence, `bench/probe_partial_terminal_mate_chain_bridges.py` now measures
the newly added terminal-extension segment separately:
`selected_terminal_extension_bases`,
`selected_terminal_extension_read_kmers`,
`selected_terminal_extension_read_supported_kmers`,
`selected_terminal_extension_read_unsupported_kmers`,
`selected_terminal_extension_read_support_fraction`,
`selected_terminal_extension_read_unsupported_base_spans`,
`selected_terminal_extension_read_supported_prefix_bases`, and
`selected_terminal_extension_read_supported_suffix_bases`.
It also records `selected_read_unsupported_island_trim_left_bases` and
`selected_read_unsupported_island_trim_right_bases`.

The new `--selected-read-unsupported-island-trim terminal-extension` mode clips
only the read-unsupported island inside the newly added terminal-extension
sequence, preserving the terminal-adjacent supported flank. This is the
truth-free version of the read/path-support idea used by larger transcriptome
assemblers: keep supported local path sequence, but do not let an unsupported
internal island promote a whole bridge. Selection can now also require
`--min-selected-terminal-extension-read-kmer-support-fraction` and
`--max-selected-terminal-extension-read-unsupported-kmers`.

On the same Cycle170 k13 terminal/mate-chain surface, Cycle173 finds the next
blocking distinction. The probe still has `231` ready bridges. Of those, `198`
are non-terminal rows, `27` terminal rows lose all selected terminal-extension
bases after island trimming, and `6` right-boundary rows retain a read-supported
terminal extension with `0` extension-unsupported k-mers. All `6` are
component-contained after the island trim, so the accepted guard keeps
`--reject-selected-component-contained` and selects `0` bridges. This means the
current safe clipped flanks are real read-supported sequence, but they do not
add non-contained assembly information yet.

Cycle173 is therefore another full-conversion diagnostic, not a recall gain.
Full recall, truth-contained recall, full/contained recall, partial recall,
mean transcript coverage, k-mer recall, precision, uncontained, and
path-chimeric are unchanged from Cycle172. The no-regression guard passes
versus Cycle172 with `0 / 300` interval changes and `0 / 300` k-mer changes.
Versus the explicit Cycle163 10-cycle baseline, Cycle173 keeps `11 / 300`
interval improvements and `12 / 300` k-mer improvements with no regressions.

Cycle 173 terminal-extension island-trim audit:
`work/readterm-partial-to-full-cycle173/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle173/cycle173_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle173/cycle173_performance_details.tsv`.
Cycle 163 is the explicit 10-cycle baseline and Cycle 172 is the previous
cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 163 | 10_cycle_baseline | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.1903117315447938 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 57152 | 1412.8466666666666 |
| 172 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 173 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |

| metric | Cycle 173 current | delta Cycle 173 vs Cycle 172 | delta Cycle 173 vs Cycle 163 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | +0.01 |
| seed3 replay mean transcript coverage | 0.1928668651461143 | 0 | +0.00255513360132051 |
| seed3 replay k-mer recall | 0.09923562486557717 | 0 | +0.000675954786135413 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 241 | 0 | +3 |
| seed3 replay assembly bases | 58846 | 0 | +1694 |
| island-trim ready / selection-pass / selected bridges | 231 / 0 / 0 | n/a | n/a |
| terminal-boundary filtered rows | 27 | n/a | n/a |
| component-contained filtered rows | 6 | n/a | n/a |
| component-novel filtered rows | 0 | n/a | n/a |
| guard status vs Cycle172 | pass | n/a | n/a |
| guard status vs Cycle163 | pass | n/a | n/a |

## Cycle 172 Performance Snapshot

Cycle 172 turns the Cycle171 read-support gate into a localization diagnostic
for partial-to-full bridge candidates. `bench/probe_partial_terminal_mate_chain_bridges.py`
now reports where read-unsupported selected k-mers occur after trim:
`selected_read_unsupported_kmer_run_count`,
`selected_read_unsupported_kmer_run_offsets`,
`selected_read_unsupported_base_span_count`,
`selected_read_unsupported_base_spans`,
`selected_read_internal_unsupported_base_span_count`,
`selected_read_longest_unsupported_base_span_bases`,
`selected_read_supported_prefix_bases`, and
`selected_read_supported_suffix_bases`. Coordinates are half-open
`start:end` intervals. The probe also accepts
`--max-selected-read-internal-unsupported-base-spans` and
`--max-selected-read-longest-unsupported-base-span-bases`, so bridge selection
can distinguish terminal trim debt from internal unsupported islands.

On the same Cycle170 k13 terminal/mate-chain surface, the unfiltered Cycle172
diagnostic still has `231` ready bridges, `13` terminal-boundary pass rows,
and `2` selected rows without the island guard. The new coordinates show why
simple trimming is not enough: all `13` boundary-pass rows contain internal
read-unsupported base spans. Internal unsupported span count is `2 / 3 / 5`
min/median/max, longest unsupported span length is `63 / 84 / 133` bp, and
the supported prefix/suffix lengths are only `15 / 51 / 98` bp and
`13 / 93 / 93` bp. The accepted Cycle172 guard uses
`--max-selected-read-internal-unsupported-base-spans 0` with the existing
component-contained/novel guards, selecting `0` bridges and filtering all
`13` boundary-pass rows at the internal-unsupported gate before component
filters fire.

Cycle172 is therefore a localization/safety cycle, not a recall-improving
replay. Full recall, truth-contained recall, full/contained recall, partial
recall, mean transcript coverage, k-mer recall, precision, uncontained, and
path-chimeric are unchanged from Cycle171. The all-transcript no-regression
guard passes versus Cycle171 with `0 / 300` interval changes and `0 / 300`
k-mer changes. Versus the explicit Cycle162 10-cycle baseline, Cycle172 keeps
`11 / 300` interval improvements and `12 / 300` k-mer improvements with no
regressions.

Cycle 172 unsupported-island bridge audit:
`work/readterm-partial-to-full-cycle172/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle172/cycle172_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle172/cycle172_performance_details.tsv`.
Cycle 162 is the explicit 10-cycle baseline and Cycle 171 is the previous
cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 162 | 10_cycle_baseline | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.1902134514465137 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 57116 | 1412.8466666666666 |
| 171 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 172 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |

| metric | Cycle 172 current | delta Cycle 172 vs Cycle 171 | delta Cycle 172 vs Cycle 162 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | +0.01 |
| seed3 replay mean transcript coverage | 0.1928668651461143 | 0 | +0.00265341369960062 |
| seed3 replay k-mer recall | 0.09923562486557717 | 0 | +0.000675954786135413 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 241 | 0 | +3 |
| seed3 replay assembly bases | 58846 | 0 | +1730 |
| island surface ready / selection-pass / selected bridges | 231 / 13 / 2 | n/a | n/a |
| accepted island guard selected bridges | 0 | n/a | n/a |
| island guard internal-unsupported filtered rows | 13 | n/a | n/a |
| boundary-pass internal unsupported span count min/median/max | 2 / 3 / 5 | n/a | n/a |
| boundary-pass longest unsupported span bases min/median/max | 63 / 84 / 133 | n/a | n/a |
| boundary-pass supported prefix / suffix bases min/median/max | 15 / 51 / 98; 13 / 93 / 93 | n/a | n/a |
| guard status vs Cycle171 | pass | n/a | n/a |
| guard status vs Cycle162 | pass | n/a | n/a |

## Cycle 171 Performance Snapshot

Cycle 171 adds read-kmer support evidence to
`bench/probe_partial_terminal_mate_chain_bridges.py`. Terminal mate-chain
bridge rows now report the trimmed selected bridge sequence's read-support
profile: `selected_read_kmer_support_k`, `selected_read_kmers`,
`selected_read_supported_kmers`, `selected_read_unsupported_kmers`, and
`selected_read_support_fraction`. The probe can also require
`--min-selected-read-kmer-support-fraction` and/or
`--max-selected-read-unsupported-kmers`, with support counted at
`--selected-read-kmer-support-min-count`.

The Cycle171 replay reuses the Cycle170 k13 terminal/mate-chain surface with
the same read-kmer trim floor (`selected_read_kmer_trim_min_count=3`) and adds
a matching read-support floor (`selected_read_kmer_support_min_count=3`). The
unfiltered diagnostic surface still has `231` ready bridges, `13` terminal
boundary pass rows, and `2` selected rows without the new guard. However, all
`13` terminal-boundary pass rows have incomplete direct read support after
trimming: their selected 25-mer support fractions range from `0.791111111111`
to `0.863187588152`, with `61..142` unsupported selected 25-mers. The accepted
Cycle171 guard uses `--min-selected-read-kmer-support-fraction 1.0`,
`--max-selected-read-unsupported-kmers 0`,
`--reject-selected-component-contained`, and
`--max-selected-component-novel-kmers 0`. It selects `0` bridges; all `13`
selection-pass rows are filtered by the read-support fraction gate before the
component-contained/component-novel gates fire.

Cycle171 is therefore another safety/diagnostic partial-to-full cycle, not a
recall gain. Full recall, truth-contained recall, full/contained recall,
partial recall, mean transcript coverage, k-mer recall, precision,
uncontained, and path-chimeric are unchanged from Cycle170. The all-transcript
no-regression guard passes versus Cycle170 with `0 / 300` interval changes and
`0 / 300` k-mer changes. Versus the explicit Cycle161 10-cycle baseline, it
retains `11 / 300` interval improvements and `12 / 300` k-mer improvements
with no regressions.

Cycle 171 read-support bridge audit:
`work/readterm-partial-to-full-cycle171/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle171/cycle171_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle171/cycle171_performance_details.tsv`.
Cycle 161 is the explicit 10-cycle baseline and Cycle 170 is the previous
cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 161 | 10_cycle_baseline | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.1899950512281135 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 57036 | 1412.8466666666666 |
| 170 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 171 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |

| metric | Cycle 171 current | delta Cycle 171 vs Cycle 170 | delta Cycle 171 vs Cycle 161 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | +0.01 |
| seed3 replay mean transcript coverage | 0.1928668651461143 | 0 | +0.00287181391800082 |
| seed3 replay k-mer recall | 0.09923562486557717 | 0 | +0.000675954786135413 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 241 | 0 | +3 |
| seed3 replay assembly bases | 58846 | 0 | +1810 |
| readsupport surface ready / selection-pass / selected bridges | 231 / 13 / 2 | n/a | n/a |
| accepted readsupport guard selected bridges | 0 | n/a | n/a |
| readsupport guard support-fraction filtered rows | 13 | n/a | n/a |
| readsupport guard unsupported-kmer filtered rows | 0 | n/a | n/a |
| readsupport guard component-contained / component-novel filtered rows | 0 / 0 | n/a | n/a |
| surface selected read-kmer trimmed rows | 2 | n/a | n/a |
| guard status vs Cycle170 | pass | n/a | n/a |
| guard status vs Cycle161 | pass | n/a | n/a |

## Cycle 170 Performance Snapshot

Cycle 170 adds component-context evidence to
`bench/probe_partial_terminal_mate_chain_bridges.py`. Terminal mate-chain
bridge rows now report whether the trimmed selected bridge sequence is already
contained in an input component record, plus selected component k-mer counts:
`selected_component_kmers`, `selected_component_existing_kmers`,
`selected_component_novel_kmers`, `selected_component_novel_fraction`, and
`selected_component_contained`. The probe also accepts
`--reject-selected-component-contained`,
`--require-selected-component-novel-kmers`, and
`--max-selected-component-novel-kmers`.

The broad Cycle170 k13 terminal/mate-chain surface has `18` terminal
pair-window candidates, `67` mate-read candidates, `33` mate-chain records,
and `231` ready local bridges. Without the new component guard, `13` rows pass
the terminal-boundary selection filters and the conflict resolver selects `2`
AT1G30814 bridges. The first selected bridge is fully component-contained
(`541 / 541` selected 25-mers already in the component set, `0` novel, contained
in `partial_internal_bridge_10` and `partial_terminal_mate_bridge_1`) and adds
no transcript coverage. The second selected bridge carries `25` component-novel
25-mers; replaying the broad set creates `1` uncontained/path-chimeric record
and still produces no interval, k-mer, or full-recall gain. The accepted
Cycle170 guard therefore uses `--reject-selected-component-contained` plus
`--max-selected-component-novel-kmers 0`, selecting `0` bridges. It records
`3` component-contained filtered rows and `10` component-novel filtered rows.

AT4G10925 remains blocked: the current all-terminal k13 surface still has one
AT4G terminal bridge candidate, but it leaves
`terminal_boundary_extension_bases=0` and is filtered by the terminal-boundary
movement gate. A relaxed k13 terminal-walk probe finds `0` walk candidates.
Cycle170 is therefore a guard/diagnostic cycle, not a recall-improving replay:
full recall, truth-contained recall, full/contained recall, partial recall,
mean transcript coverage, k-mer recall, precision, uncontained, and path
chimeric are unchanged from Cycle169. The all-transcript no-regression guard
passes versus Cycle169 with `0 / 300` interval and k-mer changes; versus the
explicit Cycle160 10-cycle baseline, Cycle170 keeps the accumulated `11 / 300`
interval and `12 / 300` k-mer improvements.

Cycle 170 component-evidence audit:
`work/readterm-partial-to-full-cycle170/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle170/cycle170_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle170/cycle170_performance_details.tsv`.
Cycle 160 is the explicit 10-cycle baseline and Cycle 169 is the previous
cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 160 | 10_cycle_baseline | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.18977665100971328 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56956 | 1412.8466666666666 |
| 169 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |
| 170 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |

| metric | Cycle 170 current | delta Cycle 170 vs Cycle 169 | delta Cycle 170 vs Cycle 160 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | +0.01 |
| seed3 replay mean transcript coverage | 0.1928668651461143 | 0 | +0.00309021413640104 |
| seed3 replay k-mer recall | 0.09923562486557717 | 0 | +0.000675954786135413 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 241 | 0 | +3 |
| seed3 replay assembly bases | 58846 | 0 | +1890 |
| broad ready / selection-pass / selected bridges | 231 / 13 / 2 | n/a | n/a |
| broad selected component-contained / novel-kmer profile | 1 / 0;25 | n/a | n/a |
| rejected broad replay uncontained contigs | 1 | n/a | n/a |
| accepted component-guard selected bridges | 0 | n/a | n/a |
| component-guard contained / novel filtered rows | 3 / 10 | n/a | n/a |
| AT4G ready / selected terminal bridges | 1 / 0 | n/a | n/a |
| relaxed k13 terminal-walk candidates | 0 | n/a | n/a |
| guard status vs Cycle169 | pass | n/a | n/a |
| guard status vs Cycle160 | pass | n/a | n/a |

## Cycle 169 Performance Snapshot

Cycle 169 adds narrow replay filters to the terminal-extension materializer:
`--candidate-id`, `--gene-id`, `--transcript`, and `--terminal-record`.
These filters let a relaxed diagnostic surface be converted into a precisely
scoped replay without hand-editing TSVs. The accepted replay uses the new
`--gene-id AT1G30814` and `--terminal-record partial_terminal_mate_bridge_4`
filters to isolate a shared left-side dead-end walk after Cycle168.

The accepted Cycle169 materialization applies one equivalent 3-transcript
AT1G30814 group. It extends `partial_terminal_mate_bridge_4` by `53` bp to
`partial_terminal_extension_90`, suppresses the covered terminal record, and
keeps the replay record count unchanged. The candidate is a
`dominant_branch_dead_end` with `branch_points=1`, `branch_min_count_ratio=3`,
`branch_max_second_count=1`, path/read support `1`, and read-kmer safety
`pass` (`0` novel 25-mers, support fraction `1.0`). AT1G30814.3/.1/.2 left
gaps each shrink by `53` bp; AT1G30814.4 gains k-mer coverage from the same
sequence context but does not gain interval coverage.

Full transcript recall, truth-contained recall, and full-or-contained recall
remain explicitly `0`; this is another partial-depth step, not a full
transcript conversion. The measurable gain versus Cycle168 is mean transcript
coverage `0.19248554027303905 -> 0.1928668651461143`, k-mer recall
`0.09905468747332881 -> 0.09923562486557717`, and mean largest gap
`1410.8433333333332 -> 1410.3133333333333`. Precision/uncontained/path-chimeric
remain `1.0`/`0`/`0`, and record inflation does not increase. The all
transcript guard passes versus Cycle168 with `3 / 300` interval improvements,
`4 / 300` k-mer improvements, and no interval, k-mer, status, or full-recall
regressions. Versus the explicit Cycle159 10-cycle baseline, Cycle169 has
`11 / 300` interval improvements and `12 / 300` k-mer improvements with no
regressions.

AT4G10925 remains the top backlog. Reprobing the current AT4G left exact/broad
k13 mate-chain surface finds `17` ready bridge rows, but `0` selected rows
under the existing terminal-boundary movement gate; the one terminal-containing
AT4G row leaves `terminal_boundary_extension_bases=0`. Post-refresh therefore
still has `18` terminal targets, with AT4G10925.3 left gap `169` first and
`0` terminal-walk candidates under the stricter k=21 settings.

Cycle 169 filtered terminal-walk audit:
`work/readterm-partial-to-full-cycle169/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle169/cycle169_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle169/cycle169_performance_details.tsv`.
Cycle 159 is the explicit 10-cycle baseline and Cycle 168 is the previous
cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 159 | 10_cycle_baseline | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.18955825079131305 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56876 | 1412.8466666666666 |
| 168 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.19248554027303905 | 0.09905468747332881 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58793 | 1410.8433333333332 |
| 169 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.1928668651461143 | 0.09923562486557717 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58846 | 1410.3133333333333 |

| metric | Cycle 169 current | delta Cycle 169 vs Cycle 168 | delta Cycle 169 vs Cycle 159 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_25 recall | 0.31 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | +0.01 |
| seed3 replay mean transcript coverage | 0.1928668651461143 | +0.00038132487307525 | +0.00330861435480125 |
| seed3 replay k-mer recall | 0.09923562486557717 | +0.00018093739224836 | +0.00067595478613541 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.8033333333333333 | 0 | +0.01 |
| seed3 replay assembly records | 241 | 0 | +3 |
| seed3 replay assembly bases | 58846 | +53 | +1970 |
| seed3 replay mean largest gap bases | 1410.3133333333333 | -0.53 | -2.5333333333333 |
| accepted gene/transcripts | AT1G30814 / AT1G30814.3;AT1G30814.1;AT1G30814.2 | n/a | n/a |
| accepted terminal/output | partial_terminal_mate_bridge_4 / partial_terminal_extension_90 | n/a | n/a |
| accepted extension / remaining gap | 53 / 585 | n/a | n/a |
| accepted branch guard | dominant_branch_dead_end, points 1, ratio 3, second 1 | n/a | n/a |
| accepted read-kmer safety | pass, 0 novel, fraction 1.0 | n/a | n/a |
| guard status vs Cycle168 | pass | n/a | n/a |
| interval improved/worsened rows vs Cycle168 | 3 / 0 | n/a | n/a |
| k-mer improved/worsened rows vs Cycle168 | 4 / 0 | n/a | n/a |
| guard status vs Cycle159 | pass | n/a | n/a |
| interval improved/worsened rows vs Cycle159 | 11 / 0 | n/a | n/a |
| k-mer improved/worsened rows vs Cycle159 | 12 / 0 | n/a | n/a |
| AT4G k13 ready/selected bridges | 17 / 0 | n/a | n/a |
| post-refresh terminal targets | 18 | n/a | n/a |
| post-refresh terminal-walk candidates | 0 | n/a | n/a |
| next top terminal backlog | AT4G10925.3 left gap 169 | n/a | n/a |

## Cycle 168 Performance Snapshot

Cycle 168 adds an explicit remaining-gap gate to terminal-extension
materialization. `bench/materialize_partial_terminal_extensions.py` now reports
`gap_remaining_bases` in applied TSV rows and FASTA headers, summarizes
`top_gap_remaining_bases`, and accepts
`--max-candidate-gap-remaining-bases` to reject walk candidates that still leave
too much of the reported terminal gap after extension. This turns the
Cycle167/168 chain-continuation replay into a measurable gap-closing selector
instead of another generic max-extension append.

The accepted Cycle168 replay starts from the Cycle167 final assembly and
continues the AT3G63400.4 right-side chain under
`--require-walk-chain-continuation`, read-kmer safety, gap overrun `0`, and
remaining-gap caps. Round 1 extends `partial_terminal_extension_87` by `80` bp
to `partial_terminal_extension_88`, leaving `116` bp of right gap. Round 2
then uses a dominant-branch max-extension candidate with `branch_points=2`,
`branch_min_count_ratio=4`, `branch_max_second_count=1`, and read-kmer safety
`pass` (`0` novel 25-mers, support fraction `1.0`) to add the exact remaining
`116` bp and emit `partial_terminal_extension_89` with
`gap_remaining_bases=0`. AT3G63400.4 right gap moves from Cycle167 `196` bp to
`0` bp, and its interval coverage moves
`0.1520112254443405 -> 0.24368568755846587`.

Full transcript recall, truth-contained recall, and full-or-contained recall
remain explicitly `0`; this closes one side of one partial transcript but does
not yet produce a full transcript because AT3G63400.4 still has a `1617` bp
left gap. The global gain is therefore still partial-depth movement: mean
transcript coverage improves
`0.19217995873265864 -> 0.19248554027303905` versus Cycle167, while
precision/uncontained/path-chimeric remain `1.0`/`0`/`0` and record inflation
does not increase. The all-transcript guard passes versus Cycle167 with
`1 / 300` interval improvements, `0` interval regressions, `0` k-mer
regressions, and `0` full-recall losses. Versus the explicit Cycle158
10-cycle baseline, Cycle168 has `11 / 300` interval improvements and `12 / 300`
k-mer improvements with no regressions.

Cycle 168 chain-continuation gap-closing audit:
`work/readterm-partial-to-full-cycle168/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle168/cycle168_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle168/cycle168_performance_details.tsv`.
Cycle 158 is the explicit 10-cycle baseline and Cycle 167 is the previous
cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 158 | 10_cycle_baseline | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.18933985057291283 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56796 | 1412.9966666666667 |
| 167 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.19217995873265864 | 0.09905468747332881 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58597 | 1410.8433333333332 |
| 168 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.19248554027303905 | 0.09905468747332881 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58793 | 1410.8433333333332 |

| metric | Cycle 168 current | delta Cycle 168 vs Cycle 167 | delta Cycle 168 vs Cycle 158 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_25 recall | 0.31 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | +0.01 |
| seed3 replay mean transcript coverage | 0.19248554027303905 | +0.00030558154038041 | +0.00314568970012622 |
| seed3 replay k-mer recall | 0.09905468747332881 | 0 | +0.00049501739388705 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.8033333333333333 | 0 | +0.01 |
| seed3 replay assembly records | 241 | 0 | +3 |
| seed3 replay assembly bases | 58793 | +196 | +1997 |
| seed3 replay mean largest gap bases | 1410.8433333333332 | 0 | -2.1533333333335 |
| accepted chain rounds | 2 | n/a | n/a |
| round1 extension / remaining gap | 80 / 116 | n/a | n/a |
| round2 extension / remaining gap | 116 / 0 | n/a | n/a |
| round2 branch guard | dominant_branch_max_extension, points 2, ratio 4, second 1 | n/a | n/a |
| accepted gene/transcript | AT3G63400 / AT3G63400.4 | n/a | n/a |
| AT3G63400.4 right gap | 0 | -196 | n/a |
| guard status vs Cycle167 | pass | n/a | n/a |
| interval improved/worsened rows vs Cycle167 | 1 / 0 | n/a | n/a |
| k-mer improved/worsened rows vs Cycle167 | 0 / 0 | n/a | n/a |
| guard status vs Cycle158 | pass | n/a | n/a |
| interval improved/worsened rows vs Cycle158 | 11 / 0 | n/a | n/a |
| k-mer improved/worsened rows vs Cycle158 | 12 / 0 | n/a | n/a |
| post-refresh terminal targets | 18 | n/a | n/a |
| post-refresh terminal-walk candidates | 0 | n/a | n/a |
| next top terminal backlog | AT4G10925.3 left gap 169 | n/a | n/a |

## Cycle 167 Performance Snapshot

Cycle 167 converts the Cycle166 truth-guided trim into a truth-free selected
read-kmer end-trim selector for terminal mate-chain bridges. The bridge probe
now accepts `--selected-read-kmer-trim-k`,
`--selected-read-kmer-trim-min-count`, `--selected-read-kmer-trim-ends`, and
`--require-selected-read-kmer-trim`. When enabled, it counts canonical k-mers in
the input reads, trims selected bridge ends until the retained end has enough
read support, records the read-kmer trim in both selected TSV rows and FASTA
headers, and can reject candidate rows that would not require any read-kmer
trim at all.

The accepted Cycle167 replay starts from the Cycle166 trimmed assembly and
requires right-boundary movement plus a selected read-kmer right trim at count
`5`. This admits two right-side bridges and filters one otherwise passing
no-trim row: AT1G30814.2 from `partial_terminal_extension_74` to
`partial_terminal_mate_single_7` extends the right boundary by `92` bp, trims
`45` unsupported right-end bases, and materializes `511` bp; AT3G63400.4 from
`partial_terminal_extension_86` to `partial_terminal_mate_single_8` extends the
right boundary by `133` bp, trims `60` unsupported right-end bases, and
materializes `245` bp. A follow-on terminal-walk pass then consumes the new
AT3G63400 bridge with read-kmer safety (`0` novel 25-mers, support fraction
`1.0`) and adds the `80` bp `partial_terminal_extension_87`, reducing the
AT3G63400.4 right gap from Cycle166 `349` bp to `196` bp.

Full transcript recall, truth-contained recall, and full-or-contained recall
remain explicitly `0`; Cycle167 is still partial-to-longer-partial movement,
not a full transcript conversion. The gain is that already recovered partials
become longer under a truth-free gate: mean transcript coverage improves
`0.19184282353654203 -> 0.19217995873265864` versus Cycle166, while
precision/uncontained/path-chimeric remain `1.0`/`0`/`0`. AT1G30814.2 interval
coverage improves by `0.02957835116425425`; AT3G63400.4 improves by
`0.07156220767072029` after the bridge plus postwalk extension. The all
transcript guard passes versus Cycle166 with `2 / 300` interval improvements,
`0` interval regressions, `0` k-mer regressions, and `0` full-recall losses.
Versus the explicit Cycle157 10-cycle baseline, Cycle167 has `11 / 300`
interval improvements and `12 / 300` k-mer improvements with no regressions.

Cycle 167 partial-to-full read-kmer trim audit:
`work/readterm-partial-to-full-cycle167/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle167/cycle167_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle167/cycle167_performance_details.tsv`.
Cycle 157 is the explicit 10-cycle baseline and Cycle 166 is the previous
cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 157 | 10_cycle_baseline | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.1891214503545126 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56716 | 1413.2633333333333 |
| 166 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.19184282353654203 | 0.09905468747332881 | 1.0 | 0 | 0 | 0.7966666666666666 | 239 | 57761 | 1410.8433333333332 |
| 167 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.19217995873265864 | 0.09905468747332881 | 1.0 | 0 | 0 | 0.8033333333333333 | 241 | 58597 | 1410.8433333333332 |

| metric | Cycle 167 current | delta Cycle 167 vs Cycle 166 | delta Cycle 167 vs Cycle 157 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_25 recall | 0.31 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | 0 | +0.01 |
| seed3 replay mean transcript coverage | 0.19217995873265864 | +0.00033713519611661 | +0.00305850837814604 |
| seed3 replay k-mer recall | 0.09905468747332881 | 0 | +0.00049501739388705 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.8033333333333333 | +0.0066666666666667 | +0.01 |
| seed3 replay assembly records | 241 | +2 | +3 |
| seed3 replay assembly bases | 58597 | +836 | +1881 |
| seed3 replay mean largest gap bases | 1410.8433333333332 | 0 | -2.42 |
| accepted read-kmer-trim bridges | 2 | n/a | n/a |
| accepted bridge genes/transcripts | AT1G30814;AT3G63400 / AT1G30814.2;AT3G63400.4 | n/a | n/a |
| accepted bridge right trims / materialized bases | 45;60 / 511;245 | n/a | n/a |
| postwalk applied extension | AT3G63400.4 / partial_terminal_extension_87 / 80 bp | n/a | n/a |
| guard status vs Cycle166 | pass | n/a | n/a |
| interval improved/worsened rows vs Cycle166 | 2 / 0 | n/a | n/a |
| k-mer improved/worsened rows vs Cycle166 | 0 / 0 | n/a | n/a |
| guard status vs Cycle157 | pass | n/a | n/a |
| interval improved/worsened rows vs Cycle157 | 11 / 0 | n/a | n/a |
| k-mer improved/worsened rows vs Cycle157 | 12 / 0 | n/a | n/a |
| post-refresh terminal targets | 19 | n/a | n/a |
| post-refresh terminal-walk candidates | 1 | n/a | n/a |
| next top terminal backlog | AT4G10925.3 left gap 169 | n/a | n/a |
| next postwalk candidate | AT3G63400.4 right 80 bp from partial_terminal_extension_87, path edge 3 | n/a | n/a |

## Cycle 166 Performance Snapshot

Cycle 166 moves the partial-to-full bridge path from "safe but no-gain" terminal
mate bridges to boundary-moving, trimmed materializations. The mate-chain bridge
probe now reports where the selected terminal record lands inside the emitted
forward bridge (`terminal_boundary_side`, `terminal_record_offset`,
`terminal_record_occurrences`, and `terminal_boundary_extension_bases`) and can
require `--require-selected-terminal-boundary-extension` before a row is
materialized. This rejects rows that contain the terminal but only extend the
wrong side or re-materialize already covered downstream sequence.

The same probe now also has explicit selected-end trim controls:
`--selected-trim-left-bases` and `--selected-trim-right-bases`. These trims are
recorded in selected TSV rows and materialized FASTA headers, and are applied
only to selected bridge materializations. In the accepted Cycle166 replay, the
AT1G30814 left terminal bridge from `partial_terminal_extension_74` to
`partial_terminal_mate_single_16` moves the left boundary by `84` bases, but the
first `38` bases form a novel uncontained prefix. Trimming that prefix leaves a
`510` bp truth-contained bridge that safely extends AT1G30814.1/.2/.3 interval
coverage while preserving the shared terminal record.

The broad negative controls explain the new gate. A broad left boundary replay
selects two AT1G30814 bridges but creates `2` uncontained/path-chimeric records.
A broad right boundary replay selects AT1G30814 plus AT3G63400 and creates `1`
uncontained/path-chimeric record. Keeping the AT1G30814 right terminal bridge
without dropping the terminal is safe but no-op: k-mer recall and mean coverage
do not move. The accepted left trimmed replay is the first Cycle166 materialized
candidate that improves partial coverage with precision `1.0` and
uncontained/path-chimeric `0`/`0`.

Full transcript recall, truth-contained full recall, and full-or-contained
recall remain explicitly `0`; this is still partial-to-longer-partial movement,
not a full transcript conversion. The measurable gain is local but real:
interval-75 recall improves from Cycle165 `0.05333333333333334` to Cycle166
`0.056666666666666664`, mean transcript coverage improves
`0.19151186232594844 -> 0.19184282353654203`, k-mer recall improves
`0.09889764747250947 -> 0.09905468747332881`, and mean largest gap drops
`1411.3033333333333 -> 1410.8433333333332`. AT1G30814.1/.2/.3 each shrink
their left largest gap by `46` bp; AT1G30814.4 improves only in k-mer coverage.

The all-transcript guard passes versus Cycle165 with `3 / 300` interval
improvements, `4 / 300` k-mer improvements, and no interval, k-mer, status, or
full-recall regressions. Versus the explicit Cycle156 10-cycle baseline,
Cycle166 has `11 / 300` interval improvements and `12 / 300` k-mer improvements
with no regressions. Post-refresh still has `19` terminal targets. The post
terminal-walk probe still has `0` candidates (`13` no-walk and `6` ambiguous),
so the next cycle should turn this trimmed bridge into a truth-free trim/safety
selector and then attack the remaining AT4G10925 left bridge backlog.

Cycle 166 boundary-moving trimmed mate-bridge audit:
`work/readterm-partial-to-full-cycle166/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle166/cycle166_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle166/cycle166_performance_details.tsv`.
Cycle 156 is the explicit 10-cycle baseline and Cycle 165 is the previous
cycle.

| Cycle | Role | Full recall | Truth-contained recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 156 | 10_cycle_baseline | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.18875573602375736 | 0.09846749442678693 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56689 | 1413.6233333333332 |
| 165 | previous_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.05333333333333334 | 0.19151186232594844 | 0.09889764747250947 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 57251 | 1411.3033333333333 |
| 166 | current_cycle | 0.0 | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.056666666666666664 | 0.19184282353654203 | 0.09905468747332881 | 1.0 | 0 | 0 | 0.7966666666666666 | 239 | 57761 | 1410.8433333333332 |

| metric | Cycle 166 current | delta Cycle 166 vs Cycle 165 | delta Cycle 166 vs Cycle 156 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay truth-contained recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_25 recall | 0.31 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.056666666666666664 | +0.00333333333333333 | +0.01 |
| seed3 replay mean transcript coverage | 0.19184282353654203 | +0.000330961210593589 | +0.00308708751278466 |
| seed3 replay k-mer recall | 0.09905468747332881 | +0.000157040000819342 | +0.000587193046541881 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7966666666666666 | +0.0033333333333333 | +0.0033333333333333 |
| seed3 replay assembly records | 239 | +1 | +1 |
| seed3 replay assembly bases | 57761 | +510 | +1072 |
| seed3 replay mean largest gap bases | 1410.8433333333332 | -0.460000000000036 | -2.77999999999997 |
| accepted gene/transcripts | AT1G30814 / AT1G30814.3;AT1G30814.1;AT1G30814.2 | n/a | n/a |
| accepted boundary extension / trim-left / materialized bases | 84 / 38 / 510 | n/a | n/a |
| guard status vs Cycle165 | pass | n/a | n/a |
| interval improved/worsened rows vs Cycle165 | 3 / 0 | n/a | n/a |
| k-mer improved/worsened rows vs Cycle165 | 4 / 0 | n/a | n/a |
| guard status vs Cycle156 | pass | n/a | n/a |
| interval improved/worsened rows vs Cycle156 | 11 / 0 | n/a | n/a |
| k-mer improved/worsened rows vs Cycle156 | 12 / 0 | n/a | n/a |
| broad left boundary replay uncontained/path-chimeric | 2 / 2 | n/a | n/a |
| broad right boundary replay uncontained/path-chimeric | 1 / 1 | n/a | n/a |
| post-refresh terminal targets | 19 | n/a | n/a |
| post-refresh terminal-walk candidates | 0 | n/a | n/a |

## Cycle 165 Performance Snapshot

Cycle 165 adds a small-extension cap to the terminal-extension materializer so
that low-support dead-end walks can be admitted only when they are explicitly
short. `bench/materialize_partial_terminal_extensions.py` now accepts
`--max-candidate-extension-bases`, reports
`filtered_extension_bases_rows` and `max_candidate_extension_bases`, and
rejects over-cap candidates before equivalent-sequence grouping. This gives the
partial-to-full loop a narrow way to consume tiny, read-kmer-supported terminal
walks without reopening broad long dead-end materialization.

The cycle first re-probed the Cycle164 AT4G10925 left terminal
`partial_terminal_mate_bridge_3`. Broad and exact-boundary pair windows still
produce terminal-pair support, but the side-aware terminal-source bridge selector
finds `0` selected rows. Dropping the terminal-source requirement selects one
mate-to-terminal diagnostic bridge, but strict evaluation shows no improvement:
it replaces `partial_terminal_mate_bridge_3` with a longer redundant
`partial_terminal_mate_bridge_4`, leaves AT4G10925 covered intervals unchanged,
and therefore is rejected as a no-gain replay.

The accepted Cycle165 replay consumes the remaining Cycle164 AT3G63400 left
dead-end walk group. Materialization requires `dead_end`, path edge/read
support `1`, branch points `0`, read-kmer safety with `0` novel 25-mers and
support fraction `1.0`, gap overrun `0`, equivalent transcript count `3`, and
the new `--max-candidate-extension-bases 20` cap. The applied row emits
`partial_terminal_extension_86`, suppresses the covered `MinTx_cp57` source,
and adds `16` net assembly bases. The new record is truth-contained with `0`
novel k-mers and covers AT3G63400.1/.3/.4.

This still is not a full transcript conversion: full recall and full/contained
recall remain `0`, and partial interval recall remains
`0.6533333333333333`. The measurable gain is on partial coverage: mean
transcript coverage improves
`0.19143596448748604 -> 0.19151186232594844`, k-mer recall improves
`0.09884302486352882 -> 0.09889764747250947`, and mean largest gap drops
`1411.4633333333334 -> 1411.3033333333333`. Precision,
uncontained-contig, and path-chimeric counts remain `1.0`/`0`/`0`.
AT3G63400.1/.3/.4 each shrink their left gaps by `16` bp. Post-Cycle165
terminal refresh still has `19` terminal targets, but the post terminal-walk
probe now has `0` walk candidates; the next cycle should return to AT4G10925
left-side mate/pair stitch evidence or a new bridge direction signal rather
than trying another simple terminal walk.

The all-transcript guard passes versus Cycle164 with `3 / 300` interval
improvements, `3 / 300` k-mer improvements, `3 / 300` largest-gap improvements,
and no interval, k-mer, status, or full-recall regressions. Versus the explicit
Cycle155 10-cycle baseline, Cycle165 has `8 / 300` interval improvements,
`8 / 300` k-mer improvements, and no regressions.

Cycle 165 capped dead-end terminal-walk audit:
`work/readterm-partial-to-full-cycle165/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle165/cycle165_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle165/cycle165_performance_details.tsv`.
Cycle 155 is the explicit 10-cycle baseline and Cycle 164 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 155 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.18853733580535711 | 0.09846749442678693 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56609 | 1413.89 |
| 164 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.05333333333333334 | 0.19143596448748604 | 0.09884302486352882 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 57235 | 1411.4633333333334 |
| 165 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.05333333333333334 | 0.19151186232594844 | 0.09889764747250947 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 57251 | 1411.3033333333333 |

| metric | Cycle 165 current | delta Cycle 165 vs Cycle 164 | delta Cycle 165 vs Cycle 155 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_25 recall | 0.31 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.05333333333333334 | 0 | +0.00666666666666667 |
| seed3 replay mean transcript coverage | 0.19151186232594844 | +7.58978384624021e-05 | +0.00297452652059133 |
| seed3 replay k-mer recall | 0.09889764747250947 | +5.46226089806479e-05 | +0.000430153045722539 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7933333333333333 | 0 | 0 |
| seed3 replay assembly records | 238 | 0 | 0 |
| seed3 replay assembly bases | 57251 | +16 | +642 |
| seed3 replay mean largest gap bases | 1411.3033333333333 | -0.160000000000082 | -2.58666666666682 |
| AT4G broad pair-window candidate rows | 12 | n/a | n/a |
| AT4G exact-boundary candidate rows | 12 | n/a | n/a |
| AT4G terminal-source selected rows | 0 | n/a | n/a |
| AT4G no-source diagnostic selected rows | 1 | n/a | n/a |
| accepted applied walk rows | 1 | n/a | n/a |
| accepted gene/transcripts | AT3G63400 / AT3G63400.1;AT3G63400.3;AT3G63400.4 | n/a | n/a |
| accepted extension/read support | 16 / 1 | n/a | n/a |
| accepted max candidate extension bases | 20 | n/a | n/a |
| accepted equivalent transcript floor | 3 | n/a | n/a |
| accepted read-kmer safe rows | 1 | n/a | n/a |
| guard status vs Cycle164 | pass | n/a | n/a |
| interval improved/worsened rows vs Cycle164 | 3 / 0 | n/a | n/a |
| k-mer improved/worsened rows vs Cycle164 | 3 / 0 | n/a | n/a |
| guard status vs Cycle155 | pass | n/a | n/a |
| interval improved/worsened rows vs Cycle155 | 8 / 0 | n/a | n/a |
| k-mer improved/worsened rows vs Cycle155 | 8 / 0 | n/a | n/a |
| post-refresh terminal targets | 19 | n/a | n/a |
| post-refresh top remaining gap | 169 | n/a | n/a |
| post-refresh terminal-walk candidates | 0 | n/a | n/a |

## Cycle 164 Performance Snapshot

Cycle 164 moves the partial-to-full effort from the already closed
AT4G10925.5 right terminal to the remaining left/source-side gap.
`bench/probe_partial_terminal_mate_chain_bridges.py` now has a side-aware
terminal orientation mode: right terminal records are tested in forward
coordinates, left terminal records are tested in reverse-complement
coordinates, and emitted bridge sequences are normalized back to the forward
component orientation. The probe also accepts repeatable `--terminal-record`
filters for narrow replay and avoids materialized-record name collisions with
records already present in the component FASTA.

The broad left-side k=13 side-aware bridge run found three selected rows, but
that replay introduced `2` uncontained and `2` path-chimeric records. That
broad materialization is therefore rejected. The accepted replay narrows the
same primitive to the AT4G10925 left terminal source
`partial_terminal_extension_79`, selecting one bridge from
`partial_terminal_extension_79` to `partial_terminal_mate_chain_8`. Both source
and target are consumed in reverse-complement coordinates
(`source_orientation=-`, `target_orientation=-`), the k=13 walk contributes
`10` extension bases with `3` overlap-equivalent bases, and the emitted forward
record is `partial_terminal_mate_bridge_3` with `230` bases. The per-record
audit marks that bridge truth-contained with `0` novel k-mers and precision
`1.0`.

This is still not full transcript recovery, so the full/full-contained columns
remain explicit and unchanged at `0`. The gain is a longer left-side
AT4G10925 partial: AT4G10925.5 left gap shrinks from `311` bp to `228` bp
while its right gap stays `0`; the other AT4G10925 isoforms shrink their left
gaps by the same `83` bp span. Aggregate partial recall stays
`0.6533333333333333`, but interval-75 recall improves
`0.04666666666666667 -> 0.05333333333333334`, mean transcript coverage
improves `0.1903117315447938 -> 0.19143596448748604`, and k-mer recall
improves `0.09855967007944176 -> 0.09884302486352882`. Precision,
uncontained-contig, and path-chimeric counts remain `1.0`/`0`/`0` on the
accepted replay.

The all-transcript guard passes versus Cycle163 with `5 / 300` interval
improvements, `5 / 300` k-mer improvements, `5 / 300` largest-gap
improvements, and no interval, k-mer, status, or full-recall regressions.
Versus the explicit Cycle154 10-cycle baseline, the same five AT4G10925 rows
improve with no regressions. Post-Cycle164 target refresh still has `19`
terminal targets; AT4G10925.3 is now the top remaining left gap at `169` bp,
and AT4G10925.5 remains left-partial at `228` bp. A post-refresh terminal walk
finds `3` AT3G left candidates, but no gap-bounded ambiguous-prefix AT4G row,
so the next cycle should continue with mate/pair-supported left bridge
extensions or stitch suppression rather than another simple terminal walk.

Cycle 164 side-aware terminal mate-chain bridge audit:
`work/readterm-partial-to-full-cycle164/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle164/cycle164_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle164/cycle164_performance_details.tsv`.
Cycle 154 is the explicit 10-cycle baseline and Cycle 163 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 154 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.30666666666666664 | 0.04666666666666667 | 0.18831893558695692 | 0.09846749442678693 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56529 | 1414.1566666666668 |
| 163 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.1903117315447938 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 57152 | 1412.8466666666666 |
| 164 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.05333333333333334 | 0.19143596448748604 | 0.09884302486352882 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 57235 | 1411.4633333333334 |

| metric | Cycle 164 current | delta Cycle 164 vs Cycle 163 | delta Cycle 164 vs Cycle 154 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_25 recall | 0.31 | 0 | +0.00333333333333335 |
| seed3 replay interval_covered_75 recall | 0.05333333333333334 | +0.00666666666666667 | +0.00666666666666667 |
| seed3 replay mean transcript coverage | 0.19143596448748604 | +0.00112423294269223 | +0.00311702890052912 |
| seed3 replay k-mer recall | 0.09884302486352882 | +0.000283354784087059 | +0.000375530436741892 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7933333333333333 | 0 | 0 |
| seed3 replay assembly records | 238 | 0 | 0 |
| seed3 replay assembly bases | 57235 | +83 | +706 |
| seed3 replay mean largest gap bases | 1411.4633333333334 | -1.38333333333321 | -2.69333333333338 |
| left pair-window candidate rows | 12 | n/a | n/a |
| left mate-sequence candidate rows | 28 | n/a | n/a |
| left mate-chain output records | 15 | n/a | n/a |
| broad side-aware k13 selected rows | 3 | n/a | n/a |
| accepted terminal record filter | partial_terminal_extension_79 | n/a | n/a |
| accepted selected bridge rows | 1 | n/a | n/a |
| accepted materialized bridge | partial_terminal_mate_bridge_3 | n/a | n/a |
| accepted source/target orientation | - / - | n/a | n/a |
| accepted walk k / extension bases | 13 / 10 | n/a | n/a |
| accepted overlap/gap equivalent bases | 3 / 0 | n/a | n/a |
| accepted bridged bases | 230 | n/a | n/a |
| accepted path minimum edge count | 1 | n/a | n/a |
| guard status vs Cycle163 | pass | n/a | n/a |
| interval improved/worsened rows vs Cycle163 | 5 / 0 | n/a | n/a |
| k-mer improved/worsened rows vs Cycle163 | 5 / 0 | n/a | n/a |
| guard status vs Cycle154 | pass | n/a | n/a |
| post-refresh terminal targets | 19 | n/a | n/a |
| post-refresh top remaining gap | 169 | n/a | n/a |
| post-refresh gap-bounded ambiguous-prefix rows | 0 | n/a | n/a |

## Cycle 163 Performance Snapshot

Cycle 163 moves the AT4G10925.5 right-side chain from broad capped walks to a
gap-bounded ambiguous-prefix closure. `bench/probe_partial_terminal_walk_extensions.py`
now accepts `--allow-gap-bounded-ambiguous-prefix` plus
`--max-ambiguous-prefix-gap-overrun-bases`, reports
`gap_bounded_ambiguous_prefix_rows`, and records the new probe settings in the
summary TSV. The new path only emits right-side candidates when an ambiguous
walk has already produced enough unambiguous prefix to close the reported
terminal gap; it trims the emitted sequence to exactly that gap and marks the
walk as `ambiguous_prefix` with an explicit
`*_ambiguous_prefix_gap_bound` stop reason.

The accepted Cycle163 replay starts from Cycle162 and converts the residual
AT4G10925.5 right gap on `partial_terminal_extension_84`. The underlying k=21
walk reaches `38` bp before the next branch; with a `36` bp reported right gap
and `--max-ambiguous-prefix-gap-overrun-bases 2`, the probe emits exactly the
36 bp prefix
`CTTTTTCCTAATTTCTATTTGGTTTTTGGAATTGAA`. The row carries path edge/read support
`4`, `branch_points=1`, `branch_min_count_ratio=6`,
`branch_max_second_count=1`, and stop reason
`dominant_branch_ambiguous_prefix_gap_bound`. A paired probe with overrun cap
`1` emits `0` walk candidates, proving the residual closure is cap-bound.
Materialization requires the explicit new stop reason, chain continuation,
read-kmer safety, path support `>= 4`, branch ratio `>= 6`, second-best branch
count `<= 1`, gap-closed fraction `1.0`, and gap overrun `<= 0`; it suppresses
`partial_terminal_extension_84` and emits `partial_terminal_extension_85`. A
paired materializer replay that only allows `dominant_branch_max_extension`
filters the same row as `filtered_walk_stop_reason`.

This still is not full transcript recovery, and the full/full-contained columns
are intentionally kept in the table: both remain `0`. The concrete improvement
is that AT4G10925.5 moves from interval coverage `0.7158067158067158` to
`0.7452907452907452`; its right gap is closed from `36` bp to `0`, while the
left gap remains `311` bp. Aggregate partial recall and interval-75 recall stay
flat at `0.6533333333333333` and `0.04666666666666667`; k-mer recall also stays
flat because the right-terminal k-mers were already represented. Mean
transcript coverage improves
`0.1902134514465137 -> 0.1903117315447938`, with precision,
uncontained-contig, and path-chimeric counts preserved at `1.0`/`0`/`0`.

The all-transcript guard passes versus Cycle162 with `1 / 300` interval
improvement and no interval, k-mer, status, or full-recall regressions. Versus
the explicit Cycle153 10-cycle baseline, Cycle163 has `8 / 300` interval
improvements, `9 / 300` k-mer improvements, `5 / 300` largest-gap improvements,
and no regressions. Post-Cycle163 target refresh drops to `19` terminal
targets: AT4G10925.5 now has only the `311` bp left gap, and the post probe
finds no further gap-bounded ambiguous-prefix candidate. The next conversion
work should therefore switch from right-prefix closure to left/source-side
bridge, extend, or stitch evidence for that remaining gap.

Cycle 163 gap-bounded ambiguous-prefix audit:
`work/readterm-partial-to-full-cycle163/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle163/cycle163_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle163/cycle163_performance_details.tsv`.
Cycle 153 is the explicit 10-cycle baseline and Cycle 162 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 153 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.30666666666666664 | 0.04666666666666667 | 0.18738610736041048 | 0.09822510659943534 | 1.0 | 0 | 0 | 0.7866666666666666 | 236 | 55519 | 1414.6566666666668 |
| 162 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.1902134514465137 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 57116 | 1412.8466666666666 |
| 163 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.1903117315447938 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 57152 | 1412.8466666666666 |

| metric | Cycle 163 current | delta Cycle 163 vs Cycle 162 | delta Cycle 163 vs Cycle 153 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_25 recall | 0.31 | 0 | +0.00333333333333335 |
| seed3 replay interval_covered_75 recall | 0.04666666666666667 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.1903117315447938 | +9.82800982801124e-05 | +0.00292562418438333 |
| seed3 replay k-mer recall | 0.09855967007944176 | 0 | +0.00033456348000642 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7933333333333333 | 0 | +0.00666666666666671 |
| seed3 replay assembly records | 238 | 0 | +2 |
| seed3 replay assembly bases | 57152 | +36 | +1633 |
| seed3 replay mean largest gap bases | 1412.8466666666666 | 0 | -1.81000000000017 |
| probe gap-bounded ambiguous-prefix rows | 1 | n/a | n/a |
| probe overrun-cap reject walk candidates | 0 | n/a | n/a |
| accepted materialized walk rows | 1 | n/a | n/a |
| accepted terminal gap bases | 36 | n/a | n/a |
| accepted gap overrun bases | 0 | n/a | n/a |
| stop-reason reject-demo filtered rows | 1 | n/a | n/a |
| all-transcript interval improved rows vs Cycle162 | 1 / 300 | +1 | n/a |
| all-transcript interval worsened rows vs Cycle162 | 0 / 300 | 0 | n/a |
| all-transcript k-mer worsened rows vs Cycle162 | 0 / 300 | 0 | n/a |
| retained/improved interval rows vs Cycle153 | 8 / 300 | n/a | n/a |
| retained/improved k-mer rows vs Cycle153 | 9 / 300 | n/a | n/a |
| post-refresh terminal targets | 19 | n/a | n/a |
| post-refresh walk candidates | 3 | n/a | n/a |
| post-refresh gap-bounded ambiguous-prefix rows | 0 | n/a | n/a |
| post-refresh ambiguous rows | 3 | n/a | n/a |

## Cycle 162 Performance Snapshot

Cycle 162 adds a terminal-gap overrun guard to the materializer before applying
the next AT4G10925.5 right-terminal extension. `bench/materialize_partial_terminal_extensions.py`
now accepts `--max-candidate-gap-overrun-bases`, reports
`filtered_gap_overrun_rows` and `max_candidate_gap_overrun_bases`, and writes
`gap_bases` plus `gap_overrun_bases` to the applied TSV. This lets late-chain
terminal extensions require that an extension stays within the reported
terminal gap, which becomes important once the remaining gap is smaller than
the local-walk max extension cap.

The accepted Cycle162 replay starts from Cycle161 and applies the next
AT4G10925.5 right-side dominant-branch walk from
`partial_terminal_extension_83`: an `80` bp walk against a `116` bp right gap,
with `gap_overrun_bases=0`, `branch_points=1`, `branch_min_count_ratio=5`,
`branch_max_second_count=1`, path edge/read support `4`, stop reason
`dominant_branch_max_extension`, `0` novel read-observed 25-mers, and read-kmer
support fraction `1.0`. Materialization requires the explicit stop reason,
chain continuation, read-kmer safety, minimum path support `4`, branch ratio
`>= 5`, second-best branch count `<= 1`, gap-closed fraction `>= 0.1`, and
gap overrun `<= 0`. It suppresses `partial_terminal_extension_83` and emits
`partial_terminal_extension_84`. A paired rejection replay with branch ratio
floor `6` filters the same candidate as `filtered_branch`; the new overrun
guard is covered by a unit test and records `0` filtered rows on this accepted
real replay.

This is still not full transcript recovery. Full recall and full/contained
recall remain `0`, partial recall remains `0.6533333333333333`,
interval-25/75 recall remain `0.31` and `0.04666666666666667`, and k-mer recall
remains `0.09855967007944176` versus Cycle161. The measurable gain is mean
transcript coverage `0.1899950512281135 -> 0.1902134514465137`, with precision,
uncontained-contig, and path-chimeric counts preserved at `1.0`/`0`/`0`. The
all-transcript guard passes versus Cycle161 with `1 / 300` interval improvement
and no interval, k-mer, status, or full-recall regressions. Versus the explicit
Cycle152 10-cycle baseline, Cycle162 has `8 / 300` interval improvements,
`9 / 300` k-mer improvements, `5 / 300` largest-gap improvements, and no
regressions.

Post-Cycle162 target refresh still has `20` terminal targets. AT4G10925.5's
right gap is now only `36` bases on `partial_terminal_extension_84`; the next
right probe is `ambiguous_walk` rather than a clean candidate, with one
accepted dominant branch already traversed before the next branch stop. The
next cycle should inspect that short remaining gap with a tighter gap-bounded
walk or mate/tiny-gap strategy rather than applying another broad `80` bp
walk.

Cycle 162 gap-overrun guard audit:
`work/readterm-partial-to-full-cycle162/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle162/cycle162_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle162/cycle162_performance_details.tsv`.
Cycle 152 is the explicit 10-cycle baseline and Cycle 161 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 152 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.30666666666666664 | 0.04666666666666667 | 0.18736447741544413 | 0.09821827877331275 | 1.0 | 0 | 0 | 0.7866666666666666 | 236 | 55517 | 1414.6566666666668 |
| 161 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.1899950512281135 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 57036 | 1412.8466666666666 |
| 162 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.1902134514465137 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 57116 | 1412.8466666666666 |

| metric | Cycle 162 current | delta Cycle 162 vs Cycle 161 | delta Cycle 162 vs Cycle 152 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_25 recall | 0.31 | 0 | +0.00333333333333335 |
| seed3 replay interval_covered_75 recall | 0.04666666666666667 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.1902134514465137 | +0.000218400218400194 | +0.00284897403106957 |
| seed3 replay k-mer recall | 0.09855967007944176 | 0 | +0.000341391306129007 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7933333333333333 | 0 | +0.00666666666666671 |
| seed3 replay assembly records | 238 | 0 | +2 |
| seed3 replay assembly bases | 57116 | +80 | +1599 |
| seed3 replay mean largest gap bases | 1412.8466666666666 | 0 | -1.81000000000017 |
| accepted materialized walk rows | 1 | n/a | n/a |
| accepted terminal gap bases | 116 | n/a | n/a |
| accepted gap overrun bases | 0 | n/a | n/a |
| max candidate gap overrun bases | 0 | n/a | n/a |
| gap-overrun filtered rows | 0 | n/a | n/a |
| branch-ratio reject-demo filtered rows | 1 | n/a | n/a |
| all-transcript interval improved rows vs Cycle161 | 1 / 300 | +1 | n/a |
| all-transcript interval worsened rows vs Cycle161 | 0 / 300 | 0 | n/a |
| all-transcript k-mer worsened rows vs Cycle161 | 0 / 300 | 0 | n/a |
| retained/improved interval rows vs Cycle152 | 8 / 300 | n/a | n/a |
| retained/improved k-mer rows vs Cycle152 | 9 / 300 | n/a | n/a |
| post-refresh terminal targets | 20 | n/a | n/a |
| post-refresh walk candidates | 3 | n/a | n/a |
| post-refresh dominant-branch walk candidates | 0 | n/a | n/a |
| post-refresh ambiguous rows | 4 | n/a | n/a |

## Cycle 161 Performance Snapshot

Cycle 161 keeps the AT4G10925.5 right-terminal chain moving while improving
the audit trail for chained dominant-branch extensions. `bench/materialize_partial_terminal_extensions.py`
now writes `walk_stop_reason`, `branch_points`, `branch_min_count_ratio`, and
`branch_max_second_count` into each materialized partial-terminal-extension
FASTA header. The applied TSV already carried those columns; recording them in
the emitted FASTA makes later chain-continuation checks and manual inspections
less dependent on sidecar files when a partial record is reused across cycles.

The accepted Cycle161 replay starts from the Cycle160 assembly and applies the
next AT4G10925.5 right-side dominant-branch walk from
`partial_terminal_extension_82`: an `80` bp walk with `branch_points=1`,
`branch_min_count_ratio=12`, `branch_max_second_count=1`, path edge/read
support `5`, stop reason `dominant_branch_max_extension`, `0` novel
read-observed 25-mers, and read-kmer support fraction `1.0`. Materialization
requires the explicit stop reason, chain continuation, read-kmer safety,
minimum path support `5`, branch ratio `>= 12`, second-best branch count `<= 1`,
and gap-closed fraction `>= 0.1`. It suppresses
`partial_terminal_extension_82`, emits `partial_terminal_extension_83`, and
records the branch provenance in the new FASTA header. A paired rejection replay
with branch ratio floor `13` filters the same candidate as `filtered_branch`.

This is still partial-to-partial extension, not full transcript recovery. Full
recall and full/contained recall remain `0`, partial recall remains
`0.6533333333333333`, interval-25/75 recall remain `0.31` and
`0.04666666666666667`, and k-mer recall remains `0.09855967007944176` versus
Cycle160. The measurable gain is mean transcript coverage
`0.18977665100971328 -> 0.1899950512281135`, with precision,
uncontained-contig, and path-chimeric counts preserved at `1.0`/`0`/`0`. The
all-transcript guard passes versus Cycle160 with `1 / 300` interval
improvement and no interval, k-mer, status, or full-recall regressions. Versus
the explicit Cycle151 10-cycle baseline, Cycle161 has `10 / 300` interval
improvements, `12 / 300` k-mer improvements, `5 / 300` largest-gap
improvements, and no regressions.

Post-Cycle161 target refresh still has `20` terminal targets. AT4G10925.5's
right gap is now `116` bases on `partial_terminal_extension_83`, and another
right-side dominant-branch candidate remains visible: `80` bp, one branch
point, branch ratio `5`, second-best count `1`, and path edge count `4`. The
next cycle can validate that candidate under the same read-kmer,
chain-continuation, second-count, and all-transcript guards, but the decreasing
branch ratio/support should keep the acceptance surface narrow.

Cycle 161 materialized-header provenance audit:
`work/readterm-partial-to-full-cycle161/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle161/cycle161_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle161/cycle161_performance_details.tsv`.
Cycle 151 is the explicit 10-cycle baseline and Cycle 160 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 151 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.30666666666666664 | 0.04666666666666667 | 0.18728804880555222 | 0.0981363448598418 | 1.0 | 0 | 0 | 0.7866666666666666 | 236 | 55493 | 1414.6566666666668 |
| 160 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.18977665100971328 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56956 | 1412.8466666666666 |
| 161 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.1899950512281135 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 57036 | 1412.8466666666666 |

| metric | Cycle 161 current | delta Cycle 161 vs Cycle 160 | delta Cycle 161 vs Cycle 151 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_25 recall | 0.31 | 0 | +0.00333333333333335 |
| seed3 replay interval_covered_75 recall | 0.04666666666666667 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.1899950512281135 | +0.000218400218400222 | +0.00270700242256128 |
| seed3 replay k-mer recall | 0.09855967007944176 | 0 | +0.000423325219599965 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7933333333333333 | 0 | +0.00666666666666671 |
| seed3 replay assembly records | 238 | 0 | +2 |
| seed3 replay assembly bases | 57036 | +80 | +1543 |
| seed3 replay mean largest gap bases | 1412.8466666666666 | 0 | -1.81000000000017 |
| accepted materialized walk rows | 1 | n/a | n/a |
| accepted materializer max branch points | 1 | n/a | n/a |
| accepted materializer min branch ratio | 12.0 | n/a | n/a |
| accepted materializer max second count | 1 | n/a | n/a |
| branch-ratio reject-demo filtered rows | 1 | n/a | n/a |
| materialized FASTA branch provenance | walk_stop_reason;branch_points;branch_min_count_ratio;branch_max_second_count | n/a | n/a |
| all-transcript interval improved rows vs Cycle160 | 1 / 300 | +1 | n/a |
| all-transcript interval worsened rows vs Cycle160 | 0 / 300 | 0 | n/a |
| all-transcript k-mer worsened rows vs Cycle160 | 0 / 300 | 0 | n/a |
| retained/improved interval rows vs Cycle151 | 10 / 300 | n/a | n/a |
| retained/improved k-mer rows vs Cycle151 | 12 / 300 | n/a | n/a |
| post-refresh terminal targets | 20 | n/a | n/a |
| post-refresh walk candidates | 4 | n/a | n/a |
| post-refresh dominant-branch walk candidates | 1 | n/a | n/a |
| post-refresh ambiguous rows | 3 | n/a | n/a |

## Cycle 160 Performance Snapshot

Cycle 160 resolves the next AT4G10925.5 right-side branch by adding a
probe-side cap on alternate branch support. `bench/probe_partial_terminal_walk_extensions.py`
now accepts `--max-dominant-branch-second-count` and records that threshold in
the probe summary. This lets the probe continue through more than one locally
dominant branch only when every accepted branch has a bounded second-best edge
count, matching the materializer-side `--max-candidate-branch-second-count`
guard added in Cycle159.

The accepted Cycle160 probe starts from the Cycle159 assembly, allows at most
`2` dominant branch points, requires top branch edge count `>= 3`, top/second
ratio `>= 5`, and second-best count `<= 1`. It emits one AT4G10925.5 right
candidate from `partial_terminal_extension_81`: an `80` bp walk with
`branch_points=2`, `branch_min_count_ratio=7`, `branch_max_second_count=1`,
path edge/read support `7`, stop reason `dominant_branch_max_extension`, `0`
novel read-observed 25-mers, and read-kmer support fraction `1.0`. A paired
probe with `--max-dominant-branch-second-count 0` emits no walk candidate, so
the new probe guard is exercised on the real target. Materialization keeps the
same explicit stop-reason, chain-continuation, read-kmer, path-support, branch
ratio, and second-count gates, suppresses `partial_terminal_extension_81`, and
emits `partial_terminal_extension_82`. A materializer rejection replay with
`--max-candidate-branch-points 1` filters the same row as `filtered_branch`.

This is still partial-to-partial extension rather than full recovery. Full
recall and full/contained recall remain `0`, partial recall remains
`0.6533333333333333`, interval-25/75 recall remain `0.31` and
`0.04666666666666667`, and k-mer recall remains `0.09855967007944176` versus
Cycle159. The concrete gain is mean transcript coverage
`0.18955825079131305 -> 0.18977665100971328`, with precision,
uncontained-contig, and path-chimeric counts preserved at `1.0`/`0`/`0`. The
all-transcript guard passes versus Cycle159 with `1 / 300` interval
improvement and no interval, k-mer, status, or full-recall regressions. Versus
the explicit Cycle150 10-cycle baseline, Cycle160 has `10 / 300` interval
improvements, `12 / 300` k-mer improvements, `5 / 300` largest-gap
improvements, and no regressions.

Post-Cycle160 target refresh still has `20` terminal targets. AT4G10925.5's
right gap is now `196` bases on `partial_terminal_extension_82`, and the next
right-side dominant-branch candidate is already visible: `80` bp, one branch
point, branch ratio `12`, second-best count `1`, and path edge count `5`. The
next cycle can validate that candidate with the same explicit second-count,
branch-ratio, read-kmer, chain-continuation, and all-transcript guards, while
keeping the weak AT3G63400 left group and AT1G30814 tiny gaps on their separate
tracks.

Cycle 160 dominant-branch second-count audit:
`work/readterm-partial-to-full-cycle160/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle160/cycle160_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle160/cycle160_performance_details.tsv`.
Cycle 150 is the explicit 10-cycle baseline and Cycle 159 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases | Mean largest gap |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 150 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.30666666666666664 | 0.04666666666666667 | 0.18728804880555222 | 0.0981363448598418 | 1.0 | 0 | 0 | 0.7966666666666666 | 239 | 57192 | 1414.6566666666668 |
| 159 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.18955825079131305 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56876 | 1412.8466666666666 |
| 160 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.18977665100971328 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56956 | 1412.8466666666666 |

| metric | Cycle 160 current | delta Cycle 160 vs Cycle 159 | delta Cycle 160 vs Cycle 150 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_25 recall | 0.31 | 0 | +0.00333333333333335 |
| seed3 replay interval_covered_75 recall | 0.04666666666666667 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.18977665100971328 | +0.000218400218400222 | +0.00248860220416106 |
| seed3 replay k-mer recall | 0.09855967007944176 | 0 | +0.000423325219599965 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7933333333333333 | 0 | -0.0033333333333333 |
| seed3 replay assembly records | 238 | 0 | -1 |
| seed3 replay assembly bases | 56956 | +80 | -236 |
| seed3 replay mean largest gap bases | 1412.8466666666666 | 0 | -1.81000000000017 |
| accepted probe dominant-branch rows | 1 | n/a | n/a |
| accepted probe max branch points | 2 | n/a | n/a |
| accepted probe min branch ratio | 5.0 | n/a | n/a |
| accepted probe max second count | 1 | n/a | n/a |
| second-count reject probe walk candidates | 0 | n/a | n/a |
| materializer branch-points reject filtered rows | 1 | n/a | n/a |
| all-transcript interval improved rows vs Cycle159 | 1 / 300 | +1 | n/a |
| all-transcript interval worsened rows vs Cycle159 | 0 / 300 | 0 | n/a |
| all-transcript k-mer worsened rows vs Cycle159 | 0 / 300 | 0 | n/a |
| retained/improved interval rows vs Cycle150 | 10 / 300 | n/a | n/a |
| retained/improved k-mer rows vs Cycle150 | 12 / 300 | n/a | n/a |
| post-refresh terminal targets | 20 | n/a | n/a |
| post-refresh walk candidates | 4 | n/a | n/a |
| post-refresh dominant-branch walk candidates | 1 | n/a | n/a |
| post-refresh ambiguous rows | 3 | n/a | n/a |

## Cycle 159 Performance Snapshot

Cycle 159 continues the Cycle158 AT4G10925.5 right terminal-chain and moves the
dominant-branch safety check into materialization. `bench/materialize_partial_terminal_extensions.py`
now records `branch_points`, `branch_min_count_ratio`, and
`branch_max_second_count` in applied rows, reports `filtered_branch_rows`, and
adds opt-in guards `--max-candidate-branch-points`,
`--min-candidate-branch-count-ratio`, and
`--max-candidate-branch-second-count`. This keeps dominant-branch continuation
from depending only on the probe-side row status; the replayed candidate must
still carry bounded branch metadata when it is actually emitted.

The accepted Cycle159 replay starts from the Cycle158 assembly and applies the
second AT4G10925.5 right-side dominant-branch walk from
`partial_terminal_extension_80`. The candidate adds `80` bp with
`branch_points=1`, `branch_min_count_ratio=6`, `branch_max_second_count=1`,
path edge/read support `6`, stop reason `dominant_branch_max_extension`, `0`
novel read-observed 25-mers, and read-kmer support fraction `1.0`. The
materializer requires the explicit stop reason, chain continuation, read-kmer
safety, minimum path support `6`, branch ratio `>= 5`, and at most one
second-edge count; it suppresses `partial_terminal_extension_80` and emits
`partial_terminal_extension_81`. A paired rejection replay raises the branch
ratio floor to `7` and filters the same row as `filtered_branch`, proving the
new materializer guard is exercised.

This still does not recover a full transcript. Full recall and full/contained
recall remain `0`, partial recall remains `0.6533333333333333`,
interval-25/75 recall remain `0.31` and `0.04666666666666667`, and k-mer recall
remains `0.09855967007944176` versus Cycle158. The concrete gain is mean
transcript coverage `0.18933985057291283 -> 0.18955825079131305`, with
precision, uncontained-contig, and path-chimeric counts preserved at
`1.0`/`0`/`0`. The all-transcript guard passes versus Cycle158 with `1 / 300`
interval improvement, `1 / 300` largest-gap improvement, and no interval,
k-mer, status, or full-recall regressions. Versus the explicit Cycle149
10-cycle baseline, Cycle159 has `11 / 300` interval improvements, `12 / 300`
k-mer improvements, `5 / 300` largest-gap improvements, and no regressions.

Post-Cycle159 target refresh still has `20` terminal targets. AT4G10925.5's
right gap is now `276` bases on `partial_terminal_extension_81`, while the next
right-side walk is an `ambiguous_walk` branch rather than another clean
dominant-branch candidate. The clean post-refresh candidates are the same
AT3G63400 left dead-end group of three transcript rows, still below the shared
transcript floor used in Cycle157. The next cycle should focus on resolving the
remaining AT4G10925.5 ambiguous branch with paired evidence or a branch-path
ranking discriminator, while keeping the tiny AT1G30814 and AT3G63400 right
gaps on the mate/tiny-gap track.

Cycle 159 materializer branch-guard audit:
`work/readterm-partial-to-full-cycle159/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle159/cycle159_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle159/cycle159_performance_details.tsv`.
Cycle 149 is the explicit 10-cycle baseline and Cycle 158 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 149 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.30666666666666664 | 0.04 | 0.18687888485894846 | 0.09791444051085794 | 1.0 | 0 | 0 | 0.7866666666666666 | 236 | 55368 |
| 158 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.18933985057291283 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56796 |
| 159 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.18955825079131305 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56876 |

| metric | Cycle 159 current | delta Cycle 159 vs Cycle 158 | delta Cycle 159 vs Cycle 149 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_25 recall | 0.31 | 0 | +0.00333333333333335 |
| seed3 replay interval_covered_75 recall | 0.04666666666666667 | 0 | +0.00666666666666667 |
| seed3 replay mean transcript coverage | 0.18955825079131305 | +0.000218400218400222 | +0.00267936593236459 |
| seed3 replay k-mer recall | 0.09855967007944176 | 0 | +0.000645229568583816 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7933333333333333 | 0 | +0.00666666666666671 |
| seed3 replay assembly records | 238 | 0 | +2 |
| seed3 replay assembly bases | 56876 | +80 | +1508 |
| accepted dominant-branch materialized rows | 1 | n/a | n/a |
| accepted branch guard max points | 1 | n/a | n/a |
| accepted branch guard min ratio | 5.0 | n/a | n/a |
| accepted branch guard max second count | 1 | n/a | n/a |
| branch-ratio reject-demo filtered rows | 1 | n/a | n/a |
| all-transcript interval improved rows vs Cycle158 | 1 / 300 | +1 | n/a |
| all-transcript interval worsened rows vs Cycle158 | 0 / 300 | 0 | n/a |
| all-transcript k-mer worsened rows vs Cycle158 | 0 / 300 | 0 | n/a |
| retained/improved interval rows vs Cycle149 | 11 / 300 | n/a | n/a |
| retained/improved k-mer rows vs Cycle149 | 12 / 300 | n/a | n/a |
| post-refresh terminal targets | 20 | n/a | n/a |
| post-refresh walk candidates | 3 | n/a | n/a |
| post-refresh dominant-branch walk candidates | 0 | n/a | n/a |
| post-refresh ambiguous rows | 4 | n/a | n/a |

## Cycle 158 Performance Snapshot

Cycle 158 turns the Cycle157 AT4G10925.5 right-side ambiguous branch into a
guarded dominant-branch walk candidate. `bench/probe_partial_terminal_walk_extensions.py`
now has an opt-in `--allow-dominant-branch` mode with
`--max-dominant-branch-points`, `--min-dominant-branch-edge-count`, and
`--min-dominant-branch-count-ratio`. By default, branch points still stop as
`ambiguous_walk`; with the new mode, the probe may continue through a limited
number of locally dominated branch points and records `branch_points`,
`branch_min_count_ratio`, and `branch_max_second_count` in each row.

The accepted Cycle158 probe uses k=21, allows at most `1` dominant branch,
requires top branch edge count `>= 3`, and requires top/second branch count
ratio `>= 3`. It emits one AT4G10925.5 right candidate from
`partial_terminal_extension_78`: an `80` bp walk with one branch point, branch
ratio `4`, second-edge count `1`, path edge count/read support `3`, stop reason
`dominant_branch_max_extension`, `0` novel read-observed 25-mers, and read-kmer
support fraction `1.0`. Materialization requires the matching stop reason and
`--require-walk-chain-continuation`, suppresses `partial_terminal_extension_78`,
emits `partial_terminal_extension_80`, keeps the record count unchanged, and
adds `80` net assembly bases. A rejection replay that allows only
`max_extension` filters the same row as `filtered_walk_stop_reason`, proving the
dominant-branch stop reason remains explicit.

This is still a partial extension, not full recovery. Full recall and
full/contained recall remain `0`, partial recall remains
`0.6533333333333333`, interval-25/75 recall remain `0.31` and
`0.04666666666666667`, and k-mer recall remains `0.09855967007944176` versus
Cycle157. The measurable gain is mean transcript coverage
`0.1891214503545126 -> 0.18933985057291283`, with precision,
uncontained-contig, and path-chimeric counts preserved at `1.0`/`0`/`0`. The
all-transcript guard passes versus Cycle157 with `1 / 300` interval improvement,
`0` k-mer improvements, `1` largest-gap improvement, and no regressions. Versus
the explicit Cycle148 10-cycle baseline, it has `11 / 300` interval
improvements, `12 / 300` k-mer improvements, and no regressions.

Post-Cycle158 target refresh still has `20` terminal targets. AT4G10925.5's
right gap is now `356` bases on `partial_terminal_extension_80`, and a next
right-side dominant-branch candidate is visible with branch ratio `6`, path edge
count `6`, and another `80` bp extension. The AT3G63400 left dead-end group
remains clean but below the previous shared-transcript floor, while AT1G30814
and AT3G63400 tiny right gaps still have no direct walk. The next cycle should
either validate that second AT4G10925.5 dominant branch with the same explicit
stop-reason/read-kmer/chain guards, or switch to a separate tiny-gap/mate
orientation probe for the stubborn AT1/AT3 right gaps.

Cycle 158 dominant-branch terminal-walk audit:
`work/readterm-partial-to-full-cycle158/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle158/cycle158_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle158/cycle158_performance_details.tsv`.
Cycle 148 is the explicit 10-cycle baseline and Cycle 157 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 148 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.30666666666666664 | 0.04 | 0.18687888485894846 | 0.09791444051085794 | 1.0 | 0 | 0 | 0.8066666666666666 | 242 | 56870 |
| 157 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.1891214503545126 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56716 |
| 158 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.18933985057291283 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56796 |

| metric | Cycle 158 current | delta Cycle 158 vs Cycle 157 | delta Cycle 158 vs Cycle 148 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_25 recall | 0.31 | 0 | +0.0033333333333333548 |
| seed3 replay interval_covered_75 recall | 0.04666666666666667 | 0 | +0.006666666666666668 |
| seed3 replay mean transcript coverage | 0.18933985057291283 | +0.00021840021840022206 | +0.0024609657139643693 |
| seed3 replay k-mer recall | 0.09855967007944176 | 0 | +0.00064522956858381608 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7933333333333333 | 0 | -0.013333333333333308 |
| seed3 replay assembly records | 238 | 0 | -4 |
| seed3 replay assembly bases | 56796 | +80 | -74 |
| dominant-branch probe candidate rows | 1 | n/a | n/a |
| dominant-branch max branch points | 1 | n/a | n/a |
| dominant-branch min ratio | 3.0 | n/a | n/a |
| terminal-walk applied rows | 1 | n/a | n/a |
| terminal-walk allowed stop reasons | dominant_branch_max_extension | n/a | n/a |
| stop-reason reject-demo filtered rows | 1 | n/a | n/a |
| all-transcript interval improved rows vs Cycle157 | 1 / 300 | +1 | n/a |
| all-transcript k-mer improved rows vs Cycle157 | 0 / 300 | 0 | n/a |
| all-transcript interval worsened rows vs Cycle157 | 0 / 300 | 0 | n/a |
| all-transcript k-mer worsened rows vs Cycle157 | 0 / 300 | 0 | n/a |
| retained/improved interval rows vs Cycle148 | 11 / 300 | n/a | n/a |
| retained/improved k-mer rows vs Cycle148 | 12 / 300 | n/a | n/a |

## Cycle 157 Performance Snapshot

Cycle 157 promotes the first shared left-side dead-end terminal walk after the
Cycle156 right-chain branch. `bench/materialize_partial_terminal_extensions.py`
now supports `--min-equivalent-candidate-transcripts`, a group-level guard that
runs after equivalent extended sequences are grouped. The materializer reports
`filtered_equivalent_transcripts_rows` and
`min_equivalent_candidate_transcripts` in summaries, so weak singleton or
small-isoform groups can be rejected even when their read-kmer safety passes.

The accepted replay starts from the Cycle156 chain-continuation assembly and
allows `dead_end` walk candidates only when the grouped extended sequence covers
at least `5` unique transcript IDs. This admits the shared AT4G10925 left
extension from the `MinTx_cp132` terminal record: one `27` bp k=21 dead-end walk
with path edge count/read support `1`, `0` novel read-observed 25-mers, and
read-kmer support fraction `1.0`. The grouped row covers AT4G10925.1/.2/.3/.4/.5,
suppresses the covered `MinTx_cp132` source record, emits
`partial_terminal_extension_79`, keeps the record count unchanged, and adds
`27` net assembly bases. The same replay filters the AT3G63400.1/.3/.4 left
dead-end group as `filtered_equivalent_transcripts` because it covers only `3`
transcripts, and a threshold-6 rejection replay filters both groups and applies
`0` rows.

This remains partial recovery, not full-length recovery. Full recall and
full/contained recall remain `0`, partial recall remains
`0.6533333333333333`, and interval-25/75 recall remain `0.31` and
`0.04666666666666667` versus Cycle156. The aggregate gains are mean transcript
coverage `0.18875573602375736 -> 0.1891214503545126` and k-mer recall
`0.09846749442678693 -> 0.09855967007944176`, while precision,
uncontained-contig, and path-chimeric counts remain `1.0`/`0`/`0`. The
all-transcript guard passes versus Cycle156 with `5 / 300` interval
improvements, `5 / 300` k-mer improvements, `4 / 300` largest-gap improvements,
and no regressions. Versus the explicit Cycle147 10-cycle baseline, it has
`11 / 300` interval improvements, `12 / 300` k-mer improvements, and no
regressions.

Post-Cycle157 target refresh still has `20` terminal targets, but the clean walk
surface narrows: AT4G10925's shared left walk is consumed, AT4G10925.5's right
side remains an ambiguous branch, and only the filtered AT3G63400 left
dead-end group remains as a clean walk candidate. The next cycle should not
lower the transcript floor for that AT3G group without extra evidence; better
targets are the branch point on AT4G10925.5 right or the AT1G30814 `1` bp and
AT3G63400 `10` bp right gaps with exact tiny-gap or mate-orientation support.

Cycle 157 shared left-walk audit:
`work/readterm-partial-to-full-cycle157/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle157/cycle157_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle157/cycle157_performance_details.tsv`.
Cycle 147 is the explicit 10-cycle baseline and Cycle 156 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 147 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.30666666666666664 | 0.04 | 0.18687888485894846 | 0.09791444051085794 | 1.0 | 0 | 0 | 0.8233333333333334 | 247 | 58451 |
| 156 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.18875573602375736 | 0.09846749442678693 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56689 |
| 157 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.1891214503545126 | 0.09855967007944176 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56716 |

| metric | Cycle 157 current | delta Cycle 157 vs Cycle 156 | delta Cycle 157 vs Cycle 147 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_25 recall | 0.31 | 0 | +0.0033333333333333548 |
| seed3 replay interval_covered_75 recall | 0.04666666666666667 | 0 | +0.006666666666666668 |
| seed3 replay mean transcript coverage | 0.1891214503545126 | +0.00036571433075524573 | +0.0022425654955641472 |
| seed3 replay k-mer recall | 0.09855967007944176 | +0.00009217565265483285 | +0.00064522956858381608 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7933333333333333 | 0 | -0.030000000000000027 |
| seed3 replay assembly records | 238 | 0 | -9 |
| seed3 replay assembly bases | 56716 | +27 | -1735 |
| terminal-walk candidate rows | 8 | n/a | n/a |
| terminal-walk applied rows | 1 | n/a | n/a |
| terminal-walk equivalent-transcript filtered rows | 1 | n/a | n/a |
| terminal-walk min equivalent transcripts | 5 | n/a | n/a |
| threshold-6 reject-demo filtered rows | 2 | n/a | n/a |
| all-transcript interval improved rows vs Cycle156 | 5 / 300 | +5 | n/a |
| all-transcript k-mer improved rows vs Cycle156 | 5 / 300 | +5 | n/a |
| all-transcript interval worsened rows vs Cycle156 | 0 / 300 | 0 | n/a |
| all-transcript k-mer worsened rows vs Cycle156 | 0 / 300 | 0 | n/a |
| retained/improved interval rows vs Cycle147 | 11 / 300 | n/a | n/a |
| retained/improved k-mer rows vs Cycle147 | 12 / 300 | n/a | n/a |

## Cycle 156 Performance Snapshot

Cycle 156 keeps the AT4G10925.5 terminal-walk chain moving, but narrows the
acceptance surface before lowering the path-edge floor from `3` to `2`.
`bench/materialize_partial_terminal_extensions.py` now supports
`--require-walk-chain-continuation`, which only materializes a walk candidate
when its terminal record is already a materialized partial-terminal extension
with matching `gene_id`, overlapping transcript ID, and the same terminal side.
The materializer also reports `filtered_walk_chain_continuation_rows` and
`require_walk_chain_continuation` in its summary output. A negative replay of
the Cycle154 capped walk from `partial_terminal_mate_bridge_3` applies `0` rows
and reports one `filtered_walk_chain_continuation` row, so the new lower
path-edge setting is limited to true same-side chain continuation rather than
restarting capped walks from mate-bridge sources.

The accepted replay starts from the Cycle155 capped-walk assembly and applies
one AT4G10925.5 right-walk candidate from `partial_terminal_extension_77`. The
candidate is another `80` bp k=21 walk stopped by `max_extension`, with path
edge count/read support `2`, `0` novel read-observed 25-mers, read-kmer support
fraction `1.0`, and gap-closed fraction `0.155` (`80 / 516`). Materialization
suppresses the covered source terminal record `partial_terminal_extension_77`,
emits `partial_terminal_extension_78`, keeps the record count unchanged, and
adds `80` net assembly bases.

This is still not a full-length conversion. Full recall and full/contained
recall remain `0`, partial recall remains `0.6533333333333333`, interval-25 and
interval-75 recall remain `0.31` and `0.04666666666666667`, and k-mer recall
remains `0.09846749442678693` versus Cycle155. The only aggregate gain this
cycle is mean transcript coverage
`0.18853733580535711 -> 0.18875573602375736`, while precision,
uncontained-contig, and path-chimeric counts remain `1.0`/`0`/`0`. The
all-transcript guard passes versus Cycle155 with `1 / 300` interval improvement,
`0` k-mer improvements, `1` largest-gap improvement, and no regressions. Versus
the explicit Cycle146 10-cycle baseline, it has `14 / 300` interval
improvements, `16 / 300` k-mer improvements, and no regressions.

Post-Cycle156 target refresh still has `20` terminal targets. AT4G10925.5's
right gap is now `436` bases on `partial_terminal_extension_78`, but the next
k=21 right-side probe is no longer a clean walk: it is an ambiguous branch after
`9` visited states. The remaining walk candidates are left-side low-support
dead-end extensions. The next cycle should therefore stop continuing the
AT4G10925.5 right chain blindly and instead inspect the branch point or switch
to exact tiny-gap / mate-orientation evidence for AT1G30814's `1` bp right gaps
and AT3G63400's `10` bp right gaps.

Cycle 156 chain-continuation terminal-walk audit:
`work/readterm-partial-to-full-cycle156/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle156/cycle156_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle156/cycle156_performance_details.tsv`.
Cycle 146 is the explicit 10-cycle baseline and Cycle 155 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 146 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.30666666666666664 | 0.04 | 0.1868689903036029 | 0.09775057268391603 | 1.0 | 0 | 0 | 0.82 | 246 | 57831 |
| 155 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.18853733580535711 | 0.09846749442678693 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56609 |
| 156 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.18875573602375736 | 0.09846749442678693 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56689 |

| metric | Cycle 156 current | delta Cycle 156 vs Cycle 155 | delta Cycle 156 vs Cycle 146 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_25 recall | 0.31 | 0 | +0.0033333333333333548 |
| seed3 replay interval_covered_75 recall | 0.04666666666666667 | 0 | +0.006666666666666668 |
| seed3 replay mean transcript coverage | 0.18875573602375736 | +0.00021840021840024981 | +0.0018867457201544591 |
| seed3 replay k-mer recall | 0.09846749442678693 | 0 | +0.00071692174287089905 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7933333333333333 | 0 | -0.026666666666666616 |
| seed3 replay assembly records | 238 | 0 | -8 |
| seed3 replay assembly bases | 56689 | +80 | -1142 |
| terminal-walk candidate rows | 1 | n/a | n/a |
| terminal-walk applied rows | 1 | n/a | n/a |
| terminal-walk required chain continuation | true | n/a | n/a |
| non-chain capped-walk reject-demo filtered rows | 1 | n/a | n/a |
| all-transcript interval improved rows vs Cycle155 | 1 / 300 | +1 | n/a |
| all-transcript k-mer improved rows vs Cycle155 | 0 / 300 | 0 | n/a |
| all-transcript interval worsened rows vs Cycle155 | 0 / 300 | 0 | n/a |
| all-transcript k-mer worsened rows vs Cycle155 | 0 / 300 | 0 | n/a |
| retained/improved interval rows vs Cycle146 | 14 / 300 | n/a | n/a |
| retained/improved k-mer rows vs Cycle146 | 16 / 300 | n/a | n/a |

## Cycle 155 Performance Snapshot

Cycle 155 advances the partial-to-full terminal-walk route by materializing the
post-Cycle154 AT4G10925.5 right walk under an explicit capped-walk acceptance
guard. `bench/materialize_partial_terminal_extensions.py` now records
`walk_stop_reason` in applied rows, reports `filtered_walk_stop_reason_rows` and
`allow_walk_stop_reasons` in summaries, and accepts repeated
`--allow-walk-stop-reason` values. Walk candidates remain backward-compatible
when no stop-reason allowlist is supplied, but a bounded walk that stopped only
because it hit `max_extension` is no longer promoted in calibrated replays
unless that stop reason is named.

The accepted replay starts from the Cycle154 terminal-source mate-bridge
assembly and applies one AT4G10925.5 right-walk candidate from
`partial_terminal_mate_bridge_3`. The candidate is an `80` bp k=21 walk,
stopped by `max_extension`, with path edge count `3`, read support `3`,
`0` novel read-observed 25-mers, read-kmer support fraction `1.0`, and a
gap-closed fraction of `0.134` (`80 / 596`). Materialization suppresses the
covered source terminal record `partial_terminal_mate_bridge_3`, emits
`partial_terminal_extension_77`, keeps the record count unchanged, and adds
`80` net assembly bases. A paired rejection replay with
`--allow-walk-stop-reason dead_end` filters the same row as
`filtered_walk_stop_reason` and applies `0` rows, proving the capped walk is not
accepted implicitly.

This is useful partial-to-full groundwork, not yet a strict full-length
conversion. Full recall and full/contained recall remain `0`, partial recall
remains `0.6533333333333333`, interval-75 recall remains
`0.04666666666666667`, and k-mer recall remains `0.09846749442678693` versus
Cycle154. The measurable gain is that interval-25 recall rises
`0.30666666666666664 -> 0.31` (`92 / 300 -> 93 / 300` transcripts), mean
transcript coverage rises
`0.18831893558695692 -> 0.18853733580535711`, and precision,
uncontained-contig, and path-chimeric counts remain `1.0`/`0`/`0`. The
all-transcript guard passes versus Cycle154 with `1 / 300` interval improvement,
`0` k-mer improvements, `1` largest-gap improvement, and no regressions. Versus
the explicit Cycle145 10-cycle baseline, the replay has `25 / 300` interval
improvements, `27 / 300` k-mer improvements, and no regressions.

Post-Cycle155 target refresh still has `20` terminal targets: `12` left and `8`
right. AT4G10925.5's right gap is now `516` bases on
`partial_terminal_extension_77`, and the next k=21 terminal-walk probe again
finds an `80` bp `max_extension` right candidate, now with path edge count `2`.
That makes the next step a chain-continuation calibration rather than a broad
walk relaxation. AT1G30814's `1` bp right gaps remain no-walk, and AT3G63400's
`10` bp right gap remains no-walk, so those should move to exact tiny-gap or
mate/orientation evidence instead of loosening the terminal-walk gate.

Cycle 155 capped terminal-walk audit:
`work/readterm-partial-to-full-cycle155/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle155/cycle155_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle155/cycle155_performance_details.tsv`.
Cycle 145 is the explicit 10-cycle baseline and Cycle 154 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval25 recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 145 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.30666666666666664 | 0.04 | 0.18539761422669337 | 0.09698927007124837 | 1.0 | 0 | 0 | 0.8133333333333334 | 244 | 55995 |
| 154 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.30666666666666664 | 0.04666666666666667 | 0.18831893558695692 | 0.09846749442678693 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56529 |
| 155 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.31 | 0.04666666666666667 | 0.18853733580535711 | 0.09846749442678693 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56609 |

| metric | Cycle 155 current | delta Cycle 155 vs Cycle 154 | delta Cycle 155 vs Cycle 145 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_25 recall | 0.31 | +0.003333333333333355 | +0.003333333333333355 |
| seed3 replay interval_covered_75 recall | 0.04666666666666667 | 0 | +0.006666666666666668 |
| seed3 replay mean transcript coverage | 0.18853733580535711 | +0.0002184002184001943 | +0.00313972157866374 |
| seed3 replay k-mer recall | 0.09846749442678693 | 0 | +0.0014782243555385571 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7933333333333333 | 0 | -0.020000000000000018 |
| seed3 replay assembly records | 238 | 0 | -6 |
| seed3 replay assembly bases | 56609 | +80 | +614 |
| terminal-walk candidate rows | 1 | n/a | n/a |
| terminal-walk applied rows | 1 | n/a | n/a |
| terminal-walk allowed stop reasons | max_extension | n/a | n/a |
| terminal-walk stop-reason reject-demo filtered rows | 1 | n/a | n/a |
| all-transcript interval improved rows vs Cycle154 | 1 / 300 | +1 | n/a |
| all-transcript k-mer improved rows vs Cycle154 | 0 / 300 | 0 | n/a |
| all-transcript interval worsened rows vs Cycle154 | 0 / 300 | 0 | n/a |
| all-transcript k-mer worsened rows vs Cycle154 | 0 / 300 | 0 | n/a |
| retained/improved interval rows vs Cycle145 | 25 / 300 | n/a | n/a |
| retained/improved k-mer rows vs Cycle145 | 27 / 300 | n/a | n/a |

## Cycle 154 Performance Snapshot

Cycle 154 resumes the terminal mate-chain route for partial-to-full conversion
on the Cycle153 assembly. The broad terminal-pair probe finds pair-window
support for all `20` refreshed terminal targets, extracts `52` mate-read
sequence candidates, compacts them into `25` mate-chain/singleton records, and
finds `59` local-walk-ready terminal/mate bridge rows. Two diagnostics explain
the acceptance boundary. The unfiltered replay selects `9` bridges and raises
coverage, but is rejected because precision drops to `0.9943495038588754` and
`5` uncontained/path-chimeric records appear. A stricter overlap/gap replay
selects only the AT3G63400 mate-to-terminal bridge, but is also rejected because
it adds `1` uncontained/path-chimeric record and gives no transcript-coverage
gain.

The accepted implementation adds terminal-mate selection gates to
`bench/probe_partial_terminal_mate_chain_bridges.py`: materialization can now
require a terminal bridge, require the terminal segment to be the source, and
filter ready rows by overlap-equivalent and gap-equivalent bases. The accepted
Cycle154 replay uses the terminal-source gate. It keeps `8 / 59` ready rows as
selection-eligible, filters `50` non-terminal rows and the single reverse
mate-to-terminal source row, then selects `3` terminal-source bridges:
AT1G30814 `partial_terminal_extension_74 -> partial_terminal_mate_chain_1`,
AT1G30814 `MinTx_cp23 -> partial_terminal_mate_single_18`, and AT4G10925
`partial_terminal_extension_43 -> partial_terminal_mate_single_17`.

The replay preserves precision/uncontained/path-chimeric at `1.0`/`0`/`0`.
Full and full/contained recall remain `0`, partial recall remains
`0.6533333333333333`, and interval-75 recall remains
`0.04666666666666667`, while mean transcript coverage improves
`0.18738610736041048 -> 0.18831893558695692` and k-mer recall improves
`0.09822510659943534 -> 0.09846749442678693`. Transcript-level deltas show the
conversion is still partial but meaningful: AT1G30814.1/.3/.4 right gaps shrink
`72 -> 1` bases, AT4G10925.5 right gap shrinks `746 -> 596` bases, and
AT1G30814.2 gains k-mer coverage without a new interval extension. The
all-transcript guard passes versus Cycle153 with `4 / 300` interval
improvements, `4 / 300` k-mer improvements, and no regressions. Versus the
accepted Cycle144 10-cycle baseline, it has `25 / 300` interval improvements
and `28 / 300` k-mer improvements with no regressions.

Post-Cycle154 target refresh still has `20` terminal targets. The k=21 terminal
walk probe now exposes one right-walk candidate on AT4G10925.5 from
`partial_terminal_mate_bridge_3` (`80` bp, path edge count `3`, stopped by the
configured max-extension cap), while AT1G30814's new `1` bp right gaps have no
walk and AT3G63400's `10` bp right gap remains no-walk. The next cycle should
calibrate that bounded AT4G10925.5 walk under read-kmer and gap-closure guards,
and keep the reverse mate-to-terminal AT3G63400 bridge rejected until a stronger
orientation or junction-novelty discriminator exists.

Cycle 154 terminal-source mate bridge audit:
`work/readterm-partial-to-full-cycle154/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle154/cycle154_performance_summary.tsv`, with
details in
`work/readterm-partial-to-full-cycle154/cycle154_performance_details.tsv`.
Cycle 144 is the explicit 10-cycle baseline and Cycle 153 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 144 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.03666666666666667 | 0.18466219609783874 | 0.09667519006960969 | 1.0 | 0 | 0 | 0.81 | 243 | 55094 |
| 153 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04666666666666667 | 0.18738610736041048 | 0.09822510659943534 | 1.0 | 0 | 0 | 0.7866666666666666 | 236 | 55519 |
| 154 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04666666666666667 | 0.18831893558695692 | 0.09846749442678693 | 1.0 | 0 | 0 | 0.7933333333333333 | 238 | 56529 |

| metric | Cycle 154 current | delta Cycle 154 vs Cycle 153 | delta Cycle 154 vs Cycle 144 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.04666666666666667 | 0 | +0.010000000000000002 |
| seed3 replay mean transcript coverage | 0.18831893558695692 | +0.0009328282265464449 | +0.0036567394891181826 |
| seed3 replay k-mer recall | 0.09846749442678693 | +0.0002423878273515867 | +0.0017923043571772407 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7933333333333333 | +0.00666666666666671 | -0.01666666666666672 |
| seed3 replay assembly records | 238 | +2 | -5 |
| seed3 replay assembly bases | 56529 | +1010 | +1435 |
| terminal-mate ready bridge rows | 59 | n/a | n/a |
| terminal-mate selection-pass rows | 8 | n/a | n/a |
| terminal-source selected bridge rows | 3 | n/a | n/a |
| terminal-mate nonterminal filtered rows | 50 | n/a | n/a |
| reverse terminal-source filtered rows | 1 | n/a | n/a |
| all-transcript interval improved rows vs Cycle153 | 4 / 300 | +4 | n/a |
| all-transcript k-mer improved rows vs Cycle153 | 4 / 300 | +4 | n/a |
| all-transcript interval worsened rows vs Cycle153 | 0 / 300 | 0 | n/a |
| all-transcript k-mer worsened rows vs Cycle153 | 0 / 300 | 0 | n/a |
| retained/improved interval rows vs Cycle144 | 25 / 300 | n/a | n/a |
| retained/improved k-mer rows vs Cycle144 | 28 / 300 | n/a | n/a |

## Cycle 153 Performance Snapshot

Cycle 153 converts the remaining AT4G10925 two-base right gap from a diagnostic
terminal-walk signal into a materialized replacement. The terminal materializer
now accepts `--allow-walk-candidates`, preserving each applied row's
`source_status`, deriving walk support from `path_min_edge_count`, and deriving
missing `gap_closed_fraction` from `extension_bases / gap_bases`. The accepted
replay requires read-kmer safety with `0` novel 25-mers, path edge count `>= 1`,
and gap-closed fraction `>= 1.0`, then applies only the unique k=21 walk
extension `GG` on `partial_terminal_extension_72`.

The replay materializes `partial_terminal_extension_76`, suppresses the
contained source `partial_terminal_extension_72`, and leaves record count
unchanged with `+2` net bases. AT4G10925.1/2/3/4 right gaps shrink `2 -> 0`
bases. Post-Cycle153 target refresh removes those four right-terminal targets:
the focused target list drops from `24` to `20` rows, and the next terminal-walk
probe has `0` right-walk candidates. Remaining walk candidates are only low
gap-closed left extensions, so the next gains need different evidence rather
than another immediate terminal-walk materialization.

Full and full/contained recall remain `0`. Relative to Cycle152, partial recall
and interval-75 recall are unchanged, while mean transcript coverage improves
`0.18736447741544413 -> 0.18738610736041048` and k-mer recall improves
`0.09821827877331275 -> 0.09822510659943534`. Precision stays `1.0`, and
uncontained/path-chimeric records remain `0`/`0`. The all-transcript guard
passes versus Cycle152 with `4 / 300` interval improvements, `4 / 300` k-mer
improvements, and no interval, k-mer, status, or full-loss regressions. Versus
the accepted Cycle143 10-cycle baseline, the replay has `30 / 300` interval
improvements and `34 / 300` k-mer improvements with no regressions.

Cycle 153 AT4G10925 terminal-walk closure audit:
`work/readterm-partial-to-full-cycle153/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle153/cycle153_performance_summary.tsv`.
Cycle 143 is the explicit 10-cycle baseline and Cycle 152 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 143 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.03666666666666667 | 0.18345497420441012 | 0.09520037962713242 | 1.0 | 0 | 0 | 0.7966666666666666 | 239 | 53336 |
| 152 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04666666666666667 | 0.18736447741544413 | 0.09821827877331275 | 1.0 | 0 | 0 | 0.7866666666666666 | 236 | 55517 |
| 153 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04666666666666667 | 0.18738610736041048 | 0.09822510659943534 | 1.0 | 0 | 0 | 0.7866666666666666 | 236 | 55519 |

| metric | Cycle 153 current | delta Cycle 153 vs Cycle 152 | delta Cycle 153 vs Cycle 143 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.04666666666666667 | 0 | +0.010000000000000002 |
| seed3 replay mean transcript coverage | 0.18738610736041048 | +0.0000216299449664 | +0.00393113315600035 |
| seed3 replay k-mer recall | 0.09822510659943534 | +0.00000682782612259 | +0.00302472697230292 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7866666666666666 | 0 | -0.010000000000000009 |
| seed3 replay assembly records | 236 | 0 | -3 |
| seed3 replay assembly bases | 55519 | +2 | +2183 |
| terminal walk candidate rows | 12 | n/a | n/a |
| terminal applied rows | 1 | 0 | n/a |
| terminal applied walk rows | 1 | +1 | n/a |
| terminal net added records | 0 | 0 | n/a |
| terminal net added bases | 2 | -22 | n/a |
| suppressed terminal records | 1 | 0 | n/a |
| suppressed terminal bases | 911 | +462 | n/a |
| terminal read-kmer promoted rows | 1 | 0 | n/a |
| all-transcript interval improved rows vs Cycle152 | 4 / 300 | +4 | n/a |
| all-transcript interval worsened rows vs Cycle152 | 0 / 300 | 0 | n/a |
| all-transcript k-mer improved rows vs Cycle152 | 4 / 300 | +4 | n/a |
| all-transcript k-mer worsened rows vs Cycle152 | 0 / 300 | 0 | n/a |
| all-transcript status worsened rows vs Cycle152 | 0 / 300 | 0 | n/a |
| all-transcript full-loss rows vs Cycle152 | 0 / 300 | 0 | n/a |
| retained/improved interval rows vs Cycle143 | 30 / 300 | n/a | n/a |
| retained/improved k-mer rows vs Cycle143 | 34 / 300 | n/a | n/a |

## Cycle 152 Performance Snapshot

Cycle 152 continues the partial-to-full terminal chain on the compact Cycle151
assembly. The terminal materializer now preserves monotonic record numbering for
`partial_terminal_extension_*` outputs: it starts new records after the highest
existing prefix index instead of reusing names of suppressed records. This keeps
replacement-chain provenance clear when a source product is removed and a longer
successor is emitted.

The accepted replay re-probes the Cycle151 assembly for `AT1G30814`,
`AT3G63400`, and `AT4G10925`, then applies only the high-overlap AT3G63400
right extension (`overlap >= 50`, gap-closed fraction `>= 0.7`, read-kmer
safety with `0` novel 25-mers). It materializes one `24` bp successor,
`partial_terminal_extension_75`, suppresses the contained source
`partial_terminal_extension_73`, and leaves the output record count unchanged.
AT3G63400.1/3 right gaps shrink `34 -> 10` bases. A broader support-1
diagnostic with overlap `>= 40` and gap-closed fraction `>= 0.45` was rejected:
it also accepted the AT1G30814 `MinTx_cp23` right extension, lowering precision
to `0.9997569866342649`, adding `1` uncontained/path-chimeric record, dropping
partial interval recall to `0.65`, and lowering mean coverage to
`0.1867141818265401`.

Full and full/contained recall still remain `0`. Relative to Cycle151, partial
recall and interval-75 recall are unchanged, while mean transcript coverage
improves `0.18728804880555222 -> 0.18736447741544413` and k-mer recall improves
`0.0981363448598418 -> 0.09821827877331275`. Precision stays `1.0`, and
uncontained/path-chimeric records remain `0`/`0`. The all-transcript guard
passes versus Cycle151 with `2 / 300` interval improvements, `3 / 300` k-mer
improvements, and no interval, k-mer, status, or full-loss regressions. Versus
the explicit Cycle142 10-cycle baseline, the replay has `120 / 300` interval
improvements and `130 / 300` k-mer improvements with no regressions.

Cycle 152 AT3G63400 terminal-chain audit:
`work/readterm-partial-to-full-cycle152/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle152/cycle152_performance_summary.tsv`.
Cycle 142 is the explicit 10-cycle baseline and Cycle 151 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 142 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.03666666666666667 | 0.17475354409969954 | 0.088696875245375 | 1.0 | 0 | 0 | 0.59 | 177 | 37788 |
| 151 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04666666666666667 | 0.18728804880555222 | 0.0981363448598418 | 1.0 | 0 | 0 | 0.7866666666666666 | 236 | 55493 |
| 152 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04666666666666667 | 0.18736447741544413 | 0.09821827877331275 | 1.0 | 0 | 0 | 0.7866666666666666 | 236 | 55517 |

| metric | Cycle 152 current | delta Cycle 152 vs Cycle 151 | delta Cycle 152 vs Cycle 142 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.04666666666666667 | 0 | +0.010000000000000002 |
| seed3 replay mean transcript coverage | 0.18736447741544413 | +0.0000764286098919 | +0.0126109333157446 |
| seed3 replay k-mer recall | 0.09821827877331275 | +0.000081933913471 | +0.00952140352793775 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7866666666666666 | 0 | +0.19666666666666666 |
| seed3 replay assembly records | 236 | 0 | +59 |
| seed3 replay assembly bases | 55517 | +24 | +17729 |
| terminal candidate rows | 16 | -4 | n/a |
| terminal applied rows | 1 | -2 | n/a |
| terminal net added records | 0 | 0 | n/a |
| terminal net added bases | 24 | -101 | n/a |
| suppressed terminal records | 1 | -2 | n/a |
| suppressed terminal bases | 449 | -1250 | n/a |
| terminal read-kmer promoted rows | 1 | -2 | n/a |
| all-transcript interval improved rows vs Cycle151 | 2 / 300 | +2 | n/a |
| all-transcript interval worsened rows vs Cycle151 | 0 / 300 | 0 | n/a |
| all-transcript k-mer improved rows vs Cycle151 | 3 / 300 | +3 | n/a |
| all-transcript k-mer worsened rows vs Cycle151 | 0 / 300 | 0 | n/a |
| all-transcript status worsened rows vs Cycle151 | 0 / 300 | 0 | n/a |
| all-transcript full-loss rows vs Cycle151 | 0 / 300 | 0 | n/a |
| retained/improved interval rows vs Cycle142 | 120 / 300 | n/a | n/a |
| retained/improved k-mer rows vs Cycle142 | 130 / 300 | n/a | n/a |

## Cycle 151 Performance Snapshot

Cycle 151 turns the Cycle150 terminal-extension products into true replacement
records instead of leaving them as additive standalone records. The terminal
materializer now accepts `--suppress-extended-terminal-records`, which omits an
input terminal record only when an applied extension product contains that
source sequence in forward or reverse-complement orientation. This keeps the
Cycle150 terminal coverage gain while removing the source records already
covered by the longer extension products.

The accepted replay uses the same Cycle150 terminal gates (`support_margin >= 2`,
`distant_support_margin >= 2`, overlap `>= 15`, gap-closed fraction `>= 0.1`,
and read-kmer safety with `0` novel 25-mers). It applies the same `3` terminal
extensions, but suppresses the three source records:
`MinTx_cp14`, `partial_internal_bridge_7`, and `partial_terminal_extension_49`.
The net output change from the Cycle149 input is `0` records and `+125` bases;
relative to Cycle150, this removes `3` records and `1699` bases.

Full and full/contained recall still remain `0`. Relative to Cycle150, every
transcript-level quality metric is unchanged: partial interval recall remains
`0.6533333333333333`, interval-75 recall remains
`0.04666666666666667`, mean transcript coverage remains
`0.18728804880555222`, k-mer recall remains `0.0981363448598418`, precision
remains `1.0`, and uncontained/path-chimeric records remain `0`/`0`. Record and
path isoform inflation improve from `0.7966666666666666` back to
`0.7866666666666666`. The Cycle150 all-transcript delta guard passes with `0`
interval, k-mer, status, or full-loss regressions; against Cycle149, the replay
retains the `7 / 300` interval and `7 / 300` k-mer improvements introduced by
Cycle150.

Cycle 151 terminal source suppression audit:
`work/readterm-partial-to-full-cycle151/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle151/cycle151_performance_summary.tsv`.
Cycle 141 is the explicit 10-cycle baseline and Cycle 150 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 141 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.03333333333333333 | 0.17403991610531575 | 0.08856373263598469 | 1.0 | 0 | 0 | 0.5866666666666667 | 176 | 37410 |
| 150 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04666666666666667 | 0.18728804880555222 | 0.0981363448598418 | 1.0 | 0 | 0 | 0.7966666666666666 | 239 | 57192 |
| 151 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04666666666666667 | 0.18728804880555222 | 0.0981363448598418 | 1.0 | 0 | 0 | 0.7866666666666666 | 236 | 55493 |

| metric | Cycle 151 current | delta Cycle 151 vs Cycle 150 | delta Cycle 151 vs Cycle 141 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.04666666666666667 | 0 | +0.0133333333333333 |
| seed3 replay mean transcript coverage | 0.18728804880555222 | 0 | +0.0132481327002365 |
| seed3 replay k-mer recall | 0.0981363448598418 | 0 | +0.00957261222385711 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7866666666666666 | -0.01 | +0.2 |
| seed3 replay assembly records | 236 | -3 | +60 |
| seed3 replay assembly bases | 55493 | -1699 | +18083 |
| terminal applied rows | 3 | 0 | n/a |
| terminal net added records | 0 | -3 | n/a |
| terminal net added bases | 125 | -1699 | n/a |
| suppressed terminal records | 3 | +3 | n/a |
| suppressed terminal bases | 1699 | +1699 | n/a |
| terminal read-kmer promoted rows | 3 | 0 | n/a |
| all-transcript interval worsened rows vs Cycle150 | 0 / 300 | 0 | n/a |
| all-transcript k-mer worsened rows vs Cycle150 | 0 / 300 | 0 | n/a |
| all-transcript status worsened rows vs Cycle150 | 0 / 300 | 0 | n/a |
| all-transcript full-loss rows vs Cycle150 | 0 / 300 | 0 | n/a |
| retained interval improvements vs Cycle149 | 7 / 300 | 0 | n/a |
| retained k-mer improvements vs Cycle149 | 7 / 300 | 0 | n/a |

## Cycle 150 Performance Snapshot

Cycle 150 stops treating the remaining bridge endpoints as only a compaction
problem and reopens terminal extension around the still-guarded genes
`AT1G30814`, `AT3G63400`, and `AT4G10925`. The terminal materializer now accepts
`--min-candidate-gap-closed-fraction`, allowing a replay to require that each
read-supported terminal extension closes a meaningful fraction of the remaining
terminal gap before grouping and materialization. This is paired with the
Cycle143-style safety gates: support margin `>= 2`, distant support margin
`>= 2`, read-kmer safety with `0` novel 25-mers and support fraction `1.0`, plus
a relaxed but guarded terminal overlap floor of `15` bases.

The focused target pass emits `24` terminal targets from `13` transcript rows
and finds `20` read-supported candidates. The accepted replay applies `3`
read-kmer-safe terminal extensions: `10` bp on the right side of
`partial_internal_bridge_7` for four AT4G10925 isoforms, `55` bp on the right
side of `partial_terminal_extension_49` for AT3G63400.1/.3, and `60` bp on the
right side of the AT1G30814 `cp14` record for AT1G30814.2. The replay adds
`3` records / `1824` bases.

Full and full/contained recall remain `0`, so this is not yet a full-transcript
conversion. It is, however, the first post-compaction cycle that moves coverage
again: relative to Cycle149, interval-75 recall improves
`0.04 -> 0.04666666666666667`, mean transcript coverage improves
`0.18687888485894846 -> 0.18728804880555222`, and k-mer recall improves
`0.09791444051085794 -> 0.0981363448598418`. K-mer precision remains `1.0`,
and uncontained/path-chimeric records remain `0`/`0`. The all-transcript delta
guard passes across all `300` truth transcripts with `7` interval improvements,
`7` k-mer improvements, and `0` interval, k-mer, status, or full-loss
regressions.

Cycle 150 remaining-endpoint terminal extension audit:
`work/readterm-partial-to-full-cycle150/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle150/cycle150_performance_summary.tsv`.
Cycle 140 is the explicit 10-cycle baseline and Cycle 149 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 140 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.03333333333333333 | 0.17403991610531575 | 0.08856373263598469 | 1.0 | 0 | 0 | 0.5866666666666667 | 176 | 37410 |
| 149 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04 | 0.18687888485894846 | 0.09791444051085794 | 1.0 | 0 | 0 | 0.7866666666666666 | 236 | 55368 |
| 150 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04666666666666667 | 0.18728804880555222 | 0.0981363448598418 | 1.0 | 0 | 0 | 0.7966666666666666 | 239 | 57192 |

| metric | Cycle 150 current | delta Cycle 150 vs Cycle 149 | delta Cycle 150 vs Cycle 140 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.04666666666666667 | +0.00666666666666667 | +0.0133333333333333 |
| seed3 replay mean transcript coverage | 0.18728804880555222 | +0.000409163946603758 | +0.0132481327002365 |
| seed3 replay k-mer recall | 0.0981363448598418 | +0.000221904348983851 | +0.00957261222385711 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7966666666666666 | +0.01 | +0.21 |
| seed3 replay assembly records | 239 | +3 | +63 |
| seed3 replay assembly bases | 57192 | +1824 | +19782 |
| terminal target rows | 13 | n/a | n/a |
| terminal candidate rows | 20 | n/a | n/a |
| terminal read-supported rows | 20 | n/a | n/a |
| terminal applied rows | 3 | +3 | n/a |
| terminal added bases | 1824 | +1824 | n/a |
| terminal support-margin filtered rows | 13 | n/a | n/a |
| terminal overlap filtered rows | 0 | n/a | n/a |
| terminal gap-closed filtered rows | 0 | n/a | n/a |
| terminal read-kmer promoted rows | 3 | +3 | n/a |
| all-transcript interval improved rows | 7 / 300 | +7 | n/a |
| all-transcript interval worsened rows | 0 / 300 | 0 | n/a |
| all-transcript k-mer improved rows | 7 / 300 | +7 | n/a |
| all-transcript k-mer worsened rows | 0 / 300 | 0 | n/a |
| all-transcript status worsened rows | 0 / 300 | 0 | n/a |
| all-transcript full-loss rows | 0 / 300 | 0 | n/a |

## Cycle 149 Performance Snapshot

Cycle 149 narrows the remaining Cycle148 `requires_interval_guard` bucket.
`bench/summarize_partial_internal_bridge_replacements.py` now separates a
truth-free `guarded_suppression_candidate` class: a bridge-contained endpoint
may enter this class only when it is not a materialized endpoint and its
accepted bridge has filtered pair-support or low-pair bridge-read-kmer evidence
from the same endpoint neighborhood. This keeps the risky bridge-only endpoints
as `requires_interval_guard`, including the low-evidence cases that the
Cycle148 individual-drop diagnostic showed could lower partial recall.

The new classification splits the same `15` endpoint rows into `5` automatic
suppression candidates, `6` guarded suppression candidates, and `4` endpoints
that still require interval guarding. `bench/apply_partial_internal_bridge_replacements.py`
now validates the required remaining container by recommendation type: automatic
suppression requires a non-suppressed non-bridge container, while guarded
suppression requires a non-suppressed bridge container. Applying both accepted
classes suppresses `11` records / `3083` bases with `0` deferred rows.

This still does not raise full recall: full and full/contained recall remain
`0`. The important movement is that more already-bridged partial endpoints can
be removed without losing any full, partial, coverage, k-mer, precision, or
chimeric signal. Relative to Cycle148, partial interval recall remains
`0.6533333333333333`, interval-75 remains `0.04`, mean transcript coverage
remains `0.18687888485894846`, k-mer recall remains `0.09791444051085794`, and
k-mer precision remains `1.0`. Record/path isoform inflation drops from
`0.8066666666666666` to `0.7866666666666666`. The all-transcript delta guard
uses the new `bench/guard_partial_internal_bridge_deltas.py --all-transcripts`
mode and passes across all `300` truth transcripts with `0` interval, k-mer,
status, or full-loss regressions.

Cycle 149 guarded bridge endpoint replacement audit:
`work/readterm-partial-to-full-cycle149/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle149/cycle149_performance_summary.tsv`.
Cycle 139 is the explicit 10-cycle baseline and Cycle 148 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 139 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.03 | 0.17391511111311608 | 0.08856373263598469 | 1.0 | 0 | 0 | 0.5833333333333334 | 175 | 37123 |
| 148 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04 | 0.18687888485894846 | 0.09791444051085794 | 1.0 | 0 | 0 | 0.8066666666666666 | 242 | 56870 |
| 149 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04 | 0.18687888485894846 | 0.09791444051085794 | 1.0 | 0 | 0 | 0.7866666666666666 | 236 | 55368 |

| metric | Cycle 149 current | delta Cycle 149 vs Cycle 148 | delta Cycle 149 vs Cycle 139 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.04 | 0 | +0.01 |
| seed3 replay mean transcript coverage | 0.18687888485894846 | 0 | +0.0129637737458324 |
| seed3 replay k-mer recall | 0.09791444051085794 | 0 | +0.00935070787487326 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.7866666666666666 | -0.02 | +0.203333333333333 |
| seed3 replay assembly records | 236 | -6 | +61 |
| seed3 replay assembly bases | 55368 | -1502 | +18245 |
| replacement endpoint rows | 15 | 0 | n/a |
| k-mer redundant endpoint rows | 15 | 0 | n/a |
| bridge-contained endpoint rows | 15 | 0 | n/a |
| non-bridge-contained endpoint rows | 5 | 0 | n/a |
| automatic suppression rows | 5 | 0 | n/a |
| guarded suppression rows | 6 | +6 | n/a |
| requires-interval-guard rows | 4 | -6 | n/a |
| suppressed records | 11 | +6 | n/a |
| suppressed bases | 3083 | +1502 | n/a |
| deferred suppression records | 0 | 0 | n/a |
| all-transcript interval worsened rows | 0 / 300 | 0 | n/a |
| all-transcript k-mer worsened rows | 0 / 300 | 0 | n/a |
| all-transcript status worsened rows | 0 / 300 | 0 | n/a |

## Cycle 148 Performance Snapshot

Cycle 148 moves the partial-to-full work from purely additive bridge emission
toward replacement/suppression of already-covered partial endpoints. The new
`bench/summarize_partial_internal_bridge_replacements.py` report audits the
endpoints used by the accepted Cycle147 internal bridges and classifies each
one using truth-free evidence: endpoint k-mer redundancy, whether the full
endpoint sequence is contained by a bridge product, and whether it is also
contained by a non-bridge record. The paired
`bench/apply_partial_internal_bridge_replacements.py` step then suppresses only
automatic candidates whose non-bridge container will remain after suppression.

The replacement report finds `15` bridge endpoint rows. All `15` have their
k-mers represented elsewhere and are contained by bridge records, but only `5`
are also contained by non-bridge records. Those `5` become automatic
suppression candidates; the other `10` are deliberately left as
`requires_interval_guard` because Cycle147 already showed that blanket endpoint
dropping can reduce partial interval recall. Applying only the automatic set
suppresses `5` records / `1581` bases and defers `0` candidates.

This cycle does not yet convert partials into full transcripts: full recall and
full/contained recall remain `0`. It does, however, prove a safe replacement
primitive. The replay preserves partial interval recall, interval-75 recall,
mean transcript coverage, k-mer recall, k-mer precision, and
uncontained/path-chimeric counts exactly relative to Cycle147 while reducing
record/path isoform inflation from `0.8233333333333334` to
`0.8066666666666666`. The all-transcript delta guard passes across `300`
truth transcripts with `0` interval, k-mer, or status regressions.

Cycle 148 internal bridge endpoint replacement audit:
`work/readterm-partial-to-full-cycle148/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle148/cycle148_performance_summary.tsv`.
Cycle 138 is the explicit 10-cycle baseline and Cycle 147 is the previous
cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Record inflation | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 138 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.17359921523239835 | 0.08856373263598469 | 1.0 | 0 | 0 | 0.58 | 174 | 36626 |
| 147 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04 | 0.18687888485894846 | 0.09791444051085794 | 1.0 | 0 | 0 | 0.8233333333333334 | 247 | 58451 |
| 148 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04 | 0.18687888485894846 | 0.09791444051085794 | 1.0 | 0 | 0 | 0.8066666666666666 | 242 | 56870 |

| metric | Cycle 148 current | delta Cycle 148 vs Cycle 147 | delta Cycle 148 vs Cycle 138 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.04 | 0 | +0.0133333333333333 |
| seed3 replay mean transcript coverage | 0.18687888485894846 | 0 | +0.0132796696265501 |
| seed3 replay k-mer recall | 0.09791444051085794 | 0 | +0.00935070787487326 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay record/path isoform inflation | 0.8066666666666666 | -0.0166666666666667 | +0.226666666666667 |
| seed3 replay assembly records | 242 | -5 | +68 |
| seed3 replay assembly bases | 56870 | -1581 | +20244 |
| replacement endpoint rows | 15 | n/a | n/a |
| k-mer redundant endpoint rows | 15 | n/a | n/a |
| bridge-contained endpoint rows | 15 | n/a | n/a |
| non-bridge-contained endpoint rows | 5 | n/a | n/a |
| automatic suppression rows | 5 | n/a | n/a |
| requires-interval-guard rows | 10 | n/a | n/a |
| suppressed records | 5 | +5 | n/a |
| suppressed bases | 1581 | +1581 | n/a |
| deferred suppression records | 0 | 0 | n/a |
| all-transcript interval worsened rows | 0 / 300 | 0 | n/a |
| all-transcript k-mer worsened rows | 0 / 300 | 0 | n/a |
| all-transcript status worsened rows | 0 / 300 | 0 | n/a |

## Cycle 147 Performance Snapshot

Cycle 147 tests whether the remaining `record_reused` conflicts hide safe
bridge products. A first compaction diagnostic removed the input endpoint
records covered by Cycle146 bridges; that reduced record count from `246` to
`232`, but it also lowered partial interval recall from
`0.6533333333333333` to `0.6433333333333333`, so endpoint dropping is not an
accepted move yet. The accepted implementation instead adds an opt-in shared
endpoint mode to `bench/materialize_partial_internal_bridges.py`:
`--allow-record-reuse`. Applied TSV rows now report `left_record_reused` and
`right_record_reused`; summaries report `applied_record_reuse_rows`,
`rejected_record_reuse_rows`, and `allow_record_reuse`.

With the Cycle146 safety gates retained (`pair_support >= 10`, low-pair
`bridge_read_kmers >= 40`, materialized endpoint extension `>= 10`, and strict
final-junction read-kmer safety), allowing record reuse admits one additional
AT4G25880 bridge that previously failed only because its left endpoint was
already used. The new bridge has `pair_support=35`, `bridge_bases=239`, and
`bridge_read_kmers=215`. It raises applied rows from `7` to `8`; the old
`40` conflict rows become existing-sequence duplicates after the one unique
shared-endpoint product is emitted.

Full and full/contained recall remain `0`, partial interval recall remains
`0.6533333333333333`, and interval-75 recall remains `0.04`. The accepted gain
is smaller than Cycle146 but still safe: mean transcript coverage improves from
`0.1868689903036029` to `0.18687888485894846`, and k-mer recall improves from
`0.09775057268391603` to `0.09791444051085794`. K-mer precision remains `1.0`,
with uncontained/path-chimeric counts still `0`/`0`. The delta guard against
Cycle146 passes: `1 / 8` scoped rows improve interval coverage, `2 / 8` improve
k-mer coverage, and there are no interval, k-mer, status, or full-loss
regressions.

Cycle 147 shared-endpoint internal replay audit:
`work/readterm-partial-to-full-cycle147/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle147/cycle147_performance_summary.tsv`.
Cycle 137 is the 10-cycle baseline and Cycle 146 is the previous cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 137 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.17359921523239835 | 0.08856373263598469 | 1.0 | 0 | 0 | 174 | 36626 |
| 146 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04 | 0.1868689903036029 | 0.09775057268391603 | 1.0 | 0 | 0 | 246 | 57831 |
| 147 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04 | 0.18687888485894846 | 0.09791444051085794 | 1.0 | 0 | 0 | 247 | 58451 |

| metric | Cycle 147 current | delta Cycle 147 vs Cycle 146 | delta Cycle 147 vs Cycle 137 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.04 | 0 | +0.0133333333333333 |
| seed3 replay mean transcript coverage | 0.18687888485894846 | +0.00000989455534555761 | +0.0132796696265501 |
| seed3 replay k-mer recall | 0.09791444051085794 | +0.000163867826941916 | +0.00935070787487326 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 247 | +1 | +73 |
| seed3 replay assembly bases | 58451 | +620 | +21825 |
| bridge target rows | 143 | 0 | n/a |
| pair-window candidate rows | 2860 | 0 | n/a |
| strict local-walk selected rows | 664 | 0 | n/a |
| internal applied rows | 8 | +1 | +8 |
| applied record-reuse rows | 1 | +1 | n/a |
| rejected record-reuse rows | 0 | -40 | n/a |
| low-pair bridge-read-kmer rejected rows | 58 | 0 | n/a |
| short materialized-endpoint rejected rows | 40 | 0 | n/a |
| scoped interval improved rows | 1 / 8 | +1 | n/a |
| scoped k-mer improved rows | 2 / 8 | +2 | n/a |
| scoped full-loss rows | 0 / 8 | 0 | n/a |

## Cycle 146 Performance Snapshot

Cycle 146 lowers the internal-bridge pair-support floor only where an additional
read-kmer evidence guard can separate safe low-support bridges from short
wrong-junction joins. `bench/materialize_partial_internal_bridges.py` now
accepts `--low-pair-support-below` and
`--min-low-pair-bridge-read-kmers`, reports
`filtered_low_pair_bridge_read_kmers_rows`, and records the configured low-pair
cutoff and bridge read-kmer floor in the materialization summary.

The Cycle145 diagnostic with `pair_support >= 10` and the endpoint-extension
guard applied `8` bridges, but the AT3G55380 bridge had only `17`
bridge-read-kmer windows, introduced `34` novel assembly 25-mers, and created
`1` uncontained/path-chimeric record. The accepted Cycle146 replay keeps the
Cycle145 endpoint guard, lowers the pair floor to `10`, and applies the low-pair
branch only below `pair_support < 20` with `bridge_read_kmers >= 40`. This
filters `58` low-pair/short-bridge rows, including AT3G55380, while admitting
two additional safe bridges: AT5G61960 (`pair_support=12`,
`bridge_read_kmers=89`) and AT1G30814 (`pair_support=10`,
`bridge_read_kmers=41`).

Full and full/contained recall remain `0`, and partial interval recall remains
`0.6533333333333333`; interval-75 recall is unchanged from Cycle145 at `0.04`.
The new safe bridges still move partial depth: mean transcript coverage improves
from `0.18539761422669337` to `0.1868689903036029`, and k-mer recall improves
from `0.09698927007124837` to `0.09775057268391603`. K-mer precision remains
`1.0`, with uncontained/path-chimeric counts still `0`/`0`. The delta guard
against Cycle145 passes for `7` applied genes: `2 / 7` scoped rows improve
interval and k-mer coverage, with no interval, k-mer, status, or full-loss
regressions.

Cycle 146 low-pair bridge-read-kmer replay audit:
`work/readterm-partial-to-full-cycle146/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle146/cycle146_performance_summary.tsv`.
Cycle 136 is the 10-cycle baseline and Cycle 145 is the previous cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 136 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.17359921523239835 | 0.08856373263598469 | 1.0 | 0 | 0 | 174 | 36626 |
| 145 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04 | 0.18539761422669337 | 0.09698927007124837 | 1.0 | 0 | 0 | 244 | 55995 |
| 146 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04 | 0.1868689903036029 | 0.09775057268391603 | 1.0 | 0 | 0 | 246 | 57831 |

| metric | Cycle 146 current | delta Cycle 146 vs Cycle 145 | delta Cycle 146 vs Cycle 136 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.04 | 0 | +0.0133333333333333 |
| seed3 replay mean transcript coverage | 0.1868689903036029 | +0.00147137607690953 | +0.0132697750712046 |
| seed3 replay k-mer recall | 0.09775057268391603 | +0.000761302612667658 | +0.00918684004793134 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 246 | +2 | +72 |
| seed3 replay assembly bases | 57831 | +1836 | +21205 |
| bridge target rows | 143 | 0 | n/a |
| pair-window candidate rows | 2860 | 0 | n/a |
| strict local-walk selected rows | 664 | 0 | n/a |
| internal applied rows | 7 | +2 | +7 |
| internal filtered pair-support rows | 412 | -178 | n/a |
| low-pair bridge-read-kmer rejected rows | 58 | +58 | n/a |
| short materialized-endpoint rejected rows | 40 | +38 | n/a |
| scoped interval improved rows | 2 / 7 | +2 | n/a |
| scoped k-mer improved rows | 2 / 7 | +2 | n/a |
| scoped full-loss rows | 0 / 7 | 0 | n/a |

## Cycle 145 Performance Snapshot

Cycle 145 refines the Cycle144 internal-bridge endpoint guard. Cycle144's
accepted replay used the coarse `--reject-materialized-endpoints` safety gate,
which safely blocked the chimeric AT1G67260 materialized-terminal endpoint but
also blocked a safe AT4G10925 bridge. The materializer now accepts
`--min-materialized-endpoint-extension-bases`, reports
`materialized_endpoint_extension_rejected_rows`, records the configured floor,
and writes the left/right materialized endpoint extension lengths into the
applied TSV. This keeps the old all-endpoint rejection available while allowing
a narrower terminal-endpoint guard.

The diagnostic sweep confirmed the risk boundary. Lowering pair support to
`16` admits one extra AT3G55380 bridge, but drops k-mer precision to
`0.9988020998485009` and adds `1` uncontained/path-chimeric record. By
contrast, keeping `pair_support >= 20` and replacing all-endpoint rejection with
`--min-materialized-endpoint-extension-bases 10` rejects the short `3` bp
AT1G67260 terminal endpoint while admitting the `17` bp AT4G10925 endpoint.
The accepted replay applies `5` bridges, filters `590` rows by pair support,
rejects `2` short materialized endpoints, skips `51` already-present sequences
and `16` endpoint conflicts, and adds `2659` bases.

Full and full/contained recall remain `0`, and partial interval recall remains
`0.6533333333333333`. The improvement is still partial-to-full groundwork, but
it is now visible in the stricter partial metrics: interval-75 recall improves
from Cycle144 `0.03666666666666667` to `0.04`, mean transcript coverage
improves to `0.18539761422669337`, and k-mer recall improves to
`0.09698927007124837`. K-mer precision stays `1.0`, with
uncontained/path-chimeric counts still `0`/`0`. The delta guard against the
Cycle144 accepted replay passes: `1 / 5` scoped transcript rows improve interval
and k-mer coverage, with no interval, k-mer, status, or full-loss regressions.

Cycle 145 internal endpoint-extension replay audit:
`work/readterm-partial-to-full-cycle145/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle145/cycle145_performance_summary.tsv`.
Cycle 135 is the 10-cycle baseline and Cycle 144 is the previous cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 135 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.1733531062220031 | 0.08856373263598469 | 1.0 | 0 | 0 | 173 | 36387 |
| 144 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.03666666666666667 | 0.18466219609783874 | 0.09667519006960969 | 1.0 | 0 | 0 | 243 | 55094 |
| 145 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.04 | 0.18539761422669337 | 0.09698927007124837 | 1.0 | 0 | 0 | 244 | 55995 |

| metric | Cycle 145 current | delta Cycle 145 vs Cycle 144 | delta Cycle 145 vs Cycle 135 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.04 | +0.00333333333333333 | +0.0133333333333333 |
| seed3 replay mean transcript coverage | 0.18539761422669337 | +0.000735418128854637 | +0.0120445080046903 |
| seed3 replay k-mer recall | 0.09698927007124837 | +0.000314080001638684 | +0.00842553743526368 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 244 | +1 | +71 |
| seed3 replay assembly bases | 55995 | +901 | +19608 |
| bridge target rows | 143 | 0 | n/a |
| pair-window candidate rows | 2860 | 0 | n/a |
| strict local-walk selected rows | 664 | 0 | n/a |
| internal applied rows | 5 | +1 | +5 |
| internal filtered pair-support rows | 590 | 0 | n/a |
| materialized-endpoint rejected rows | 0 | -6 | n/a |
| short materialized-endpoint rejected rows | 2 | +2 | n/a |
| scoped interval improved rows | 1 / 5 | +1 | n/a |
| scoped k-mer improved rows | 1 / 5 | +1 | n/a |
| scoped full-loss rows | 0 / 5 | 0 | n/a |

## Cycle 144 Performance Snapshot

Cycle 144 starts from the broad terminal replay accepted in Cycle143 and moves
back into internal bridging. The new implementation makes the bridge replay
gate auditable at materialization time: `bench/materialize_partial_internal_bridges.py`
now accepts `--min-selected-pair-support`, emits `filtered_pair_support_rows`,
and records `min_selected_pair_support` in the summary TSV. This lets a broad
selected local-walk surface be reused while enforcing the pair-support floor in
the same report that records endpoint, existing-sequence, conflict, and final
junction-safety rejections.

The broad strict local-walk surface is large: Cycle144 regenerates `143`
global bridge targets from `replay_cycle143_all_terminal_margin2_overlap17.fa`,
emits `2860` pair-window candidates, validates `2144` exact local walks, and
finds `664` rows that pass bridge 25-mer and final-junction 25-mer novelty `0`.
Materializing those selected rows without extra guards is unsafe despite the
read-kmer checks: it applies `9` bridges, raises interval-75 recall to `0.04`,
but drops k-mer precision to `0.9979520288798639` and adds `2`
uncontained/path-chimeric records. The accepted replay uses
`--min-selected-pair-support 20` plus `--reject-materialized-endpoints`. It
filters `590` selected rows by pair support, rejects `6` materialized-endpoint
bridges, skips `48` already-present sequences and `16` endpoint conflicts, and
applies `4` internal bridges.

Full and full/contained recall still remain `0`, partial interval recall stays
`0.6533333333333333`, and interval-75 recall stays
`0.03666666666666667`. The accepted internal bridges improve partial depth:
mean transcript coverage rises from Cycle143 `0.18345497420441012` to
`0.18466219609783874`, and k-mer recall rises from `0.09520037962713242` to
`0.09667519006960969`. Precision remains `1.0`, and uncontained/path-chimeric
counts remain `0`/`0`. The scoped bridge delta guard passes for the four
applied genes (`AT1G57800`, `AT3G63400`, `AT4G25880`, `AT4G29950`): all `4 / 4`
transcript rows improve interval and k-mer coverage, with no interval, k-mer,
status, or full-loss regressions.

Cycle 144 global internal replay audit:
`work/readterm-partial-to-full-cycle144/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle144/cycle144_performance_summary.tsv`.
Cycle 134 is the 10-cycle baseline and Cycle 143 is the previous cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 134 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.17322791993914205 | 0.08856373263598469 | 1.0 | 0 | 0 | 172 | 36196 |
| 143 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.03666666666666667 | 0.18345497420441012 | 0.09520037962713242 | 1.0 | 0 | 0 | 239 | 53336 |
| 144 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.03666666666666667 | 0.18466219609783874 | 0.09667519006960969 | 1.0 | 0 | 0 | 243 | 55094 |

| metric | Cycle 144 current | delta Cycle 144 vs Cycle 143 | delta Cycle 144 vs Cycle 134 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.03666666666666667 | 0 | +0.01 |
| seed3 replay mean transcript coverage | 0.18466219609783874 | +0.00120722189342862 | +0.0114342761586967 |
| seed3 replay k-mer recall | 0.09667519006960969 | +0.00147481044247727 | +0.008111457433625 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 243 | +4 | +71 |
| seed3 replay assembly bases | 55094 | +1758 | +18898 |
| bridge target rows | 143 | n/a | n/a |
| pair-window candidate rows | 2860 | n/a | n/a |
| strict local-walk selected rows | 664 | n/a | n/a |
| internal applied rows | 4 | +4 | +4 |
| internal filtered pair-support rows | 590 | +590 | n/a |
| materialized-endpoint rejected rows | 6 | +6 | n/a |
| scoped interval improved rows | 4 / 4 | +4 | n/a |
| scoped k-mer improved rows | 4 / 4 | +4 | n/a |
| scoped full-loss rows | 0 / 4 | 0 | n/a |

## Cycle 143 Performance Snapshot

Cycle 143 broadens the safe terminal-extension path from the AT2G16970-focused
Cycle142 replay to all partial transcripts in the seed3 panel. The new
implementation is a terminal materializer overlap gate:
`bench/materialize_partial_terminal_extensions.py` now accepts
`--min-candidate-overlap-bases`, reports `filtered_overlap_rows`, and records
the configured threshold in the materialization summary. This lets the broad
terminal rescue require a minimum exact terminal anchor in addition to strict
extension-context read-kmer safety and positive support margins.

The rejected broad diagnostic is useful context: applying all read-kmer-safe
terminal candidates with support/distant margin >=1 adds one full transcript,
but precision falls to `0.9971937933311323` and `7` uncontained/path-chimeric
records appear. Tightening to support/distant margin >=3 is safe but smaller.
The accepted Cycle143 operating point is support/distant margin >=2 plus
`--min-candidate-overlap-bases 17`. It applies `62` terminal records from
`317` candidate rows, filters `185` by support margin and `10` by overlap, and
keeps `0` read-kmer safety rejections among accepted rows.

The headline full and partial-count metrics still do not move: full recall and
full/contained recall remain `0`, partial interval recall remains
`0.6533333333333333`, and interval-75 recall remains
`0.03666666666666667`. The improvement is in partial depth/quality: mean
transcript coverage rises from Cycle142 `0.17475354409969954` to
`0.18345497420441012`, and k-mer recall rises from `0.088696875245375` to
`0.09520037962713242`, while k-mer precision stays `1.0` and
uncontained/path-chimeric counts stay `0`/`0`. The per-transcript delta guard
passes on the scoped applied set: `110 / 112` transcript rows improve interval
coverage, `110 / 112` improve k-mer coverage, `21` improve largest gap, and
there are `0` interval/k-mer/status/full regressions.

Cycle 143 broad terminal replay audit:
`work/readterm-partial-to-full-cycle143/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle143/cycle143_performance_summary.tsv`.
Cycle 133 is the 10-cycle baseline and Cycle 142 is the previous cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 133 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.17232108732142296 | 0.08841352046128793 | 1.0 | 0 | 0 | 170 | 35682 |
| 142 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.03666666666666667 | 0.17475354409969954 | 0.088696875245375 | 1.0 | 0 | 0 | 177 | 37788 |
| 143 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.03666666666666667 | 0.18345497420441012 | 0.09520037962713242 | 1.0 | 0 | 0 | 239 | 53336 |

| metric | Cycle 143 current | delta Cycle 143 vs Cycle 142 | delta Cycle 143 vs Cycle 133 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.03666666666666667 | 0 | +0.01 |
| seed3 replay mean transcript coverage | 0.18345497420441012 | +0.00870143010471058 | +0.0111338868829872 |
| seed3 replay k-mer recall | 0.09520037962713242 | +0.00650350438175741 | +0.00678685916584448 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 239 | +62 | +69 |
| seed3 replay assembly bases | 53336 | +15548 | +17654 |
| terminal target rows | 370 | n/a | n/a |
| terminal extension candidate rows | 317 | n/a | n/a |
| terminal applied rows | 62 | +61 | +61 |
| terminal filtered support-margin rows | 185 | n/a | n/a |
| terminal filtered overlap rows | 10 | +10 | n/a |
| scoped interval improved rows | 110 / 112 | +110 | n/a |
| scoped k-mer improved rows | 110 / 112 | +110 | n/a |
| scoped largest-gap improved rows | 21 / 112 | +21 | n/a |
| scoped full-loss rows | 0 / 112 | 0 | n/a |

## Cycle 142 Performance Snapshot

Cycle 142 moves the terminal-left partial-to-full path past the Cycle140/141
support-margin tie. `bench/probe_partial_terminal_extensions.py` now separates
near conflicts from distant conflicts for same-length terminal extensions and
adds `mate_containment_support`, a paired-read tie-break that prefers the
extension whose supporting read's mate is contained in the candidate extended
sequence. `bench/materialize_partial_terminal_extensions.py` now records
near/distant conflict counts and can require
`--min-candidate-distant-support-margin` before grouping.

This distinction matters on AT2G16970. The two left-extension reads for
`partial_terminal_extension_5` disagree by one base. A near-conflict replay
without mate tie-breaking picked the lexicographic `ACGT` allele, raised k-mer
recall slightly, but dropped k-mer precision to `0.9990377583618798` and added
`1` uncontained/path-chimeric record, so it is rejected. With
`--mate-containment-min-bases 70`, the probe selects the read-pair-consistent
`ACAT` allele instead: read support `1`, conflict count `1`,
near/distant conflicts `1`/`0`, distant support margin `1`, mate containment
support `1`, and `0` novel extension-context 25-mers. Materialization adds one
new 378 bp record from a 39 bp left extension.

The accepted replay keeps full and full/contained recall at `0`, but improves
partial quality without a safety regression. Interval-75 recall rises from
Cycle141 `0.03333333333333333` to `0.03666666666666667`, mean transcript
coverage rises to `0.17475354409969954`, and k-mer recall rises to
`0.088696875245375`. K-mer precision remains `1.0`, and
uncontained/path-chimeric counts remain `0`/`0`. Across the eight AT2G16970
isoforms, interval coverage improves for `8 / 8`, k-mer coverage improves for
`8 / 8`, largest gap improves for `8 / 8`, one transcript crosses the 75%
interval threshold, covered bases increase by `312`, and there are no interval
worsenings or full losses.

The post-terminal internal bridge pass still does not produce a new bridge:
the refreshed surface has `3` bridge gaps, `150` pair-window candidates, `43`
validated local walks, `8` existing-sequence-ready rows, `50` bridge read-kmer
safety rejections, and `0` materialization-ready rows.

Cycle 142 mate-aware terminal replay audit:
`work/readterm-partial-to-full-cycle142/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle142/cycle142_performance_summary.tsv`.
Cycle 132 is the 10-cycle baseline and Cycle 141 is the previous cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 132 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.17205506647034333 | 0.08841352046128793 | 1.0 | 0 | 0 | 169 | 35520 |
| 141 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.03333333333333333 | 0.17403991610531575 | 0.08856373263598469 | 1.0 | 0 | 0 | 176 | 37410 |
| 142 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.03666666666666667 | 0.17475354409969954 | 0.088696875245375 | 1.0 | 0 | 0 | 177 | 37788 |

| metric | Cycle 142 current | delta Cycle 142 vs Cycle 141 | delta Cycle 142 vs Cycle 132 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.03666666666666667 | +0.00333333333333333 | +0.01 |
| seed3 replay mean transcript coverage | 0.17475354409969954 | +0.000713627994383792 | +0.00269847762935621 |
| seed3 replay k-mer recall | 0.088696875245375 | +0.000133142609390319 | +0.000283354784087073 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 177 | +1 | +8 |
| seed3 replay assembly bases | 37788 | +378 | +2268 |
| terminal candidate rows | 13 | n/a | n/a |
| terminal applied rows | 1 | +1 | n/a |
| terminal top mate-containment support | 1 | +1 | n/a |
| internal materialization-ready rows | 0 | 0 | n/a |
| internal existing-sequence ready rows | 8 | -2 | n/a |
| AT2G16970 interval improved rows | 8 / 8 | +8 | n/a |
| AT2G16970 k-mer improved rows | 8 / 8 | +8 | n/a |
| AT2G16970 interval75 gain rows | 1 / 8 | +1 | n/a |
| AT2G16970 full-loss rows | 0 / 8 | 0 | n/a |
| AT2G16970 covered bases delta sum | +312 | +312 | n/a |

## Cycle 141 Performance Snapshot

Cycle 141 moves the internal local-walk validator closer to the materializer by
detecting already-present final bridge sequences before writing `selected.tsv`.
`bench/validate_partial_internal_local_walks.py` now reports
`final_sequence_already_present`, counts `existing_sequence_ready_rows` in the
summary TSV, and prevents read/junction-safe rows from becoming
`materialization_ready=true` when the final left/bridge/right sequence is
already present in the input FASTA. This does not relax bridge novelty or final
junction safety; it removes redundant handoff rows earlier.

On the Cycle140 accepted seed3 replay, the cp82-side exact bridges still fail
bridge read-kmer safety with `7` novel bridge 25-mers. A wider long-shrink
diagnostic (`--max-gap-shrink-bases 160`) finds `10` local-walk rows that pass
both bridge read-kmer safety and final junction-context safety, but all `10`
produce a final sequence already present in the component FASTA. Before Cycle
141, those rows would be selected and then skipped by the materializer as
`existing_sequence`. With the new validator guard, the same surface reports
`existing_sequence_ready_rows=10`, `materialization_ready_rows=0`, and
`selected_rows=0`.

The accepted replay is therefore a clean no-op relative to Cycle140. Full recall
and full/contained recall remain `0`, partial interval recall remains
`0.6533333333333333`, interval-75 recall remains `0.03333333333333333`, mean
transcript coverage remains `0.17403991610531575`, k-mer recall remains
`0.08856373263598469`, precision remains `1.0`, and uncontained/path-chimeric
counts remain `0`/`0`. Across AT2G16970 there are `0 / 8` interval improvements,
`0 / 8` interval regressions, and `0 / 8` full losses. This cycle does not claim
a recall gain; it prevents already-materialized safe bridges from occupying the
selection surface.

Cycle 141 existing-sequence guarded internal replay audit:
`work/readterm-partial-to-full-cycle141/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle141/cycle141_performance_summary.tsv`.
Cycle 131 is the 10-cycle baseline and Cycle 140 is the previous cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 131 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.17073264458351725 | 0.08841352046128793 | 1.0 | 0 | 0 | 168 | 35076 |
| 140 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.03333333333333333 | 0.17403991610531575 | 0.08856373263598469 | 1.0 | 0 | 0 | 176 | 37410 |
| 141 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.03333333333333333 | 0.17403991610531575 | 0.08856373263598469 | 1.0 | 0 | 0 | 176 | 37410 |

| metric | Cycle 141 current | delta Cycle 141 vs Cycle 140 | delta Cycle 141 vs Cycle 131 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.03333333333333333 | 0 | +0.0066666666666666645 |
| seed3 replay mean transcript coverage | 0.17403991610531575 | 0 | +0.0033072715217984938 |
| seed3 replay k-mer recall | 0.08856373263598469 | 0 | +0.00015021217469675385 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 176 | 0 | +8 |
| seed3 replay assembly bases | 37410 | 0 | +2334 |
| internal input rows | 30 | 0 | n/a |
| internal validated rows | 10 | 0 | n/a |
| internal exact-gap validated rows | 10 | 0 | n/a |
| internal existing-sequence ready rows | 10 | +10 | n/a |
| internal materialization-ready rows | 0 | 0 | n/a |
| internal selected rows | 0 | 0 | n/a |
| internal applied rows | 0 | 0 | n/a |
| AT2G16970 interval-improved rows | 0 / 8 | n/a | n/a |
| AT2G16970 interval75-gain rows | 0 / 8 | n/a | n/a |
| AT2G16970 full-loss rows | 0 / 8 | 0 | n/a |

## Cycle 140 Performance Snapshot

Cycle 140 returns to terminal completion after the Cycle139 safe internal
bridge. The terminal-extension probe now reports `support_margin` as
`read_support - conflicting_read_count`, lifts `top_support_margin` into the
summary TSV, and uses the margin in `terminal_priority_score`. This makes the
probe surface line up with the materializer's support-margin gate, so low-margin
terminal candidates are visible before replay instead of only after rejection.

On the Cycle139 accepted seed3 replay, the refreshed AT2G16970 terminal surface
has `16` terminal targets and `13` read-supported candidates. With the strict
extension read-kmer gate (`read_kmer_safety_k=25`, `0` novel extension-context
25-mers, support fraction `1.0`) and `--min-candidate-support-margin 1`, Cycle
140 applies one grouped right extension of `partial_terminal_extension_7`. The
applied row is shared by `AT2G16970.6;AT2G16970.4`, adds `48` extension bases,
has read support `5`, conflict count `0`, and support margin `5`. The eight
left-extension rows on `partial_terminal_extension_5` still have support margin
`0` and are rejected. Two right-extension groups are existing sequences.

The post-terminal internal pass rebuilds the AT2G16970 bridge surface and finds
`3` bridge gaps, `30` pair-window candidates, and `10` validated local walks,
but `10` rows fail bridge read-kmer safety and no internal row is selected. The
accepted Cycle140 replay is therefore the terminal extension only, with no
internal bridge materialization.

The result is another partial-to-longer-partial gain, not full recovery. Full
recall and full/contained recall remain `0`, and partial interval recall remains
`0.6533333333333333`. Interval-75 recall rises from `0.03` to
`0.03333333333333333`, mean transcript coverage rises from
`0.17391511111311608` to `0.17403991610531575`, k-mer recall remains
`0.08856373263598469`, precision remains `1.0`, and
uncontained/path-chimeric counts remain `0`/`0`. In AT2G16970, interval
coverage improves for `1 / 8` isoforms and worsens for `0 / 8`; AT2G16970.6
gains `48` covered bases and crosses the 75% interval threshold.

Cycle 140 support-margin-ranked terminal replay audit:
`work/readterm-partial-to-full-cycle140/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle140/cycle140_performance_summary.tsv`.
Cycle 130 is the 10-cycle baseline and Cycle 139 is the previous cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 130 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.17049009616047409 | 0.08841352046128793 | 1.0 | 0 | 0 | 167 | 34948 |
| 139 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.03 | 0.17391511111311608 | 0.08856373263598469 | 1.0 | 0 | 0 | 175 | 37123 |
| 140 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.03333333333333333 | 0.17403991610531575 | 0.08856373263598469 | 1.0 | 0 | 0 | 176 | 37410 |

| metric | Cycle 140 current | delta Cycle 140 vs Cycle 139 | delta Cycle 140 vs Cycle 130 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.03333333333333333 | +0.003333333333333334 | +0.0066666666666666645 |
| seed3 replay mean transcript coverage | 0.17403991610531575 | +0.0001248049921996619 | +0.003549819944841659 |
| seed3 replay k-mer recall | 0.08856373263598469 | 0 | +0.00015021217469675385 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 176 | +1 | +9 |
| seed3 replay assembly bases | 37410 | +287 | +2462 |
| terminal targets | 16 | n/a | n/a |
| terminal candidate rows | 13 | n/a | n/a |
| terminal top support margin | 5 | n/a | n/a |
| terminal applied rows | 1 | +1 | n/a |
| terminal filtered-support-margin rows | 8 | +8 | n/a |
| internal bridge gaps | 3 | -2 | n/a |
| internal pair-window candidate rows | 30 | -20 | n/a |
| internal validated rows | 10 | +7 | n/a |
| internal read-kmer-safety rejected rows | 10 | 0 | n/a |
| internal selected rows | 0 | -2 | n/a |
| internal applied rows | 0 | -1 | n/a |
| AT2G16970 interval-improved rows | 1 / 8 | 0 | n/a |
| AT2G16970 interval75-gain rows | 1 / 8 | 0 | n/a |
| AT2G16970 full-loss rows | 0 / 8 | 0 | n/a |

## Cycle 139 Performance Snapshot

Cycle 139 attacks the partial-to-full conversion bottleneck by widening the
pair-window candidate surface instead of relaxing the read-kmer gates. The
internal pair-window probe now accepts `--max-windows-per-target`, emits
`window_rank`, and records the configured limit in the summary TSV. The default
is still `1`, preserving the previous best-window behavior unless a replay asks
for more candidates.

On the Cycle138 accepted seed3 replay, AT2G16970 still has `5` bridge targets.
Running the probe with `--max-windows-per-target 10` expands this to `50`
pair-window candidates: `40` safe-role rows, `20` regression-review rows, and
`40` calibration rows. The strict local-walk validator still requires bridge
read-kmer safety and final left/bridge/right junction-context safety at 25-mers
with `0` novel k-mers. From the wider surface it validates `3` exact-gap rows,
selects `2` junction-safe rows, and rejects `18` rows at the final junction
gate. The materializer applies one new sequence and skips the duplicate selected
row as an existing sequence.

The applied record is `partial_internal_bridge_3`, a `497` bp sequence from
`partial_terminal_extension_7` into cp83 with a `125` bp internal bridge. Its
bridge has `101` read-observed 25-mers and `0` novel bridge 25-mers; its final
junction context has `149` read-observed 25-mers and `0` novel junction-context
25-mers. This is a real safe bridge across the same cp83 endpoint family, but
it passes the final junction gate that rejected the previous unsafe cp83
candidates.

The accepted replay is still not full recovery: full recall and full/contained
recall remain `0`, and partial interval recall remains
`0.6533333333333333`. The useful movement is partial-to-nearer-full: interval-75
recall rises from `0.02666666666666667` to `0.03`, mean transcript coverage
rises from `0.17359921523239835` to `0.17391511111311608`, k-mer recall remains
`0.08856373263598469`, precision remains `1.0`, and
uncontained/path-chimeric counts remain `0`/`0`. In AT2G16970, interval
coverage improves for `1 / 8` isoforms and worsens for `0 / 8`; AT2G16970.5
moves from `0.6702047005307051` to `0.7649734647460197`, gaining `125`
covered bases and crossing the 75% interval threshold.

Cycle 139 top-N pair-window internal bridge audit:
`work/readterm-partial-to-full-cycle139/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle139/cycle139_performance_summary.tsv`.
Cycle 129 is the 10-cycle baseline and Cycle 138 is the previous cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 129 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.1703179650215402 | 0.08841352046128793 | 1.0 | 0 | 0 | 166 | 34851 |
| 138 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.17359921523239835 | 0.08856373263598469 | 1.0 | 0 | 0 | 174 | 36626 |
| 139 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.03 | 0.17391511111311608 | 0.08856373263598469 | 1.0 | 0 | 0 | 175 | 37123 |

| metric | Cycle 139 current | delta Cycle 139 vs Cycle 138 | delta Cycle 139 vs Cycle 129 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.03 | +0.0033333333333333305 | +0.0033333333333333305 |
| seed3 replay mean transcript coverage | 0.17391511111311608 | +0.00031589588071773145 | +0.0035971460915758813 |
| seed3 replay k-mer recall | 0.08856373263598469 | 0 | +0.00015021217469675385 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 175 | +1 | +9 |
| seed3 replay assembly bases | 37123 | +497 | +2272 |
| bridge gaps | 5 | n/a | n/a |
| pair-window candidate rows | 50 | +45 | n/a |
| max windows per target | 10 | +9 | n/a |
| materialization-ready rows | 2 | +2 | n/a |
| junction-safety rejected rows | 18 | +16 | n/a |
| internal selected rows | 2 | +2 | n/a |
| internal applied rows | 1 | +1 | n/a |
| internal existing-sequence rows | 1 | +1 | n/a |
| AT2G16970 interval-improved rows | 1 / 8 | +1 | n/a |
| AT2G16970 interval75-gain rows | 1 / 8 | +1 | n/a |
| AT2G16970 full-loss rows | 0 / 8 | 0 | n/a |

## Cycle 138 Performance Snapshot

Cycle 138 moves the final-junction read-kmer safety check from materialization
time into local-walk validation and selection. Cycle 137 proved that the
terminal-to-cp83 chain should be rejected because the final
left/bridge/right junction context has novel read k-mers. Cycle 138 makes that
truth-free evidence available before `selected.tsv` is written:
`bench/validate_partial_internal_local_walks.py` now accepts
`--junction-read-kmer-safety-k`, `--max-junction-novel-read-kmers`, and
`--min-junction-read-kmer-support-fraction`, writes junction-context support
columns, and gates `materialization_ready` on both bridge-only safety and final
junction-context safety. The selected TSV also carries the junction-context
support fields for downstream audits.

On the Cycle137 accepted seed3 replay, the AT2G16970 surface again has `5`
bridge gaps and `5` pair-window candidates. Bridge-only validation would make
two terminal-to-cp83 rows pre-junction-ready: both have `0` novel bridge
25-mers. With Cycle138's pre-selection junction gate, both rows are rejected
before selection because their final junction contexts still have `24` novel
25-mers and support fraction `0.81954887218`. The local-walk summary therefore
reports `2` junction-safety rejected rows, `0` materialization-ready rows, and
`0` selected rows. The materializer is a clean no-op.

The accepted replay is unchanged from Cycle137: full recall and full/contained
recall remain `0`, partial interval recall remains `0.6533333333333333`,
interval-75 recall remains `0.02666666666666667`, mean transcript coverage
remains `0.17359921523239835`, k-mer recall remains `0.08856373263598469`,
precision remains `1.0`, and uncontained/path-chimeric counts remain `0`/`0`.
This cycle does not claim a recall gain; it changes the selector so unsafe
terminal-to-internal chains are no longer surfaced as materialization
candidates.

Cycle 138 pre-selection final-junction internal bridge audit:
`work/readterm-partial-to-full-cycle138/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle138/cycle138_performance_summary.tsv`.
Cycle 128 is the 10-cycle baseline and Cycle 137 is the previous cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 128 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.1703179650215402 | 0.08841352046128793 | 1.0 | 0 | 0 | 166 | 34851 |
| 137 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.17359921523239835 | 0.08856373263598469 | 1.0 | 0 | 0 | 174 | 36626 |
| 138 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.17359921523239835 | 0.08856373263598469 | 1.0 | 0 | 0 | 174 | 36626 |

| metric | Cycle 138 current | delta Cycle 138 vs Cycle 137 | delta Cycle 138 vs Cycle 128 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.02666666666666667 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.17359921523239835 | 0 | +0.00328125021085815 |
| seed3 replay k-mer recall | 0.08856373263598469 | 0 | +0.000150212174696754 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 174 | 0 | +8 |
| seed3 replay assembly bases | 36626 | 0 | +1775 |
| bridge gaps | 5 | n/a | n/a |
| pair-window candidate rows | 5 | n/a | n/a |
| pre-junction-ready rows | 2 | 0 | n/a |
| junction-safety rejected rows | 2 | 0 | n/a |
| materialization-ready rows | 0 | -2 | n/a |
| internal selected rows | 0 | -2 | n/a |
| internal applied rows | 0 | 0 | n/a |
| AT2G16970 interval-improved rows | 0 / 8 | n/a | n/a |
| AT2G16970 interval-worsened rows | 0 / 8 | n/a | n/a |
| AT2G16970 k-mer-improved rows | 0 / 8 | n/a | n/a |
| AT2G16970 full-loss rows | 0 / 8 | n/a | n/a |

## Cycle 137 Performance Snapshot

Cycle 137 makes the terminal-to-internal chaining guard more specific. Cycle
136 blocked freshly materialized terminal records as internal bridge endpoints;
that was safe, but it did not explain whether a future staged bridge was
sequence-supported at the actual new junctions. `bench/materialize_partial_internal_bridges.py`
now accepts `--junction-read-kmer-safety-k`, `--max-junction-novel-read-kmers`,
and `--min-junction-read-kmer-support-fraction`. When enabled, it builds read
k-mers from `--left/--right` reads and checks the final
left-endpoint/bridge/right-endpoint junction context before emitting a new
internal bridge record. Applied TSV rows now include
`junction_read_kmer_safety_status`, `junction_context_kmers`,
`novel_junction_context_kmers`, and `junction_read_kmer_support_fraction`.

On the Cycle136 accepted seed3 replay, the AT2G16970 bridge surface remains
`5` bridge gaps, `5` pair-window candidates, and `2` selected local-walk rows.
Both selected rows are the terminal-to-cp83 chain that Cycle136 blocked by
endpoint class. With `--junction-read-kmer-safety-k 25`,
`--max-junction-novel-read-kmers 0`, and support fraction `1.0`, Cycle137
rejects both rows as `junction_read_kmer_unsafe`: each has `133`
junction-context 25-mers, `24` novel junction-context 25-mers, and support
fraction `0.81954887218`. This is the exact missing evidence that the bridge
body-only safety check could not see; the bridge sequence itself still has `85`
read-observed 25-mers and `0` novel bridge 25-mers.

The accepted replay is therefore a clean no-op relative to Cycle136: full
recall, full/contained recall, partial interval recall, interval-75 recall,
mean transcript coverage, k-mer recall, precision, uncontained contigs, and
path-chimeric records are unchanged. That is intentional here: Cycle137 turns a
class-level "do not chain fresh endpoints" stop into a truth-free final-junction
test that can safely allow a future terminal-to-internal chain if both new
junctions are read-supported.

Cycle 137 final-junction internal bridge audit:
`work/readterm-partial-to-full-cycle137/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle137/cycle137_performance_summary.tsv`.
Cycle 127 is the 10-cycle baseline and Cycle 136 is the previous cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 127 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.1702960351969788 | 0.08838620915679761 | 1.0 | 0 | 0 | 165 | 34370 |
| 136 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.17359921523239835 | 0.08856373263598469 | 1.0 | 0 | 0 | 174 | 36626 |
| 137 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.17359921523239835 | 0.08856373263598469 | 1.0 | 0 | 0 | 174 | 36626 |

| metric | Cycle 137 current | delta Cycle 137 vs Cycle 136 | delta Cycle 137 vs Cycle 127 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.02666666666666667 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.17359921523239835 | 0 | +0.00330318003541955 |
| seed3 replay k-mer recall | 0.08856373263598469 | 0 | +0.000177523479187078 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 174 | 0 | +9 |
| seed3 replay assembly bases | 36626 | 0 | +2256 |
| bridge gaps | 5 | n/a | n/a |
| pair-window candidate rows | 5 | n/a | n/a |
| materialization-ready rows | 2 | 0 | n/a |
| internal selected rows | 2 | 0 | n/a |
| internal junction-safety rejected rows | 2 | +2 | n/a |
| internal materialized-endpoint rejected rows | 0 | -2 | n/a |
| internal applied rows | 0 | 0 | n/a |
| rejected-row junction context k-mers | 133 | n/a | n/a |
| rejected-row novel junction context k-mers | 24 | n/a | n/a |
| rejected-row junction support fraction | 0.81954887218 | n/a | n/a |
| AT2G16970 interval-improved rows | 0 / 8 | n/a | n/a |
| AT2G16970 interval-worsened rows | 0 / 8 | n/a | n/a |
| AT2G16970 k-mer-improved rows | 0 / 8 | n/a | n/a |
| AT2G16970 full-loss rows | 0 / 8 | n/a | n/a |

## Cycle 136 Performance Snapshot

Cycle 136 moves the partial-to-full replay gate from a raw support floor to a
support-vs-conflict margin and adds a guard against chaining freshly
materialized partial records into internal bridges in the same replay cycle.
`bench/materialize_partial_terminal_extensions.py` now accepts
`--min-candidate-support-margin`, computed as
`read_support - conflicting_read_count`, reports `filtered_support_margin`
rows, and records per-row `conflicting_read_count` and `support_margin` in the
applied TSV. `bench/materialize_partial_internal_bridges.py` now accepts
`--reject-materialized-endpoints`; when enabled, bridge rows that use a
`materialized_partial_*` record as either endpoint are rejected with
`materialized_endpoint`.

On the Cycle135 seed3 replay, the refreshed AT2G16970 terminal surface again
has `16` terminal targets and `13` read-supported terminal candidates. Cycle
136 uses `--min-candidate-read-support 1 --min-candidate-support-margin 1`
with the strict extension read-kmer gate. This rejects the eight left-extension
rows on `partial_terminal_extension_5` because each has support `1`, conflict
`1`, and margin `0`. It keeps the grouped right extension on
`partial_terminal_extension_6` because support `5`, conflict `1`, and margin
`4` pass; the emitted record adds `48` extension bases and is shared by
AT2G16970.8/6/4. The cp82 right-extension group is skipped as an existing
sequence.

The post-terminal internal scan still finds `5` bridge gaps, `5` pair-window
candidates, and `2` selected local-walk rows. Both selected rows bridge from the
newly materialized `partial_terminal_extension_7` into cp83, so the new endpoint
guard rejects both (`2` materialized-endpoint rows, `0` internal rows applied).
The separate unguarded diagnostic is preserved at
`work/readterm-partial-to-full-cycle136/replay_cycle136_terminal_plus_internal_unguarded.*`;
it would add one internal record but produces `1` uncontained contig,
`1` path-chimeric record, and k-mer precision `0.9990757143957483`, so it is
not promoted.

Full recall and full/contained recall remain `0`, and partial interval recall
and interval-75 recall remain `0.6533333333333333` and
`0.02666666666666667`. Mean transcript coverage rises from
`0.1733531062220031` to `0.17359921523239835`; k-mer recall remains
`0.08856373263598469`, precision remains `1.0`, and uncontained/path-chimeric
counts remain `0`/`0`. AT2G16970 interval coverage improves for `2 / 8`
isoforms (`AT2G16970.5` and `.6`) and worsens for `0 / 8`; both gain `48`
covered bases.

Cycle 136 support-margin terminal and guarded-internal audit:
`work/readterm-partial-to-full-cycle136/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle136/cycle136_performance_summary.tsv`.
Cycle 126 is the 10-cycle baseline and Cycle 135 is the previous cycle.

| Cycle | Role | Full recall | Full/contained recall | Partial recall | Interval75 recall | Mean transcript coverage | K-mer recall | Precision | Uncontained | Path chimeric | Records | Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 126 | 10_cycle_baseline | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.1702960351969788 | 0.08838620915679761 | 1.0 | 0 | 0 | 166 | 34525 |
| 135 | previous_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.1733531062220031 | 0.08856373263598469 | 1.0 | 0 | 0 | 173 | 36387 |
| 136 | current_cycle | 0.0 | 0.0 | 0.6533333333333333 | 0.02666666666666667 | 0.17359921523239835 | 0.08856373263598469 | 1.0 | 0 | 0 | 174 | 36626 |

| metric | Cycle 136 current | delta Cycle 136 vs Cycle 135 | delta Cycle 136 vs Cycle 126 |
|---|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.02666666666666667 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.17359921523239835 | +0.000246109010395262 | +0.00330318003541955 |
| seed3 replay k-mer recall | 0.08856373263598469 | 0 | +0.000177523479187078 |
| seed3 replay k-mer precision | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 |
| seed3 replay assembly records | 174 | +1 | +8 |
| seed3 replay assembly bases | 36626 | +239 | +2101 |
| terminal applied rows | 1 | 0 | n/a |
| terminal filtered-support rows | 0 | -8 | n/a |
| terminal filtered-support-margin rows | 8 | +8 | n/a |
| terminal min candidate read support | 1 | -1 | n/a |
| terminal min candidate support margin | 1 | n/a | n/a |
| internal selected rows | 2 | 0 | n/a |
| internal materialized-endpoint rejected rows | 2 | n/a | n/a |
| internal applied rows | 0 | 0 | n/a |
| unguarded internal diagnostic uncontained contigs | 1 | n/a | n/a |
| unguarded internal diagnostic path-chimeric records | 1 | n/a | n/a |
| AT2G16970 interval-improved rows | 2 / 8 | n/a | n/a |
| AT2G16970 interval-worsened rows | 0 / 8 | n/a | n/a |
| AT2G16970 k-mer-improved rows | 0 / 8 | n/a | n/a |
| AT2G16970 full-loss rows | 0 / 8 | n/a | n/a |

## Cycle 135 Performance Snapshot

Cycle 135 adds an opt-in terminal materialization support floor so replay can
keep read-kmer-safe extensions that have enough independent read support while
rejecting low-support extensions that look read-observed but risky. The new
`bench/materialize_partial_terminal_extensions.py --min-candidate-read-support`
gate runs before equivalent-sequence grouping and reports `filtered_support`
rows plus the configured floor in the materialization summary.

On the Cycle134 seed3 replay, the refreshed AT2G16970 terminal surface still has
`16` terminal targets and `13` read-supported candidates. An unfiltered replay
would apply both a `16` bp right extension of `partial_terminal_extension_4` and
a `39` bp left extension of `partial_terminal_extension_5`; the latter has only
one supporting read and produced one uncontained/path-chimeric record in the
diagnostic replay. Cycle 135 therefore uses
`--min-candidate-read-support 2` with the same strict read-kmer safety gate
(`read_kmer_safety_k=25`, `max_extension_novel_read_kmers=0`, support fraction
`1.0`). This filters all eight low-support left-extension rows and applies only
the grouped right-extension row for `AT2G16970.8;AT2G16970.6;AT2G16970.4`.

The applied right extension adds one `191` bp truth-contained record with `16`
extension bases, `6` compatible reads, and `0` novel extension-context 25-mers.
The repeated cp82 right-extension group is skipped as an existing sequence. The
strict post-terminal internal bridge pass again selects only already-present
cp83 rows (`2` selected, `2` existing-sequence, `0` applied), so the final replay
is the support-gated terminal replay.

Full recall and full/contained recall remain `0`, and partial interval recall
and interval-75 recall remain `0.6533333333333333` and
`0.02666666666666667`. Mean transcript coverage rises from
`0.17322791993914205` to `0.1733531062220031`; k-mer recall remains
`0.08856373263598469`, precision remains `1.0`, and uncontained/path-chimeric
counts remain `0`/`0`. AT2G16970 interval coverage improves for `3 / 8`
isoforms (`AT2G16970.5`, `.6`, `.8`) and worsens for `0 / 8`, while k-mer,
largest-gap, and full-loss rows stay flat.

Cycle 135 support-gated terminal-extension audit:
`work/readterm-partial-to-full-cycle135/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle135/cycle135_performance_summary.tsv`.
Cycle 125 is the 10-cycle baseline and Cycle 134 is the previous cycle.

| metric | Cycle 125 baseline | Cycle 134 previous | Cycle 135 current | delta Cycle 135 vs Cycle 134 | delta Cycle 135 vs Cycle 125 |
|---|---:|---:|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0.0 | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0.0 | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0.6533333333333333 | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.02666666666666667 | 0.02666666666666667 | 0.02666666666666667 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.1702960351969788 | 0.17322791993914205 | 0.1733531062220031 | +0.0001251862828610395 | +0.0030570710250242827 |
| seed3 replay k-mer recall | 0.08832475872169439 | 0.08856373263598469 | 0.08856373263598469 | 0 | +0.00023897391429029968 |
| seed3 replay k-mer precision | 1.0 | 1.0 | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 | 0 | 0 |
| seed3 replay assembly records | 166 | 172 | 173 | +1 | +7 |
| seed3 replay assembly bases | 34376 | 36196 | 36387 | +191 | +2011 |
| terminal targets | n/a | n/a | 16 | n/a | n/a |
| terminal extension candidate rows | n/a | n/a | 13 | n/a | n/a |
| terminal right / left candidate rows | n/a | n/a | 5 / 8 | n/a | n/a |
| terminal top extension bases | n/a | n/a | 16 | n/a | n/a |
| terminal top gap after extension | n/a | n/a | 145 | n/a | n/a |
| terminal top gap closed fraction | n/a | n/a | 0.0993788819876 | n/a | n/a |
| terminal applied rows | n/a | n/a | 1 | n/a | n/a |
| terminal filtered-support rows | n/a | n/a | 8 | n/a | n/a |
| terminal existing-sequence rows | n/a | n/a | 1 | n/a | n/a |
| terminal read-kmer-safe rows | n/a | n/a | 10 | n/a | n/a |
| terminal read-kmer-safety-promoted rows | n/a | n/a | 1 | n/a | n/a |
| terminal min candidate read support | n/a | n/a | 2 | n/a | n/a |
| bridge gaps | n/a | n/a | 5 | n/a | n/a |
| pair-window candidate rows | n/a | n/a | 5 | n/a | n/a |
| materialization-ready rows | n/a | n/a | 2 | n/a | n/a |
| internal selected rows | n/a | n/a | 2 | n/a | n/a |
| internal applied rows | n/a | n/a | 0 | n/a | n/a |
| internal existing-sequence rows | n/a | n/a | 2 | n/a | n/a |
| AT2G16970 interval-improved rows | n/a | n/a | 3 / 8 | n/a | n/a |
| AT2G16970 interval-worsened rows | n/a | n/a | 0 / 8 | n/a | n/a |
| AT2G16970 k-mer-improved rows | n/a | n/a | 0 / 8 | n/a | n/a |
| AT2G16970 largest-gap-improved rows | n/a | n/a | 0 / 8 | n/a | n/a |
| AT2G16970 full-loss rows | n/a | n/a | 0 / 8 | n/a | n/a |

## Cycle 134 Performance Snapshot

Cycle 134 moves the terminal-extension probe from a single suffix-only gain to
a bidirectional terminal-gap closure replay. `bench/probe_partial_terminal_extensions.py`
now reports `gap_after_extension_bases` and `gap_closed_fraction` for every
candidate and lifts the top candidate's values into the summary TSV. This keeps
partial-to-full progress visible even when the strict full/contained metrics do
not move yet.

On the Cycle133 seed3 replay, the Cycle134 terminal sweep uses
`--min-anchor 25 --max-overlap 160 --max-extension-bases 320` and keeps the
same strict read-kmer materialization gate (`read_kmer_safety_k=25`,
`max_extension_novel_read_kmers=0`, support fraction `1.0`). The refreshed
AT2G16970 surface has `16` terminal targets and `13` read-supported candidates:
`5` right-side and `8` left-side. Two grouped records are applied. The first
extends `partial_terminal_extension_2` on the right by `47` bp for
`AT2G16970.4;AT2G16970.8;AT2G16970.6` with `9` supporting reads. The second
extends `partial_terminal_bridge_stitch_1` on the left by `44` bp and is shared
across all eight AT2G16970 isoforms. Both applied rows have `0` novel
extension-context 25-mers and support fraction `1.0`. The repeated cp82
right-extension row is grouped and skipped as an existing sequence.

The follow-up internal bridge scan after the terminal replay still finds only
already-present cp83 gap-shrink bridges under the strict bridge read-kmer gate:
`5` bridge gaps, `5` pair-window candidates, `2` materialization-ready rows,
and `0` internal applied rows. A relaxed cp82 diagnostic with `7` novel bridge
25-mers was checked separately and was not promoted because it added a
path-chimeric/uncontained record without recall gain.

Full recall and full/contained recall remain `0`, so this is still
partial-to-longer-partial progress rather than true full recovery. Partial
interval recall remains `0.6533333333333333`, interval-75 recall remains
`0.02666666666666667`, and precision remains `1.0` with `0` uncontained and
`0` path-chimeric records. Mean transcript coverage rises from
`0.17232108732142296` to `0.17322791993914205`, and k-mer recall rises from
`0.08841352046128793` to `0.08856373263598469`. Across AT2G16970, all `8 / 8`
isoforms gain interval coverage, k-mer coverage, and a `44` bp largest-gap
reduction, with `0 / 8` regressions and `0 / 8` full-loss rows.

Cycle 134 anchor25 terminal-gap closure audit:
`work/readterm-partial-to-full-cycle134/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle134/cycle134_performance_summary.tsv`.
Cycle 124 is the 10-cycle baseline and Cycle 133 is the previous cycle.

| metric | Cycle 124 baseline | Cycle 133 previous | Cycle 134 current | delta Cycle 134 vs Cycle 133 | delta Cycle 134 vs Cycle 124 |
|---|---:|---:|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0.0 | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0.0 | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0.6533333333333333 | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.02666666666666667 | 0.02666666666666667 | 0.02666666666666667 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.1702960351969788 | 0.17232108732142296 | 0.17322791993914205 | +0.0009068326177190944 | +0.0029318847421632432 |
| seed3 replay k-mer recall | 0.08825648046046859 | 0.08841352046128793 | 0.08856373263598469 | +0.00015021217469675385 | +0.00030725217551609563 |
| seed3 replay k-mer precision | 1.0 | 1.0 | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 | 0 | 0 |
| seed3 replay assembly records | 167 | 170 | 172 | +2 | +5 |
| seed3 replay assembly bases | 34227 | 35682 | 36196 | +514 | +1969 |
| terminal targets | n/a | n/a | 16 | n/a | n/a |
| terminal extension candidate rows | n/a | n/a | 13 | n/a | n/a |
| terminal right / left candidate rows | n/a | n/a | 5 / 8 | n/a | n/a |
| terminal top extension bases | n/a | n/a | 47 | n/a | n/a |
| terminal top gap after extension | n/a | n/a | 193 | n/a | n/a |
| terminal top gap closed fraction | n/a | n/a | 0.195833333333 | n/a | n/a |
| terminal applied rows | n/a | n/a | 2 | n/a | n/a |
| terminal existing-sequence rows | n/a | n/a | 1 | n/a | n/a |
| terminal read-kmer-safe rows | n/a | n/a | 3 | n/a | n/a |
| terminal read-kmer-safety-promoted rows | n/a | n/a | 1 | n/a | n/a |
| bridge gaps | n/a | n/a | 5 | n/a | n/a |
| pair-window candidate rows | n/a | n/a | 5 | n/a | n/a |
| materialization-ready rows | n/a | n/a | 2 | n/a | n/a |
| internal selected rows | n/a | n/a | 2 | n/a | n/a |
| internal applied rows | n/a | n/a | 0 | n/a | n/a |
| internal existing-sequence rows | n/a | n/a | 2 | n/a | n/a |
| AT2G16970 interval-improved rows | n/a | n/a | 8 / 8 | n/a | n/a |
| AT2G16970 interval-worsened rows | n/a | n/a | 0 / 8 | n/a | n/a |
| AT2G16970 k-mer-improved rows | n/a | n/a | 8 / 8 | n/a | n/a |
| AT2G16970 largest-gap-improved rows | n/a | n/a | 8 / 8 | n/a | n/a |
| AT2G16970 full-loss rows | n/a | n/a | 0 / 8 | n/a | n/a |

## Cycle 133 Performance Snapshot

Cycle 133 attacks the partial-to-full path where several terminal-extension
candidates produce the same final sequence. `bench/materialize_partial_terminal_extensions.py`
now groups equivalent final extended sequences before materialization, merges
their candidate IDs/transcripts/guard roles, and reports the strongest support
fields on the single applied row. This prevents isoform-shared terminal evidence
from being split across duplicate `existing_sequence` rows before the next
bridge/stitch probe sees it.

On the Cycle132 seed3 replay, the refreshed AT2G16970 terminal surface has `16`
terminal targets and `5` read-supported right-extension candidates. Three
candidates extend `partial_terminal_extension_2` by the same `34` bp suffix.
After grouping, the materializer emits one `162` bp
`partial_terminal_extension_3` row with candidate IDs
`partial_terminal_extension_1;partial_terminal_extension_2;partial_terminal_extension_3`
and transcripts `AT2G16970.4;AT2G16970.8;AT2G16970.6`. The added extension has
`34 / 34` observed extension-context 25-mers and `0` novel 25-mers, so the
regression-review row is promoted by the read-kmer safety gate. Two additional
candidate rows for `MinTx_cp82` are grouped and skipped as an already-present
sequence.

The follow-up internal probe after that terminal extension finds `5` residual
bridge gaps, `5` pair-window candidates, and `2` materialization-ready
gap-shrink rows. Both selected rows bridge `partial_terminal_extension_3` to the
already-present cp83 sequence, so the internal materializer correctly reports
`2` `existing_sequence` rows and applies `0` additional internal records. This
is useful evidence, but it is not the full/contained conversion yet: full recall
and full/contained recall remain `0`. Partial interval recall remains
`0.6533333333333333`, interval-75 recall remains `0.02666666666666667`, and
k-mer recall remains `0.08841352046128793`. Mean transcript coverage rises from
`0.17205506647034333` to `0.17232108732142296`; precision remains `1.0`,
uncontained contigs remain `0`, and path-chimeric records remain `0`. Across all
eight AT2G16970 isoforms, interval coverage improves for `3 / 8`
(`AT2G16970.5`, `AT2G16970.6`, `AT2G16970.8`), worsens for `0 / 8`, and has no
k-mer/status/full-loss regression.

Cycle 133 grouped terminal-extension plus internal-probe audit:
`work/readterm-partial-to-full-cycle133/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle133/cycle133_performance_summary.tsv`.
Cycle 123 is the 10-cycle baseline and Cycle 132 is the previous cycle.

| metric | Cycle 123 baseline | Cycle 132 previous | Cycle 133 current | delta Cycle 133 vs Cycle 132 | delta Cycle 133 vs Cycle 123 |
|---|---:|---:|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0.0 | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0.0 | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0.6533333333333333 | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.02666666666666667 | 0.02666666666666667 | 0.02666666666666667 | 0 | 0 |
| seed3 replay mean transcript coverage | 0.1702960351969788 | 0.17205506647034333 | 0.17232108732142296 | +0.00026602085107962914 | +0.0020250521244441488 |
| seed3 replay k-mer recall | 0.08825648046046859 | 0.08841352046128793 | 0.08841352046128793 | 0 | +0.00015704000081934177 |
| seed3 replay k-mer precision | 1.0 | 1.0 | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 | 0 | 0 |
| seed3 replay assembly records | 169 | 169 | 170 | +1 | +1 |
| seed3 replay assembly bases | 34340 | 35520 | 35682 | +162 | +1342 |
| terminal targets | n/a | n/a | 16 | n/a | n/a |
| terminal extension candidate rows | n/a | n/a | 5 | n/a | n/a |
| terminal extension selected rows | n/a | n/a | 5 | n/a | n/a |
| terminal applied rows | n/a | n/a | 1 | n/a | n/a |
| terminal existing-sequence rows | n/a | n/a | 1 | n/a | n/a |
| terminal read-kmer-safe rows | n/a | n/a | 2 | n/a | n/a |
| terminal read-kmer-safety-promoted rows | n/a | n/a | 1 | n/a | n/a |
| bridge gaps | n/a | 8 | 5 | n/a | n/a |
| pair-window candidate rows | n/a | 8 | 5 | n/a | n/a |
| materialization-ready rows | n/a | 4 | 2 | n/a | n/a |
| internal selected rows | n/a | 4 | 2 | n/a | n/a |
| internal applied rows | n/a | 1 | 0 | n/a | n/a |
| internal existing-sequence rows | n/a | 3 | 2 | n/a | n/a |
| AT2G16970 interval-improved rows | n/a | 3 / 8 | 3 / 8 | 0 | n/a |
| AT2G16970 interval-worsened rows | n/a | 0 / 8 | 0 / 8 | 0 | n/a |
| AT2G16970 k-mer-improved rows | n/a | 0 / 8 | 0 / 8 | 0 | n/a |
| AT2G16970 full-loss rows | n/a | 0 / 8 | 0 / 8 | 0 | n/a |

## Cycle 132 Performance Snapshot

Cycle 132 moves the partial-to-full work from standalone terminal extension
back into internal bridging. `bench/validate_partial_internal_local_walks.py`
now has `--allow-read-kmer-safe`, allowing a non-safe-role local-walk bridge to
become materialization-ready only when the bridge has read-kmer evidence
(`bridge_read_kmers > 0`) and satisfies the configured
`--read-kmer-safety-k`, `--max-bridge-novel-read-kmers`, and
`--min-bridge-read-kmer-support-fraction` gates. Short bridges that have no
read-kmers at the requested safety k remain dependent on the existing safe-role
path. `bench/summarize_partial_bridge_targets.py` also gains
`--role-source-targets`, and `bench/materialize_partial_internal_bridges.py`
now carries read-kmer-promotion evidence into its applied and summary TSVs.

On the Cycle131 seed3 replay, the refreshed AT2G16970 internal surface has `8`
bridge gaps and `8` pair-window candidates. Local-walk validation finds `3`
exact-gap local walks and `4` materialization-ready rows. The key promoted row
bridges `MinTx_cp125(+) -> partial_terminal_mate_single_3(-)` across a `248` bp
gap for AT2G16970.6/8. Its bridge has `224 / 224` observed bridge 25-mers and
`0` novel bridge 25-mers, so it is selected even though the transcript row has
no safe role. The materializer emits one new `444` bp internal bridge record;
the duplicated isoform row and two safe calibration gap-shrink rows are skipped
as existing sequences.

This is still not full recovery, but it is the strongest recent partial-to-full
conversion movement: the replay joins previously separate partial intervals.
Full and full/contained recall remain `0`, partial interval recall remains
`0.6533333333333333`, and k-mer recall remains `0.08841352046128793`.
Mean transcript coverage rises from `0.17073264458351725` to
`0.17205506647034333`; precision remains `1.0`, uncontained contigs remain
`0`, and path-chimeric records remain `0`. AT2G16970.6 and AT2G16970.8 each
gain `248` covered bases, AT2G16970.1 gains a 4 bp interval join via an
already-existing sequence, and no AT2G16970 isoform loses interval/k-mer/status
coverage.

Cycle 132 read-kmer-safe internal-stitch audit:
`work/readterm-partial-to-full-cycle132/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle132/cycle132_performance_summary.tsv`.
Cycle 122 is the 10-cycle baseline and Cycle 131 is the previous cycle.

| metric | Cycle 122 baseline | Cycle 131 previous | Cycle 132 current | delta Cycle 132 vs Cycle 131 | delta Cycle 132 vs Cycle 122 |
|---|---:|---:|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0.0 | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0.0 | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0.6533333333333333 | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.013333333333333334 | 0.02666666666666667 | 0.02666666666666667 | 0 | +0.013333333333333336 |
| seed3 replay mean transcript coverage | 0.1671474829777671 | 0.17073264458351725 | 0.17205506647034333 | +0.00132242188682608 | +0.00490758349257623 |
| seed3 replay k-mer recall | 0.08790826132821701 | 0.08841352046128793 | 0.08841352046128793 | 0 | +0.00050525913307092 |
| seed3 replay k-mer precision | 1.0 | 1.0 | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 | 0 | 0 |
| seed3 replay assembly records | 163 | 168 | 169 | +1 | +6 |
| seed3 replay assembly bases | 33890 | 35076 | 35520 | +444 | +1630 |
| bridge gaps | n/a | n/a | 8 | n/a | n/a |
| pair-window candidate rows | n/a | n/a | 8 | n/a | n/a |
| exact-gap validated rows | n/a | n/a | 3 | n/a | n/a |
| materialization-ready rows | n/a | n/a | 4 | n/a | n/a |
| selected read-kmer-safety-promoted rows | n/a | n/a | 2 | n/a | n/a |
| applied replay rows | n/a | 1 | 1 | 0 | n/a |
| applied read-kmer-safety-promoted rows | n/a | n/a | 1 | n/a | n/a |
| existing-sequence rows | n/a | 4 | 3 | -1 | n/a |
| AT2G16970 interval-improved rows | n/a | 3 / 8 | 3 / 8 | 0 | n/a |
| AT2G16970 interval-worsened rows | n/a | 0 / 8 | 0 / 8 | 0 | n/a |
| AT2G16970 k-mer-improved rows | n/a | 0 / 8 | 0 / 8 | 0 | n/a |
| AT2G16970 full-loss rows | n/a | 0 / 8 | 0 / 8 | 0 | n/a |

## Cycle 131 Performance Snapshot

Cycle 131 turns the Cycle130 diagnostic terminal-extension chain into a
truth-free safety-gated replay. `bench/materialize_partial_terminal_extensions.py`
now accepts read FASTQ/FASTA inputs plus `--read-kmer-safety-k`; it checks the
new terminal-extension boundary context against read-observed k-mers before a
candidate can be materialized. With `--allow-read-kmer-safe`, a non-safe-role
candidate can bypass the safe-role requirement only when the added context has
no more than the configured novel read k-mers and satisfies the configured read
k-mer support fraction. `bench/summarize_partial_terminal_targets.py` also
gains `--role-source-targets`, so repeated terminal-target refreshes preserve
previous safe/regression/calibration labels without narrowing the gene-scoped
target surface.

On the Cycle130 seed3 replay, the refreshed AT2G16970 terminal surface has
`16` terminal-side targets and `5` read-supported right-extension candidates.
The leading candidate extends the Cycle130 `partial_terminal_extension_1`
record by another `31` bases from `4` supporting reads. The Cycle131
materializer runs with `read_kmer_safety_k=25`, `max_extension_novel_read_kmers=0`,
and `min_extension_read_kmer_support_fraction=1.0`; all `31` extension-context
25-mers are read-observed, so the regression-review row is promoted by
read-kmer safety. The four remaining candidate rows are existing sequences
after deduplication.

The result is still a partial-to-longer-partial gain rather than full recovery.
Full and full/contained recall remain `0`, partial interval recall remains
`0.6533333333333333`, and k-mer recall remains `0.08841352046128793`.
Mean transcript coverage rises from `0.17049009616047409` to
`0.17073264458351725`; k-mer precision remains `1.0`, uncontained contigs
remain `0`, and path-chimeric records remain `0`. Across AT2G16970,
AT2G16970.5, AT2G16970.6, and AT2G16970.8 each gain `31` covered bases;
interval coverage improves for `3 / 8` isoforms and worsens for `0 / 8`, with
no k-mer/status/full-loss regression.

Cycle 131 read-kmer-safe terminal-extension audit:
`work/readterm-partial-to-full-cycle131/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle131/cycle131_performance_summary.tsv`.
Cycle 121 is the 10-cycle baseline and Cycle 130 is the previous cycle.

| metric | Cycle 121 baseline | Cycle 130 previous | Cycle 131 current | delta Cycle 131 vs Cycle 130 | delta Cycle 131 vs Cycle 121 |
|---|---:|---:|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0.0 | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0.0 | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0.6533333333333333 | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.013333333333333334 | 0.02666666666666667 | 0.02666666666666667 | 0 | +0.013333333333333336 |
| seed3 replay mean transcript coverage | 0.1671474829777671 | 0.17049009616047409 | 0.17073264458351725 | +0.00024254842304316 | +0.00358516160575015 |
| seed3 replay k-mer recall | 0.08790826132821701 | 0.08841352046128793 | 0.08841352046128793 | 0 | +0.00050525913307092 |
| seed3 replay k-mer precision | 1.0 | 1.0 | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 | 0 | 0 |
| seed3 replay assembly records | 163 | 167 | 168 | +1 | +5 |
| seed3 replay assembly bases | 33890 | 34948 | 35076 | +128 | +1186 |
| terminal targets | n/a | n/a | 16 | n/a | n/a |
| terminal extension candidate rows | n/a | n/a | 5 | n/a | n/a |
| terminal extension selected regression-review rows | n/a | n/a | 2 | n/a | n/a |
| read-kmer-safe candidate rows | n/a | n/a | 5 | n/a | n/a |
| read-kmer-safety promoted rows | n/a | n/a | 1 | n/a | n/a |
| read-kmer-safety rejected rows | n/a | n/a | 0 | n/a | n/a |
| applied terminal-extension rows | n/a | 1 | 1 | 0 | n/a |
| existing-sequence rows | n/a | 2 | 4 | +2 | n/a |
| AT2G16970 interval-improved rows | n/a | 3 / 8 | 3 / 8 | 0 | n/a |
| AT2G16970 interval-worsened rows | n/a | 0 / 8 | 0 / 8 | 0 | n/a |
| AT2G16970 k-mer-improved rows | n/a | 0 / 8 | 0 / 8 | 0 | n/a |
| AT2G16970 full-loss rows | n/a | 0 / 8 | 0 / 8 | 0 | n/a |

## Cycle 130 Performance Snapshot

Cycle 130 moves the partial-to-full terminal-extension path through the next
orientation barrier. `bench/probe_partial_terminal_extensions.py` now probes
`record_orientation=-` terminal records in transcript orientation before read
overlap scoring, and the new
`bench/materialize_partial_terminal_extensions.py` can append selected terminal
extension candidates with a default safe-role gate plus an existing-sequence
guard. The replay below intentionally uses `--no-require-safe` as a diagnostic
promotion of one `regression_review` row; this is not yet the default safe
promotion path.

On the Cycle129 seed3 replay, the Cycle130 terminal target refresh emits `12`
terminal-side targets from `6` AT2G16970 transcripts. Orientation-aware probing
finds `3` read-supported candidates and no unsupported-orientation rows. The
newly exposed candidate is the right extension of
`partial_terminal_mate_single_3` in reverse orientation for AT2G16970.4:
`22` extension bases, `53` overlap bases, and `8` supporting reads. The
materializer applies that one diagnostic row, skips the two cp82 candidates as
already-present sequences, and adds one `97` bp record.

The gain is still partial, not full. Full and full/contained recall remain
`0`, partial interval recall remains `0.6533333333333333`, and k-mer recall
remains `0.08841352046128793`. Mean transcript coverage rises from
`0.1703179650215402` to `0.17049009616047409` with precision still `1.0`,
uncontained contigs still `0`, and path-chimeric records still `0`. Across the
AT2G16970 isoforms, interval coverage improves for `3 / 8` transcripts and
worsens for `0 / 8`: AT2G16970.5, AT2G16970.6, and AT2G16970.8 each gain
`22` covered bases, while k-mer coverage is unchanged.

Cycle 130 reverse-terminal-extension audit:
`work/readterm-partial-to-full-cycle130/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle130/cycle130_performance_summary.tsv`.
Cycle 120 is the 10-cycle baseline and Cycle 129 is the previous cycle.

| metric | Cycle 120 baseline | Cycle 129 previous | Cycle 130 current | delta Cycle 130 vs Cycle 129 | delta Cycle 130 vs Cycle 120 |
|---|---:|---:|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0.0 | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0.0 | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0.6533333333333333 | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.013333333333333334 | 0.02666666666666667 | 0.02666666666666667 | 0 | +0.013333333333333336 |
| seed3 replay mean transcript coverage | 0.1671474829777671 | 0.1703179650215402 | 0.17049009616047409 | +0.00017213113893389 | +0.00334261318270699 |
| seed3 replay k-mer recall | 0.08790826132821701 | 0.08841352046128793 | 0.08841352046128793 | 0 | +0.00050525913307092 |
| seed3 replay k-mer precision | 1.0 | 1.0 | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 | 0 | 0 |
| seed3 replay assembly records | 163 | 166 | 167 | +1 | +4 |
| seed3 replay assembly bases | 33890 | 34851 | 34948 | +97 | +1058 |
| terminal extension candidate rows | n/a | n/a | 3 | n/a | n/a |
| terminal extension selected safe rows | n/a | n/a | 0 | n/a | n/a |
| terminal extension selected regression-review rows | n/a | n/a | 2 | n/a | n/a |
| terminal extension unsupported-orientation rows | n/a | n/a | 0 | n/a | n/a |
| applied terminal-extension rows | n/a | 0 | 1 | +1 | n/a |
| existing-sequence rows | n/a | 2 | 2 | 0 | n/a |
| AT2G16970 interval-improved rows | n/a | 0 / 8 | 3 / 8 | +3 | n/a |
| AT2G16970 k-mer-improved rows | n/a | 0 / 8 | 0 / 8 | 0 | n/a |
| AT2G16970 full-loss rows | n/a | 0 / 8 | 0 / 8 | 0 | n/a |

## Cycle 129 Performance Snapshot

Cycle 129 hardens the Cycle128 orientation-aware gap-shrink path before trying
to promote broader cp82-side stitching. `bench/validate_partial_internal_local_walks.py`
now has an opt-in read-kmer safety gate for selected bridge sequence:
`--read-kmer-safety-k`, `--max-bridge-novel-read-kmers`, and
`--min-bridge-read-kmer-support-fraction`. This checks a longer read-observed
k-mer set than the local-walk graph itself, so short-read de Bruijn paths that
can be assembled from supported edges but are not observed as longer bridge
k-mers can be rejected without using truth. `bench/materialize_partial_internal_bridges.py`
also rejects a selected bridge when the materialized sequence is already present
in the input replay, preventing duplicate bridge inflation on repeated cycles.

On the Cycle128 seed3 replay, the Cycle129 target refresh finds `6` AT2G16970
internal gaps and `6` pair-window candidates. Bounded gap-shrink validation with
`read_kmer_safety_k=25` selects the two cp83 safe rows but rejects the
regression-review cp82 short-walk row: its `334` bp bridge has `7` novel bridge
25-mers and only `0.977419354839` bridge 25-mer support. The cp83 bridge rows
have `0` novel bridge 25-mers, but both materialized sequences already exist
from Cycle128, so the materializer emits a clean no-op: `0` applied rows,
`2` existing-sequence rows, and no added records or bases.

The Cycle129 replay therefore preserves Cycle128 metrics exactly. Full and
full/contained recall remain `0`, partial interval recall remains
`0.6533333333333333`, seed3 k-mer recall remains `0.08841352046128793`, mean
transcript coverage remains `0.1703179650215402`, k-mer precision remains
`1.0`, uncontained contigs remain `0`, and path-chimeric records remain `0`.
This is a safety/progression cycle rather than a recall-gain cycle: it prevents
the known unsafe cp82 diagnostic candidate from being promoted by pair support
alone, and it keeps the cp83 gain from being counted twice.

Cycle 129 read-kmer-safe gap-shrink audit:
`work/readterm-partial-to-full-cycle129/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle129/cycle129_performance_summary.tsv`.
Cycle 119 is the 10-cycle baseline and Cycle 128 is the previous cycle.

| metric | Cycle 119 baseline | Cycle 128 previous | Cycle 129 current | delta Cycle 129 vs Cycle 128 | delta Cycle 129 vs Cycle 119 |
|---|---:|---:|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0.0 | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0.0 | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0.6533333333333333 | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.013333333333333334 | 0.02666666666666667 | 0.02666666666666667 | 0 | +0.013333333333333334 |
| seed3 replay mean transcript coverage | 0.1670539044185212 | 0.1703179650215402 | 0.1703179650215402 | 0 | +0.003264060603019009 |
| seed3 replay k-mer recall | 0.08786046654535895 | 0.08841352046128793 | 0.08841352046128793 | 0 | +0.0005530539159289832 |
| seed3 replay k-mer precision | 1.0 | 1.0 | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| seed3 replay path-chimeric records | 0 | 0 | 0 | 0 | 0 |
| seed3 replay assembly records | 162 | 166 | 166 | 0 | +4 |
| seed3 replay assembly bases | 33716 | 34851 | 34851 | 0 | +1135 |
| safety-selected rows | not evaluated | 3 | 2 | -1 | n/a |
| read-kmer-safety rejected rows | not evaluated | not evaluated | 1 | n/a | n/a |
| existing-sequence rows | not evaluated | 0 | 2 | +2 | n/a |
| applied bridge/stitch rows | 1 | 1 | 0 | -1 | -1 |
| AT2G16970 guard | pass | pass | pass | pass | pass |
| AT2G16970 interval-improved rows | 8 / 8 | 1 / 8 | 0 / 8 | -1 | n/a |
| AT2G16970 k-mer-improved rows | 8 / 8 | 3 / 8 | 0 / 8 | -3 | n/a |

## Cycle 128 Performance Snapshot

Cycle 128 moves the partial-to-full bridge path past the `+/+`-only internal
gap assumption. `bench/probe_partial_internal_pair_windows.py` now probes left
and right records in transcript orientation, `bench/validate_partial_internal_local_walks.py`
propagates those orientations into local-walk validation and can optionally
select bounded gap-shrink stitches, and `bench/materialize_partial_internal_bridges.py`
emits materialized bridge records in transcript order by reverse-complementing
`-` oriented sides when needed. The relaxed stitch selector is opt-in via
`--allow-gap-shrink-stitches --max-gap-shrink-bases`; default exact-gap behavior
is unchanged.

On the Cycle127 seed3 replay, regenerating AT2G16970 bridge targets finds `7`
internal gaps. Orientation-aware pair-window probing makes all `7` eligible and
finds `7` pair-window candidates, including `4` safe rows; these were previously
blocked by orientation conflicts around `partial_terminal_mate_single_3`. Strict
local-walk validation finds no exact-gap-ready rows, but it does find three
unique safe walks that are each `16` bp shorter than the truth-derived gap. With
the bounded gap-shrink mode enabled, the selector emits `3` rows and the
materializer applies the first non-regression-review, safe-only candidate:
`partial_terminal_mate_single_3` in `-` orientation to `MinTx_cp83` in `+`
orientation, a `273` bp bridge across a `289` bp target gap with pair support
`15`.

The resulting replay adds one `481` bp internal bridge record. Full/full-contained
recall is still `0`, so this is not yet a full-transcript conversion. It is,
however, a guarded partial-to-longer-partial gain: seed3 k-mer recall rises from
`0.08838620915679761` to `0.08841352046128793`, mean transcript coverage rises
from `0.1702960351969788` to `0.1703179650215402`, k-mer precision remains
`1.0`, and uncontained contigs remain `0`. The AT2G16970 guard passes with
`0` interval/k-mer/status/full-loss regressions. The broader AT2G16970 delta has
`1/8` interval-improved rows, `3/8` k-mer-improved rows, and `0` worsened rows:
AT2G16970.1 joins `656-1238;1248-1513` into `656-1513`, while AT2G16970.2 and
AT2G16970.5 gain k-mer coverage through the shared cp83 junction.

Cycle 128 partial-to-full gap-shrink audit:
`work/readterm-partial-to-full-cycle128/`. The machine-readable cycle table is
`work/readterm-partial-to-full-cycle128/cycle128_performance_summary.tsv`.
Cycle 118 is the 10-cycle baseline and Cycle 127 is the previous cycle.

| metric | Cycle 118 baseline | Cycle 127 previous | Cycle 128 current | delta Cycle 128 vs Cycle 127 | delta Cycle 128 vs Cycle 118 |
|---|---:|---:|---:|---:|---:|
| seed3 replay full recall | 0.0 | 0.0 | 0.0 | 0 | 0 |
| seed3 replay full/contained recall | 0.0 | 0.0 | 0.0 | 0 | 0 |
| seed3 replay partial interval recall | 0.6533333333333333 | 0.6533333333333333 | 0.6533333333333333 | 0 | 0 |
| seed3 replay interval_covered_75 recall | 0.013333333333333334 | 0.02666666666666667 | 0.02666666666666667 | 0 | 0.013333333333333334 |
| seed3 replay mean transcript coverage | 0.1670539044185212 | 0.1702960351969788 | 0.1703179650215402 | +0.00002192982456139525 | +0.003264060603019009 |
| seed3 replay k-mer recall | 0.08778536045801058 | 0.08838620915679761 | 0.08841352046128793 | +0.00002731130449032393 | +0.0006281600032773532 |
| seed3 replay k-mer precision | 1.0 | 1.0 | 1.0 | 0 | 0 |
| seed3 replay uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| seed3 replay assembly records | 161 | 165 | 166 | +1 | +5 |
| seed3 replay assembly bases | 32609 | 34370 | 34851 | +481 | +2242 |
| orientation-aware bridge targets eligible | not evaluated | not evaluated | 7 / 7 | n/a | n/a |
| safe pair-window candidates | not evaluated | not evaluated | 4 | n/a | n/a |
| gap-shrink local-walk selected rows | not evaluated | not evaluated | 3 | n/a | n/a |
| applied gap-shrink stitch rows | not evaluated | not evaluated | 1 | n/a | n/a |
| AT2G16970 guard | n/a | pass | pass | pass | n/a |
| AT2G16970 interval-improved rows | n/a | 0 / 8 | 1 / 8 | +1 | n/a |
| AT2G16970 k-mer-improved rows | n/a | 0 / 8 | 3 / 8 | +3 | n/a |

## Cycle 127 Performance Snapshot

Cycle 127 turns the Cycle126 terminal-retention safety finding into an explicit
contained-terminal drop policy. `bench/materialize_partial_terminal_bridge_stitches.py`
now supports `--terminal-drop-policy contained`, which drops a selected terminal
record only when the materialized stitch contains the entire terminal sequence.
This is a replay-inflation guard for the native path materializer: keep shared
terminal evidence by default, but remove exact duplicates when the stitched path
already carries the terminal fragment.

On the Cycle126 seed3 stitch surface, the selected `295` bp
`partial_terminal_bridge_stitch_1` contains the full
`partial_terminal_extension_3` sequence. The contained-drop replay removes both
the superseded `partial_terminal_mate_bridge_2` and the retained terminal
duplicate, leaving the same stitched path as the sole representative of that
terminal span. Replay size drops from `166` records / `34525` bp to `165`
records / `34370` bp.

The Cycle127 replay preserves Cycle126 quality exactly: seed3 k-mer recall
remains `0.08838620915679761`, mean transcript coverage remains
`0.1702960351969788`, k-mer precision remains `1.0`, uncontained contigs remain
`0`, and full/full-contained recall remains `0`. The Cycle126 guard passes with
`0` interval/k-mer/status/full-loss regressions; the all-transcript delta is
empty, confirming this is a duplicate-removal cycle rather than a new recovery
gain.

Cycle 127 contained-terminal-drop audit:
`work/readterm-terminal-stitch-drop-cycle127/`. The machine-readable cycle table
is `work/readterm-terminal-stitch-drop-cycle127/cycle127_performance_summary.tsv`.
Cycle 117 is the 10-cycle baseline and Cycle 126 is the previous cycle.

| metric | Cycle 117 baseline | Cycle 126 previous | Cycle 127 current | delta Cycle 127 vs Cycle 126 | delta Cycle 127 vs Cycle 117 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| terminal drop policy | n/a | retain | contained | n/a | n/a |
| terminal-contained stitch rows | n/a | not evaluated | 1 | n/a | n/a |
| terminal records dropped | n/a | 0 | 1 | 1 | n/a |
| selected stitch rows | n/a | 1 | 1 | 0 | n/a |
| guard vs Cycle126 | n/a | not evaluated | pass, 0 regressions | n/a | n/a |
| retained guard vs Cycle125 | n/a | not evaluated | pass, 6/6 scoped k-mer improved | n/a | n/a |
| seed3 replay full recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay full/contained recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay partial interval recall | n/a | 0.6533333333333333 | 0.6533333333333333 | 0 | n/a |
| seed3 replay interval_covered_75 recall | n/a | 0.02666666666666667 | 0.02666666666666667 | 0 | n/a |
| seed3 replay mean transcript coverage | n/a | 0.1702960351969788 | 0.1702960351969788 | 0 | n/a |
| seed3 replay k-mer recall | n/a | 0.08838620915679761 | 0.08838620915679761 | 0 | n/a |
| seed3 replay k-mer precision | n/a | 1.0 | 1.0 | 0 | n/a |
| seed3 replay uncontained contigs | n/a | 0 | 0 | 0 | n/a |
| seed3 replay assembly records | n/a | 166 | 165 | -1 | n/a |
| seed3 replay assembly bases | n/a | 34525 | 34370 | -155 | n/a |

## Cycle 126 Performance Snapshot

Cycle 126 closes the sub-k terminal overlap left by Cycle 125. The new
`bench/materialize_partial_terminal_bridge_stitches.py` tool takes selected
terminal-mate bridge records, selected terminal-pair windows, and the current
replay FASTA, then materializes exact suffix-prefix micro-overlap stitches from
bridge records into terminal records. The default replay policy drops only the
source bridge that is superseded by a stitch and retains the terminal record,
because the terminal fragment remains shared evidence for sibling isoforms.

On the Cycle125 seed3 replay, the stitch materializer inspects `2`
bridge-to-terminal pairs and selects one exact `6` bp overlap:
`partial_terminal_mate_bridge_2 -> partial_terminal_extension_3`. This emits a
`295` bp `partial_terminal_bridge_stitch_1` record, drops the superseded
`partial_terminal_mate_bridge_2`, and keeps the terminal source record. The
replay remains `166` records and grows from `34376` to `34525` bp.

The Cycle126 replay is still not a full-recall conversion, but it extends one
previously separate bridge/terminal pair into a longer truth-contained path.
Versus Cycle125, seed3 k-mer recall improves from `0.08832475872169439` to
`0.08838620915679761`, k-mer precision remains `1.0`, uncontained contigs
remain `0`, full/full-contained recall remains `0`, and the AT2G16970 guard
passes with `0` interval/k-mer regressions and `0` full losses. The
per-transcript delta shows `8` AT2G16970 isoforms with k-mer coverage
improvement and `0` interval-worsened transcripts.

Cycle 126 terminal bridge-stitch audit:
`work/readterm-terminal-bridge-stitch-cycle126/`. The machine-readable cycle
table is
`work/readterm-terminal-bridge-stitch-cycle126/cycle126_performance_summary.tsv`.
Cycle 116 is the 10-cycle baseline and Cycle 125 is the previous cycle.

| metric | Cycle 116 baseline | Cycle 125 previous | Cycle 126 current | delta Cycle 126 vs Cycle 125 | delta Cycle 126 vs Cycle 116 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| stitch candidate pairs | n/a | not evaluated | 2 | n/a | n/a |
| ready micro-overlap stitch rows | n/a | not evaluated | 1 | n/a | n/a |
| selected stitch rows | n/a | not evaluated | 1 | n/a | n/a |
| selected stitch bases | n/a | not evaluated | 295 | n/a | n/a |
| selected stitch overlap | n/a | not evaluated | 6 | n/a | n/a |
| guard vs Cycle125 | n/a | not evaluated | pass, 0 interval/k-mer regressions | n/a | n/a |
| retained guard vs Cycle124 | n/a | not evaluated | pass, 6/6 scoped k-mer improved | n/a | n/a |
| seed3 replay full recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay full/contained recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay partial interval recall | n/a | 0.6533333333333333 | 0.6533333333333333 | 0 | n/a |
| seed3 replay interval_covered_75 recall | n/a | 0.02666666666666667 | 0.02666666666666667 | 0 | n/a |
| seed3 replay mean transcript coverage | n/a | 0.1702960351969788 | 0.1702960351969788 | 0 | n/a |
| seed3 replay k-mer recall | n/a | 0.08832475872169439 | 0.08838620915679761 | 0.0000614504351032219 | n/a |
| seed3 replay k-mer precision | n/a | 1.0 | 1.0 | 0 | n/a |
| seed3 replay uncontained contigs | n/a | 0 | 0 | 0 | n/a |
| seed3 replay assembly records | n/a | 166 | 166 | 0 | n/a |
| seed3 replay assembly bases | n/a | 34376 | 34525 | 149 | n/a |

## Cycle 125 Performance Snapshot

Cycle 125 starts the terminal mate-chain bridge/fill step directly. The new
`bench/probe_partial_terminal_mate_chain_bridges.py` tool probes local read
graph walks between the Cycle124 terminal record and mate-chain records, tests
both mate orientations, selects unique non-overlapping bridges, writes selected
bridge FASTA, and can produce a replay FASTA. Terminal records are retained by
default because a terminal-to-mate bridge can be isoform-specific while the
terminal fragment itself remains shared evidence for sibling isoforms.

On the Cycle124 seed3 replay, the bridge probe checks `64` oriented source/target
pairs and finds `3` ready read-supported bridges (`walk_k=17`,
`path_min_edge_count>=2`). The non-overlapping selector materializes two bridge
records: terminal-to-`partial_terminal_mate_chain_1` in reverse orientation and
`partial_terminal_mate_single_2` to `partial_terminal_mate_single_4` in plus
orientation. The conservative replay drops the three mate records that are
covered by those bridges, retains the terminal record, and adds `411` bridge
bases, yielding `166` records / `34376` bp.

The Cycle125 replay is still not a full-recall conversion, but it does convert
two previously separate mate/terminal fragments into read-supported paths
without interval regression. Versus Cycle124, seed3 k-mer recall improves from
`0.08825648046046859` to `0.08832475872169439`, k-mer precision remains `1.0`,
uncontained contigs remain `0`, full/full-contained recall remains `0`, and
the AT2G16970 guard passes with `0` interval/k-mer regressions and `0` full
losses. The all-transcript delta shows `8` AT2G16970 isoforms with k-mer
coverage improvement and `0` interval-worsened transcripts.

Cycle 125 terminal-mate bridge audit:
`work/readterm-terminal-mate-bridge-cycle125/`. The machine-readable cycle table
is `work/readterm-terminal-mate-bridge-cycle125/cycle125_performance_summary.tsv`.
Cycle 115 is the 10-cycle baseline and Cycle 124 is the previous cycle.

| metric | Cycle 115 baseline | Cycle 124 previous | Cycle 125 current | delta Cycle 125 vs Cycle 124 | delta Cycle 125 vs Cycle 115 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| bridge candidate pairs | n/a | not evaluated | 64 | n/a | n/a |
| ready read-graph bridge rows | n/a | not evaluated | 3 | n/a | n/a |
| selected bridge rows | n/a | not evaluated | 2 | n/a | n/a |
| selected bridge bases | n/a | not evaluated | 411 | n/a | n/a |
| guard vs Cycle124 | n/a | not evaluated | pass, 0 interval/k-mer regressions | n/a | n/a |
| retained guard vs Cycle121 | n/a | not evaluated | pass, 6/6 scoped interval/k-mer/gap improved | n/a | n/a |
| seed3 replay full recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay full/contained recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay partial interval recall | n/a | 0.6533333333333333 | 0.6533333333333333 | 0 | n/a |
| seed3 replay interval_covered_75 recall | n/a | 0.02666666666666667 | 0.02666666666666667 | 0 | n/a |
| seed3 replay mean transcript coverage | n/a | 0.1702960351969788 | 0.1702960351969788 | 0 | n/a |
| seed3 replay k-mer recall | n/a | 0.08825648046046859 | 0.08832475872169439 | 0.0000682782612257959 | n/a |
| seed3 replay k-mer precision | n/a | 1.0 | 1.0 | 0 | n/a |
| seed3 replay uncontained contigs | n/a | 0 | 0 | 0 | n/a |
| seed3 replay assembly records | n/a | 167 | 166 | -1 | n/a |
| seed3 replay assembly bases | n/a | 34227 | 34376 | 149 | n/a |

## Cycle 124 Performance Snapshot

Cycle 124 compacts the Cycle 123 mate-derived left-prefix reads into exact
overlap chains. `bench/materialize_partial_terminal_mate_chains.py` selects
reciprocal-best exact suffix-prefix overlaps among terminal mate-sequence
candidates, writes chained records plus unchained singleton records, and
records the overlap profile and compacted bases for audit.

On the six Cycle123 safe left-terminal mate sequences, the materializer selects
two edges:
`partial_terminal_mate_sequence_4 -> partial_terminal_mate_sequence_2 ->
partial_terminal_mate_sequence_5`, with overlap profile `60;53`. That produces
one `112` bp chain plus three unchained `75` bp records. The mate-derived replay
input shrinks from `6` records / `450` bp to `4` records / `337` bp. The
Cycle124 replay preserves the Cycle123 local gains exactly and lowers replay
record/base inflation: seed3 mean transcript coverage remains
`0.1702960351969788`, k-mer recall remains `0.08825648046046859`, k-mer
precision remains `1.0`, uncontained contigs remain `0`, replay assembly
records drop from `169` to `167`, and replay assembly bases drop from `34340`
to `34227`.

Cycle 124 terminal-mate-chain audit:
`work/readterm-terminal-mate-chain-cycle124/`. The machine-readable cycle table
is `work/readterm-terminal-mate-chain-cycle124/cycle124_performance_summary.tsv`.
Cycle 114 is the 10-cycle baseline and Cycle 123 is the previous cycle.

| metric | Cycle 114 baseline | Cycle 123 previous | Cycle 124 current | delta Cycle 124 vs Cycle 123 | delta Cycle 124 vs Cycle 114 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| mate-chain input candidate records | n/a | 6 | 6 | 0 | n/a |
| mate-chain output records | n/a | not evaluated | 4 | n/a | n/a |
| mate-chain compacted bases | n/a | not evaluated | 113 | n/a | n/a |
| mate-chain top overlap profile | n/a | not evaluated | 60;53 | n/a | n/a |
| guard vs Cycle123 | n/a | not evaluated | pass, 0 regressions | n/a | n/a |
| retained guard vs Cycle121 | n/a | not evaluated | pass, 6/6 improved | n/a | n/a |
| seed3 replay full recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay full/contained recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay partial interval recall | n/a | 0.6533333333333333 | 0.6533333333333333 | 0 | n/a |
| seed3 replay interval_covered_75 recall | n/a | 0.02666666666666667 | 0.02666666666666667 | 0 | n/a |
| seed3 replay mean transcript coverage | n/a | 0.1702960351969788 | 0.1702960351969788 | 0 | n/a |
| seed3 replay k-mer recall | n/a | 0.08825648046046859 | 0.08825648046046859 | 0 | n/a |
| seed3 replay k-mer precision | n/a | 1.0 | 1.0 | 0 | n/a |
| seed3 replay uncontained contigs | n/a | 0 | 0 | 0 | n/a |
| seed3 replay assembly records | n/a | 169 | 167 | -2 | n/a |
| seed3 replay assembly bases | n/a | 34340 | 34227 | -113 | n/a |

## Cycle 123 Performance Snapshot

Cycle 123 converts the Cycle 122 left-terminal pair-window evidence into
mate-read sequence candidates. `bench/extract_partial_terminal_mate_sequences.py`
uses terminal pair-window rows plus matched read pairs, keeps the opposite mate
read when the other read carries the terminal boundary k-mer, and requires
safe-role support by default before writing candidate TSV/FASTA outputs.

On the Cycle122 safe left-terminal rows, the extractor emits `6` unique `75`
bp mate-sequence candidates. Appending those candidates to the Cycle121
selected replay improves the seed3 local replay while preserving precision:
k-mer precision remains `1.0`, uncontained contigs remain `0`, seed3 mean
transcript coverage rises to `0.1702960351969788`, and seed3 k-mer recall
rises to `0.08825648046046859`. Full/full-contained recall is still unchanged;
this is a partial-coverage gain, not full recovery. The AT2G16970 delta guard
passes over `6` scoped transcripts with `6/6` interval-improved rows, `6/6`
k-mer-improved rows, `6/6` largest-gap-improved rows, and no interval, k-mer,
status, or full-loss regressions.

Cycle 123 terminal-mate-sequence audit:
`work/readterm-terminal-mate-sequence-cycle123/`. The machine-readable cycle
table is
`work/readterm-terminal-mate-sequence-cycle123/cycle123_performance_summary.tsv`.
Cycle 113 is the 10-cycle baseline and Cycle 122 is the previous cycle.

| metric | Cycle 113 baseline | Cycle 122 previous | Cycle 123 current | delta Cycle 123 vs Cycle 122 | delta Cycle 123 vs Cycle 113 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| terminal mate-sequence candidates | n/a | not evaluated | 6 | n/a | n/a |
| AT2G16970 delta guard | n/a | not evaluated | pass | n/a | n/a |
| AT2G16970 interval-improved rows | n/a | not evaluated | 6 / 6 | n/a | n/a |
| AT2G16970 k-mer-improved rows | n/a | not evaluated | 6 / 6 | n/a | n/a |
| AT2G16970 largest-gap-improved rows | n/a | not evaluated | 6 / 6 | n/a | n/a |
| seed3 replay full recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay full/contained recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay partial interval recall | n/a | 0.6533333333333333 | 0.6533333333333333 | 0 | n/a |
| seed3 replay interval_covered_75 recall | n/a | 0.013333333333333334 | 0.02666666666666667 | +0.013333333333333334 | n/a |
| seed3 replay mean transcript coverage | n/a | 0.1671474829777671 | 0.1702960351969788 | +0.003148552219211697 | n/a |
| seed3 replay k-mer recall | n/a | 0.08790826132821701 | 0.08825648046046859 | +0.000348219132251576 | n/a |
| seed3 replay k-mer precision | n/a | 1.0 | 1.0 | 0 | n/a |
| seed3 replay uncontained contigs | n/a | 0 | 0 | 0 | n/a |
| seed3 replay assembly records | n/a | 163 | 169 | +6 | n/a |
| seed3 replay assembly bases | n/a | 33890 | 34340 | +450 | n/a |

## Cycle 122 Performance Snapshot

Cycle 122 adds a terminal mate-pair window probe for the remaining
post-Cycle121 terminal gaps. `bench/probe_partial_terminal_pair_windows.py`
uses the terminal-target TSV, selected replay FASTA, and matched read pairs to
scan near-boundary anchor k-mers on each left or right terminal record. It
reports exact-boundary pair support separately from window-only support, so a
blocked terminal walk can be separated into "no paired-read evidence" versus
"paired evidence exists, but no contiguous extension sequence has been
materialized yet."

On the Cycle121 selected AT2G16970 replay, the probe finds support for all
`12/12` terminal targets: `6` left, `6` right, `6` safe, `6`
regression-review, and `8` calibration-role rows. All `12` rows have
exact-boundary pair support and `0` rows are unsupported. This does not change
full/full-contained/partial recall or the seed3 replay metrics, but it is an
important diagnosis: the remaining left `428` bp prefix gap is not lacking
paired-read boundary evidence; it lacks a materialized contiguous extension.

Cycle 122 terminal-pair-window audit:
`work/readterm-terminal-pair-window-cycle122/`. The machine-readable cycle
table is
`work/readterm-terminal-pair-window-cycle122/cycle122_performance_summary.tsv`.
Cycle 112 is the 10-cycle baseline and Cycle 121 is the previous cycle.

| metric | Cycle 112 baseline | Cycle 121 previous | Cycle 122 current | delta Cycle 122 vs Cycle 121 | delta Cycle 122 vs Cycle 112 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| terminal targets | n/a | not evaluated | 12 | n/a | n/a |
| terminal pair-window candidates | n/a | not evaluated | 12 / 12 | n/a | n/a |
| safe terminal pair-window candidates | n/a | not evaluated | 6 | n/a | n/a |
| left / right terminal pair-window candidates | n/a | not evaluated | 6 / 6 | n/a | n/a |
| exact-boundary pair-supported rows | n/a | not evaluated | 12 | n/a | n/a |
| unsupported terminal pair rows | n/a | not evaluated | 0 | n/a | n/a |
| top terminal pair support | n/a | not evaluated | 8 at 21 bp anchor | n/a | n/a |
| seed3 replay full recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay full/contained recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay partial interval recall | n/a | 0.6533333333333333 | 0.6533333333333333 | 0 | n/a |
| seed3 replay mean transcript coverage | n/a | 0.1671474829777671 | 0.1671474829777671 | 0 | n/a |
| seed3 replay k-mer recall | n/a | 0.08790826132821701 | 0.08790826132821701 | 0 | n/a |
| seed3 replay k-mer precision | n/a | 1.0 | 1.0 | 0 | n/a |
| seed3 replay uncontained contigs | n/a | 0 | 0 | 0 | n/a |
| seed3 replay assembly records | n/a | 163 | 163 | 0 | n/a |
| seed3 replay assembly bases | n/a | 33890 | 33890 | 0 | n/a |

## Cycle 121 Performance Snapshot

Cycle 121 converts the Cycle 120 terminal-walk probe output into a guarded
sequence-level selection surface. `bench/select_partial_terminal_walk_candidates.py`
reads the terminal-walk candidate TSV plus FASTA, groups exact extended
sequences, preserves source candidate IDs, transcripts, and guard roles, and
requires at least one safe row by default before writing a selected replay
FASTA record.

On the Cycle 120 AT2G16970 right-walk output, `5` walk-candidate rows collapse
to `1` selected `174` bp sequence. The selected row keeps `3` safe rows, `2`
regression-review rows, `4` calibration rows, and the source IDs
`partial_terminal_walk_1..5`, so downstream replay can carry one sequence
without losing the evidence that made it eligible. Replaying the selected FASTA
preserves the Cycle 120 local gains exactly but does not move full recall.
Post-Cycle120 target refresh also shows the next bottleneck: left terminal
walks produce `0` candidates, and right re-walks produce `0` safe candidates
for the remaining safe `20` bp right gap.

Cycle 121 terminal-walk selection audit:
`work/readterm-terminal-walk-select-cycle121/`. The machine-readable cycle
table is
`work/readterm-terminal-walk-select-cycle121/cycle121_performance_summary.tsv`.
Cycle 111 is the 10-cycle baseline and Cycle 120 is the previous cycle.

| metric | Cycle 111 baseline | Cycle 120 previous | Cycle 121 current | delta Cycle 121 vs Cycle 120 | delta Cycle 121 vs Cycle 111 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| terminal-walk input candidates | n/a | 5 | 5 | 0 | n/a |
| terminal-walk selected sequences | n/a | not evaluated | 1 | n/a | n/a |
| terminal-walk duplicate candidate rows | n/a | not evaluated | 4 | n/a | n/a |
| selected source candidate count | n/a | not evaluated | 5 | n/a | n/a |
| post-Cycle120 left walk candidates | n/a | not evaluated | 0 | n/a | n/a |
| post-Cycle120 right safe walk candidates | n/a | not evaluated | 0 | n/a | n/a |
| Cycle121 guard vs Cycle120 | n/a | not evaluated | pass, 0 regressions | n/a | n/a |
| Cycle121 retained guard vs Cycle119 | n/a | not evaluated | pass, 3/5 improved | n/a | n/a |
| seed3 replay full recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay full/contained recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay partial interval recall | n/a | 0.6533333333333333 | 0.6533333333333333 | 0 | n/a |
| seed3 replay mean transcript coverage | n/a | 0.1671474829777671 | 0.1671474829777671 | 0 | n/a |
| seed3 replay k-mer recall | n/a | 0.08790826132821701 | 0.08790826132821701 | 0 | n/a |
| seed3 replay k-mer precision | n/a | 1.0 | 1.0 | 0 | n/a |
| seed3 replay uncontained contigs | n/a | 0 | 0 | 0 | n/a |
| seed3 replay assembly records | n/a | 163 | 163 | 0 | n/a |
| seed3 replay assembly bases | n/a | 33890 | 33890 | 0 | n/a |
| AT2G16970.3 right / left gaps | n/a | 20 / 428 | 20 / 428 | 0 / 0 | n/a |

## Cycle 120 Performance Snapshot

Cycle 120 attacks the remaining Cycle 119 right-terminal tail with a unique
read-graph walk. `bench/probe_partial_terminal_walk_extensions.py` builds a
read de Bruijn graph from the matched seed3 read pairs, starts from each
terminal record k-mer, and walks only while the outgoing edge is unique. On
the `seed3_stitched_plus` right-terminal targets it emits `5` walk candidates,
including `3` safe rows, and records the `AT2G16970.4` target as an ambiguous
branch instead of forcing a sequence.

The top safe continuation extends
`work|readterm-partial-terminal-extension-cycle118|partial_terminal_extension_1`
by `14` bp with sequence `ATTTTTTTTACAAA` and minimum walk-edge count `1`.
Appending the walk candidates to the Cycle 119 replay keeps full/full-contained
and partial recall unchanged, keeps k-mer precision at `1.0`, keeps
uncontained contigs at `0`, and improves the seed3 replay locally. The
AT2G16970 delta guard passes over all eight isoforms with `3/8`
interval-improved rows, `3/8` k-mer-improved rows, and `0`
interval, k-mer, status, or full-loss regressions. For `AT2G16970.3`, the
right gap shrinks from `34` to `20` bp while the left gap remains `428` bp.

Cycle 120 terminal-walk audit:
`work/readterm-partial-terminal-walk-cycle120/`. The machine-readable cycle
table is
`work/readterm-partial-terminal-walk-cycle120/cycle120_performance_summary.tsv`.
Cycle 110 is the 10-cycle baseline and Cycle 119 is the previous cycle.

| metric | Cycle 110 baseline | Cycle 119 previous | Cycle 120 current | delta Cycle 120 vs Cycle 119 | delta Cycle 120 vs Cycle 110 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| terminal-walk targets | n/a | not evaluated | 6 | n/a | n/a |
| terminal-walk candidates | n/a | not evaluated | 5 total / 3 safe | n/a | n/a |
| terminal-walk ambiguous rows | n/a | not evaluated | 1 | n/a | n/a |
| AT2G16970 delta guard | n/a | not evaluated | pass | n/a | n/a |
| AT2G16970 interval-improved rows | n/a | not evaluated | 3 / 8 | n/a | n/a |
| AT2G16970 k-mer-improved rows | n/a | not evaluated | 3 / 8 | n/a | n/a |
| seed3 replay full recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay full/contained recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay partial interval recall | n/a | 0.6533333333333333 | 0.6533333333333333 | 0 | n/a |
| seed3 replay mean transcript coverage | n/a | 0.1670539044185212 | 0.1671474829777671 | +0.00009357855924591041 | n/a |
| seed3 replay k-mer recall | n/a | 0.08786046654535895 | 0.08790826132821701 | +0.00004779478285805994 | n/a |
| seed3 replay k-mer precision | n/a | 1.0 | 1.0 | 0 | n/a |
| seed3 replay uncontained contigs | n/a | 0 | 0 | 0 | n/a |
| seed3 replay assembly records | n/a | 162 | 163 | +1 | n/a |
| seed3 replay assembly bases | n/a | 33716 | 33890 | +174 | n/a |
| AT2G16970.3 right / left gaps | n/a | 34 / 428 | 20 / 428 | -14 / 0 | n/a |
| AT2G16970.3 interval delta | n/a | not evaluated | +0.008922880815806278 | n/a | n/a |
| AT2G16970.3 k-mer delta | n/a | not evaluated | +0.009061488673139162 | n/a | n/a |

## Cycle 119 Performance Snapshot

Cycle 119 takes the read-supported terminal extensions from Cycle 118 and
materializes an ordered exact-overlap stitch into the existing AT2G16970 bridge
replay. `bench/materialize_partial_terminal_stitches.py` consumes a selected
chain of `record:*` and `extension:*` parts, requires exact suffix-prefix
overlap at every boundary, and appends a new stitched replay record while
leaving all source records intact.

The selected seed3 chain is
`extension:partial_terminal_extension_4 -> partial_internal_bridge_1 ->
partial_internal_bridge_2 -> extension:partial_terminal_extension_2`. Its
overlap profile is `2;610;133`, yielding one `1107` bp
`partial_terminal_stitch_1` record. The stitched-only replay passes the
AT2G16970 delta guard over all eight isoforms. The Cycle 119 evaluation keeps
the Cycle 118 terminal-extension candidate records and adds this stitched
record, so full/full-contained/partial recall are still unchanged, k-mer
precision remains `1.0`, uncontained contigs remain `0`, and seed3 k-mer recall
improves from `0.08778536045801058` to `0.08786046654535895` versus Cycle 118.
The guard sees `8/8` interval-improved rows, `8/8` k-mer-improved rows, and
`0` interval, k-mer, status, or full-loss regressions.

Cycle 119 terminal-stitch audit:
`work/readterm-partial-terminal-stitch-cycle119/`. The machine-readable cycle
table is
`work/readterm-partial-terminal-stitch-cycle119/cycle119_performance_summary.tsv`.
Cycle 109 is the 10-cycle baseline and Cycle 118 is the previous cycle.

| metric | Cycle 109 baseline | Cycle 118 previous | Cycle 119 current | delta Cycle 119 vs Cycle 118 | delta Cycle 119 vs Cycle 109 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| terminal-stitch selected/applied rows | n/a | not evaluated | 1 / 1 | n/a | n/a |
| terminal-stitch added record | n/a | not evaluated | 1107 bp, overlap 2;610;133 | n/a | n/a |
| AT2G16970 delta guard | n/a | not evaluated | pass | n/a | n/a |
| AT2G16970 interval-improved rows | n/a | not evaluated | 8 / 8 | n/a | n/a |
| AT2G16970 k-mer-improved rows | n/a | not evaluated | 8 / 8 | n/a | n/a |
| seed3 replay full recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay full/contained recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay partial interval recall | n/a | 0.6533333333333333 | 0.6533333333333333 | 0 | n/a |
| seed3 replay mean transcript coverage | n/a | 0.1670539044185212 | 0.1670539044185212 | 0 | n/a |
| seed3 replay k-mer recall | n/a | 0.08778536045801058 | 0.08786046654535895 | +0.00007510608734836999 | n/a |
| seed3 replay k-mer precision | n/a | 1.0 | 1.0 | 0 | n/a |
| seed3 replay uncontained contigs | n/a | 0 | 0 | 0 | n/a |
| AT2G16970.3 right / left gaps | n/a | 34 / 428 | 34 / 428 | 0 / 0 | n/a |
| AT2G16970.3 k-mer delta vs Cycle 118 | n/a | not evaluated | +0.014239482200647302 | n/a | n/a |

## Cycle 118 Performance Snapshot

Cycle 118 tests the Cycle 117 terminal-extension targets against matched reads.
`bench/probe_partial_terminal_extensions.py` consumes the terminal-target TSV,
the Cycle 116 local-walk replay FASTA, and FASTQ reads, then emits exact
terminal-overlap extension candidates plus optional candidate FASTA. Unsupported
rows remain in the TSV, while the summary separates safe, regression-review,
calibration, left, and right candidate activity.

On the Cycle 116 seed3 local-walk replay, all `12` AT2G16970 terminal target
rows have read-supported candidates at `min_anchor=35`: `6` right-terminal and
`6` left-terminal candidates. The top safe candidate extends `MinTx_cp82` on
the right by `27` bp with read support `2` and overlap `48`; the left-prefix
candidate extends `MinTx_cp70` by `9` bp with support `1`. Appending the unique
candidate sequences to the seed3 replay adds `3` records / `939` bp after exact
deduplication, keeps k-mer precision at `1.0`, keeps uncontained contigs at
`0`, raises seed3 mean transcript coverage by `0.0003451563190078888`, and
raises seed3 k-mer recall by `0.00017069565306450374`. Full/full-contained
recall remains unchanged. For the top safe transcripts `AT2G16970.2`,
`AT2G16970.3`, and `AT2G16970.5`, the right terminal gap shrinks from `61` to
`34` bp and the left gap shrinks from `437` to `428` bp.

Cycle 118 terminal-extension audit:
`work/readterm-partial-terminal-extension-cycle118/`. The machine-readable
cycle table is
`work/readterm-partial-terminal-extension-cycle118/cycle118_performance_summary.tsv`.
Cycle 108 is the 10-cycle baseline and Cycle 117 is the previous cycle.

| metric | Cycle 108 baseline | Cycle 117 previous | Cycle 118 current | delta Cycle 118 vs Cycle 117 | delta Cycle 118 vs Cycle 108 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| terminal-extension target rows | n/a | not evaluated | 12 | n/a | n/a |
| terminal-extension candidates | n/a | not evaluated | 12 | n/a | n/a |
| safe terminal-extension candidates | n/a | not evaluated | 6 | n/a | n/a |
| right / left candidates | n/a | not evaluated | 6 / 6 | n/a | n/a |
| top terminal extension | n/a | not evaluated | AT2G16970.2 right MinTx_cp82 +27 bp support 2 | n/a | n/a |
| seed3 replay full recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay full/contained recall | n/a | 0.0 | 0.0 | 0 | n/a |
| seed3 replay partial interval recall | n/a | 0.6533333333333333 | 0.6533333333333333 | 0 | n/a |
| seed3 replay mean transcript coverage | n/a | 0.1667087480995133 | 0.1670539044185212 | +0.0003451563190078888 | n/a |
| seed3 replay k-mer recall | n/a | 0.08761466480494608 | 0.08778536045801058 | +0.00017069565306450374 | n/a |
| seed3 replay k-mer precision | n/a | 1.0 | 1.0 | 0 | n/a |
| seed3 replay uncontained contigs | n/a | 0 | 0 | 0 | n/a |
| AT2G16970.2 right / left gaps | n/a | 61 / 437 | 34 / 428 | -27 / -9 | n/a |
| AT2G16970.3 right / left gaps | n/a | 61 / 437 | 34 / 428 | -27 / -9 | n/a |
| AT2G16970.5 right / left gaps | n/a | 61 / 437 | 34 / 428 | -27 / -9 | n/a |

## Cycle 117 Performance Snapshot

Cycle 117 moves the partial-to-full work from an already validated internal
bridge toward terminal completion. `bench/summarize_partial_terminal_targets.py`
reads labeled `evaluate_sim.py --per-transcript-out` rows plus the focused
experiment worklist, keeps the safe/regression-review/calibration transcript
roles, and emits left/right terminal gaps with the boundary component record
that would need extension.

On the Cycle 116 seed3 local-walk replay, the terminal-target pass finds `12`
remaining AT2G16970 terminal targets at `min_gap_bases=1`; using
`min_gap_bases=25` keeps `10`. The highest-priority safe rows are
`AT2G16970.2` and `AT2G16970.3`, each with a right-terminal `61` bp gap after
`MinTx_cp82`, followed by the larger left-terminal `437` bp gap before
`MinTx_cp70`. This cycle intentionally does not promote a new FASTA mutation,
so full/full-contained/partial recall stay flat. The useful change is that the
next mutation target is now narrow: first probe a read-supported right-terminal
extension for the shared `MinTx_cp82` `61` bp gap, then re-evaluate before
attempting the larger left-prefix rescue.

Cycle 117 terminal-target audit:
`work/readterm-partial-terminal-targets-cycle117/`. The machine-readable cycle
table is
`work/readterm-partial-terminal-targets-cycle117/cycle117_performance_summary.tsv`.
Cycle 107 is the 10-cycle baseline and Cycle 116 is the previous cycle.

| metric | Cycle 107 baseline | Cycle 116 previous | Cycle 117 current | delta Cycle 117 vs Cycle 116 | delta Cycle 117 vs Cycle 107 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| terminal targets, min gap 1 | n/a | not evaluated | 12 | n/a | n/a |
| terminal targets, min gap 25 | n/a | not evaluated | 10 | n/a | n/a |
| safe terminal targets | n/a | not evaluated | 6 | n/a | n/a |
| regression-review terminal targets | n/a | not evaluated | 6 | n/a | n/a |
| calibration terminal targets | n/a | not evaluated | 8 | n/a | n/a |
| top terminal target | n/a | not evaluated | AT2G16970.2 right 61 bp after MinTx_cp82 | n/a | n/a |
| second terminal target | n/a | not evaluated | AT2G16970.3 right 61 bp after MinTx_cp82 | n/a | n/a |

## Cycle 116 Performance Snapshot

Cycle 116 adds a read-k-mer local-walk validator for the safe pair-window
targets from Cycle 115. `bench/validate_partial_internal_local_walks.py` builds
a directed read k-mer graph from the matched reads, seeds the walk from the
left and right window anchors, and extracts a bridge sequence only when the
unique local path has exact target geometry. It can also emit a
`bench/materialize_partial_internal_bridges.py`-compatible selected TSV. During
the replay, Cycle 116 fixes chained materialization naming: the materializer
now avoids reusing an existing `partial_internal_bridge_N` record id, so
downstream per-record/per-transcript evaluation sees newly added bridges rather
than collapsing them behind an earlier materialized record name.

On the Cycle 115 seed3 safe pair-window rows, k=17 validates one exact-gap
local walk: `AT2G16970.3 MinTx_cp4 -> MinTx_cp82`, a `59` bp bridge with pair
support `10` and minimum walk-edge count `1`. The longer safe
`MinTx_cp70 -> MinTx_cp83` gap has no k=17 walk, and k=21 validates `0` safe
rows, so this remains a replay candidate rather than a native-default
promotion. Materializing the k=17 bridge on top of the Cycle 113 replay adds
`partial_internal_bridge_2` (`802` bp), keeps k-mer precision at `1.0`, keeps
uncontained contigs at `0`, and passes the AT2G16970 per-transcript delta
guard. Locally, `AT2G16970.3` interval coverage improves by
`0.0376035691523263`, k-mer coverage improves by `0.0297734627831715`, and the
covered intervals join from `437-1316;1375-1508` to `437-1508`. Seed3 aggregate
mean transcript coverage improves by `0.0001253452305077507` and k-mer recall
by `0.00015704000081934177`; full/full-contained recall is still unchanged.

Cycle 116 local-walk audit:
`work/readterm-partial-internal-local-walk-cycle116/`. The machine-readable
cycle table is
`work/readterm-partial-internal-local-walk-cycle116/cycle116_performance_summary.tsv`.
Cycle 106 is the 10-cycle baseline and Cycle 115 is the previous cycle.

| metric | Cycle 106 baseline | Cycle 115 previous | Cycle 116 current | delta Cycle 116 vs Cycle 115 | delta Cycle 116 vs Cycle 106 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| k17 local-walk safe rows | n/a | not evaluated | 2 | n/a | n/a |
| k17 validated exact-gap rows | n/a | not evaluated | 1 | n/a | n/a |
| k21 validated exact-gap rows | n/a | not evaluated | 0 | n/a | n/a |
| local-walk selected bridges | n/a | not evaluated | 1 | n/a | n/a |
| materialized local-walk bridge | n/a | not evaluated | AT2G16970.3 MinTx_cp4->MinTx_cp82 59 bp | n/a | n/a |
| seed3 local-walk mean coverage delta | n/a | not evaluated | 0.0001253452305077507 | n/a | n/a |
| seed3 local-walk k-mer recall delta | n/a | not evaluated | 0.00015704000081934177 | n/a | n/a |
| AT2G16970.3 interval delta | n/a | not evaluated | 0.0376035691523263 | n/a | n/a |
| AT2G16970.3 k-mer delta | n/a | not evaluated | 0.0297734627831715 | n/a | n/a |
| delta guard status | n/a | not evaluated | pass | n/a | n/a |

## Cycle 115 Performance Snapshot

Cycle 115 adds a pair-window probe for the safe chained internal gaps that
Cycle 114 could not promote with same-read bridge sequence. `bench/probe_partial_internal_pair_windows.py`
indexes paired-read k-mers, then scans configurable suffix/prefix offset
windows around each target's left and right boundary records. It reports
exact-boundary pair support separately from window-only support and does not
emit FASTA candidates. The intended use is to hand safe targets to a later
graph-fill/local-walk sequence validator without pretending that mate support
alone is a materializable bridge.

On the seed3 materialized AT2G16970 target set, the a8..16 / 75 bp window
probe with `min_pair_support=5` finds `5/5` pair-window candidates and `2`
safe-role candidates. The safe rows are `AT2G16970.5 MinTx_cp70 -> MinTx_cp83`
with a `410` bp gap and pair support `15`, and `AT2G16970.3 MinTx_cp4 ->
MinTx_cp82` with a `59` bp gap and pair support `10`; both are window-only,
with exact-boundary pair support `0`. A stricter a12..16 probe finds `3`
candidates but `0` safe-role candidates, which keeps the interpretation
honest: this cycle widens the target evidence for partial-to-full conversion,
but does not yet justify materialization or change headline recall.

Cycle 115 pair-window audit:
`work/readterm-partial-internal-pair-window-cycle115/`. The machine-readable
cycle table is
`work/readterm-partial-internal-pair-window-cycle115/cycle115_performance_summary.tsv`.
Cycle 105 is the 10-cycle baseline and Cycle 114 is the previous cycle.

| metric | Cycle 105 baseline | Cycle 114 previous | Cycle 115 current | delta Cycle 115 vs Cycle 114 | delta Cycle 115 vs Cycle 105 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| a8 pair-window target rows | n/a | not evaluated | 5 | n/a | n/a |
| a8 pair-window candidates | n/a | not evaluated | 5 | n/a | n/a |
| a8 safe pair-window candidates | n/a | not evaluated | 2 | n/a | n/a |
| a8 window-only supported rows | n/a | not evaluated | 2 | n/a | n/a |
| a8 top safe pair-window target | n/a | not evaluated | AT2G16970.5 MinTx_cp70->MinTx_cp83 support 15 gap 410 | n/a | n/a |
| a8 second safe pair-window target | n/a | not evaluated | AT2G16970.3 MinTx_cp4->MinTx_cp82 support 10 gap 59 | n/a | n/a |
| a12 pair-window candidates | n/a | not evaluated | 3 | n/a | n/a |
| a12 safe pair-window candidates | n/a | not evaluated | 0 | n/a | n/a |

## Cycle 114 Performance Snapshot

Cycle 114 adds a transcript-scoped delta guard around the Cycle 113
materialized internal bridge and refreshes the next chained bridge targets.
`bench/guard_partial_internal_bridge_deltas.py` compares the baseline and
materialized `evaluate_sim.py --per-transcript-out` tables over the transcripts
listed in the applied bridge rows, restores guard roles from the bridge-target
TSV, and fails on interval/k-mer/status regressions, full-recall loss, or no
local interval/k-mer gain. This gives the partial-to-full work a truth-audited
local safety check before a native mutation.

The seed3 materialized `AT2G16970 MinTx_cp125 -> MinTx_cp4` bridge `CTGT`
passes that guard across four scoped isoforms:
`AT2G16970.2`, `.3`, `.4`, and `.7`. All `4` improve interval coverage and all
`4` improve k-mer coverage, with `0` interval regressions, `0` k-mer
regressions, `0` status regressions, and `0` full losses. The smallest scoped
gain is interval `+0.00237812128418557` and k-mer `+0.016887816646562`.
Refreshing targets after materialization yields `12` rows / `6` bridge gaps,
including `3` safe gaps. The top chained safe target is now
`AT2G16970.3 MinTx_cp4 -> MinTx_cp82` with a `59` bp gap. A same-read a8 probe
on the seed3 materialized FASTA finds `2` calibration-only candidate rows, but
the selector keeps `0` safe groups, so headline recall remains unchanged and
the next bridge attempt should add pair-anchored or graph-fill evidence for the
safe chained gaps instead of relaxing the selector globally.

Cycle 114 guard/chained-bridge audit:
`work/readterm-partial-internal-bridge-guard-cycle114/`. The machine-readable
cycle table is
`work/readterm-partial-internal-bridge-guard-cycle114/cycle114_performance_summary.tsv`.
Cycle 104 is the 10-cycle baseline and Cycle 113 is the previous cycle.

| metric | Cycle 104 baseline | Cycle 113 previous | Cycle 114 current | delta Cycle 114 vs Cycle 113 | delta Cycle 114 vs Cycle 104 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| materialized bridge rows | n/a | 1 | 1 | 0 | n/a |
| delta guard status | n/a | not evaluated | pass | n/a | n/a |
| delta guard scoped transcripts | n/a | not evaluated | 4 | n/a | n/a |
| delta guard interval improved / worsened | n/a | not evaluated | 4 / 0 | n/a | n/a |
| delta guard k-mer improved / worsened | n/a | not evaluated | 4 / 0 | n/a | n/a |
| delta guard full losses | n/a | not evaluated | 0 | n/a | n/a |
| minimum scoped interval delta | n/a | not evaluated | 0.00237812128418557 | n/a | n/a |
| minimum scoped k-mer delta | n/a | not evaluated | 0.016887816646562 | n/a | n/a |
| chained bridge target rows | n/a | not evaluated | 12 | n/a | n/a |
| chained bridge gaps | n/a | not evaluated | 6 | n/a | n/a |
| chained safe bridge gaps | n/a | not evaluated | 3 | n/a | n/a |
| top chained target | n/a | not evaluated | AT2G16970.3 MinTx_cp4->MinTx_cp82 gap 59 | n/a | n/a |
| chained a8 probe candidate rows | n/a | not evaluated | 2 | n/a | n/a |
| chained selector selected safe groups | n/a | not evaluated | 0 | n/a | n/a |

## Cycle 113 Performance Snapshot

Cycle 113 materializes the guarded bridge selected in Cycle 112 into a replay
FASTA with auditable apply metadata. `bench/materialize_partial_internal_bridges.py`
reads the selected bridge TSV plus the component FASTA, inserts selected bridge
records after their left source records, preserves the original records, and
writes applied/summary TSVs. Rows with missing source/target records or reused
source/target records are rejected before FASTA emission.

On the Cycle 112 selected set, seed3 applies the single guarded
`AT2G16970 MinTx_cp125 -> MinTx_cp4` bridge `CTGT`; seed2 remains a no-op. The
seed3 materialized replay adds `1` record / `735` bp, with `0` missing-record
and `0` conflict rows. Evaluating that replay keeps seed3 full and
full/contained recall at `0`, keeps uncontained contigs at `0`, and moves seed3
mean transcript coverage from `0.1665502787547368` to `0.16658340286900555`
and k-mer recall from `0.08736203523841062` to `0.08745762480412674`. For
`AT2G16970.2`, interval coverage rises from `0.6939024390243902` to
`0.6963414634146341`, k-mer coverage rises from `0.6330445544554455` to
`0.6503712871287128`, and the covered interval joins from
`437-702;706-1579` to `437-1579`. This is still partial-to-longer-partial
movement rather than a full transcript recovery.

Cycle 113 materialization audit:
`work/readterm-partial-internal-bridge-materialize-cycle113/`. The
machine-readable cycle table is
`work/readterm-partial-internal-bridge-materialize-cycle113/cycle113_performance_summary.tsv`.
Cycle 103 is the 10-cycle baseline and Cycle 112 is the previous cycle.

| metric | Cycle 103 baseline | Cycle 112 previous | Cycle 113 current | delta Cycle 113 vs Cycle 112 | delta Cycle 113 vs Cycle 103 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| guarded selected groups | n/a | 1 | 1 | 0 | n/a |
| materialized bridge rows | n/a | not evaluated | 1 | n/a | n/a |
| materialized added records | n/a | not evaluated | 1 | n/a | n/a |
| materialized added bases | n/a | not evaluated | 735 | n/a | n/a |
| materialized conflicts / missing | n/a | not evaluated | 0 / 0 | n/a | n/a |
| materialized bridge | n/a | MinTx_cp125->MinTx_cp4 CTGT | MinTx_cp125->MinTx_cp4 CTGT | n/a | n/a |
| seed3 materialized mean coverage delta | n/a | not evaluated | 3.31241142687566e-05 | n/a | n/a |
| seed3 materialized k-mer recall delta | n/a | not evaluated | 9.55895657161199e-05 | n/a | n/a |
| seed3 materialized AT2G16970.2 interval delta | n/a | not evaluated | 0.0024390243902439 | n/a | n/a |
| seed3 materialized AT2G16970.2 k-mer delta | n/a | not evaluated | 0.0173267326732673 | n/a | n/a |
| seed3 materialized full/contained delta | n/a | not evaluated | 0 | n/a | n/a |

## Cycle 112 Performance Snapshot

Cycle 112 adds a guard layer for the short-anchor evidence that Cycle 111 left
as unsafe to promote. `bench/select_partial_internal_bridge_candidates.py`
collapses read-spanning probe rows by label/gene/left record/right record/bridge
sequence, then requires a gap-consistent bridge plus support and role guards
before it emits a deduplicated selected FASTA. The default guard used here is:
anchor `>=8`, read support `>=2`, pair support `>=1`, at least one safe-role
row, and `bridge_bases == gap_bases`.

On matched Cycle 104-era seed3 reads, the relaxed a8 probe finds `6`
read-spanning candidate rows across `3` record-pair groups. The selector keeps
exactly one guarded group: `AT2G16970 MinTx_cp125 -> MinTx_cp4`, bridge `CTGT`,
read support `2`, pair support `1`, covering safe, calibration, and
regression-review rows for
`AT2G16970.2;AT2G16970.3;AT2G16970.4;AT2G16970.7`. Seed2 has no selected group.
Adding this selected candidate to the seed3 replay improves seed3 mean
transcript coverage from `0.1665502787547368` to `0.16658340286900555` and
k-mer recall from `0.08736203523841062` to `0.08745762480412674`, with
full/full-contained recall still `0` and uncontained contigs still `0`. For
AT2G16970.2 specifically, the covered intervals join from
`437-702;706-1579` to `437-1579`; this is partial-to-longer-partial movement,
not a full recovery yet.

Cycle 112 bridge-selector audit:
`work/readterm-partial-internal-bridge-probe-cycle112/`. The machine-readable
cycle table is
`work/readterm-partial-internal-bridge-probe-cycle112/cycle112_performance_summary.tsv`.
Cycle 102 is the 10-cycle baseline and Cycle 111 is the previous cycle.

| metric | Cycle 102 baseline | Cycle 111 previous | Cycle 112 current | delta Cycle 112 vs Cycle 111 | delta Cycle 112 vs Cycle 102 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| read-spanning probe candidate rows | n/a | 1 | 6 | +5 | n/a |
| guarded candidate groups | n/a | not evaluated | 3 | n/a | n/a |
| guarded selected groups | n/a | not evaluated | 1 | n/a | n/a |
| selected safe groups | n/a | not evaluated | 1 | n/a | n/a |
| selected regression-review groups | n/a | not evaluated | 1 | n/a | n/a |
| selected calibration groups | n/a | not evaluated | 1 | n/a | n/a |
| selected bridge | n/a | none | MinTx_cp125->MinTx_cp4 CTGT | n/a | n/a |
| selected bridge read/pair support | n/a | none | 2 / 1 | n/a | n/a |
| seed3 selected mean coverage delta | n/a | not evaluated | 3.31241142687566e-05 | n/a | n/a |
| seed3 selected k-mer recall delta | n/a | not evaluated | 9.55895657161199e-05 | n/a | n/a |
| seed3 selected full/contained delta | n/a | not evaluated | 0 | n/a | n/a |

## Cycle 111 Performance Snapshot

Cycle 111 starts probing the Cycle 110 internal bridge targets against matched
reads rather than truth coordinates. `bench/probe_partial_internal_bridges.py`
loads a bridge-target TSV, the replay component FASTA, and oriented reads. It
emits a bridged candidate FASTA record only when one read contains the left
record suffix anchor, the inferred bridge sequence, and the right record prefix
anchor in order. Paired-anchor support is counted separately because it does not
define the missing sequence.

An initial diagnostic with the later `readext-suffixguard-seeds23` read panel
found no long-anchor support because that panel did not contain the Cycle 104
AT2G16970 target transcripts. Rerunning against the matched Cycle 104-era
Arabidopsis degraded seed2/seed3 reads under
`work/source-sink-terminal-tail-replay-selected-cycle/panel/sim/` gives one
conservative same-read bridge candidate across the `10` Cycle 110 target gaps:
seed3 `AT2G16970.1` calibration-only `MinTx_cp5 -> MinTx_cp83`, bridge
`GTCCATTGAC`, read support `1`, supported anchors `12-16`. The top safe
`AT2G16970.2/3` `MinTx_cp125 -> MinTx_cp4` 4 bp gap is still unsupported at the
conservative anchor floor. Short-anchor diagnostics do produce many candidates,
but they are low-specificity and are not promoted.

Adding the one seed3 bridged candidate to the seed3 replay FASTA is safe but not
yet a full-recovery event: seed3 mean transcript coverage rises from
`0.1665502787547368` to `0.1665722085792982`, k-mer recall rises from
`0.08736203523841062` to `0.087437141325759`, full and full/contained recall
stay `0`, and uncontained contigs stay `0`. The aggregate headline table is
therefore unchanged; the next cycle should add specificity checks plus a
pair-anchored local graph walk for the exact cp125->cp4 safe gap.

Cycle 111 bridge-probe audit:
`work/readterm-partial-internal-bridge-probe-cycle111/`. The machine-readable
cycle table is
`work/readterm-partial-internal-bridge-probe-cycle111/cycle111_performance_summary.tsv`.
Cycle 101 is the 10-cycle baseline and Cycle 110 is the previous cycle.

| metric | Cycle 101 baseline | Cycle 110 previous | Cycle 111 current | delta Cycle 111 vs Cycle 110 | delta Cycle 111 vs Cycle 101 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| target transcript rows scanned | n/a | 18 | 18 | 0 | n/a |
| internal bridge gaps | n/a | 10 | 10 | 0 | n/a |
| probe target gaps | n/a | not evaluated | 10 | n/a | n/a |
| read-spanning bridge candidates | n/a | not evaluated | 1 | n/a | n/a |
| safe read-spanning candidates | n/a | not evaluated | 0 | n/a | n/a |
| regression-review read-spanning candidates | n/a | not evaluated | 0 | n/a | n/a |
| calibration read-spanning candidates | n/a | not evaluated | 1 | n/a | n/a |
| top probe transcript | n/a | AT2G16970.2 | AT2G16970.1 | n/a | n/a |
| top probe records | n/a | MinTx_cp125->MinTx_cp4 | MinTx_cp5->MinTx_cp83 | n/a | n/a |
| top probe bridge sequence | n/a | not evaluated | GTCCATTGAC | n/a | n/a |
| seed3 candidate mean coverage delta | n/a | not evaluated | 2.19298245613953e-05 | n/a | n/a |
| seed3 candidate k-mer recall delta | n/a | not evaluated | 7.51060873483839e-05 | n/a | n/a |
| seed3 candidate full/contained delta | n/a | not evaluated | 0 | n/a | n/a |

## Cycle 110 Performance Snapshot

Cycle 110 starts the partial-to-full bridge/stitch implementation work from the
Cycle 109 AT2G16970 experiment worklist. A direct exact-overlap stitch probe on
the Cycle 104 `seed2_profile` replay selected rows produced `0` candidates, so
the remaining AT2G16970 partials are not simple suffix-prefix overlaps. The new
`bench/summarize_partial_bridge_targets.py` tool consumes the Cycle 109
experiment worklist plus labeled `evaluate_sim.py --per-transcript-out` tables
and emits concrete internal record-pair bridge gaps, retaining safe,
calibration, and regression-review roles on every row.

On the Cycle 104 three-seed profile replay per-transcript outputs, Cycle 110
finds `10` AT2G16970 internal bridge gaps across `18` target transcript rows:
`5` safe-role gaps, `5` regression-review gaps, and `7` calibration-role gaps.
The top target remains `AT2G16970.2`. Its highest-priority short bridge is the
`seed3_profile` `MinTx_cp125:581-702:+ -> MinTx_cp4:706-1316:+` gap (`4` bp),
while the earlier `seed2_profile` partial also exposes the larger
`MinTx_cp116:383-504:+ -> MinTx_cp2:698-1632:+` internal gap (`194` bp). This
cycle still does not change the assembly FASTA used for headline evaluation; it
narrows the next mutating bridge operation to exact record-pair targets.

Cycle 110 bridge-target audit:
`work/readterm-partial-bridge-targets-cycle110/`. The machine-readable target
table is
`work/readterm-partial-bridge-targets-cycle110/cycle110_partial_bridge_targets.tsv`,
the compact summary is
`work/readterm-partial-bridge-targets-cycle110/cycle110_partial_bridge_summary.tsv`.
The cycle-numbered performance table is
`work/readterm-partial-bridge-targets-cycle110/cycle110_performance_summary.tsv`.
Cycle 100 is the 10-cycle baseline and Cycle 109 is the previous cycle.

| metric | Cycle 100 baseline | Cycle 109 previous | Cycle 110 current | delta Cycle 110 vs Cycle 109 | delta Cycle 110 vs Cycle 100 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| exact-overlap stitch candidates | n/a | not evaluated | 0 | n/a | n/a |
| target transcript rows scanned | n/a | not evaluated | 18 | n/a | n/a |
| internal bridge gaps | n/a | not evaluated | 10 | n/a | n/a |
| safe bridge gaps | n/a | not evaluated | 5 | n/a | n/a |
| regression-review bridge gaps | n/a | not evaluated | 5 | n/a | n/a |
| calibration bridge gaps | n/a | not evaluated | 7 | n/a | n/a |
| top bridge gene | n/a | AT2G16970 | AT2G16970 | n/a | n/a |
| top bridge transcript | n/a | AT2G16970.2 | AT2G16970.2 | n/a | n/a |
| max bridge gap bases | n/a | not evaluated | 410 | n/a | n/a |

## Cycle 109 Performance Snapshot

Cycle 109 turns the Cycle 108 gene-level target summary into a focused
experiment worklist. `bench/summarize_read_terminal_primary_shorter_guard.py`
now accepts `--experiment-worklist-out`, emitting the top-ranked gene, stage,
safe transcript set, regression-review transcript set, calibration transcript
set, and the runner-ready compare arg. This keeps the next mutating
bridge/stitch cycle from rediscovering the same target selection by hand.

On the Cycle 104 three-seed replay outputs, the emitted experiment worklist has
one row: `AT2G16970` at stage `bridge_stitch_after_terminal_extend`, top
transcript `AT2G16970.2`, safe transcripts
`AT2G16970.2;AT2G16970.3;AT2G16970.5`, and regression-review transcripts
`AT2G16970.3;AT2G16970.4;AT2G16970.7`. The compare variant remains the guarded
`open_terminal_bridge12_max30` replay. Headline recall is unchanged; this cycle
narrows the next implementation target to a single gene-level probe with its
positive and negative transcript guard set.

Cycle 109 primary-shorter experiment worklist audit:
`work/readterm-primary-shorter-experiment-worklist-cycle109/`. The
machine-readable table is
`work/readterm-primary-shorter-experiment-worklist-cycle109/cycle109_performance_summary.tsv`,
and the focused worklist is
`work/readterm-primary-shorter-experiment-worklist-cycle109/cycle109_primary_shorter_experiment_worklist.tsv`.
Cycle 99 is the 10-cycle baseline and Cycle 108 is the previous cycle.

| metric | Cycle 99 baseline | Cycle 108 previous | Cycle 109 current | delta Cycle 109 vs Cycle 108 | delta Cycle 109 vs Cycle 99 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| recommended gene | n/a | not evaluated | AT2G16970 | n/a | n/a |
| top transcript | n/a | not evaluated | AT2G16970.2 | n/a | n/a |
| experiment worklist rows | n/a | not evaluated | 1 | n/a | n/a |
| experiment stage | n/a | not evaluated | bridge_stitch_after_terminal_extend | n/a | n/a |
| safe transcripts | n/a | not evaluated | AT2G16970.2;AT2G16970.3;AT2G16970.5 | n/a | n/a |
| regression-review transcripts | n/a | not evaluated | AT2G16970.3;AT2G16970.4;AT2G16970.7 | n/a | n/a |
| experiment compare variant | n/a | not evaluated | rtsr_primary_shorter_bridge12_profile_profile_open_terminal_bridge12_max30 | n/a | n/a |

## Cycle 108 Performance Snapshot

Cycle 108 adds a gene-level target summary for the primary-shorter
partial-to-full worklist. `bench/summarize_read_terminal_primary_shorter_guard.py`
now accepts `--target-summary-out`, aggregates the transcript-level target
records by gene, computes safe extend/k-mer counts, rejected-regression counts,
terminal-gap and interval-loss signals, and ranks the genes by a bridge/stitch
priority score. This is the handoff from "which transcript changed" to "which
gene should get the next guarded bridge/stitch implementation".

On the Cycle 104 three-seed replay outputs, Cycle 108 ranks `AT2G16970` first
with recommended next stage `bridge_stitch_after_terminal_extend` and top
transcript `AT2G16970.2`. That gene has one direct safe partial-extend target,
two safe partial k-mer targets, and three rejected-regression targets from the
looser bridge4 probe, making it the best focused target for designing a
bridge/stitch guard that keeps the `bridge12_profile` gains while avoiding the
lower-threshold interval-loss cases. `AT1G30814` ranks second as a terminal
extend/recheck target, and `AT1G16360` is retained as regression-only guard
evidence.

Cycle 108 primary-shorter target summary audit:
`work/readterm-primary-shorter-target-summary-cycle108/`. The machine-readable
table is
`work/readterm-primary-shorter-target-summary-cycle108/cycle108_performance_summary.tsv`,
and the gene-level target summary is
`work/readterm-primary-shorter-target-summary-cycle108/cycle108_primary_shorter_target_summary.tsv`.
Cycle 98 is the 10-cycle baseline and Cycle 107 is the previous cycle.

| metric | Cycle 98 baseline | Cycle 107 previous | Cycle 108 current | delta Cycle 108 vs Cycle 107 | delta Cycle 108 vs Cycle 98 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| guard recommended variant | n/a | not evaluated | bridge12_profile | n/a | n/a |
| target records | n/a | not evaluated | 23 | n/a | n/a |
| safe partial extend targets | n/a | not evaluated | 2 | n/a | n/a |
| rejected regression targets | n/a | not evaluated | 5 | n/a | n/a |
| target summary genes | n/a | not evaluated | 3 | n/a | n/a |
| recommended gene | n/a | not evaluated | AT2G16970 | n/a | n/a |
| recommended stage | n/a | not evaluated | bridge_stitch_after_terminal_extend | n/a | n/a |
| top transcript | n/a | not evaluated | AT2G16970.2 | n/a | n/a |

## Cycle 107 Performance Snapshot

Cycle 107 adds a concrete target worklist for the primary-shorter
partial-to-full surface. `bench/summarize_read_terminal_primary_shorter_guard.py`
now accepts `--target-records-out`, reads each replay `delta_records` TSV, and
annotates changed transcripts with the guard recommendation state,
`target_action`, and `next_stage_hint`. This turns the Cycle 105/106 aggregate
guard into a transcript-level bridge/stitch planning table: safe rank-1 profile
effects are separated from lower-threshold regressions before any global bridge
threshold is relaxed.

On the Cycle 104 three-seed replay outputs, the Cycle 107 worklist contains
`23` transcript delta rows. The recommended `bridge12_profile` contributes `7`
safe rows: `2` `safe_partial_extend_target` rows, `2`
`safe_partial_kmer_target` rows, and `3` secondary k-mer signals. The two direct
partial extend targets are `AT2G16970.2` and `AT1G30814.4`; `AT2G16970.2`
keeps the `terminal_extend_then_stitch` bucket and is the first concrete
bridge/stitch-after-terminal-extend target. The rejected `bridge4` group
contributes `5` `rejected_regression_review` rows, including the large
AT2G16970/AT1G16360 interval-loss cases that explain why lower bridge thresholds
should be redesigned as a bridge/stitch guard rather than promoted directly.

Cycle 107 primary-shorter target audit:
`work/readterm-primary-shorter-targets-cycle107/`. The machine-readable table is
`work/readterm-primary-shorter-targets-cycle107/cycle107_performance_summary.tsv`,
and the per-transcript worklist is
`work/readterm-primary-shorter-targets-cycle107/cycle107_primary_shorter_targets.tsv`.
Cycle 97 is the 10-cycle baseline and Cycle 106 is the previous cycle.

| metric | Cycle 97 baseline | Cycle 106 previous | Cycle 107 current | delta Cycle 107 vs Cycle 106 | delta Cycle 107 vs Cycle 97 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| guard recommended variant | n/a | not evaluated | bridge12_profile | n/a | n/a |
| guard selected rows | n/a | not evaluated | 2 | n/a | n/a |
| guard added bases | n/a | not evaluated | 10 | n/a | n/a |
| target records | n/a | not evaluated | 23 | n/a | n/a |
| safe partial extend targets | n/a | not evaluated | 2 | n/a | n/a |
| safe partial k-mer targets | n/a | not evaluated | 2 | n/a | n/a |
| safe secondary k-mer signals | n/a | not evaluated | 3 | n/a | n/a |
| rejected regression targets | n/a | not evaluated | 5 | n/a | n/a |
| rejected nonpromoted signals | n/a | not evaluated | 11 | n/a | n/a |

## Cycle 106 Performance Snapshot

Cycle 106 upgrades the Cycle 105 primary-shorter guard from a local
recommendation table into a runner-compatible handoff. The guard TSV now carries
`required_eval_sum_delta`, `candidate_delta_gate`,
`required_summary_sum_delta`, `summary_filter_group_next_stage`, and next
strict-delta panel arguments. That means the rank-1
`open_terminal_bridge12_max30` profile can be passed to `--compare-variant-plan`
and still require nonnegative k-mer/coverage deltas, no uncontained contigs, and
zero interval/k-mer/terminal-gap regressions before the candidate is treated as
safe follow-up evidence.

The Cycle 106 real-data audit reuses the Cycle 104 three-seed replay outputs
with the stronger handoff columns. The emitted plan is accepted by the existing
`run_real_panel.py` compare-variant-plan parser and exposes the expected
aggregate gates. The recommended `bridge12_profile` evidence remains `2`
primary-shorter rows / `10` bp with zero interval/gap regressions; the looser
`bridge4` row remains rejected with `5` interval-worsened transcripts, `3`
terminal-gap regressions, and `interval_50_delta=-3`. Headline recall is still
unchanged because this cycle prepares the guarded profile for the next normal
compare run rather than applying a new native assembly mutation.

Cycle 106 primary-shorter handoff audit:
`work/readterm-primary-shorter-handoff-cycle106/`. The machine-readable table is
`work/readterm-primary-shorter-handoff-cycle106/cycle106_performance_summary.tsv`.
Cycle 96 is the 10-cycle baseline and Cycle 105 is the previous cycle.

| metric | Cycle 96 baseline | Cycle 105 previous | Cycle 106 current | delta Cycle 106 vs Cycle 105 | delta Cycle 106 vs Cycle 96 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| guard recommended variant | n/a | not evaluated | bridge12_profile | n/a | n/a |
| guard selected rows | n/a | not evaluated | 2 | n/a | n/a |
| guard added bases | n/a | not evaluated | 10 | n/a | n/a |
| handoff runner-compatible | n/a | not evaluated | true | n/a | n/a |
| handoff next panel args present | n/a | not evaluated | true | n/a | n/a |
| rejected variant | n/a | not evaluated | bridge4 | n/a | n/a |
| rejected interval-worsened transcripts | n/a | not evaluated | 5 | n/a | n/a |
| rejected terminal-gap worsened transcripts | n/a | not evaluated | 3 | n/a | n/a |
| rejected interval-50 delta | n/a | not evaluated | -3 | n/a | n/a |

## Cycle 105 Performance Snapshot

Cycle 105 adds a promotion guard for the primary-shorter partial-to-full replay
surface. `bench/summarize_read_terminal_primary_shorter_guard.py` groups
repeated `LABEL=DIR` replay runs, carries selected row/base activity, bridge
support minima, primary-shorter row counts, precision/uncontained safety, and
per-transcript improvement/regression counters into a rank-1 guard table. This
keeps the Cycle 104 `open_terminal_bridge12_max30` focused replay separate from
the looser `bridge>=4,max30` probe before either path is sent into a normal
compare-variant run.

On the Cycle 104 three-seed replay outputs, the guard recommends
`bridge12_profile` and emits a compare arg for
`--mintx-component-read-terminal-support-rejected-replay-surface-profile
open_terminal_bridge12_max30`. The recommended profile keeps the same `2`
primary-shorter rows / `10` bp signal with `source_bridge_support_sum_min=12`,
`2` interval improvements, `7` k-mer improvements, `2` terminal-gap
improvements, and zero interval/k-mer/terminal-gap regressions. The looser
`bridge4` group remains rejected: it selects `4` rows / `27` bp, but its
selected bridge support falls to `5`, it has `5` interval-worsened transcripts,
`3` terminal-gap regressions, `interval_50_delta=-3`, and
`completion_uncovered_bases_delta=2519`.

Cycle 105 primary-shorter guard audit:
`work/readterm-primary-shorter-guard-cycle105/`. The machine-readable table is
`work/readterm-primary-shorter-guard-cycle105/cycle105_performance_summary.tsv`.
Cycle 95 is the 10-cycle baseline and Cycle 104 is the previous cycle.

| metric | Cycle 95 baseline | Cycle 104 previous | Cycle 105 current | delta Cycle 105 vs Cycle 104 | delta Cycle 105 vs Cycle 95 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| guard recommended variant | n/a | not evaluated | bridge12_profile | n/a | n/a |
| guard recommendation status | n/a | not evaluated | recommended | n/a | n/a |
| guard selected rows | n/a | not evaluated | 2 | n/a | n/a |
| guard added bases | n/a | not evaluated | 10 | n/a | n/a |
| guard primary-shorter rows | n/a | not evaluated | 2 | n/a | n/a |
| guard trimmed-minus-added bases | n/a | not evaluated | 31 | n/a | n/a |
| guard source bridge support min | n/a | not evaluated | 12 | n/a | n/a |
| guard changed transcripts | n/a | not evaluated | 7 | n/a | n/a |
| guard interval-improved transcripts | n/a | not evaluated | 2 | n/a | n/a |
| guard interval-worsened transcripts | n/a | not evaluated | 0 | n/a | n/a |
| guard k-mer improved transcripts | n/a | not evaluated | 7 | n/a | n/a |
| guard k-mer worsened transcripts | n/a | not evaluated | 0 | n/a | n/a |
| guard terminal-gap improved transcripts | n/a | not evaluated | 2 | n/a | n/a |
| guard terminal-gap worsened transcripts | n/a | not evaluated | 0 | n/a | n/a |
| guard full interval delta | n/a | not evaluated | 0 | n/a | n/a |
| guard interval-50 delta | n/a | not evaluated | 0 | n/a | n/a |
| guard uncovered-bases delta | n/a | not evaluated | -10 | n/a | n/a |
| rejected variant | n/a | not evaluated | bridge4 | n/a | n/a |
| rejected selected rows | n/a | not evaluated | 4 | n/a | n/a |
| rejected added bases | n/a | not evaluated | 27 | n/a | n/a |
| rejected source bridge support min | n/a | not evaluated | 5 | n/a | n/a |
| rejected interval-worsened transcripts | n/a | not evaluated | 5 | n/a | n/a |
| rejected terminal-gap worsened transcripts | n/a | not evaluated | 3 | n/a | n/a |
| rejected interval-50 delta | n/a | not evaluated | -3 | n/a | n/a |
| rejected uncovered-bases delta | n/a | not evaluated | 2519 | n/a | n/a |

## Cycle 104 Performance Snapshot

Cycle 104 starts widening the safe open-terminal surface beyond the Cycle 101
five-base cap. `bench/replay_read_terminal_support_rejected.py` now has an
explicit `--allow-primary-shorter-sequence-added-bases` calibration flag for
primary rows whose `candidate_sequence` is a concrete prefix/suffix extension
but adds fewer bases than `trimmed_extension_bases`. `bench/compare.py` forwards
the same control, and the support-rejected replay panel aggregator preserves it
in emitted compare args. The named `open_terminal_bridge12_max30` profile
combines that flag with the open-terminal surface, `source_bridge_support_sum`
at least `12`, and a `30` bp trimmed-extension ceiling.

On the Cycle 65 Arabidopsis degraded three-seed sidecars, the looser
`bridge>=4,max30` probe is rejected despite retaining k-mer precision and
uncontained safety: it selects `4` rows / `27` bp but causes `5`
interval-worsened transcripts, `3` terminal-gap regressions, and
`interval_50_delta=-3`. Tightening to the named `open_terminal_bridge12_max30`
profile leaves `2` rows / `10` bp, both primary-shorter rows, with `2`
interval improvements, `0` interval worsenings, `7` k-mer improvements, `0`
k-mer worsenings, `2` terminal-gap improvements, and `0` terminal-gap
worsenings. This is still a focused replay probe rather than a default
assembler gain, so headline full/contained recall remains flat.

Cycle 104 primary-shorter bridge profile audit:
`work/readterm-primary-shorter-bridge-cycle104/`. The machine-readable table is
`work/readterm-primary-shorter-bridge-cycle104/cycle104_performance_summary.tsv`.
Cycle 94 is the 10-cycle baseline and Cycle 103 is the previous cycle.

| metric | Cycle 94 baseline | Cycle 103 previous | Cycle 104 current | delta Cycle 104 vs Cycle 103 | delta Cycle 104 vs Cycle 94 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| bridge12 max30 selected rows | n/a | not evaluated | 2 | n/a | n/a |
| bridge12 max30 added bases | n/a | not evaluated | 10 | n/a | n/a |
| bridge12 max30 primary-shorter rows | n/a | not evaluated | 2 | n/a | n/a |
| bridge12 max30 trimmed-minus-added bases | n/a | not evaluated | 31 | n/a | n/a |
| bridge12 max30 changed transcripts | n/a | not evaluated | 7 | n/a | n/a |
| bridge12 max30 interval-improved transcripts | n/a | not evaluated | 2 | n/a | n/a |
| bridge12 max30 interval-worsened transcripts | n/a | not evaluated | 0 | n/a | n/a |
| bridge12 max30 k-mer improved transcripts | n/a | not evaluated | 7 | n/a | n/a |
| bridge12 max30 terminal-gap improved transcripts | n/a | not evaluated | 2 | n/a | n/a |
| bridge12 max30 terminal-gap worsened transcripts | n/a | not evaluated | 0 | n/a | n/a |
| bridge12 max30 full interval delta | n/a | not evaluated | 0 | n/a | n/a |
| bridge12 max30 interval-50 delta | n/a | not evaluated | 0 | n/a | n/a |
| bridge12 max30 uncovered-bases delta | n/a | not evaluated | -10 | n/a | n/a |
| bridge4 max30 interval-worsened transcripts | n/a | not evaluated | 5 | n/a | n/a |
| bridge4 max30 terminal-gap worsened transcripts | n/a | not evaluated | 3 | n/a | n/a |
| bridge4 max30 interval-50 delta | n/a | not evaluated | -3 | n/a | n/a |

## Cycle 103 Performance Snapshot

Cycle 103 carries the Cycle 102 `open_terminal_max5` named profile into the
recommendation and variant-plan handoff used by follow-up compare runs.
`bench/summarize_support_rejected_replay_panel.py` now forwards replay
`--surface-profile` settings into the emitted compare arg and includes the
profile in the generated `compare_variant` label, so the safe short-tail replay
cannot be confused with the broader open-terminal surface.

Using the Cycle 101/102 matched three-seed evidence, the rank-1 recommendation
now emits a reusable variant-plan row for the compare arg
`--mintx-component-read-terminal-support-rejected-replay-surface-profile open_terminal_max5`.
This is still a handoff cycle rather than a new headline recall gain: full
transcript recall, full/contained recall, partial recall, mean coverage, and
k-mer recall remain flat. The actionable gain is that the safe partial tail set
is now machine-promotable into the next mutating compare variant.

Cycle 103 open-terminal max5 recommendation audit:
`work/readterm-open-terminal-max5-recommendation-cycle103/`. The
machine-readable table is
`work/readterm-open-terminal-max5-recommendation-cycle103/cycle103_performance_summary.tsv`.
Cycle 93 is the 10-cycle baseline and Cycle 102 is the previous cycle.

| metric | Cycle 93 baseline | Cycle 102 previous | Cycle 103 current | delta Cycle 103 vs Cycle 102 | delta Cycle 103 vs Cycle 93 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| max5 selected rows | n/a | 16 | 16 | 0 | n/a |
| max5 added bases | n/a | 45 | 45 | 0 | n/a |
| max5 changed transcripts | n/a | 61 | 61 | 0 | n/a |
| max5 interval-improved transcripts | n/a | 32 | 32 | 0 | n/a |
| max5 interval-worsened transcripts | n/a | 0 | 0 | 0 | n/a |
| max5 terminal-gap improved transcripts | n/a | 24 | 24 | 0 | n/a |
| max5 terminal-gap worsened transcripts | n/a | 0 | 0 | 0 | n/a |
| max5 mean coverage delta mean | n/a | 0.0000542133082958 | 0.0000542133082958 | 0 | n/a |
| max5 k-mer recall delta mean | n/a | 0.0000512086959194 | 0.0000512086959194 | 0 | n/a |
| max5 uncontained contig delta max | n/a | 0 | 0 | 0 | n/a |
| rank-1 recommendation emitted | n/a | not evaluated | true | n/a | n/a |
| variant plan emitted | n/a | not evaluated | true | n/a | n/a |
| variant label includes profile | n/a | not evaluated | true | n/a | n/a |
| compare arg includes surface profile | n/a | true | true | unchanged | n/a |

## Cycle 102 Performance Snapshot

Cycle 102 promotes the safe short-tail replay band from Cycle 101 into a named
profile. `bench/replay_read_terminal_support_rejected.py --surface-profile
open_terminal_max5` now opens the same support-rejected/not-required
read-terminal surface as `open_terminal`, disables the boundary-container
requirement, and applies the five-base trimmed-extension ceiling internally.
`bench/compare.py` can forward this through the existing
`--mintx-component-read-terminal-support-rejected-replay-surface-profile`
option, so a compare variant can request the short-tail band by name.

The named profile reproduces the Cycle 101 `open_patch_max5` candidate set
exactly on the three degraded Arabidopsis seeds. This is a reproducibility and
handoff step rather than a new headline recall gain: `16` selected rows,
`45` added bases, `61` changed transcripts, `32` interval-improved
transcripts, `0` interval-worsened transcripts, `24` terminal-gap
improvements, no k-mer precision loss, and no uncontained-contig increase.
The next mutating step is to run `open_terminal_max5` as a normal compare
variant and use pair/bridge evidence to widen beyond the five-base tail ceiling.

Cycle 102 named open-terminal max5 profile audit:
`work/readterm-open-terminal-max5-profile-cycle102/`. The machine-readable
table is
`work/readterm-open-terminal-max5-profile-cycle102/cycle102_performance_summary.tsv`.
Cycle 92 is the 10-cycle baseline and Cycle 101 is the previous cycle.

| metric | Cycle 92 baseline | Cycle 101 previous | Cycle 102 current | delta Cycle 102 vs Cycle 101 | delta Cycle 102 vs Cycle 92 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| open-terminal profile forwarded by compare | n/a | true | true | unchanged | n/a |
| named max5 profile available | n/a | false | true | +1 | n/a |
| named max5 matches Cycle 101 selected candidates | n/a | n/a | true | n/a | n/a |
| max5 selected rows | n/a | 16 | 16 | 0 | n/a |
| max5 added bases | n/a | 45 | 45 | 0 | n/a |
| max5 changed transcripts | n/a | 61 | 61 | 0 | n/a |
| max5 interval-improved transcripts | n/a | 32 | 32 | 0 | n/a |
| max5 interval-worsened transcripts | n/a | 0 | 0 | 0 | n/a |
| max5 terminal-gap improved transcripts | n/a | not recorded | 24 | n/a | n/a |
| max5 terminal-gap worsened transcripts | n/a | not recorded | 0 | n/a | n/a |
| max5 mean coverage delta mean | n/a | 0.0000542133082958 | 0.0000542133082958 | 0 | n/a |
| max5 k-mer recall delta mean | n/a | 0.0000512086959194 | 0.0000512086959194 | 0 | n/a |
| max5 precision delta min | n/a | 0 | 0 | 0 | n/a |
| max5 uncontained contig delta sum | n/a | 0 | 0 | 0 | n/a |
| candidate surface recommendation | n/a | not evaluated | promote_open_terminal_max5_named_profile | n/a | n/a |

## Cycle 101 Performance Snapshot

Cycle 101 makes the Cycle 100 read-terminal surface actionable as a replay
profile. `bench/replay_read_terminal_support_rejected.py` now accepts
`--surface-profile open_terminal`, which selects the
`support_rejected`/`not_required` read-terminal extension surface without
requiring boundary-container provenance. `bench/compare.py` forwards the same
profile with
`--mintx-component-read-terminal-support-rejected-replay-surface-profile`, so
the profile can be exercised by normal compare runs instead of only by a
one-off script command.

The profile confirms both opportunity and risk. Broad open-terminal replay
changes many transcripts and improves k-mer recall, but it is not safe:
`open_copy_both` has mean coverage delta `+0.00129948973441` and k-mer recall
delta `+0.000976379135529`, while losing k-mer precision and adding `4`
uncontained contigs across the three seeds. The first safe truth-free band is
short: `open_patch_max5` selects `16` rows / `45` bases, changes `61`
transcripts, improves `32` interval-covered transcripts and `24` terminal gaps,
and has `0` interval-worsened transcripts, `0` precision loss, and `0`
uncontained-contig increase. Full recall does not move yet, but this gives a
small safe partial/k-mer gain and a clear next step: promote max5 into a
compare variant, then add bridge/pair evidence to unlock longer extensions.

Cycle 101 open-terminal support-rejected replay audit:
`work/readterm-open-terminal-surface-cycle101/`. The machine-readable table is
`work/readterm-open-terminal-surface-cycle101/cycle101_performance_summary.tsv`.
Cycle 91 is the 10-cycle baseline and Cycle 100 is the previous cycle.

| metric | Cycle 91 baseline | Cycle 100 previous | Cycle 101 current | delta Cycle 101 vs Cycle 100 | delta Cycle 101 vs Cycle 91 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| read-terminal truth-supported non-existing-container rows | n/a | 1239 | 1239 | 0 | n/a |
| read-terminal truth-uncontained non-existing-container rows | n/a | 115 | 115 | 0 | n/a |
| read-terminal rejected truth-supported rows | n/a | 845 | 845 | 0 | n/a |
| open-terminal replay variants evaluated | n/a | not evaluated | 15 | n/a | n/a |
| compare forwards open-terminal profile | n/a | not evaluated | true | n/a | n/a |
| safe replay variant | n/a | not evaluated | open_patch_max5 | n/a | n/a |
| safe replay selected rows | n/a | not evaluated | 16 | n/a | n/a |
| safe replay added bases | n/a | not evaluated | 45 | n/a | n/a |
| safe replay changed transcripts | n/a | not evaluated | 61 | n/a | n/a |
| safe replay interval-improved transcripts | n/a | not evaluated | 32 | n/a | n/a |
| safe replay interval-worsened transcripts | n/a | not evaluated | 0 | n/a | n/a |
| safe replay terminal-gap improved transcripts | n/a | not evaluated | 24 | n/a | n/a |
| safe replay terminal-gap worsened transcripts | n/a | not evaluated | 0 | n/a | n/a |
| safe replay mean coverage delta mean | n/a | not evaluated | 0.0000542133082958 | n/a | n/a |
| safe replay k-mer recall delta mean | n/a | not evaluated | 0.0000512086959194 | n/a | n/a |
| safe replay precision delta min | n/a | not evaluated | 0 | n/a | n/a |
| safe replay uncontained contig delta sum | n/a | not evaluated | 0 | n/a | n/a |
| safe replay interval50 recall delta mean | n/a | not evaluated | 0 | n/a | n/a |
| safe replay interval75 recall delta mean | n/a | not evaluated | 0 | n/a | n/a |
| safe replay full recall delta mean | n/a | not evaluated | 0 | n/a | n/a |
| broad copy mean coverage delta mean | n/a | not evaluated | 0.00129948973441 | n/a | n/a |
| broad copy k-mer recall delta mean | n/a | not evaluated | 0.000976379135529 | n/a | n/a |
| broad copy precision delta min | n/a | not evaluated | -0.00186849010098 | n/a | n/a |
| broad copy uncontained contig delta sum | n/a | not evaluated | 4 | n/a | n/a |
| candidate surface recommendation | n/a | not evaluated | recommend_open_patch_max5_calibration_only | n/a | n/a |

Selected replay variant comparison:

| variant | selected rows | added bases | changed transcripts | interval improved | interval worsened | mean coverage delta | k-mer recall delta | precision delta min | uncontained delta | recommendation |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| open_patch_max5 | 16 | 45 | 61 | 32 | 0 | 0.0000542133082958 | 0.0000512086959194 | 0 | 0 | recommended_safe_replay_surface |
| open_copy_max5 | 16 | 45 | 61 | 32 | 0 | 0.0000542133082958 | 0.0000512086959194 | 0 | 0 | recommended_safe_replay_surface |
| open_copy_both | 48 | 948 | 142 | 110 | 0 | 0.00129948973441 | 0.000976379135529 | -0.00186849010098 | 4 | unsafe_uncontained_increase |
| open_patch_both | 48 | 948 | 142 | 106 | 16 | -0.000907740904214 | 0.000976379135529 | -0.00186849010098 | 4 | unsafe_uncontained_increase |

## Cycle 100 Performance Snapshot

Cycle 100 moves the partial-to-full work from a boundary-only negative result
to a cross-source candidate surface audit. The new
`bench/summarize_candidate_surfaces.py` normalizes heterogeneous TSV sidecars
from boundary joins, read-terminal candidates/applied rows, source-sink
truth sidecars, and mate-union candidate rows. It distinguishes an
existing-container no-op, where the candidate is already contained by an
existing record, from a candidate that absorbs an existing same-component
partial. It also treats `evaluate_sim.py` rows such as `status=truth_contained`
as truth labels, not candidate acceptance labels.

The result identifies the current real target. The Cycle 99 boundary surface
still has `0` truth-supported non-existing-container rows and `428`
truth-uncontained non-existing-container rows. In contrast, read-terminal
candidate rows across seeds 1-3 have `1239` truth-supported
non-existing-container rows and `115` truth-uncontained rows. The most
important backlog is not the already accepted subset: `845` of those
truth-supported non-existing-container rows are `support_rejected`, carrying
`11598` rejected extension bases. Headline recall and focused replay metrics
are unchanged because this cycle is diagnostic, but the next mutating cycle
should now replay/materialize support-rejected read-terminal extensions under
bridge/stitch guards rather than promote the unsafe boundary surface.

Cycle 100 candidate surface audit:
`work/candidate-surface-audit-cycle100/`. The machine-readable table is
`work/candidate-surface-audit-cycle100/cycle100_performance_summary.tsv`.
Cycle 90 is the 10-cycle baseline and Cycle 99 is the previous cycle.

| metric | Cycle 90 baseline | Cycle 99 previous | Cycle 100 current | delta Cycle 100 vs Cycle 99 | delta Cycle 100 vs Cycle 90 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| boundary truth-supported non-existing-container rows | n/a | 0 | 0 | 0 | n/a |
| boundary truth-uncontained non-existing-container rows | n/a | 428 | 428 | 0 | n/a |
| candidate surface records audited | n/a | not evaluated | 2535 | n/a | n/a |
| candidate surface sources audited | n/a | not evaluated | 11 | n/a | n/a |
| candidate surface recommended sources | n/a | not evaluated | 8 | n/a | n/a |
| read-terminal candidate truth-supported non-existing-container rows | n/a | not evaluated | 1239 | n/a | n/a |
| read-terminal candidate truth-uncontained non-existing-container rows | n/a | not evaluated | 115 | n/a | n/a |
| read-terminal candidate truth-supported non-existing-container fraction | n/a | not evaluated | 0.915066469719 | n/a | n/a |
| read-terminal candidate positive truth-supported non-existing-container rows | n/a | not evaluated | 394 | n/a | n/a |
| read-terminal candidate rejected truth-supported non-existing-container rows | n/a | not evaluated | 845 | n/a | n/a |
| read-terminal candidate truth-supported non-existing-container extension bases | n/a | not evaluated | 18745 | n/a | n/a |
| read-terminal rejected truth-supported non-existing-container extension bases | n/a | not evaluated | 11598 | n/a | n/a |
| read-terminal applied truth-supported non-existing-container rows | n/a | not evaluated | 102 | n/a | n/a |
| source-sink truth-supported non-existing-container rows | n/a | not evaluated | 3 | n/a | n/a |
| mate-union truth-supported non-existing-container rows | n/a | not evaluated | 0 | n/a | n/a |
| candidate surface recommendation | n/a | not evaluated | rt_candidates_surface_present_boundary_no_surface | n/a | n/a |

Focused Arabidopsis component replay:

| metric | Cycle 99 focused previous | Cycle 100 focused current | delta Cycle 100 vs Cycle 99 |
|---|---:|---:|---:|
| full transcript recall | 0.36 | 0.36 | 0 |
| full/contained recall | 0.36 | 0.36 | 0 |
| partial interval recall | 0.38 | 0.38 | 0 |
| mean transcript coverage | 0.6075083347347516 | 0.6075083347347516 | 0 |
| k-mer recall | 0.8001958310580526 | 0.8001958310580526 | 0 |
| uncontained contigs | 13 | 13 | 0 |
| assembly records | 51 | 51 | 0 |

## Cycle 98 Performance Snapshot

Cycle 98 keeps the boundary-join work on the partial-to-full conversion
question, but moves the instrumentation one step closer to the candidate
generator. Rust now annotates every boundary-join diagnostic candidate with
`boundary_join_effect` when `--component-boundary-join-candidates` is active,
instead of only adding effect fields to selected patch candidates. That makes
`selection_rejected`, `existing_contained_rejected`, `duplicate_rejected`, and
`fit_rejected` rows visible to the same effect analysis used in Cycle 97.

Replaying the same small boundary diagnostic under the Cycle 98 binary changes
the audit surface from the old `294` rows with `294` missing effect fields to
`956` rows with `956` effect-annotated rows and `0` missing effect fields. The
newly visible rows explain the current boundary source: `526` rows are
truth-supported, but they are same-component exact existing-container
rediscoveries (`526/528` existing-contained rows). The non-contained candidate
surface remains unsafe for mutation: `428` non-contained rows have `0`
truth-supported and `428` truth-uncontained labels, and all `5` accepted rows
are truth-uncontained. So this is not a recall gain, but it prevents us from
mistaking hidden rejected candidates for a missed bridge worklist.

Cycle 98 all-status boundary-effect diagnostic:
`work/boundary-effect-all-status-cycle98/`. The machine-readable table is
`work/boundary-effect-all-status-cycle98/cycle98_performance_summary.tsv`.
Cycle 88 is the 10-cycle baseline and Cycle 97 is the previous cycle.

| metric | Cycle 88 baseline | Cycle 97 previous | Cycle 98 current | delta Cycle 98 vs Cycle 97 | delta Cycle 98 vs Cycle 88 |
|---|---:|---:|---:|---:|---:|
| full transcript recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| full/contained recall | 0.00111111111111111 | 0.00111111111111111 | 0.00111111111111111 | 0 | 0 |
| partial interval recall | 0.637777777777778 | 0.637777777777778 | 0.637777777777778 | 0 | 0 |
| mean transcript coverage | 0.160279639499264 | 0.160279639499264 | 0.160279639499264 | 0 | 0 |
| k-mer recall | 0.0865836630604365 | 0.0865836630604365 | 0.0865836630604365 | 0 | 0 |
| k-mer precision | 1 | 1 | 1 | 0 | 0 |
| uncontained contigs | 0 | 0 | 0 | 0 | 0 |
| assembly records | 460 | 460 | 460 | 0 | 0 |
| assembly bases | 91185 | 91185 | 91185 | 0 | 0 |
| current boundary rows audited | n/a | 588 | 588 | 0 | n/a |
| current boundary materializable-effect rows | n/a | 0 | 0 | 0 | n/a |
| all-status boundary candidate rows | n/a | not evaluated | 956 | n/a | n/a |
| all-status effect-annotated rows | n/a | not evaluated | 956 | n/a | n/a |
| all-status missing-effect rows | n/a | not evaluated | 0 | n/a | n/a |
| all-status truth-supported rows | n/a | not evaluated | 526 | n/a | n/a |
| all-status truth-uncontained rows | n/a | not evaluated | 430 | n/a | n/a |
| existing-contained rows | n/a | not evaluated | 528 | n/a | n/a |
| existing-contained truth-supported rows | n/a | not evaluated | 526 | n/a | n/a |
| non-contained truth-supported rows | n/a | not evaluated | 0 | n/a | n/a |
| non-contained truth-uncontained rows | n/a | not evaluated | 428 | n/a | n/a |
| accepted truth-supported rows | n/a | not evaluated | 0 | n/a | n/a |
| accepted truth-uncontained rows | n/a | not evaluated | 5 | n/a | n/a |

Focused Arabidopsis component replay:

| metric | Cycle 97 focused previous | Cycle 98 focused current | delta Cycle 98 vs Cycle 97 |
|---|---:|---:|---:|
| full transcript recall | 0.36 | 0.36 | 0 |
| full/contained recall | 0.36 | 0.36 | 0 |
| partial interval recall | 0.38 | 0.38 | 0 |
| mean transcript coverage | 0.6075083347347516 | 0.6075083347347516 | 0 |
| k-mer recall | 0.8001958310580526 | 0.8001958310580526 | 0 |
| uncontained contigs | 13 | 13 | 0 |
| assembly records | 51 | 51 | 0 |
