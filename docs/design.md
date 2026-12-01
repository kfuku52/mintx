# MinTx Design

MinTx is a low-memory de novo transcriptome assembler for short RNA-seq reads.

The next-generation engine is implemented behind `--engine v2` while the
established implementation remains the default control. Its architecture and
promotion gates are specified in [v2-architecture.md](v2-architecture.md).

## Name

`MinTx` is pronounced **min-tex**. The name intentionally carries three meanings:

- **minimizer**: future graph construction and read threading should be minimizer-bucketed;
- **minimum memory**: RAM should be a first-class metric;
- **transcriptome**: `Tx` abbreviates transcript/transcriptome.

## Target

The target is not to clone Trinity or rnaSPAdes. The target is to outperform them on practical runtime/RAM while preserving high-confidence transcript reconstruction.

The design bias is:

- prefer sparse, evidence-supported transcript paths over exhaustive isoform enumeration;
- use external-memory and compact graph construction when data size demands it;
- keep ambiguity inspectable rather than hiding it in overconfident FASTA output.

The default CLI keeps that conservative bias. High-recall experiments that
intentionally tolerate more ambiguous or novel-junction records should use an
explicit preset, currently `--component-preset degraded-recall-aggressive` or
its clearer alias `--component-preset degraded-recall-full-chase`, so safe
MinTx rows and recall-search rows remain separately reportable.

## Implementation Overview

The core implementation is organized around:

```text
reads
  -> in-memory k-mer counts or minimizer-bucketed external counts
  -> compact sorted solid-kmer table
  -> directed de Bruijn unitig traversal
  -> internal unitig graph, including short branch segments
  -> optional GFA1 unitig graph
  -> optional read-thread bridge counts
  -> optional sparse bridge-supported path cover
```

This provides a fast, smoke-testable assembly pipeline and a stable CLI while leaving room to improve internals.

The multi-k runner (`bench/run_mintx_multik.py`) accumulates exact and
containment-related evidence from `k=19,21,25,31`. Its default
`evidence-read-rescue-cover` mode combines the residual-cover base, long
read-supported single-k rescue, and the compact output profile described below.
The earlier `evidence-path-cover` mode partitions candidates into exact-
containment families and emits one path per family. Within 20 bases of a
maximal family root it prefers greater accumulated cross-k support, then the
shortest equally supported path. The bounded shorter-path tie break prevents a
weak terminal extension from deleting a better reconstructed 90%-length
carrier. `evidence-path-cover`, `maximal`, `containment-tree`, and `none` remain
explicit ablations; `--path-cover-max-terminal-trim` controls the bounded
uncertainty window.

The opt-in `evidence-residual-cover` mode improves the high-recall/record-count
Pareto point without returning to a dense containment tree. It starts from the
same primary path, then emits at most one residual path per family when that
path has a different direct-k signature, contributes k values absent from the
primary preferentially, stays within 75 bases of the family root, and trails
the primary accumulated support by at most one. The 25-case locked panel gives
4,370/7,200 true 90%-coverage hits in 14,741 records, versus 17,029 records for
the equal-recall containment tree. `--residual-path-max-terminal-trim` and
`--residual-path-max-support-gap` expose the two bounds. This mode is explicit
because the one-path default remains a valid lower-cardinality Pareto point.

Two counter backends are available:

- `--counter memory`: in-memory `HashMap<u64, u32>` counting, useful for small data and regression tests.
- `--counter bucket`: writes minimizer-hash buckets, then sorts/counts each bucket independently. This avoids retaining the complete k-mer count table in RAM.

The bucket backend writes consecutive same-bucket k-mers as run-compressed records: `len + first_kmer + 2-bit suffix bases`. This is a practical super-k-mer-like encoding for short reads and reduces temporary I/O compared with writing each k-mer as a standalone `u64`.

If a bucket would expand beyond `--max-bucket-kmers`, MinTx can handle it in two ways. The default `--bucket-overflow chunk` writes sorted chunks capped by `--max-bucket-kmers` and k-way merge-counts them with at most `--merge-fan-in` files open at once. The fallback `--bucket-overflow split` recursively hash-splits into `--split-buckets` partitions until the bucket is under the cap or `--max-split-depth` is reached.

After counting, solid k-mers are stored as a sorted `Vec<(u64, u32)>`. Neighbor tests use binary search instead of `HashMap::contains_key`, which reduces graph-table overhead while keeping traversal deterministic.

Traversal edge state is stored as one outgoing-edge bitmask byte per solid k-mer. Each of the four possible directed de Bruijn successors maps to one bit, replacing the earlier `HashSet<(from, to)>` representation.

MinTx now keeps short unitigs in the internal graph even when they are below `--min-len`. The primary FASTA output still applies `--min-len`, but GFA, bridge threading, and `--paths` use the full internal graph. This matters for isoform graphs where shared exons create many short branch segments.

Optional `--gfa` output writes the emitted unitig graph in GFA1. Because the current unitig representation duplicates the boundary k-mer at branch and merge points, GFA links use a `kM` overlap between unitigs that share that boundary k-mer.

Optional `--paths` output builds a first sparse transcript-path baseline. MinTx streams reads over unitigs to count unitig-to-unitig bridge support, using only k-mers that map uniquely to one unitig so duplicated branch-boundary k-mers do not create arbitrary read-thread assignments. `--pair-links` additionally streams synchronized paired-end fragments and records unitig-to-unitig span support across the oriented fragment. The path layer keeps only graph-compatible joins where the left unitig's last k-mer equals the right unitig's first k-mer, then greedily selects a vertex-disjoint path cover. The default `--path-mode coverage` ranks joins by read-thread support with a penalty for coverage discordance; `--path-mode greedy` keeps the earlier bridge-support-only ordering; `--path-mode bridge-length` is a compact-output probe that ranks read-supported bridge joins ahead of graph-fill joins and then favors longer endpoint unitigs before falling back to coverage score; `--path-mode bridge-span` is the span-oriented sibling that ranks bridge joins by the total two-endpoint span before falling back to endpoint balance and coverage score; `--path-mode adaptive` uses coverage scoring and automatically applies an effective `--max-path-edges` from `3` to `20`, scaled by unresolved branch count; `--path-mode confident` keeps only clear endpoint winners by score margin; `--path-mode safe` keeps only candidate joins whose source has one candidate outgoing edge and whose target has one candidate incoming edge. `--max-path-edges` can cap long local chains while the component solver is being refined. `--min-path-len` can lower the path FASTA length threshold without changing the primary unitig FASTA `--min-len`. `--path-fill-graph` adds low-priority graph-compatible joins without read bridge support, giving a high-recall stress baseline while reporting how many graph-fill candidates and selected joins were used. `--junction-contigs` is a non-default supplemental FASTA that walks only direct graph-compatible bridge edges with at least `--junction-min-bridge-support` support, extends through unambiguous in/out degree, and removes shorter records contained in longer emitted junction contigs. `--component-junction-stitch` can promote this evidence into component-path output only when a junction contig suffix-prefix stitches into a record anchored by at least one selected component path; unanchored junction-only records are discarded before the final contained-record filter, so this mode targets missing-interval closure without record-count inflation. After guarded junction stitching, deletion-only junction patching can add a bounded number of long-anchor internal deletion variants when a junction contig's prefix and suffix both anchor inside one component record and the replacement strictly shortens the internal segment. `--components` writes weak components of the retained candidate graph with branch counts, source/sink counts, graph-fill edge counts, and internal/external pair-link support. `--component-paths` is the first hybrid component solver: it seeds from length-filtered greedy graph-fill paths, suppresses extra expansion on small local branches, adds residual edge-flow paths only for large branchy DAG components, splits residual extras at seed-novel edges whose direct support is below `--component-min-novel-edge-support`, rejects seeded residual extras shorter than `--component-min-extra-edges`, trims selected-path weak end edges when sequence loss stays below `--component-trim-weak-end-bases` and clipped coverage drops below `--component-trim-weak-end-max-cov-ratio`, stitches selected component-path FASTA records when they have a unique same-component suffix-prefix overlap of at least `--component-stitch-overlap-bases`, recombines selected paths at shared unitigs, direct existing candidate edges between selected paths, or direct shortcut edges within a selected path with `--component-crossover-paths-per-component`, extends selected paths by up to `2` unambiguous terminal candidate edges per side by default, removes final records fully contained in longer same-component records, filters same-component near-identical or near-contained records within `--component-near-duplicate-max-diffs`, can optionally prune short single-part final records with absolute or component-relative support gates, can optionally prune weak deletion-patch records with bridge/coverage density gates, can optionally prune records that are short relative to enough longer same-component alternatives, and prunes residual extras whose long-range pair-link rate is too high; cyclic components still fall back to bounded beam search. Stitch matching preserves chain-forming overlaps first, then prefers the longer merged record when same-overlap candidates compete for the same right endpoint. Crossover repair creates prefix/suffix recombinations only through existing graph-compatible edges, rejects cyclic or duplicate unitig paths, scores candidates with the same coverage-dispersion penalty, rejects candidates below a component-relative selected-path length floor, and keeps a bounded top set per component; the current default keeps up to `8` crossover paths per component, requires crossover length to be at least `0.55` of the longest selected path in that component, and allows connector walks of up to `2` non-graph-fill edges only when every connector edge has direct support of at least `5`. The final contained-record, near-duplicate, optional short-single, optional weak-single, optional weak-patch, and optional short-relative filters reduce isoform-fragment and low-count error-variant redundancy after stitching without changing path inference. The long-range pair-link threshold defaults to auto mode (`-1.0`), currently `8.5` for `k<=25` and `9.5` for larger k, after the shared-exon stress sweep favored `k=25`. Residual extras also get a seed-edge novelty bonus and path-level coverage-dispersion penalty before final selection, while exact seed-edge duplicates are filtered. Low-novelty graph-fill-heavy extras are additionally compared with the median in-path pair-consistency of seed paths in the same component; the default keeps them only when they reach `0.95` of that seed baseline. After graph-kmer deletion and internal-merge repair, prefix-graft patching adds graph-fill-free same-component 5' prefixes when the suffix record's start has an exact internal anchor of at least `80` bases and the added prefix is at least `80` bases; this targets low-expression transcripts whose k-mers are present but whose terminal interval is fragmented. Bubble-merge patching then expands reciprocal same-component gaps between shared upstream/downstream anchors when the new join's crossing k-mers are all in the graph and at least `20` are novel relative to existing component records. The report now also records selected-path pair-consistency, selected long-pair-rate, selected graph-fill-fraction, terminal-extension, crossover, contained-record, near-duplicate, short-single, weak-single, weak-patch, and short-relative filtering, junction-contig, component-junction-stitch, junction-delete, graph-delete, internal-merge, prefix-graft, bubble-merge patch counts, and source-to-sink diagnostics, then enumerates source-to-sink beam candidates only as diagnostics and counts selected-similar, pair-consistent, pair-rejected, selected-envelope-consistent, terminal-supported, strict-edge-supported, terminal-rejected, terminal-graph-fill, and missing-baseline candidates. `--component-confidence` can write a final-record TSV with hard/normal/soft tiers, confidence score, graph-fill fraction, bridge density, mean coverage, NNLS fitted abundance, fitted abundance fraction, fitted mean coverage, residual fraction, and patch class, while `--component-tier-prefix` writes exclusive tier FASTAs without changing the primary component FASTA. `--component-source-sink-candidates` can write those gated candidates to a diagnostic FASTA, but current stress evaluation shows they must not be unioned into the default transcript output. Seed-subtracted residual coverage and coordinate-descent abundance-fit filters are available as experimental diagnostics, but remain disabled by default because their first sweeps reduced recall on the shared-exon stress set. Aggressive long-path novelty pruning was tested and left out of the default for the same reason. This intentionally avoids exhaustive isoform enumeration while making the retained joins inspectable through `--bridges`, `--pair-links`, `--components`, `--component-paths`, `--component-confidence`, `--component-tier-prefix`, `--junction-contigs`, `--component-source-sink-candidates`, `--gfa`, and report metrics.

Optional Swiss-Prot evidence is deliberately separated from default de novo
assembly. `mintx db ensure swissprot --diamond-db` can prebuild the cached
Swiss-Prot FASTA and DIAMOND database before an assembly run; the FASTA
download and DIAMOND `makedb` steps use the same lock-file coordination as
annotation, so concurrent jobs converge on one cached copy and one `.dmnd`
index. `--swissprot-guide annotate` resolves a Swiss-Prot FASTA from
`--swissprot-fasta` or the shared MinTx DB cache, downloads it when enabled and
missing, builds a DIAMOND database, and BLASTX-annotates the primary `--output`
FASTA to an outfmt6 sidecar. It also annotates non-empty boundary-join and
source-to-sink candidate FASTAs when those diagnostic outputs are requested,
and repeated `--swissprot-candidate-fasta LABEL=PATH` arguments can attach the
same evidence path to bench-materialized candidate surfaces. It does not change
path selection, component patching, or FASTA content. The report records DB
provenance, lock wait time, DIAMOND DB creation, primary and candidate evidence
paths, hit counts, and optional candidate-summary metrics. The candidate
summary is one row per candidate FASTA record: BLASTX HSPs are grouped by
Swiss-Prot accession, then reduced to top accession, second-best bitscore,
top-hit margin, ambiguity flag, query/protein span, same-accession coordinate
monotonicity, frame consistency, and a coarse `protein_guidance_class`. This
keeps protein evidence structured enough for future `rank` and `rescue` modes
while requiring candidate truth-label calibration before protein-guided joins
are allowed to affect output. `bench/summarize_swissprot_candidate_summary.py`
performs that calibration join for simulated truth: it combines the candidate
summary with per-record truth labels, emits strata/gate audits, and keeps any
future protein-guided selector tied to measured truth-supported retention and
truth-uncontained rejection rather than raw BLASTX score alone.
Swiss-Prot candidate replay summaries also expose stitch-policy audit counters
for contained-base flank stitching: effective `longest` versus `shortest`
right-flank groups, plus consumed right-side outlier records and record bases.
`bench/compare.py` lifts these fields into compare summaries and writes a
per-base stitch audit TSV that records candidate flank lengths, chosen policy,
replaced IDs, and right-outlier IDs. `bench/summarize_swissprot_stitch_audit.py`
then joins the audit back to calibrated candidate records so shortest-policy
groups can be labeled as truth-safe or truth-unsafe in simulation and inspected
with deployable proxy fields such as terminal extension length and source
coverage. The `shortest-if-terminal-window` replay policy is the first
truth-free promotion of that audit path: it only takes the shorter right flank
when the right candidates carry matching read-terminal suffix extension evidence
inside the configured length window. This makes protein-guided partial-to-full
experiments inspectable before promoting any selector into default de novo
assembly. The contained-base stitcher can also require all selected flank
candidates around a base to share one non-empty Swiss-Prot `top_accession`,
which turns protein identity into a deployable ambiguity guard before flanks
are joined. Generated Swiss-Prot replay compare recommendations now carry this
same-accession guard by default, while manual replay can still run without it
for ablation. The next guard also retains Swiss-Prot protein coordinate spans in
the replay selected TSV and requires same-accession flanks to have overlapping
or near-adjacent protein intervals before stitching. Generated Swiss-Prot replay
recommendations use a preset-specific protein-coordinate gap: `default` and
`full-chase` allow 1 aa, while `full-chase-noisy` allows 3 aa for opt-in
partial-to-full search. Manual replay keeps the stricter 0-aa gap default
unless the max-gap option is supplied. This rejects distant-domain joins even
when the accession matches, and the audit TSV records the intervals, gap, and
compatibility decision. Guard scope is explicit: `all-flanks` keeps
the historical group-wide behavior, while `required-flanks` evaluates only the
candidate rows retained by the effective shortest/window stitch policy so
dropped outliers do not block a supported partial-to-full join. Generated
Swiss-Prot replay recommendations use `required-flanks`. A separate generated
order guard requires guarded left-flank protein interval ends to be no farther
downstream than guarded right-flank interval ends, preventing a widened or noisy
coordinate-gap setting from stitching an overlapping but reversed-domain pair
while still allowing nested overlap evidence. Generated `full-chase-noisy`
replay recommendations allow 1 aa of endpoint slack for this order guard, while
default/manual and normal `full-chase` replay keep zero slack unless requested.
Replay recommendation aggregation uses the same conservative-first evidence
gates, but when default, `full-chase`, and `full-chase-noisy` have identical
supported-recovery and uncontained-drop evidence it ranks `full-chase-noisy`
first, then `full-chase`, then default. The rank profile and numeric priority
are written to the aggregate/recommendation/worklist TSVs, preserved by the
`run_real_panel.py` next-replay audit, and copied onto `panel_commands.tsv` rows
so this opt-in partial-to-full lane is auditable after handoff. If a worklist
contains multiple recommended rows for the same group, `run_real_panel.py` can
also filter the selected next-replay row by `replay_rank_profile` and maximum
numeric `replay_rank_priority`. Generated next-replay worklists include those
rank filters in `next_replay_runner_args`, allowing the recommended handoff to
be run directly while preserving the selected `full-chase-noisy` profile.
`run_real_panel.py` can consume the worklist directly as well, expanding the
selected row's args-in, group, rank, strict-delta, and audit fields before
applying the replay plan. Direct worklist consumption selects on
`next_replay_args_in`, so compact worklists can omit the duplicated
`next_replay_panel_args` payload and still replay through the rank-1 TSV.
`bench/summarize_swissprot_replay_recommendations.py` emits that compact shape
when `--next-replay-worklist-omit-panel-args` is set, and `run_real_panel.py`
forwards that mode from
`--swissprot-replay-recommendations-next-replay-worklist-omit-panel-args` during
post-panel recommendation aggregation. The selected worklist row's source path,
line, group, compare variant, and rank are preserved in both the next-replay
audit and `panel_commands.tsv`.
The replay guard can also require each guarded row to carry a parseable non-zero
Swiss-Prot `top_frame` with `top_frame_consistent=true`, blocking discordant
BLASTX HSP frame evidence before a stitch is emitted without requiring the
retained rows to have the same query-relative frame. After replay evaluation,
`bench/summarize_swissprot_replay_partial_targets.py` joins remaining
partial-completion opportunities back to selected replay records
so the next implementation can target the exact terminal or stitch/bridge
records that still block full transcript recovery. Its optional
`--terminal-targets-out` sidecar writes those unresolved replay records in the
same schema consumed by the partial-terminal extension probe, preserving
transcript/gene IDs, terminal side, truth interval coordinates, record
orientation, gap size, and a deterministic priority score. When the selected
sidecar comes from terminal-extension materialization rather than Swiss-Prot
replay, the join indexes `output_record_name` and `applied_id` as hit IDs and
keeps the source terminal record, source-chain depth, extension length,
remaining gap, and read-kmer safety status. That keeps second-hop terminal
extension candidates auditable without rebuilding a bespoke TSV. The
partial-terminal probe mirrors that recursive provenance by reporting each
candidate's materialized source depth plus summary counts for positive support
margin, positive distant margin, recursive positive-margin candidates, and
positive-margin candidates that close their terminal gap exactly. It also
counts positive-margin candidates whose overlap is pinned to the minimum anchor,
so recursive terminal walks can stop before a thin-anchor extension replaces a
previous precision-safe terminal record.

Swiss-Prot cache writers use a persistent file in `locks/` and release its OS lock by closing the handle. On cache reuse MinTx checks the saved gzip-validation stamp against file metadata. It rechecks under the lock before downloading or validating an existing file through EOF. Downloads and DIAMOND indexes are built in private staging directories before publication. Drain older MinTx writers before migration. A leftover legacy `.lock` file requires the operator to confirm that its owner has finished before removing it. The new `.flock` inode stays in place across runs.

Implementation detail: when `--path-graph-fill-reciprocal-best` is enabled, graph-fill candidates are ranked and filtered in a local buffer before being appended to the bridge-supported candidate list. This preserves the same tie-breaking and emitted FASTA as the earlier retain-after-append implementation while avoiding temporary pollution of the retained candidate list.

Implementation detail: `--component-output-mode read-kmer-cover` applies the same capped read-kmer coverage objective to final `PathSequenceRecord`s after component stitching, patching, and pruning. The default `ranked` mode with `--component-max-output-bases 0` preserves the previous component FASTA exactly. When a component base budget is set, ranked mode keeps existing order under the budget, while read-kmer-cover builds weighted canonical k-mer vectors for the final component records, greedily selects records by marginal covered read-kmer support per `bases + record_penalty`, can require `--component-min-novel-kmer-fraction` for records opened after earlier selections, and reports component output, novelty, and budget filter counts. This is intentionally a final-output selector: it can improve low-depth public compactness, but it does not replace upstream component inference or solve transcript equivalence.

Current implementation note: final path FASTA selection now has compact selectors beyond the default rank order. `--path-output-mode length-ranked` prefers longer bridge-supported records after the path cover is built; `read-kmer-cover` greedily maximizes capped input-read k-mer support per emitted base; `support-read-kmer-cover` adds bridge support as pseudo read-kmer value in the same greedy density objective; and `bridge-read-kmer-cover` keeps bridge-supported records first, then uses the read-kmer-cover objective only to fill the remaining low-support tail. Candidate weighted k-mers are stored as parallel `u64` k-mer and capped `u8` weight vectors, which keeps larger tail pools below the D16 rnaSPAdes RSS baseline. After selection and budgeting, optional `--path-overlap-compact-min-overlap`/`--path-overlap-compact-max-overlap` can greedily merge uniquely matching final records when every newly crossing junction k-mer is present in the solid read-kmer table; optional `--path-approx-overlap-compact-*` then merges uniquely best short suffix-prefix overlaps with a low-frequency prefix seed and ungapped identity check. `--path-approx-overlap-compact-revcomp` adds the reverse-complement counterpart as a conservative one-edge pass: it indexes prefixes of reverse-complemented selected records, keeps only reciprocal best suffix-to-reverse-prefix candidates, and greedily rejects conflicting pairs instead of building orientation-flipping chains. `--path-approx-overlap-compact-revcomp-max-overlap` can widen only that reverse-complement pass while leaving the forward pass cheap. The D16 compact bridge-cover row uses a `506kb` budget, an `8000` candidate pool, and exact overlap range `10..31` as an earlier speed-preserving public row: it reaches remap `0.5607` and remap/Mbase `1.10900794522` while staying faster and lower-RSS than local rnaSPAdes. Adding approximate overlap range `20..80` at identity `0.95` merges `42` more records and reaches remap `0.5627` and remap/Mbase `1.11738610684` at the same initial budget. A follow-up budget sweep found the approximate pass can lower the remap-preserving D16 diagnostic point to a `500kb` budget, emitting `497,577` bases with remap `0.5606` and remap/Mbase `1.12665979336`, while `499kb` slips to remap `0.5602`. The upstream ambiguity probe `--path-graph-fill-unbridged-endpoints` then cuts graph-fill candidates from `19,684` to `15,803` by adding graph-fill joins only at endpoints without competing read-supported joins; with the same approximate compaction it reaches the rounded remap-preserving boundary at `499kb`, emitting `496,631` bases with remap `0.5603`, remap/Mbase `1.12820182389`, and a direct 3-run mean of `4.13666666667s`/`161,166,677.333` bytes, while `498kb` slips to remap `0.5599`. Adding `--path-graph-fill-max-coverage-ratio 4` skips coverage-discordant graph-fill joins, cuts graph-fill candidates further to `14,850`, and lowers the remap-preserving D16 boundary to `480kb`, emitting `478,360` bases with remap `0.5613`, remap/Mbase `1.17338406221`, and a direct 3-run mean of `4.25166666667s`/`157,865,301.333` bytes; `470kb` slips to remap `0.5566`. On D67, the same ratio `4` gate also improves the coverage-mode compact row: `316kb/read-kmer-cover/limit5900` emits `315,972` bases with remap `0.2766`, remap/Mbase `0.875394022255`, and `165,975,381.333` bytes RSS, while the adjacent `315kb` smoke falls to remap `0.2762`. Lowering the read-kmer-cover candidate limit below `8000` trims `write_paths` time in smoke runs but is rejected as a compactness preset: `500kb/limit7000` already drops to remap `0.5596`, and `506kb/limit7000` preserves remap only by emitting `503,625` bases with lower density than the `499kb/limit8000` boundary. Optional `--path-prune-pure-graph-fill-max-len` adds a post-selection density probe that removes short final records composed only of graph-fill joins, optionally capped by `--path-prune-pure-graph-fill-max-mean-cov`; `--path-prune-pure-graph-fill-keep-min-bridge-support-sum` can rescue otherwise pruned pure graph-fill records with stronger summed bridge support. On D16, the `506kb` bridge-cover row plus approximate overlap compaction and `max-len=190,max-mean-cov=1.5,keep-min-support=8` filters `792` pure graph-fill records and reaches remap/Mbase `1.31578947368` at remap `0.5159`, so it remains a non-remap-preserving density diagnostic rather than a preset. The paired selection-time variant, `--path-skip-pure-graph-fill-max-len` with optional `--path-skip-pure-graph-fill-max-mean-cov`, skips the same class before budget selection and lets later candidates refill the budget; the D16 `190/1.5` probe refilled to `505,631` bases and remap `0.5513` but fell to remap/Mbase `1.09032080707`, confirming that post-selection pruning is the better diagnostic density test for now. The support/read-kmer unified objective was also rejected as a D16 preset: `support-read-kmer-cover` at the same 506kb setting reached remap `0.5428` and remap/Mbase `1.07373522576`, below the two-stage bridge-cover selector. Optional `--path-near-contained-identity` adds a sequence-only post-selection filter that removes shorter approximate contained records using a sorted seed index, grouped query seeds, a non-current-hit seed prefilter, and ungapped identity checks in both orientations; `--path-near-contained-max-len` can bound query records while still indexing longer possible containers. On the D16 `480kb` gfcov4 row, `identity=0.94,max-len=250` removes `28` short records, emits `474,422` bases, keeps remap `0.5612`, and raises remap/Mbase to `1.18291310268`; the direct 3-run mean with the prefilter is `4.826s`/`178,092,714.667` bytes RSS with `1,859ms` in `write_paths`, so it remains a diagnostic compactness knob rather than a preset. Optional `--path-graph-fill-min-pair-support` can hard-prune graph-fill path edges without paired-fragment support, and `--path-graph-fill-pair-span-bonus` can soft-rank graph-fill edges with paired-fragment support as extra pseudo-span, but the first D16 probes reduced remap in both cases, so they remain diagnostic evidence probes. The default `mintx assemble` path settings keep these knobs disabled; the explicit D16 `d16-density` wrapper preset enables unbridged-endpoint graph-fill, graph-fill coverage ratio `3`, reciprocal-best graph-fill, bounded pure graph-fill tailing, forward approximate overlap `10..80/id0.92/seed10`, and reverse-complement approximate overlap up to `120`. The `d16-density-aggressive` wrapper preset keeps the same backbone but lowers the forward approximate-overlap gate to `6..80/id0.90/seed6`; when the seed-6 primary pass barely moves (`<= max_prefix_hits` forward merges), a second long-seed rescue pass scans `>=10` bp overlaps with seed `10` and identity at least `0.92`. Public D16 rows compact well in the primary pass and therefore preserve the existing `440,458` base, remap `0.5640`, remap/Mbase `1.28048531302` output, while the nine-seed simulated safety matrix now raises mean full-transcript k-mer recall from `0.7222222222222222` to `0.7314814814814815`, raises mean k-mer recall from `0.918870955238` to `0.919548458072`, lowers mean record inflation from `3.7901234567901234` to `3.4382716049382713`, and lowers mean uncontained contigs from `126.22222222222223` to `113.88888888888889`. Pure-graph-fill pruning, near-contained filtering, support-read-kmer-cover, and pair-support gates remain diagnostics. The last selector is currently a D16-style compact public-data knob, not a D67 default, and the adaptive wrapper treats it as an explicit bridge-span request so it can skip the full k-mer-ratio preflight.

Current implementation note: read-kmer-cover now extracts per-record weighted canonical k-mers by sorting and deduplicating a compact vector instead of allocating a temporary `HashSet` for every candidate record. This preserves the selected FASTA exactly on the D16 `480kb/novel30/limit8000/gfcov4` row while lowering the direct 3-run mean from `4.25166666667s` to `4.06333333333s` and `write_paths` from `1,266ms` to `1,062.33333333ms`; a retuned `475kb/novel45` D16 row then preserves local rnaSPAdes-level remap at `0.5604` while emitting `473,613` bases in `3.89933333333s`. The same rewrite keeps the D67 `316kb/read-kmer-cover/limit5900/gfcov4` FASTA checksum unchanged and drops the smoke `write_paths` time to `339ms`; after retuning, the `312.5kb/limit7500/gfcov4` D67 row emits `312,424` bases with remap `0.2763`, remap/Mbase `0.884375080019`, and a direct 3-run mean of `4.24033333333s`/`165,220,352` bytes RSS.

Current implementation note: `--path-read-kmer-cover-record-penalty` adds an optional MDL-style opening cost to the read-kmer-cover density denominator, ranking candidates by marginal capped read-kmer support per `bases + penalty`. It is disabled by default and preserves old behavior at `0`. On D67, `penalty=700` moves the compact coverage row to `285kb/limit7500/gfcov4`, emitting `284,964` bases with remap `0.2765`, remap/Mbase `0.970298002555`, N50 `166`, and a direct 3-run mean of `4.29733333333s`/`169,593,514.667` bytes RSS. On D16, `penalty=100` at the `475kb/novel45` row is only a diagnostic micro-gain in output shape and remap/Mbase, with slower `write_paths`, so D16 still needs an upstream path-generation improvement.

Current implementation note: approximate final path compaction now probes two aligned seeds for each candidate suffix-prefix overlap: the first seed and the terminal seed within the overlap. This keeps the existing reciprocal unique-best and ungapped identity gates, but avoids missing high-identity overlaps whose first seed contains the mismatch. The prefix seed index is bucketed by seed offset, with each bucket sorted by `(seed, record)`, avoiding the earlier `HashMap<Vec<_>>` memory spike and reducing each lookup from a whole-index binary search to a small offset-local search. The overlap loop no longer allocates a small offset vector per candidate, precomputes required identity matches by overlap length, tracks each left record's best right-side candidate in a reusable vector instead of a hash table, and exits the identity scan early once the remaining suffix-prefix bases cannot still reach the requested threshold. Selected reciprocal-best overlaps are then assembled into non-branching chains, so a path like `A->B->C` is merged in one pass instead of needing multiple compaction iterations. On D16, the direct `470kb/novel45/limit7500/gfcov4` bridge-cover row with approximate overlap `20..80` at identity `0.95` emits `467,477` bases in `2,973` records, keeps remap `0.5604`, raises remap/Mbase to `1.19877555473`, and stays faster/lower-RSS than the local rnaSPAdes baseline at `4.03833333333s`/`177,239,381.333` bytes RSS. The adaptive wrapper smoke emits the same FASTA checksum and metrics with preflight skipped, resolved `bridge-span`, and auto min bridge support `4`. A two-stage `--path-graph-fill-after-bridge-cover` probe first selects the read-supported bridge cover and then adds graph-fill joins at endpoints still open after that cover. On the same D16 row it emits only one extra base (`467,478`), keeps remap `0.5604`, slightly lowers remap/Mbase to `1.19877299039`, and takes `4.217s`/`178,339,840` bytes RSS, so it is retained as a diagnostic but rejected as the public preset. The reciprocal-best density backbone uses `10..80/id0.92/seed10` plus reciprocal-best graph-fill, merges `157` records at the `462kb/minbridge5/gfcov3` boundary, and remains faster than local rnaSPAdes in the direct 3-run mean.

Current implementation note: `--path-near-contained-forward-only` is an opt-in diagnostic speed knob for the near-contained final path filter. It preserves the default bidirectional behavior unless explicitly requested, reports `path_near_contained_forward_only`, and skips the reverse-complement containment pass only when a positive `--path-near-contained-identity` is set. On the current D16 `470kb/novel45/limit7500/gfcov4` row it cuts the near-contained smoke from `4.668s` to `4.555s`, but leaves six reverse-orientation contained records in the output and lowers the compactness gain, so it is not a public preset.

Current implementation note: raising the D16 bridge-span compact row's `--min-path-bridge-support` from `4` to `5`, tightening `--path-graph-fill-max-coverage-ratio` from `4` to `3`, lowering the budget to `457800`, enabling reciprocal-best graph-fill, loosening forward approximate overlap to `10..80/id0.92/seed10`, adding bounded pure graph-fill tailing at `max_len=125,max_mean_cov=1.1`, and widening only the reverse-complement approximate overlap pass to `120` bp is the current conservative density preset. The local-buffer reciprocal-best implementation keeps graph-fill candidates out of the retained bridge-supported list until after the reciprocal-best subset is selected. The bounded tail keeps longer or higher-coverage pure graph-fill records in the bridge-first pass, but lets short low-coverage pure graph-fill records compete in the read-kmer-cover tail. The reverse-complement compactor then merges unique reciprocal suffix-to-reverse-prefix pairs after the forward approximate-overlap pass; on the current D16 row it contributes `208` final approximate-overlap merges. The 3-run direct row emits `442,716` bases in `2,576` records, keeps remap at the local rnaSPAdes rounded value `0.5603`, raises remap/Mbase to `1.26559690637`, and records `4.285s`/`177,741,824` bytes RSS after the offset-bucket and vector-candidate-cache runtime rewrite. `bench/run_mintx_adaptive.py --path-compact-preset d16-density` now fills that bounded-tail setting, reverse-complement compaction, revcomp max-overlap `120`, and lower budget in addition to reciprocal-best graph-fill and auto min bridge support `5`. `--path-compact-preset d16-density-aggressive` additionally lowers the forward approximate-overlap gate to `6..80/id0.90/seed6` and enables the low-seed long-overlap rescue only when the primary pass is saturated. On D16 it emits `440,458` bases in `1,790` records with remap `0.5640` and remap/Mbase `1.28048531302`. The safety matrix in `work/probe-path-compact-safety-small-seeds7-23-noguard-recover/summary.tsv` and `work/probe-path-compact-safety-skew64-seeds7-13-19-noguard-recover/summary.tsv` shows a small k-mer recall gain across the nine tested isoform runs while lowering record inflation and uncontained contigs versus `d16-density`.

Current implementation note: path-output reports now include selected-record diagnostics for `path_zero_bridge_support_records/bases`, `path_no_edge_records/bases`, `path_graph_fill_records/bases`, and `path_pure_graph_fill_records/bases`. These are report-only metrics and do not affect selection. On the previous `462kb` reciprocal-best D16 density row, the report shows `1,038` zero-bridge/no-edge records contributing `115,503` bases, `1,778` graph-fill-containing records contributing `340,633` bases, and `1,652` pure graph-fill records contributing `279,289` bases. The fixed `bench/diagnose_path_records.py` parser also anchors header field names so `bridge_edges` and `graph_fill_edges` are not collapsed into suffix keys, and it can join MinTx `--pair-links` TSVs back to path records. A fresh record diagnostic on that same FASTA shows only `17` alignment-zero records (`2,029` bases), while the no-edge singleton tail still recruits reads (`2,307` primary alignments over `115,503` bases), and `909` no-edge records have zero external pair-link support while still carrying `1,940` primary alignments. The remaining D16 gap is therefore not dead sequence and not a simple paired-scaffold absorption target. Wholesale `--path-bridge-cover-tail-pure-graph-fill` still drops remap to `0.5428`, but the bounded `125/1.1` form improves the reciprocal-best row and is now enabled by the explicit `d16-density` preset. Follow-up smokes still show simple global pruning is too blunt: bridge-support-sum, mean-coverage, selector replacement, wholesale pure graph-fill tail demotion, stricter graph-fill coverage ratio, minbridge6, terminal trimming, pair-link pruning, component-path read-kmer set cover, `min-path-len`, near-contained overhang, delayed graph-fill, and narrow pure graph-fill pruning probes either lose remap or add enough time before closing the rnaSPAdes remap/Mbase gap.

Current implementation note: connector-walk crossover is no longer disabled by default. It now uses `--component-crossover-connector-edges 2` with `--component-crossover-connector-min-support 5`, so only short non-graph-fill connector walks whose every edge has at least five direct bridge-support reads can compete with direct selected-path crossovers. On the current shared-exon stress checks this keeps k-mer precision at `1.0` and `0` uncontained contigs while improving full transcript recall.

Current implementation note: small branchy component expansion is now configurable through `--component-expand-branch-points`. The default `16` preserves the high-precision local default by expanding only large branchy components, while `1` forces residual flow expansion for every branchy component. Seeded residual extras now also require `--component-min-extra-edges 5` by default, which restored k-mer precision to `1.0` on the large skew default-like run without changing full recall or uncontained counts. The robust large 192-transcript clean bundle is available as `--component-preset large-clean`; it enables junction stitching, uses `--component-expand-branch-points 1`, sets component path/crossover caps to `4`, and applies the weak-single, weak-patch, and bridge-density-guarded short-relative pruning gates from the sweep. Across all twelve large uniform/skew runs, this p4x4 clean preset lowers uncontained records from the matching no-short-relative p4 output's `278` to `91` and keeps max record inflation at `1.015625`. The recall-oriented `--component-preset large-recall` raises `--component-paths-per-component` and `--component-crossover-paths-per-component` to `6` while keeping the same pruning gates; across the same twelve runs it improves average full transcript recall from `0.91015625` to `0.9249131944444443`, raises skew64 average full recall from `0.8342013888888888` to `0.8567708333333331`, and keeps max record inflation at `1.0260416666666667`. The aggressive `--component-preset large-skew` also raises `--component-junction-delete-max-patches`, `--component-graph-delete-max-patches`, and `--component-internal-merge-max-patches` to `24`, searches zero-novel recycled graph-delete candidates with one component-anchor part, emits them directly only after two anchor parts or later supported repair, adds a small existing-record-kmer deletion pass that can also use guarded plain source records, and adds reciprocal plus singleton high-support segment-chain passes after final pruning. Record-delete candidates are ranked by source-novel junction k-mers, graph-fill-free source evidence, and bridge support before the existing anchor and length tie-breakers; reciprocal-chain candidates require both directions and emit only the shorter direction, at most one per component, while singleton-chain candidates require a unique non-reciprocal same-component candidate with length at least `1050` and summed bridge support at least `7500`. Across the current twelve `large-skew` singleton probe runs it raises average full transcript recall to `0.953125`, skew64 average full recall to `0.9105902777777778`, and average transcript coverage to `0.9644103312385974`, with minimum full recall `0.8697916666666666`, minimum k-mer precision `0.9988669667945735`, total uncontained contigs `94`, max record inflation `1.03125`, and `93` full-kmer-not-full transcripts. The bridge-density guard protects short, high-support true isoforms that the earlier length-only `min-longer=3` gate removed on large uniform seeds `37` and `43`; the p6 `min-longer=3` bridge-guarded probe still over-pruned uniform seed `59`, so `min-longer=4` remains the robust gate.

Current implementation note: graph-kmer deletion patching is now enabled after junction-contig patching. It scans existing component-anchored records for bounded internal deletions and emits a new variant only when every k-mer crossing the new deletion junction exists in the graph, at least `20` crossing k-mers are novel relative to already emitted component records, and the deleted segment is between `40` and `360` bases. Candidate selection now ranks all graph-supported deletion candidates globally instead of retaining only one best deletion per source record, so higher patch caps can recover multiple exon-skipping variants from the same large isoform component. This deliberately targets exon-skipping variants without opening the broader, previously rejected internal-replacement search.

Current implementation note: component internal-merge patching now runs after graph-kmer deletion patching. It adds bounded same-component variants when one component record's suffix exactly anchors inside another component-anchored record and the right-hand suffix contributes at least `100` new bases. The default derives the minimum overlap from `k-1`, scans overlaps up to `160` bases, and keeps at most `8` merge patches. This targets full-kmer-but-fragmented transcripts without introducing new k-mers.

Current implementation note: component prefix-graft patching now runs after internal-merge patching. It adds bounded same-component variants when a graph-fill-free component record contains the start of another graph-fill-free component record as an exact internal anchor, contributing at least `80` missing 5' bases. The symmetric suffix-graft pass then adds bounded 3' suffixes when a graph-fill-free component record's end anchors inside another graph-fill-free same-component record with at least `80` added suffix bases. These repair terminal-loss patterns without allowing graph-fill-heavy recombinations; the final contained-record filter removes shorter fragments when the grafted record is retained.

Current implementation note: component bubble-merge patching now runs after prefix-graft patching. It finds two component-anchored records from the same graph component that share upstream and downstream exact anchors, require both intervening gaps to be between `40` and `360` bases by default, and emits the expanded gap combination only when every crossing k-mer at the new join is present in the graph and at least `20` crossing k-mers are novel relative to existing component records. This targets reciprocal cassette combinations without turning on broad internal replacement.

Current implementation note: exact-overlap segment-chain patching is a narrower promotion of the segment-chain diagnostic. It runs after final pruning. The reciprocal pass requires reciprocal exact-overlap candidates between the same two component records, emits only the shorter direction, and keeps only the top-ranked candidate per component by overlap and bridge support. The singleton pass then allows a non-reciprocal candidate only when it is the sole candidate in its component and passes high length/support thresholds. Both are disabled by default; `--component-preset large-skew` enables reciprocal patches with `--component-reciprocal-chain-min-overlap-bases 200 --component-reciprocal-chain-max-patches 4` and singleton patches with `--component-singleton-chain-min-length 1050 --component-singleton-chain-min-bridge-support-sum 7500 --component-singleton-chain-max-patches 4`. A refreshed broad segment-chain diagnostic after these passes, `work/proto-segchain-singleton-current-fitdiag`, emits `273` candidates across the twelve large uniform/skew runs and labels all `273` as truth-uncontained even with paired-link support rates and local abundance-fit scores added. The pre-reciprocal fit diagnostic in `work/proto-segchain-large-fitdiag-plain-rd` shows truth-contained and uncontained pair-consistency fractions overlapping, global abundance-fit improvements near zero, and local replacement-fit improvements overlapping between truth-contained and uncontained candidates. The next segment work should therefore use structural ambiguity resolution across the whole isoform set rather than relax these final exact-overlap gates, add a pair-link-only gate, or add an abundance-fit-only gate.

Current implementation note: boundary-join patching is the first Rust promotion of the unitig-boundary prefix/suffix join diagnostic. It is disabled by default and enabled with `--component-boundary-join-max-patches N`. Candidates cut two same-component records at mapped unitig boundaries, join a left prefix to a right suffix, require no novel crossing k-mers by default, and then pass local abundance-fit, optional local fitted-abundance-fraction, normalized pair-consistency, long-pair-rate, and per-component conflict gates. The implementation uses a sparse pair-link adjacency for cross-boundary support, appends `boundary_join_evidence` fit/abundance/score/cross-support metadata to accepted path headers, reruns the contained-record filter after adding accepted boundary joins, and rolls back each component's boundary patches when they do not make any same-component record contained or terminal-overhang-contained. `--component-boundary-join-candidates` writes the same evidence plus selected/rejected status labels for calibration without changing output selection; rescued and no-containment-rejected rows also carry `rescue_eligible` plus semicolon-delimited `rescue_reason` values for the active rescue gates. `bench/summarize_boundary_join_candidates.py` sweeps those FASTAs across local fitted-abundance thresholds so public and large-skew candidate sets can be compared before the selector is tightened, can join simulated-truth per-record labels when available, and now leaves the parsed per-candidate evidence/truth table in compare and matrix runs. `bench/compare.py --mintx-component-boundary-join-candidate-sweep` and `bench/matrix.py --component-boundary-join-candidate-sweep` wire that calibration into ordinary compare or seed-matrix runs and record both status-based and truth-based gate-threshold counts beside the usual truth/remap metrics; `bench/aggregate_boundary_join_candidate_sweeps.py --recommend` rolls those per-run sweeps up across seeds or compare-summary metadata groups and ranks thresholds that preserve truth-supported/contained and status-positive candidates. `bench/analyze_boundary_join_candidate_records.py` then reads the parsed records directly, summarizes evidence distributions by status/truth strata, and compares arbitrary truth-free numeric gates or compound AND gates before a rescue or rollback gate is promoted; `--recommend-out` applies the same retention constraints and annotates the best passing gate per label for replay, while `--variant-plan-out --base-compare-arg "..."` emits replay-ready compare-variant rows for supported rescue knobs. Optional rescue thresholds keep selected non-consolidating boundary joins only when they include graph-fill evidence and have very low minimum bridge support; `--component-boundary-join-rescue-min-score` is the normalized evidence gate, `--component-boundary-join-rescue-min-local-fit-abundance-fraction` can require the candidate to retain fitted local abundance, `--component-boundary-join-rescue-min-bridge-support-sum` remains available as an absolute-support diagnostic, and `--component-boundary-join-rescue-allow-graph-fill-free` can drop the graph-fill-evidence precondition for calibration-only replays. On the current large-skew checks the clean mode gives a small full-length recall lift with unchanged or slightly improved k-mer precision and no uncontained/inflation regression versus the baseline; `--component-boundary-join-rescue-min-score 45` recovers an additional seed59 full-length transcript at a small record-inflation cost, but the newer abundance gate should be used as a calibration guard before broadening rescue beyond explicit diagnostics. A graph-fill-free replay rescued both useful seed47 no-containment candidates but also rescued a known seed43 truth-uncontained candidate without full-recall gain, so graph-fill-free remains diagnostic-only and the next selector needs a containment-effect or ambiguity scorer rather than a broader global rescue gate. Both modes increase runtime enough to remain explicit high-recall diagnostics rather than part of `large-skew`.

Current implementation note: boundary-join candidate diagnostics now annotate every emitted candidate status with `boundary_join_effect` values measured against the pre-patch same-component records when `--component-boundary-join-candidates` is active: same-component record count, maximum exact shared bases/fraction, longest prefix and suffix support, and prefix/suffix span and overlap. These fields are diagnostic-only and are preserved by `bench/summarize_boundary_join_candidates.py --records-out`, so accepted, rescued, no-containment, selection-rejected, fit-rejected, duplicate, and existing-contained candidates can all be audited for partial-to-full effect.

Current implementation note: partial-completion recommendation summaries can
emit a compact next-branch worklist with
`bench/summarize_partial_completion_plans.py --next-branch-worklist-out`. The
worklist keeps only recommended rows with a concrete follow-up stage, excluding
generic expand or collect-evidence rows that do not yet map to a replay branch.
Each row carries the branch calibration args, replay args, replay phase/order,
stage, gates, and source-plan provenance needed to run guarded terminal-extend
or mate-union follow-ups without rereading the full recommendation TSV. Both
panel runners forward the output path as
`--partial-completion-plan-summary-next-branch-worklist-out`, and they also
forward matching stage, status, and max-replay-order filters. This lets
simulated and real-read panels leave a branch-specific partial-to-full queue
beside their ordinary partial summary and recommendation artifacts.

Current limitations:

- the current graph is directed, not bidirected/canonical;
- unstranded libraries may produce reverse-complement duplicate fragments;
- graph traversal still keeps solid k-mers in memory, but in compact sorted form;
- overflow heuristics still need tuning on larger datasets;
- `--paths` is a coverage-aware greedy sparse baseline; use component-path output for the current transcript-level assembly path.

Multi-k post-assembly defaults to
`--compaction evidence-read-rescue-cover`. This mode retains the supported
residual-cover base, scores long single-k paths with base-unique canonical
25-mers and paired-fragment equivalence classes, applies a local BIC penalty,
and rejects isolated novel-k-mer islands consistent with an unsupported single
substitution. The default 25-marker ceiling is the maximum-recall profile;
`--read-rescue-island-max-novel-kmers 100` selects the more conservative
balanced profile. The selector is reference-free; transcript truth is used
only by the benchmark evaluator.

Read-rescue output then applies an evidence-aware, reference-free near-
containment pass. It votes for ungapped placements with exact 15-mer seeds,
checks both orientations, and permits at most 10 terminal overhang bases. The
default `--read-rescue-output-profile standard` uses 0.99 identity plus only
long singleton sentinels. On the locked 25-case panel it emits 6,341 records
with 4,296/7,200 90%-covered truth transcripts, compared with Trinity's 6,338
records and 4,294 hits on the same panel. The optional `compact` profile uses
0.999 identity without a sentinel union and emits 9,290 records while retaining
4,462 hits. `max-recall` restores long support sentinels and emits 12,710 records
while preserving all 4,470 hits. These profiles expose the recall/cardinality
tradeoff explicitly. The report records the selected profile, the pre-compaction
count, and the number filtered. The optional `compact` profile preserves the
max-recall panel Gene-DE MCC, precision, and recall exactly; Switch AUPRC changes
from 0.90868 to 0.90671. The default `standard` profile reaches Switch MCC
0.84814 versus 0.83359 for `max-recall`, while Gene-DE MCC changes from 0.92681
to 0.92541.

## Intended SOTA-Oriented Architecture

```text
FASTQ
  -> ntCard-like k-mer spectrum estimation
  -> minimizer-bucketed external counting
  -> compact solid-kmer table or succinct compacted de Bruijn graph
  -> unitig/minimizer index
  -> streaming read threading and paired-end bridge collection
  -> component diagnostics
  -> residual-flow component paths
  -> component-level sparse path cover
  -> EM/NNLS abundance pruning
  -> transcripts.fa + graph.gfa + confidence.tsv
```

## Core Research Bets

1. **Graph construction is the main avoidable cost.**
   Trinity/rnaSPAdes-era designs spend heavily on graph construction and graph-local read handling. Modern compacted de Bruijn graph construction and minimizer partitioning should reduce memory pressure.

2. **Transcript output should be sparse.**
   Short reads cannot always identify all isoforms uniquely. A sparse path-cover objective should reduce false isoform inflation and runtime.

3. **Read evidence should be streamed.**
   Reads should be consumed into compact bridge/equivalence evidence, not retained per component.

## Near-Term Implementation Milestones

1. External k-mer counter:
   - implemented: partition k-mers by minimizer hash;
   - implemented: write consecutive same-bucket k-mers as run-compressed records;
   - implemented: recursively split oversized buckets under `--max-bucket-kmers`;
   - implemented: sort/count each bucket and emit solid k-mers;
   - implemented: sorted-chunk merge overflow path with bounded fan-in;
   - next: tune chunk fan-in and split heuristics on larger datasets.

2. Bidirected compact graph:
   - implemented: sorted compact solid-kmer table for directed traversal;
   - implemented: compact outgoing-edge bitset for traversal state;
   - implemented: GFA1 output for emitted directed unitigs;
   - canonical k-mers;
   - oriented unitig traversal;
   - bidirected GFA output for unstranded data.

3. Sparse path inference:
   - implemented: unitig bridge graph;
   - implemented: coverage-aware greedy sparse path cover;
   - implemented: confident endpoint-winner path baseline;
   - implemented: safe unambiguous-edge sparse path cover baseline;
   - implemented: hybrid component-level path cover;
   - next: min-cost-flow or NNLS refinement.

4. Evaluation:
   - simulation with known transcripts;
   - implemented: shared-exon isoform simulation model;
   - BUSCO or conserved ortholog recovery;
   - read remapping;
   - chimeric sequence rate;
   - runtime and peak RSS.

## Latest Smoke Result

On the bundled synthetic smoke dataset generated with 32 transcripts, 5000 paired-end fragments, `k=25`, `min_count=2`, and `--revcomp-right`, the bucket counter produced the same assembly-quality metrics as the memory counter:

- k-mer recall: `0.9605685795100436`
- k-mer precision: `1.0`
- full transcript recall at 90% coverage: `0.96875`
- reverse-complement duplicate contigs: `0`
- GFA links: `9`
- sparse paths: `40` paths from `49` unitigs, with `9` candidate joins and `0` unresolved branch points

The latest path FASTA preserves the same simulated truth metrics as the unitig FASTA on this smoke dataset while reducing output records from `49` to `40` and increasing N50 from `1167` to `1345`.

The benchmark harness recorded `6,430,720` bytes peak RSS, `815,704` temporary bucket bytes, and `10,657` maximum loaded bucket k-mers for the latest normal bucket-counter smoke run on this machine before enabling path output. A coverage-path-enabled matrix run recorded `8,855,552` bytes peak RSS for the normal bucket variant. A flat `u64` bucket stream for the same 510,000 valid k-mers would be about `4,080,000` bytes. A forced chunk-overflow run with `--max-bucket-kmers 100` preserved the same truth metrics, capped loaded bucket size at `100`, and used `8,895,707` temporary bucket bytes. A forced hash-split run under the same cap used `16,574,412` temporary bucket bytes. This is only a smoke test, not a SOTA claim. The current component-solver default uses `min_count=4`; the refreshed smoke run in `work/matrix-default-mincount4-smoke` emits `36` component records with full transcript recall `1.0`, k-mer recall `0.9991202346041056`, k-mer precision `1.0`, contained contig fraction `1.0`, `0` uncontained contigs, and record inflation `1.0`.

## Latest Isoform Stress Result

The shared-exon stress dataset generated with `--model isoform --genes 12 --isoforms-per-gene 3 --exons-per-gene 5` exposes the current path-cover gap. Raw unitig output still has very low k-mer recall, `0.05579178885630499`, because most graph unitigs are below the primary FASTA `--min-len` threshold.

Duplicate-aware bridge threading is now the largest isoform-stress gain. On this dataset MinTx skipped `1819` duplicated unitig k-mers in the bridge index, retained `33684` unique bridge-index k-mers, and produced `2377` path candidate edges. It also records `30000` paired fragments, `18014` distinct pair links, and `2437` graph-compatible pair links for the component solver. Uncapped `--path-mode coverage` now reports `65` sparse paths, path k-mer recall `0.7162023460410557`, precision `0.9412274785624819`, contained path fraction `0.5692307692307692`, and record inflation `1.8055555555555556`. Dynamic `--path-mode adaptive` reports `888` unresolved branch points, effective `max_path_edges` `20`, `67` sparse paths, recall `0.7096774193548387`, precision `0.9428265316061167`, contained path fraction `0.582089552238806`, and record inflation `1.8611111111111112`. Lowering only the path output threshold with `--min-path-len 75` raises adaptive path recall to `0.786217008797654` with precision `0.9236069244681767` and record inflation `2.4722222222222223`. The current high-recall graph-fill baseline, `--path-mode coverage --path-fill-graph --min-path-len 125`, reports `3858` path candidates, `1481` graph-fill candidates, `29` paths, k-mer recall `0.9775659824046921`, precision `0.9947776783049835`, record inflation `0.8055555555555556`, full transcript k-mer recall `1.0`, and mean transcript k-mer coverage `0.9903984343307002`.

The current hybrid component solver default uses `k=25`, `min_count=4`, `--junction-min-bridge-support 3`, the auto long-pair threshold, weak seed-novel edge splitting, coverage-aware weak-end trimming, `10` paths per branchy component, same-component overlap stitching with the length-aware tie-break, `2` unambiguous terminal extension edges per side, up to `8` selected-path crossover recombinations per component, a `0.55` component-relative crossover length floor, support-gated connector walks of up to `2` edges with minimum direct support `5`, junction-prefix tie resolution toward longer component-anchored records, deletion-only junction patching with `80` bp anchors and a `360` bp deletion cap, graph-kmer deletion patching with at least `20` novel graph-supported crossing k-mers, internal-merge patching with a derived `k-1` overlap and at least `100` added suffix bases, bubble-merge patching with `80` bp anchors, `40..360` bp reciprocal gaps, and at least `20` novel graph-supported crossing k-mers, final same-component contained-record filtering with a `4` bp terminal-overhang allowance, and near-duplicate filtering with a `1` mismatch allowance. The `work/sweep-uniform-neardup-junction3/summary.tsv` robustness sweep over seeds `7,11,13,17,19,23` reaches full transcript recall `1.0`, k-mer precision `1.0`, total uncontained contigs `0`, and record inflation `1.0` for both the new default and a direct `junction3` comparison. On skewed-expression isoform stress generated with `--expression-model geometric --expression-dynamic-range 64`, `work/sweep-skew64-terminal-extend/summary.tsv` shows that terminal extension is essential, while `work/sweep-skew64-junction1/summary.tsv` and `work/sweep-skew64-low-support/summary.tsv` show that lowering junction support from `10` to `3` rescues one low-expression prefix without introducing uncontained contigs. The current skewed-expression best is `work/sweep-skew64-low-support/summary.tsv` `bridge1_junction3`: average full transcript recall `0.9907407407407408`, minimum full recall `0.9722222222222222`, k-mer precision `1.0`, total uncontained contigs `0`, and record inflation `1.0` over seeds `7,13,19`; the remaining missed transcript has only about `86` expected fragments and still has full k-mer coverage but incomplete interval reconstruction. The external comparison in `work/compare-seed19-mincount4-external-conda/summary.tsv` confirms the corrected `min_count=4` default on the previously weakest uniform seed: MinTx matches Trinity at full transcript recall `1.0` and k-mer precision `1.0`, while using `6.765s` and `10,522,624` bytes peak RSS versus Trinity's `70.668s` and `660,168,704` bytes.
