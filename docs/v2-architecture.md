# MinTx v2 architecture and completion contract

MinTx v2 is a new engine inside the existing MinTx product and repository. It
is selected with `mintx assemble --engine v2`. The implementation is split
into small workspace crates and is evaluated against established external
assemblers; the previous MinTx engine is not part of the comparison set.

## Data flow

```text
FASTQ sequence + Phred quality
  -> exact canonical u128 k-mers (k <= 63)
  -> hash buckets and bounded external sort/merge
  -> quality-aware exact k-mer spectrum
  -> isolated-substitution correction and two-anchor weak-window mercy
  -> error-load-adaptive solid threshold (3 or 5)
  -> corrected low-k graph proposals and evidence-gated rescue
  -> optional corrected high-k graph and reference-free cross-k completion
  -> bidirected de Bruijn graph
  -> reverse-complement-deduplicated compacted unitigs
  -> 2-bit packed UnitigStore
  -> deterministic sharded unique-k-mer read, fragment, and optional long-read threading
  -> phase-path hyperedges and pair links
  -> safe paths plus phase-constrained path extension
  -> competitive evidence-class EM abundance fit
  -> bounded read/mate terminal completion
  -> reciprocal-unique exact-overlap stitching and canonical deduplication
  -> high / discovery / fragment confidence tiers
```

The Bloom-filter family of methods remains suitable as a counting prefilter,
but the final graph is exact. This keeps false-positive graph edges out of the
path solver and makes every emitted transition auditable.

## Workspace boundaries

- `mintx-io`: streaming FASTA/FASTQ/gzip input, multiline FASTQ support,
  sequence-quality length validation, Phred preservation, and paired-record
  identity validation.
- `mintx-kmer`: canonical 2-bit `u128` k-mers through k=63, rolling quality
  minima, O(1) rolling forward/reverse-complement canonicalization, exact
  external bucket/chunk sort and merge-counting, compact exact membership, and
  optional two-pass spectral correction.
- `mintx-cdbg`: compact bidirected node state, local quality/count edge model,
  reverse-complement edge accounting, cDBG compaction, packed sequence storage,
  and GFA output.
- `mintx-evidence`: compact unique-placement index, oriented read paths,
  retained unitig/read offsets, repeated-placement ambiguity detection,
  hop/base/outer-fragment-bounded unique pair bridges, complete fragment paths,
  long-read paths, and evidence classes.
- `mintx-infer`: safe-path extraction, phase-context branch extension,
  non-exhaustive candidate construction, evidence-class EM, deterministic
  deduplication, and confidence tiers.
- `mintx-v2`: pipeline orchestration, corrected low-k rescue, terminal
  completion, reciprocal overlap stitching, atomic FASTA output, reports, tier
  FASTAs, confidence TSV, and CLI-compatible configuration.

No source from GPL assemblers is copied. Their algorithms are treated as
literature references and reimplemented against MinTx's own data model. The
tracked research inventory and clean-room transfer notes are in
[`assembler-method-research.tsv`](assembler-method-research.tsv).

## Current invariants

1. FASTQ qualities are never discarded before graph construction.
2. Each counter buffers writes to a fixed number of buckets. It releases
   the writers before merging. A bucket larger than `max_bucket_records`
   becomes sorted chunks and is merge-counted exactly.
3. A k-mer and its reverse complement have one graph node. Both oriented graph
   states remain traversable.
4. Traversing an edge marks its reverse-complement edge. Workers look up
   the first 256 steps of up to 4,096 boundary walks at a time. A single
   traversal applies the live edge mask in state and base order, continues
   longer walks and handles cycles. Prefetch limits never truncate a unitig.
5. Graph-path joins must exist in the unitig graph. Branch extension requires
   unique topology or phased read/fragment evidence with a dominance margin.
   Paired bridges additionally require inward-facing offset geometry and a
   bounded estimated outer fragment span. Final sequence-level stitching
   requires an unambiguous overlap at both ends. Any terminal disagreement
   must also pass the spanning-read checks below.
6. Candidate sequences are canonicalized and exactly deduplicated before EM.
7. The primary FASTA and every diagnostic output are deterministic for fixed
   inputs and settings.
8. v2 cannot be promoted or described as superior on simulation alone.

The canonical scanner and substitution correction share a rolling scan
of both strands. A byte lookup encodes bases. An invalid byte resets
both words and the consecutive-base count. The scan selects `u64` for
k ≤ 32 and `u128` for larger valid k, once per sequence. It still emits
`u128` keys and keeps the forward strand on ties. The
[rolling scan evaluation](rolling_scan_2026-12-17.md) compares runtime
and output hashes with the previous implementation.

For k ≤ 32, the placement index retains the first occurrence of each key
in unitig order. A repeated key stays in the table for membership queries
but can never place a read. The next window first checks the adjacent
entry in the direction of the read. A miss uses linear probing with a
short hash tag in the spare bits of the 32-bit slot. Every hit must match
the entire key. Larger k values still use sorted keys and binary search.

To find a unique path between two mates, the search first walks backward
from the target in breadth-first order. It queues at most 32 oriented
unitigs and stores the shortest hop count in each of 128 bins. Collisions
can only lower the bound. The forward search can rule out an extension
only when the reverse walk finished every level up to the remaining hop
budget and the bound exceeds that budget. If the queue fills, longer
paths are still explored. The original cycle, length and ambiguity checks
remain in force. See the
[read placement and pair bridge measurements](read_placement_2026-12-17.md).

Inference canonicalizes and merges candidate paths in place. Sequences
below the minimum length contribute to the exact distinct-sequence count
without retaining their transcript metadata. The EM fit stores compatible
transcript indices in a single vector, with one end offset and weight per
nonempty evidence class. It traverses the same classes and members in the
same order on every iteration, reusing two abundance buffers. The
[inference memory measurements](inference_memory_2026-12-17.md) distinguish
live heap allocations from the peak resident size of the whole process.

The balanced command-line profile uses 256 exact hash buckets for regular
inputs totaling at least 64 MiB when the Unix soft open-file limit is at least
576. Smaller inputs, unknown sizes and lower limits use 64. The report records
the bucket count used. Both choices partition by the same full canonical k-mer
hash and retain the same counts.

Each writer buffers 32 KiB through 256 buckets. For larger bucket counts the
buffer size is 8 MiB divided by the bucket count, with a floor of 8 KiB.
When counting two k values without the read store, a second thread handles
the low-k writer. With at least three threads a reader can decompress and
parse the next batch while both writers run. Each queue holds one batch.
The reader hands off a batch at 256 records or after reaching 1 MiB of
IDs, sequences and qualities. The same records pass through both writers
in input order. Single-thread and read-store runs keep their serial input
paths.

When correction will recount all keys, the first pass consumes each
completed bucket directly. Counts and quality evidence have already been
aggregated for each key within its bucket. The correction model needs
only exact membership, so it stores unsorted 64-bit keys for k up to 32
and 128-bit keys above that. If an adaptive retry is possible, it saves
the keys meeting the retry threshold separately. The final graph still
uses a sorted spectrum with the complete counts.

The final spectrum grows in steps of at least one eighth of its current
length when another bucket does not fit. It releases excess capacity before
sorting. For large spectra, workers partition by the full key around an
order statistic and sort disjoint slices in place. Parallel sorting uses
at most one worker per 131,072 entries, up to the configured thread count.

When both k values are corrected, the low-k graph is compacted before the
primary recount. The report attributes this interval to graph construction
and excludes it from counting. For a full recount, the empty node buffer
can hold the next spectrum if the element sizes and alignments match.
An adaptive retry can also reuse the discarded counts' buffer. If a supplied
buffer holds every bucket without growth and has at most one eighth of the
result length to spare, the counter keeps its capacity for new keys.
The compacted unitigs are scanned once the primary keys are available.
Only the current bounded run of absent keys between two hits is needed.
Multiple proposals for a key keep the highest
quality. Since proposed keys are absent from the primary spectrum, the
sorted entries can be shifted from the end to insert them in place.

During inference, local support queries use a fixed array of up to four
context unitigs and one candidate. Whole-path queries skip directly to
the suffix of the history used by the witness index.
The [spectrum measurements](spectrum_memory_2026-12-17.md) cover both
the Rust allocations and whole-process resource use.

The experimental `--v2-sparse-correction-recount` skips keys already in
the correction model. In this mode the original sorted entries are retained
and merged with the rescued entries for both the primary and low-k graphs.
Without correction, the graph uses the first-pass spectrum directly.

The default `--v2-spectral-correction` pass first corrects only uniquely
supported isolated substitutions. It then recounts low-frequency k-mers only
where the weak window is bounded on both sides by first-pass solid windows.
It does not lower the graph threshold globally. Anchor presence is stored
independently from Phred quality, so an ordinary high-quality observation
cannot masquerade as graph-context evidence. When the corrected-read fraction
is at least 0.20, the first-pass solid set is rebuilt at count 5 and correction
is rerun; otherwise count 3 is retained. The correction, mercy, adaptive-filter,
anchor, exact-set byte, and timing counters are written to the run report.

Correction saves the original window minima before editing a read. When
the read is unchanged, the anchor pass reuses its exact membership hits.
Edited reads and runs with correction thresholds set to zero obtain fresh
hits on the final sequence. The anchor pass converts these hits into a mask
of rescued weak windows, preserving the stronger quality at each position.

For k = 21–32 and tables with at least 65,536 slots, v2 also indexes
three masked projections of each solid key in a bitmap of up to 16 MiB.
Each projection omits one block of positions. A single substitution in
that block preserves the other two blocks on both strands. A negative
lookup rules out all substitutions in the block. Positive lookups still
need an exact key match to supply a vote. The correction index byte count
includes the bitmap.

The [correction scan](correction_votes_2026-12-17.md) tracks overlapping
windows in four rolling bitsets. One counts original hits and three mark
windows that could support an edit in each block. At most 63 windows cover
a base. A candidate can be skipped once its score plus all remaining votes
falls below the required score. A candidate that could still tie a valid
winner must be checked. Edits take effect only after scoring the entire read.

### Sample-specific threshold diagnostics

Add `--v2-threshold-audit thresholds.tsv` to a paired-end v2 assembly to
record candidate thresholds alongside the configured assembly. The audit
uses the existing graph-threading and low-k rescue stages. It needs no
reference assembly or additional input pass.

- **Maximum paired fragment span.** The audit samples one in four oriented
  placements by hash. Both reads must match their complete intervals within
  the same unitig and be in fragment order. The three groups have
  512–1,023, 1,024–2,047, and at least 2,048 bases of available sequence
  after the start of the left read. The audit reports their medians,
  99th and 99.5th percentiles. It uses the two longest adjacent groups
  with at least 1,000 observations each. It recommends the larger-window
  group's 99.5th percentile when both 99.5th percentiles fit within the
  smaller window and their difference is within 10% of the larger-window
  group's estimate. Otherwise it reports the configured
  cutoff as the recommendation. These counts are read pairs, including
  possible duplicates. The estimated change counts only primary pairs
  with a unique bridge and compatible placement under the current
  graph and search limits. It includes spans rejected by the configured
  cutoff. An experiment can replay the recommendation with
  `--v2-max-pair-fragment-bases`.
- **Minimum low-k boundary support.** The audit writes the histogram of
  accumulated pair support before candidates are split into early and
  deferred merges, including the zero-support bin when present. Early
  candidates still pass the existing merge and extension checks. Use
  `--v2-multi-k-boundary-min-pair-support` to compare explicit thresholds
  with balanced's default of 20. An explicit zero defers all candidates.

Compare each candidate threshold independently for expressed transcript
and splice-junction recovery, proper-pair rate, and split-chimera
candidates on held-out libraries before adopting it.

## Remaining algorithmic work before promotion

The current vertical slice implements the complete pipeline, but it is not yet
the promoted production engine. The following refinements are required by the
acceptance contract rather than treated as optional follow-up work:

- replace the current global count/quality rule with a calibrated
  component-local true-k-mer posterior; the implemented two-anchor mercy pass
  is deliberately conservative but is not yet a posterior model;
- generalize the implemented corrected low/high-k rescue from configured
  auxiliary k values to component-adaptive schedules without retaining
  multiple full graphs or re-threading every read;
- preserve coherent bubbles and solve each acyclic component with a sparse
  coverage/phase flow objective;
- extend the implemented graph-path fragment-competitive EM to fresh
  sequence-level remapping and calibrate confidence with held-out fragments;
- add explicit cross-component and split-alignment risk guards before a record
  can enter the high-confidence tier;
- move the final exact spectrum and placement index to disk-backed succinct
  structures if peak-RAM panels show that their vectors dominate.

These gaps correspond to capabilities that are effective in other assembler
families but are not yet equivalent in v2: rnaSPAdes carries sequence across an
iterative multi-k graph and performs paired path extension; its error-correction
and graph-simplification stack is also more mature. RNA-Bloom uses probabilistic
counting and Bloom-filter graph structures to reduce counting/sorting cost.
TransLiG and Trinity/Butterfly solve broader component path-selection problems
than the current residual walk. v2 now has conservative counterparts for
multi-k rescue, whole-fragment phase, EM, and reciprocal stitching, but not a
component-adaptive multi-k schedule, a full exSPAnder-like paired extender, or a
true sparse transcript-flow solver. The 1M comparison below shows that these
are performance-relevant omissions rather than documentation-only differences.

## Real-RNA-first implementation decisions (2026-07-22)

SIRV is now a regression guard, not the optimization target.  Algorithm
changes are admitted on fixed real-RNA-seq panels using expressed and overall
bidirectional-90 recovery, expressed splice-junction recall, split-alignment
chimera rate, fragment explanation, wall time, and peak RSS.

The first complete-fragment witness index stores only evidence paths longer
than the existing five-unitig local phase window.  A prefix trie plus failure
links carries the longest compatible fragment witness through branch
extension in O(total threaded evidence) index construction.  The conservative
single-path pool is built with the old local phase index and is always retained;
whole-path witnesses can only propose component-gated alternatives.  On the
fixed Arabidopsis DRR016127 1M-pair panel, the pre-optimization full index
reduced balanced output from 70,978 to 65,226 records and split-chimera
candidates from 92 to 50, but expressed bidirectional-90 recovery changed from
277 to 276.  It therefore remains opt-in and is not counted as a recall win.
The earlier all-substring trie was rejected immediately because construction
exceeded four minutes and duplicated too much evidence memory.
Restricting the trie to evidence paths longer than the existing local window
reduced the 100k-pair index to 41,685 nodes / 6.8 MB.  On the 1M-pair panel,
this optimized form emitted 64,971 records, preserved overall and expressed
bidirectional-90 recovery exactly at 364 and 277, reduced split-chimera
candidates from 92 to 53, and slightly raised expressed splice recall from
0.25458130 to 0.25463517.  Its measured peak RSS was 2.263 GiB.  This became
part of the balanced profile after the same direction held on the cross-species
real-read panel.

The first accumulated multi-k layer is graph-internal rather than a FASTA
union.  A lower-k spectrum is counted in the same input pass, compacted, and
used only to propose short primary-k runs that are absent from the primary
spectrum but bounded on both sides by primary solid k-mers in one sufficiently
covered, non-branching low-k unitig.  These proposals are inserted before the
single primary graph is built and are marked with anchor evidence.  On the
Arabidopsis 100k-pair pilot, low k=19 proposed 170 primary-k windows across 57
bounded gaps and raised one-direction expressed 90% recovery from 28 to 29,
but expressed bidirectional-90 remained 18 and the chimera count remained 1.
This is safe enough to continue as an opt-in substrate, but it does not yet
satisfy the full-length recall objective; mate-recruited local assembly remains
required.

The [low-k proposal scan](parallel_low_k_2026-12-17.md) partitions
whole unitigs across the configured threads. Each worker shares the
read-only primary membership table and keeps its own pending gap.
The caller scans the first range and collects the others in order.
One global sort and deduplication retains the highest quality for
each proposed key, including keys found in different ranges. Fewer
than 2,048 unitigs use the serial path.

The corrected multi-k rescue layer extends that substrate without taking a
blind FASTA union.  When enabled, the low-k spectrum receives its own
two-anchor correction, the low-k graph is threaded with the original read
pairs, and low-k inference runs before the primary graph is allocated.  The
low-k graph and placement index are then released, so the two compacted graphs
are not retained simultaneously.  A low-k sequence may enter the primary pool
only when every ambiguous transition has direct phase support and it has at
least eight read witnesses or four pair witnesses; exact primary-k duplicates
are discarded.  On the fixed Arabidopsis 1M-pair panel with low k=23, 20,442
supported low-k candidates were considered, 14,453 were exact primary
duplicates, and 5,989 were admitted.  Overall bidirectional-90 recovery rose
from 364 to 399 and TPM>=1 bidirectional-90 recovery from 277 to 309, while
split-chimera candidates fell from 92 to 74.  Expressed splice-junction recall
rose from 0.25458130 to 0.25929996.  Original-read remapping also improved:
mate rate 0.85787600 to 0.87315450, both-mate/fragment explanation 0.81164100
to 0.83663700, and proper-pair rate 0.73122700 to 0.75859100.  The cost was
275.96 seconds and 3.06 GiB peak RSS versus the earlier witness measurement of
132.46 seconds and 2.263 GiB under a different machine-load interval. The later
cross-species checks admitted this layer to the balanced profile, while exact
counting remains the main runtime target.

Candidate abundance fitting now has an optional fragment-competitive pruning
step.  Evidence classes are made from the original threaded reads and pairs;
EM assigns shared fragment responsibility jointly across compatible paths.
Only non-high-tier candidates below normalized abundance 1e-10 are removed,
so unambiguous high-tier unitigs cannot disappear merely because all of their
fragments multi-map.  The integrated run on the same 1M input preserved overall
and expressed bidirectional-90 recovery at 399 and 309, reduced records from
69,840 to 64,886, redundancy from 0.15284937 to 0.13045958, and split-chimera
candidates from 74 to 67.  The integrated 100k run reproduced the no-recall-loss
result and reduced its chimera candidates from one to zero.

The same accepted combination was checked on fixed 20k-pair public biological
RNA-seq subsets from buckwheat (DRR001237), human (DRR001624), Arabidopsis
(DRR016127), and zebrafish (DRR067136).  Relative to the immediately preceding
v2 witness profile, mapped-mate rates changed 0.031425 to 0.041850, 0.106475 to
0.109525, 0.440150 to 0.443150, and 0.198850 to 0.201425 respectively; proper
pair rates for the combined profile were 0.012400, 0.089900, 0.374350, and
0.129300.  Existing same-subset three-run external mapped-mate means were
0.049767/0.082400 (RNA-Bloom/rnaSPAdes) for buckwheat, 0.095100/0.150300 for
human, 0.412300/0.560300 for Arabidopsis, and 0.154000/0.276300 for zebrafish.
Thus the combined v2 profile improves over its predecessor on all four species
and exceeds RNA-Bloom on three, but remains below rnaSPAdes on all four.  These
small subsets are cross-species direction and failure guards, not substitutes
for full-depth reciprocal transcript recovery panels.

The balanced boundary checkpoint uses one ordinary read-consensus round with
single-observation admission, followed by one mate-geometry-validated round.
The ordinary observation still requires up to 50 terminal bases of exact
agreement; paired observations additionally require exact mate k-mers within
the allowed fragment span. The original sequence is kept when cumulative
growth exceeds 100 bases or 25% of the pre-paired length. A single round
checks this bound before allocating the extended sequence. Multiple rounds
save the original sequence and confidence on the first change and restore
both if the final result exceeds either limit. In the original 1M experiment,
bounded extension raised overall/expressed bidirectional-90 recovery from 399/309 to 569/450,
both-mate explanation from 0.833396 to 0.876344, proper-pair rate from 0.754406
to 0.808805, and expressed splice recall from 0.258675 to 0.295153.  Redundancy
fell from 0.130460 to 0.086025.  Conservative split-chimera candidates rose from
67 to 78, so the setting is a balanced-profile recall gain rather than a solved
chimera problem.  It took 295.26 seconds and 2.93 decimal GB peak RSS.

The boundary setting improved mapped-mate rates on every fixed 20k-pair
cross-species holdout: buckwheat 0.041850 to 0.045225, human 0.109525 to
0.116225, Arabidopsis 0.443150 to 0.478600, and zebrafish 0.201425 to 0.236725.
Human GENCODE-v50 expressed reciprocal-90 recovery rose from seven to eight;
RNA-Bloom recovered six and rnaSPAdes nine on that low-depth subset.

The reciprocal-overlap layer joins supported fragments using exact suffix
and prefix matches. The main balanced search scans all starts of 100–1,000 base
overlaps on both strands. Each parent must contribute at least 100 novel
bases. Canonical duplicates count once. Nested partners spelling the same
extension use the longest matching witness. Distinct alternatives at either
end and unresolved repetitive anchors veto a join. Both parents must have
no unsupported ambiguous transitions. With a positive pair threshold and
paired input, each needs pair, long-read or sufficient read support and at
least one must meet the pair threshold. These are parent-level checks.
They cannot prove that one physical fragment spans the overlap.

Both overlap searches first test three bits of a single 64-bit word
selected by the rolling hash. A missing bit rules out the prefix. A hit
still requires a search of the sorted full hashes and a sequence check.
The bit array uses half as many words as the prefix count rounded up to
a power of two, with a minimum of one word.

With paired short reads, the balanced CLI also checks 20–99 consecutive
matching bases between ordinary parents. Each must contribute at least 100
novel bases by default. Both need read support, at least four pairs,
the discovery pair minimum and no unsupported or non-dominant transitions.
Existing matches, unresolved choices and terminal conflicts in the main
search veto the affected ends. The second search checks reciprocity
only for eligible sources, keeping weak partners in the prefix index
so that they can still block an ambiguous join.

For an exact short overlap, several partners can begin at the same
offset and differ only in how far their sequences extend. The
[paired prefix check](paired_prefixes_2026-12-17.md) sorts them by
length and requires each sequence to be an exact prefix of the next.
Every partner must choose the same source and overlap in reverse.
A weak parent, a different offset, a divergent continuation or a
terminal disagreement blocks this group. The longest partner then
enters the same flank validation as any other short overlap. Prefix
groups use only unclaimed markers. A pair that has an inward hit on
an existing flank or casts a base vote cannot support a prefix group.
This rule does not apply to the main search or to base corrections.

When just the last base of the left parent disagrees after this match,
the search can clip that base and use the right parent's continuation.
It also checks the clipped suffixes of skipped sources for competing
partners at either end. A shorter source that is an exact suffix of the
chosen source, including its last base, gives the same continuation if
it matches the same right parent at the same offset. Every other
competing placement still blocks the repair.

In addition to the flank evidence below, reads must support the
disputed base. Normally at least three distinct combinations
of mate, strand and offset must span the preceding k bases and the first
k bases of the continuation. Agreement must outnumber opposition by at
least three to one. Stricter configured thresholds still apply. An
overlap shorter than k uses the left flank to complete the preceding
k-mer. The disputed base counts toward fragment span and cannot serve
as a flank anchor. Existing markers and pair placements take priority.

There is one exception to the base vote thresholds for short repairs.
It requires terminal support and dominance settings of 1 and a first-cycle
noise signal on exactly one mate, estimated during the paired terminal
pass described below. The sole opposing vote must be the first sequenced
base of that mate in reverse orientation. The entire read (at least 2k
bases) must match the original left end. A forward read from the other
mate must match the right parent in full, starting in the overlap with
at least k bases before the disputed position and at least 2k from it
onward. Pairs used to link the flanks cannot supply either of these
votes. Both flank placements remain mandatory. See the
[short overlap evaluation](first_cycle_bridges_2026-12-17.md).

The same input scan used for disputed bases checks pairs on the two
novel flanks. Each mate must match at least two non-overlapping k-mers
outside the shared sequence, in a consistent inward placement. Repeated
markers and palindromes cannot establish a placement. The fragment span
includes the overlap and cannot exceed the configured limit. At least
two pairs must support the join, with different outer positions on each
flank. Stricter mate, terminal and discovery support minima still apply.
The join preserves its parents. Even correctly placed pairs provide
limited evidence about splice choices far from the overlap.

This search requires paired terminal extension, competitive pruning, a
positive discovery pair threshold, k ≥ 20 and a novel flank minimum of
at least 2k. It skips long-read inputs and reverse-complemented left
libraries. Specifying `--v2-overlap-stitch-min-overlap` explicitly
(`--overlap-stitch-min-overlap` in the standalone CLI) applies that
minimum to all joins. In particular, setting it to 100 restores the prior
balanced search. Existing library entrypoints keep their overlap limits.
Use `run_with_options` with `RunOptions::paired_bridges` to opt in.
When enabled, the report adds `paired_bridge_min_overlap` and
`paired_bridge_supported` (exact and repaired short joins combined,
before final sequence deduplication).
The [paired bridge evaluation](paired_bridges_2026-12-17.md) reports
recovery, split alignments, redundancy and the cost of the second search.
The [terminal disagreement evaluation](short_repairs_2026-12-17.md)
isolates the additional effect of repairing short overlaps.

During the first paired terminal pass, stitchable paths with dominant
transitions and at least two supporting pairs can also query the sequence
one base and up to k − 1 bases inside each end. The extension and overlap
limits must leave room for k new bases. The queries share one read scan
but use separate counters. Each proposed base requires two consistent
paired observations and a threefold lead over the next base. Stricter
configured thresholds still apply. Conflicting corrections veto the edit.

A proposal may change one base within that interval and must extend at
least k bases beyond the original end. The original records must agree on
the full minimum overlap before the changed position. The whole proposal
must match the other parent exactly. Only one end of a join may use a
correction. The original parent sequences and paths are retained.

The one-base inset can also repair an end added by read extension, even
without a second transcript to join. This requires short paired reads
only, competitive pruning, a positive discovery pair threshold, read
support and at least four supporting pairs on the path. The original
terminal base must have just one read vote at the natural end of the
extension, and just one inset vote ending there. Direct paired evidence
for extension on either end or repairs qualifying on both ends vetoes
replacement. The consensus rule requires at least two other pairs to
agree on a different base and the next k bases. Their usable spans must
differ, with no conflicting votes through those k bases. Stricter
configured support and dominance thresholds apply.

With k ≥ 20, ordinary paired orientation, minimum support 1 and dominance
1, the same scan also tests FASTQ observations individually. Each mate's
central 2k bases must have exactly one contiguous placement within the
allowed fragment span. The inferred spans must be distinct. Ambiguous
placements within a pair, missing qualities, clipped overhangs and
ambiguous bases disqualify this route. Every continuing overhang must
have Phred scores of at least 20 throughout.

The first cycle of a read can be unreliable even with high reported
quality. The [first-cycle check](first_cycle_2026-12-17.md) measures
disagreement separately for R1 and R2 using the same paired pass. Each
control has one observation ending at the disputed base and two others
that agree there and continue for at least k more bases. The continuing
overhangs differ in length. Each distinct inward-facing k-mer counts
once per mate. With at least 64 controls and disagreement at more than
half of them, the first cycle of that mate is flagged for this assembly.

- With one continuing pair, the proposed base needs a score of at least
  30 and a lead of at least 5 over the read ending at the disputed base.
  If the latter's first cycle is flagged, a score of at least 30 that
  matches or exceeds the original score suffices.
- With two continuing pairs, their overhangs must differ in length.
  The shorter must exceed k/3 bases and agree with the longer through
  its penultimate base. If both the stopping and shorter observations
  have flagged first cycles, the minimum can fall to five bases when
  the longer observation meets the same quality test as a lone
  continuing pair. Agreement through the penultimate base still applies.

The longer observation can add at most a quarter of the parent length
before trimming. Discard its two outermost bases to protect subsequent
exact overlaps, then require at least k new bases. If the consensus rule
also succeeds, prefer the longer repair only when it includes the entire
confirmed prefix. The paired extension count includes the actual growth.
Identical copies of the displaced sequence, including reverse complements,
are excluded during overlap deduplication. The
[terminal repair evaluation](terminal_witnesses_2026-12-17.md) details
the gains and the allocation measurements for ordinary extensions.

If the only inward observation is a stop from the uniquely flagged
mate, the same scan can use [overlapping pairs](overlapping_ends_2026-12-17.md)
that point out of the assembled sequence. Their marker is the k-mer
immediately inside the singleton, in the opposite orientation. A
marker shared by indexed ends or repeated within a fragment is
ineligible. Another read-supported path with the original terminal
k-mer also blocks this correction. These observations do not enter
the inward consensus or the first-cycle estimate.

Each pair must overlap exactly by at least 2k bases in one placement
within the fragment limit, with both mates contributing unique sequence.
The overhang must have Phred scores of at least 20 throughout. The
replacement base must reach 30 and match or exceed the original quality.
Require distinct read starts and fragment spans, agreement throughout
the shared sequence, and at least one mate overlap covering the edit.
Use only the shortest confirmed overhang, subject to the same quarter-length
bound and two-base trim as above.

If only the last base disagrees, the exact suffix before that base can
also nominate a join. Ordinarily, each end needs just one such partner
and no competing exact match, paired correction or unresolved repetitive bucket.
Both parents need read support, at least four pairs, the discovery pair
minimum, and zero non-dominant or unsupported transitions. This check
requires paired terminal extension, competitive pruning and a positive
discovery pair threshold.

The main search also checks for a longer repair that contains a shorter
exact continuation. The end needing correction must still be free. All
its potential partners (at most 32) must meet the support checks and spell
the same sequence from the disputed base onward. Each partner must have
just one disputed partner and an unambiguous exact continuation toward
a third ordinary parent. The repair must include that entire continuation
and add at least the minimum novel flank beyond it (100 bases by default).
The longest overlap represents the group at one vote site. Existing exact
choices and blocked ends are preserved. See the
[overlap evaluation](nested_overlaps_2026-12-17.md).

For these candidates a separate paired read scan checks the k-mer just
before the disagreement and the next k bases from the continuous parent.
The longer repairs share this scan and can only use markers left unclaimed
by earlier checks. Palindromes and markers shared within a group of sites
at the same priority are excluded.
Each input pair can vote once per site. Conflicting observations within
a pair are discarded. At least three different combinations of mate,
orientation and offset must span all 2k bases. The configured support
minimum also applies to spanning pairs. For the disputed base alone, all
informative votes, including shorter matches, must favor the proposed base
by at least three to one or the configured dominance if stricter. This
local check cannot resolve distant combinations of splice choices.

Paired competitive pruning also screens non-high primary records when
discovery support thresholds are enabled. Paths with an unsupported fork
and fewer read plus pair observations than non-dominant transitions stay
in the tier outputs. Long-read support exempts a path from these screens.

When the discovery pair threshold is positive, the final primary selection
also checks paths with both unsupported and non-dominant transitions.
It counts each as a risk factor, so a transition with both flags counts
twice. If the sum exceeds read plus pair support, both terminal k-mers
must have stronger alternatives to exclude the path. Each alternative
must have the same inward-facing end, more paired support, at least two
pairs, the configured pair minimum and no unsupported transitions. The
test skips paths shorter than 2k and paths with indistinguishable ends.
If any one stronger alternative has both ends, the records may instead
represent different internal splice choices. The end test keeps both in
that case. The end pair is unordered to cover either strand.

For paths with at least as many observations as risk factors, the end
test requires at least two non-dominant transitions and an unsupported
fork. No eligible alternative may share both ends, even at lower support.
At each end, a unique winner by pair count must beat the candidate, match
at least 2k bases inward and continue at least k bases from the first
difference. The two matching stretches must leave an internal gap. The
test keeps the candidate if the winners themselves share any exact 2k
block when oriented to match the candidate. Small sequence differences
can interrupt both terminal matches within the same transcript.

The same paired mode separately checks unsupported paths for crossovers
at a junction or across one shared unitig of length at most 2k. For
example, fragments leaving A-B must always continue to a different exit
than C, and those entering B-C must always arrive from somewhere other
than A. Each side must have a single observed alternative with enough
pairs to meet both discovery thresholds and a minimum of two. Any read
supporting A-B-C or a pair link between A and C, even an ambiguous link,
vetoes that local exclusion. The check skips repeated unitigs within a
window, inspects both strands and counts each evidence class's pairs at
most once per direction and context.

For paths with at least two unsupported ambiguous transitions, the
[arm check](unsupported_arms_2026-12-17.md) also examines a fork where
only one side branches. If X has a single exit to B and is at least 2k
long, the check requires no observed X-B transition and a single other
entry to B supported by enough pairs to meet both discovery thresholds
and a minimum of two. That pair count must also exceed the candidate's
combined read and pair support. A mate link from X to B or any later
unitig on this path protects the arm, including ambiguous links. The
reverse direction uses the same test.

For a shorter X between two forks A and B, the junction k-mers overlap.
Both A-X and X-B must be unobserved, with X having one entry and one
exit. Both competing connections must meet the pair floor and at least
one must beat the candidate's combined support. A mate link between A
and B or from X to either side of the path vetoes this exclusion.

When ambiguous pair links are recorded, the [weak crossover
check](weak_crossovers_2026-12-17.md) also considers paths with at least
two non-dominant transitions, even if both transitions have support.
For A-X-B, X must have one entry and one exit, span at most 2k + 1
bases, and leave at least 4k graph bases on each side. Both edges must
occur exactly once in the same single evidence class, with one to three
pairs and no independent single-read or long-read support. A mate link
across either edge, even an ambiguous link, protects the path.

A must have exactly one other exit D and B exactly one other entry E.
Let S be the maximum of eight and both discovery thresholds. Count
paired fragments on A-D and E-B separately. Either of these tests
can establish competition.

- For one or two pairs through X, both alternatives have at least S pairs.
- For one to three pairs through X, one alternative has at least S pairs.
  The other has at least half of S rounded up, at least twice the count
  through X and at least the configured discovery pair minimum. At least
  one alternative must occur on [two distinct paired paths](competing_paths_2026-12-17.md).
  Repeats within a class, reverse views of the same path and classes
  without paired support do not count toward this requirement.

Skip shared arms, alternatives already on the path and
adjacent bubbles where A and E share a start or D and B share an end.
Only exclude a path if graph traversal proves D cannot reach E. If
the forward search exceeds 64 states, try the reverse strand from E.
If neither search resolves connectivity, keep the path.

The [foldback check](foldbacks_2026-12-17.md) uses the same paired
mode with ambiguous links recorded. It examines candidates with a
non-dominant transition when the path revisits a unitig in the opposite
orientation. Starting at the innermost opposite pair, the two arms must
mirror each other for at least 4k bases and a quarter of the final
sequence per arm. Each unitig contributes its length less k. The turn
must fit the bridge hop and internal base limits, and its internal base
count plus k must fit the fragment length limit.

Keep the candidate if a mate link connects the two arms or their outer
flanks, including ambiguous links. A read, paired path or long read that
visits the innermost unitig in both orientations also protects it.
The entire original graph sequence must still occur in the final
sequence for exclusion. High-tier and long-read-supported candidates
remain exempt.

These final checks only change the primary FASTA. All original candidates
remain available in the all-tier FASTA, and the confidence table, tier
files and graph are unchanged.

The [December 2026 comparison](terminal_2026-12-16.md) records recovery,
split alignments, lost junctions and repeated timings. On the 1M input,
expressed bidirectional-90 recovery rose from 465 to 470. On the 3M input
it stayed at 1,494 after preserving alternative paths with shared ends.
The [read-end repair evaluation](terminal_repair_2026-12-17.md) raised
these counts to 472 and 1,498 with unchanged split candidate sets.
The same comparison covers the end index. A byte at each initial hash
slot marks the high three hash bits seen there before linear probing.
An absent bit rules out the key. A present bit still requires an exact
lookup. Adjacent offsets delimit the hits for each key.

In the original 1M boundary experiment, 393 unique stitched
sequences were proposed, 392 were novel relative to the canonical output, and
659 reverse-complement duplicates were removed. Relative to the boundary-only
profile, overall/expressed bidirectional-90 recovery rose from 569/450 to
575/455, conservative split-chimera candidates fell from 78 to 77, redundancy
fell from 0.086025 to 0.071416, and expressed splice recall rose from 0.295153
to 0.305592. Both-mate and proper-pair rates were effectively unchanged at
0.876243 and 0.808921. The stitch itself took 0.22 seconds.

Two tempting broader changes were rejected on the same biological panel.
Three ordinary terminal rounds raised expressed recovery only from 455 to 457
and improved both/proper mapping, but reduced overall recovery from 575 to 574,
raised split-chimera candidates from 77 to 88, and increased wall time from
299.98 to 364.66 seconds. Removing every exactly contained record reduced the
FASTA by 4,781 records but lost one overall and one expressed reciprocal-90
call and worsened the chimera rate. Neither is part of `--v2-balanced`.

Changing only the primary k also failed on the fixed 100k biological pilot.
Balanced k=27 recovered 33 overall and 30 TPM>=1 reciprocal-90 transcripts;
k=41 recovered 30/27 and k=55 recovered 32/29, with lower both-mate and proper-
pair rates at both larger k values. The k=55 recovery set nevertheless contained
three expressed transcripts absent from k=27, giving a 36/33 theoretical union.
This motivated the implemented `--v2-adaptive-high-k 55` layer. It counts k=55
from the already corrected reads in the primary correction pass, builds and
releases a separate high-k graph, and admits only two reference-free classes:
(1) a pair-supported bridge whose primary-k surface is at least 85% represented,
which adds at least 50 new high-k contexts and has at most one unsupported
transition; or (2) a high-confidence bounded same-end terminal swap. Compact
Bloom filters are used only for surface/context membership; graph counting and
the final sequence set remain exact.

On the 1M panel the optional layer admitted 2,490 sequences and changed
overall/expressed reciprocal-90 recovery from 575/455 to 578/457, with no lost
recovered targets and no increase in split-chimera count (77 in both outputs).
Expressed splice recall rose from 0.305592 to 0.306422, both-mate explanation
from 0.876243 to 0.878921, and proper-pair rate from 0.808921 to 0.814425.
It also increased wall time from the then-current 287.74-second balanced baseline
to 403.65 seconds, so it remains an
explicit maximum-recall experiment rather than part of `--v2-balanced`.
Component-BFS targeting retained only one of the three added overall targets
and was even slower (450.58 seconds); merging an uncorrected high-k spectrum
added no recovery. Both targeting variants were rejected. The result supports
component-adaptive local high-k construction, not replacing the default k or
appending an entire high-k FASTA.
Reciprocal-best exact overlap was also screened: it did not raise recovery at
100k and produced exactly the current reciprocal-unique FASTA at 1M.

For k<=28, exact observations now pack the k-mer and evidence byte into one
8-byte record rather than a 9-byte record. This preserves the assembly sequence
set and reduced exact-count temporary data from about 5.54 GB to 4.93 GB on the
1M run. For k<=24, files removed at the end of counting use seven-byte records;
`--keep-temps` retains the original eight-byte format. On the fixed 1M panel,
this cut raw temporary writes from 4.93 GB to 4.61 GB and the sampled peak disk
allocation from 2.64 GB to 2.48 GB, with byte-identical assembly outputs.

A fixed-width LSD radix sort prototype preserved the FASTA but raised
peak RSS from 3.10 to 3.25 GB for only a small count-time change, so it was
rejected in favor of the lower-memory comparison sort. Coverage-dominant
fallback is also now honored by multi-variant path
search (it was previously ignored there), but stays disabled in balanced because
the tested coverage settings changed composition without improving reciprocal
recovery.

The exact primary spectrum, uncompacted bidirected graph, and placement index
previously remained live after their final algorithmic use because report
fields were read near pipeline shutdown. Their scalar statistics are now
captured immediately, the spectrum and DBG are released after unitig
construction, and the placement table is released after read threading. On the
1M panel the assembly SHA-256 and report counts remained identical; maximum RSS
fell from 3.1007 to 3.0244 decimal GB and wall time from 299.98 to 287.74
seconds. This lifetime change does not alter graph, evidence, or selection
semantics.

Graph construction now also consumes the exact-count entry vector. On targets
where `KmerCount` and graph `Node` have the same allocation layout, each entry
is converted in place; other targets fall back to the ordinary allocating
conversion. This removes the temporary overlap of roughly 10.95 million
32-byte count and node records. On the same 1M input the FASTA remained
byte-identical and maximum RSS fell from 3.0244 to 2.8750 decimal GB. The
measured wall time was 292.35 seconds versus 287.74 seconds in the preceding
run; graph time itself changed from 82.19 to 81.95 seconds, while the observed
wall difference came from count-phase run-to-run variation.

The accepted cross-k boundary integration admits path-validated low-k rescue
candidates before terminal completion only when their accumulated pair support
is at least 20. Weaker rescue candidates retain the previous post-boundary
merge order. Extending every rescue candidate raised overall/expressed
reciprocal-90 recovery to 579/459 but also raised split-chimera candidates from
77 to 81. The pair gate instead reached 582/462 with 77 chimeras, splice
precision 0.74170146, expressed splice recall 0.30577551, both-mate explanation
0.88009500, proper-pair rate 0.82061800, and redundancy 0.06758257. It emitted
66,674 records, took 293.83 seconds, and peaked at 2.9794 decimal GB. A 100k
screen kept zero chimeras and slightly improved mate/proper-pair mapping. The
report records the configured threshold plus boundary candidate and accepted
counts; balanced uses 20, while zero preserves post-boundary-only rescue.

Those development-screen splice/chimera values were produced by schema-v2.
The same retained assembly's corrected schema-v4 values appear in the primary
panel table below; the rejected historical variants have not been reevaluated.

Two subsequent chimera probes were rejected. Restricting removal to exactly
contained records with unsupported joins selected 26 records but none of the
77 chimeras. Splitting every candidate at unsupported ambiguous transitions
reduced 100k reciprocal-90 recovery from 33/22 to 32/21, introduced one chimera,
and increased output from 9,407 to 9,628 records. Neither behavior remains in
the implementation.

The human DRR001624 subset was also aligned against GENCODE v50 rather than
judged by read remapping alone.  Among 6,883 transcripts with Salmon TPM>=1,
the pre-boundary v2 profile recovered 10 at at least 90% reference coverage and seven
at reciprocal 90% coverage.  RNA-Bloom recovered eight and six; rnaSPAdes
recovered 14 and nine.  The subset contains only 20,000 read pairs, so these
small absolute counts are a cross-species structural check, not a stable ranking
of full-depth human transcriptome recall.

The earlier unbounded repeated terminal extension was explicitly rejected.
Three mate-geometry-gated rounds reduced overall/expressed bidirectional-90
recovery from 22/20 to 21/19 by extending the short chloroplast transcript
ATCG00820.1 from 252 to 435 bp.  Preserving every intermediate parent avoided
the recall loss but raised 100k redundancy above 50%.  The implemented bounded
selector instead keeps only one final hypothesis and restores the original on
excessive relative growth.  One round is used by `--v2-balanced`; additional
rounds remain diagnostic.

The current option named `component_flow` is a bounded residual-coverage walk
plus independent candidate risk gate.  It is not the required joint
phase-preserving path/abundance flow solver and must not be described as one.
An experimental `joint_path_cover` layer now performs a deterministic weighted
set cover over multi-unitig fragment classes not explained by the conservative
baseline.  It charges each branch-specific evidence class once across competing
alternatives and always preserves the baseline.  This is a real joint selector,
but it is not promoted: on the 100k real-RNA pilot, unique-support thresholds
of both two and one reduced overall/expressed bidirectional-90 recovery from
23/21 to 21/19, despite reducing records from 9,207 to 7,951 and keeping zero
chimera candidates.  The failure shows that local fragment set cover is too
aggressive when different low-expression isoforms share all observed fragment
windows.  The abundance EM guard is retained because it achieved sparsity
without that recall loss; future flow work must model shared-exon abundance
rather than treating an explained fragment class as exhausted.

## Acceptance evidence

Promotion requires all four evidence classes below. The gate runner is
`bench/validate_v2_acceptance.py` and intentionally fails when a class is
missing.

### Synthetic transcriptomes

Panels cover shared-exon isoforms, paralogs, repeats, expression ranges,
degradation, low depth, and sequencing-error gradients. Required metrics are
full and partial/full recall, k-mer recall/precision, uncontained or chimeric
record rate, record/base inflation, wall time, peak RSS, and temporary disk.

### Spike-ins

SIRV or Sequins reads are evaluated with `bench/evaluate_spike_in.py`. Required
metrics are transcript recovery, assembly-record precision, cross-gene split
chimera rate, and rank agreement between known concentration and Salmon
abundance after assembly-to-spike assignment.

### Real paired RNA-seq

The real runner compares `mintx-v2` with rnaSPAdes and RNA-Bloom; TransLiG and
Trinity can be added when available. Tool-neutral metrics include:

- annotation and TPM>=1 transcript recovery;
- reciprocal-coverage recovery to penalize fused records;
- read, both-mate, SAM proper-pair, and fragment-explanation rates;
- annotated and expressed splice-junction precision/recall from genome spliced
  alignments;
- conservative, strict, and ultra split-alignment chimera rates;
- redundancy, longest-per-gene statistics, and BUSCO completeness;
- wall time, peak RSS, peak work-directory bytes, retained output bytes, and
  file counts.

### Reproducibility and quantification

Public biological samples use deterministic paired bootstraps. The abundance
panel measures Salmon mapping, transcript-abundance rank Spearman, top-decile
overlap, reference-TPM coverage, bootstrap standard deviation, and
between-sample variation. Replicated-condition panels continue to require
Gene-DE MCC, isoform-switch AUPRC, and DTU reproducibility.

## Promotion thresholds

Against each selected external assembler, v2 may not regress recall, precision,
proper-pair explanation, splice-junction quality, BUSCO, or abundance stability
beyond the small tolerances encoded in the validator. Chimera rates have upper
guards. The aspirational resource targets are at most 75% of external wall
time and 60% of external peak RAM. Synthetic, spike-in, real-RNA-seq, and
abundance gates must all pass; a missing value is a failure, not a skipped
check.

The stronger product claim—substantially better than established assemblers—is
made only after the same panels place v2 on a non-dominated recall/chimera/RAM/
time frontier against every external baseline.

## Current measured status (2026-07-27)

The fixed primary panel is 1,000,000 paired reads from Arabidopsis DRR016127.
All five assemblies below were reevaluated by schema-v4
`evaluate_real_rnaseq_assemblies.py` with the same read hashes, TAIR10 cDNA and
genome, Ensembl Plants release-63 GFF3, and the sample-specific Salmon TPM>=1
set (19,691 transcripts).  This table intentionally excludes the previous
MinTx engine.

| assembly | records | ref bi90 | expr bi90 | chimera count / rate | splice precision | expressed splice recall | both mates | proper pairs | wall s | peak RSS GB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MinTx v2 balanced latest | 66,674 | 582 | 462 | 68 / 0.001020 | 0.9757 | 0.3680 | 0.8801 | 0.8206 | 293.83 | 2.98 |
| RNA-Bloom 2.0.1 | 15,074 | 599 | 466 | 2 / 0.000133 | 0.9850 | 0.3036 | 0.8648 | 0.8411 | 88.05 | 4.71 |
| rnaSPAdes 4.3.0 | 26,679 | 776 | 610 | 4 / 0.000150 | 0.9837 | 0.4268 | 0.9146 | 0.8866 | 69.03 | 3.05 |
| TransLiG 1.3 | 8,479 | 595 | 464 | 50 / 0.005897 | 0.9847 | 0.2535 | 0.8284 | 0.8015 | 655.84 | 2.47 |
| Trinity 2.15.2 | 21,180 | 755 | 593 | 26 / 0.001228 | 0.9788 | 0.3880 | 0.9025 | 0.8732 | 14,997.84 | 1.92 |

The 2026-10-13 reevaluation uses bidirectional splice orientation (`-u b`) and
a matching `splice:hq` index. Fresh schema-v4 genome alignments are combined
with the closed cDNA and paired-remapping stages on the same assembly bytes;
stage functions, actual arguments, executable bytes, and input hashes were
verified unchanged. The wall/RSS columns retain the original July measurements.
Forward-only alignment had penalized canonical reverse-complemented records,
and the old index overrode the requested minimizer window. See the
[implementation record](sota_recovery_fixes_2026-10-13.md) for stage provenance.

`records` is the number of emitted assembly sequences. `ref bi90` counts
annotated transcripts for which both reference coverage and assembly-record
coverage are at least 90%; `expr bi90` applies the same reciprocal criterion
only to sample transcripts with TPM>=1. `chimera count / rate` is the number
and fraction of assembly records with a conservative multi-locus split-genome
alignment. `splice precision` is the annotated fraction of assembled splice
junctions, while `expressed splice recall` is the recovered fraction of
annotated junctions belonging to TPM>=1 transcripts. `both mates` requires both
reads of a pair to align to the assembly; `proper pairs` additionally requires
the aligner to mark proper paired geometry. Wall time is end-to-end assembly
time, and peak RSS is the maximum resident memory in decimal GB.

The accepted v2 combination is a real improvement over its preceding balanced
profile: expressed reciprocal-90 recovery rose from 309 to 462, both-mate
explanation from 0.833396 to 0.880095, proper-pair rate from 0.754406 to
0.820618, and redundancy fell from 0.130460 to 0.067583. It is close to
RNA-Bloom and TransLiG in expressed reciprocal recovery while exceeding both
in expressed splice recall and both-mate explanation. MinTx is faster than
TransLiG and Trinity and uses less peak RAM than RNA-Bloom and rnaSPAdes, but
Trinity has the lowest measured peak RAM and ranks second behind rnaSPAdes in
reciprocal recovery and pair mapping. rnaSPAdes leads the six higher-is-better
recovery, splice, and pair fields and is fastest; RNA-Bloom has the lowest
split-chimera rate. The stronger performance claim is not met.

Resource measurements are machine- and dataset-dependent. Trinity's wall time
sums the original and checkpoint-resumed active run segments after the bundled
macOS ParaFly execution ran serially; the resumed phase used an eight-worker
ParaFly-compatible executor. Its peak RSS is the maximum measured across an
equivalent preprocessing run and the resumed assembly segment.

The second real-data panel is the complete 1,753,545-pair biological RNA-seq
run E-MTAB-5522/ERR1898120 (75 bp paired end), containing SIRV E0 and ERCC
spike-ins. Reads, reference FASTAs, annotations, and concentration truth are
checksum-pinned by `prepare_public_spike_in.py`. The structural denominator is
the 69 equimolar SIRV isoforms; ERCC is used for abundance rank agreement.

| assembly | SIRV recall | spike precision | spike-associated chimera | ERCC Spearman | wall s | peak RSS GiB |
|---|---:|---:|---:|---:|---:|---:|
| MinTx v2 current native | 0.4638 | 0.7500 | 0.0401 | 0.8561 | 108.49 | 1.742 |
| RNA-Bloom 2.0.1 | 0.5507 | 0.5207 | 0.0909 | 0.8495 | 150.16 | 6.457 |
| rnaSPAdes 4.3.0 | 0.3188 | 0.3333 | 0.1111 | 0.8499 | 73.99 | 3.095 |

This confirms the RAM, precision, and chimera advantages on actual spike-in
RNA-seq. v2 is now 27.8% faster than RNA-Bloom but remains 46.6% slower than
rnaSPAdes, and its SIRV recall remains below RNA-Bloom. The current FASTA is
byte-identical to the pre-optimization assembly. The speedup comes from
deterministic evidence shards (128.8 s to 20.3 s) and replacing an accidental
quadratic unused-unitig scan with an O(N) bitmap (path extension 45.3 s to
0.259 s). An unguarded four-path branch enumeration raises recall to 0.5942 but
also raises spike-associated chimera to 0.1274, so it is a diagnostic upper
bound rather than a promotable profile.

The final 1M profile uses k=27, minimum length 100, 16-hop fragment bridges,
and eight workers. Its standardized quality metrics below remain valid because
the optimized parallel implementation emits the same FASTA. The same defaults
now take 13.51 s and 384 MB peak RSS on the fixed 100k-pair pilot. On the
24-transcript high-error synthetic panel, adaptive solid selection activates
count 5 and exactly reproduces the manual best FASTA: single-record 90% recall
0.625, full-transcript k-mer recall 0.9583, k-mer precision 0.9862, and path
chimera rate 0.1481.

Candidate filtering is not the main recovery bottleneck. The earlier unfiltered
60,021-candidate diagnostic raised ref90 only from 409 to 410 while increasing
chimera candidates from 21 to 40; its aggregate k-mer surface could cover 590
references at 90%, showing that path organization was the limiting layer.
Generic overlap compaction, weaker phase dominance, longer phase context,
coverage fallback, observed-edge pruning, raw count-2 admission, and blind
post-hoc multi-k unions did not help. The later reciprocal-only overlap rule and
graph-internal corrected low-k rescue are the safe subsets now retained. The
next algorithmic requirement is a true phase-preserving component flow solver,
component-adaptive multi-k refinement, and stronger paired path extension—not
broader unfiltered output admission.

Promotion remains blocked on replicated-condition reproducibility and the
external recovery/runtime gap shown above. The real spike-in abundance panel is
now implemented and mandatory in the validator.
