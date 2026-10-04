# Experimental two-sided graph repair

Evidence under `work/` or machine-absolute paths is stored locally/on QNAP and is excluded from Git. Original receipts are not bundled on GitHub; see [evidence locations and current status](sota_publication_status_2026-10-04.md).

The v2 local repair module repairs short missing connections between existing
primary-graph components. It queries immutable raw read pairs, constructs a
bounded local graph, and inserts certified bridge unitigs before placement,
read threading, and inference. The bridge is part of the graph and GFA output;
it is not appended to the final FASTA as an independent transcript.

This is an opt-in experiment. The implementation has passed small fixtures;
it has not yet demonstrated recovery, chimera, or resource improvements on an
independent RNA panel.

## Region and evidence selection

Each oriented terminal contributes its unique nonbranching upstream context.
The final `2 * primary_k` bases must thread completely through unique k-mer
placements and end at that terminal. Two distinct context syncmers are queried
with `MatchMode::All` within each flank. The left and right neighborhoods are
then combined by union: the same physical pair need not contain both flanks.
Mate closure is inherent in the pair-level store.

All terminal seeds are prefetched together. Page requests are inverted across
regions, so the initial audit decodes each requested page once. The per-region
pair/page caps, per-seed posting scan cap, and global region-pair association cap
are explicit. Repeated posting scans also have a global upper bound of 64 times
the association cap. The default integration limits retained candidate payload
to 128 MiB and rejects an oversized raw page before decoding it. These are
payload/work bounds, not a prediction of whole-process RSS.

Exceeding a local bound produces an unresolved row. Exceeding a global
association, byte, or posting-scan bound fails the audit rather than silently
omitting competing evidence. `seed_posting_scan_upper_bound` records metadata
cardinalities; it is an upper bound, not the actual decoded posting count.

The first implementation retrieves reads from the two anchor neighborhoods.
It does not yet expand an overlap frontier to fetch reads that touch neither
anchor. Long intervals with no anchor-linked raw-read chain remain unresolved.

## Certification

The local graph uses exact directed raw-read transitions at a smaller or equal
k. Qualities follow sequence orientation. Local transition support saturates at
the proposal threshold to bound memory; certification recomputes complete
independent-fragment evidence. Every actual base in the complete local or
primary `k + 1` transition word must meet the quality threshold. The test is
strand-invariant and cannot borrow quality from other bases, a window mean,
or the read mean. Missing or length-mismatched qualities cannot propose a path.
The separate mean-quality gate for complete physical reads remains unchanged.
The search explores supported paths under its node, walk, and length caps. It
stops once two distinct paths prove ambiguity, bounding stored path and
candidate-pair-set copies. The TSV explicitly identifies `local_paths=2` as
“at least two,” rather than an exhaustive path count. No greedy consensus
selects one competing path.

A candidate is certified only when:

- both endpoint contexts have complete unique primary-graph placements;
- actual mates directly cover each complete unique `2 * primary_k` flank with
  adequate base qualities;
- at least 3 independent inward fragments span the missing connection;
- upstream fragment starts occupy at least 2 independent bins;
- every novel primary-k transition is observed in reads from at least 2
  independent fragments;
- the mates have unique exact positions in the assembled local context and
  its bounded existing-graph extensions, compatible inward geometry, bounded
  fragment span, and adequate quality;
- no other repair claims its physical pairs or graph terminal endpoints;
- the endpoints belong to different weak graph components and the new
  component connections form a forest.

Duplicate pair IDs with identical inferred fragment start/end coordinates
count once. Both orientations of one repair are collapsed into a single
bidirected graph insertion. The existing one-sided terminal patch thresholds
are unchanged.

A raw mate may extend past a nonbranching context when a retained graph branch
shortens that context. A complete actual unique flank fixes its coordinate;
every base inside the local context must match exactly, and every outside base
must match an exact, unique walk in the existing graph. The walk decodes only
the requested unitig interval and shares a single walk-state budget across all
candidate mates for the bridge. Exhaustion leaves the bridge unresolved;
competing placements remain ambiguous. This does not permit partial read
matches, mismatches, or inferred outside bases. Coordinates can begin before
the context, so duplicate fragment endpoints and start bins use signed values.

TSV schema 2 adds `local_candidate_pairs` for the two-flank union,
`fully_placed_pairs` for raw pair IDs with both mates placed,
`geometry_fragments` for distinct fragment endpoints passing geometry,
`graph_extended_fragments` for accepted independent fragments using an outside
graph walk, and `graph_placement_states` for its shared work budget. The
original `candidate_pairs` column remains the left-flank query size. These
counts distinguish retrieval shortage from read placement and certification.

This first mode's component-forest rule is a conservative scope restriction.
It also excludes legitimate acyclic isoform shortcuts and bubbles within an
existing weak component. Same-component rows distinguish a directed cycle, an
acyclic shortcut excluded by this scope, and an exhausted bounded reachability
check. These counts must guide a later expansion of the repair mode; weak
connectivity must not be presented as a general directed-cycle test.

After application, the caller rebuilds the placement index and threads input
reads against the changed graph before inference. Existing unitig IDs remain
stable. `UnitigGraph::append_terminal_bridges` validates the complete batch's
topology, both shared primary endpoint k-mers, and sequence/coverage/quality
before mutation. A later invalid bridge cannot leave an earlier one applied.
It inserts both forward and reverse-complement links, and ordinary graph path
materialization and GFA output consume the new unitigs. The single-bridge API
delegates to this batch implementation.

Terminal target lookup uses an exact-key index and stops immediately when the
target cap is exceeded, so it does not compare every terminal pair. Reverse
views use a canonical bridge hash key. Weak components are indexed once; batch
application does not rescan the whole graph for every separate-component
bridge. The local node and walk caps still apply to each candidate neighborhood.

## Pruning snapshot scope

`BidirectedGraph::snapshot_weak_tips` copies the exact weak paths considered by
the existing weak-tip pruner before node IDs change. It retains oriented
sequence, weak-node counts and mean qualities, and the attachment count under
a global base budget. Its TSV explicitly identifies `pre_weak_tip_pruning`.

This snapshot does not include k-mers already removed by count filtering,
adaptive filtering, or correction. The initial repair audit also does not yet
use snapshots to recover such stages. These remain separate diagnostic and
implementation steps; the snapshot must not be described as a complete
pre-filter reservoir.

## Validation and next decision

The fixed 1M graph-aware diagnostic run nominated 710 local paths in 701 TSV
rows and certified no bridge. A read-only reconstruction reproduced all
692 single-path rows' query, placement, geometry, anchor, and support counts.
The other 9 rows contained competing paths. This explains the current run;
it is not a claim that every useful RNA repair is impossible.

Under the current fixed-flank contract, a certifiable physical pair must
directly contain both 54-base flanks in its actual mates. It must therefore
appear in both complete flank syncmer queries. Their intersection is an
upper bound on independent fragment support. Intersection cardinalities
were 0 for 226 rows, 1 for 330, 2 for 128, and 3 for 8 rows. The 684 rows
below 3 cannot pass the fragment gate through a placement improvement or
additional frontier retrieval. All remaining 8 rows have a novel primary
transition with globally insufficient independent raw support.

Complete raw-store queries of syncmers selected inside each primary `k+1`
word proved insufficient transition support for 681 rows. Of these,
representative bottlenecks had one raw occurrence in one pair for 674 rows,
two mate occurrences in the same pair for 5 rows, and no occurrence for
2 rows. Raw occurrence count 2 must not be called 2 independent fragments.
Seed-free words remained unresolved: all words were completely queried in
259 rows; 433 contained at least one seed-free word. A different complete
word proves insufficient support in 422 of those 433. The remaining 11
are already excluded by the carrier-pair upper bound. No budget was exceeded.

Query completeness follows from position-independent closed-syncmer
selection inside an exact word, strand-invariant canonical keys, and the
pair-level index's lack of a quality filter. A production-generated 8-pair
fixture checked read boundaries, reverse complements, duplicate mate and
read occurrences, false-positive seed co-occurrences, directional appended
base quality, and an exact seed-free word that correctly stayed unresolved.
The reproducible work artifact `local-placement-diagnosis.md` and
`local-transition-global-1m-all.{summary,rows,words,placements}.json` under
`work/sota-20261002/` retain the complete query metadata and raw witnesses.

These candidates therefore provide no demonstrated frontier or placement
gain with the existing biological gates. The next region-selection audit
must examine other raw-supported weak intervals and place their actual
flanks in the primary graph, including internal graph boundaries and
retained successors. Reference and comparator hypotheses may guide this
diagnosis, but must never become production proposals or acceptance inputs.

That follow-up audit selected 101 raw-supported short transition runs in
63 fixed comparator hypotheses. All 202 actual 54-base flanks had a unique
exact graph path, and all 101 full left-flank/bridge/right-flank spans already
existed in the primary graph. The joins were internal for 100 left flanks and
all right flanks; the other left join had an existing successor. None was a
dead end. This cohort therefore does not demonstrate a missed recoverable
bridge from terminal-only nomination. It requires a full-hypothesis graph,
threading, and path-selection diagnosis before adding repair proposals.
See [the full-cohort flank audit](sota_flank_graph_diagnosis_2026-10-02.md).

Truth-known fixtures cover a missing internal interval, correct bidirected path
materialization, new read placement through the inserted bridge, competing
paralog paths, duplicate and variably trimmed duplicate fragments, missing
qualities, critical low-quality bases, incomplete flank carriers, acyclic
same-component shortcut scope exclusions, atomic batch failure, and resource
limits.
Fixtures also cover mates extending through graph branches outside a bounded
linear context, context boundaries within a unitig, unexplained raw bases,
signed-coordinate duplicates, and a shared graph read-walk budget.
An additional rotating-quality fixture leaves all three independent FRs and
their unique flanks intact, but puts a different internal Q0 base in each
fragment's same critical word. The former window-mean/appended-base guard
miscounted minimum support as two; the corrected all-base guard reports zero
and leaves the repair unresolved. Both right-flag values and explicit left RC
are covered, along with missing/short quality, exact threshold equality,
both raw directions, and overlapping mates that own one physical pair.

The next real-data decision must use the audit's explicit rejection counts.
If anchor-linked raw reads produce too few complete paths, add bounded overlap
frontier retrieval while preserving alternatives and physical-pair ownership.
If paths exist but fail fragment or transition support, inspect those witnesses
before changing certification. Production repair must never use reference or
competitor assembly sequences to propose or accept a bridge.
