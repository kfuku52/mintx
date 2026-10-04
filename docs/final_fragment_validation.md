# Experimental final-candidate fragment audit

Evidence under `work/` or machine-absolute paths is stored locally/on QNAP and is excluded from Git. Original receipts are not bundled on GitHub; see [evidence locations and current status](sota_publication_status_2026-10-04.md).

`fragment_validation.rs` audits nominated intervals in the actual final
candidate sequences after terminal completion, low-k merging and stitching.
It reads immutable paired records from `PairStore`. It accepts no genome,
annotation, competitor assembly, or oracle list and never changes candidates,
their confidence, graph topology, or output selection.
The input is the final candidate vector, including candidates excluded by
output selection. Emitted-candidate summaries require matching row identifiers
to the output FASTA; all-candidate counts are not emitted-assembly counts.

The current mode is observational. Its scope is `nominated_sites_only`;
`compatible` is a local fragment certificate under the bounded mapping model.
It is not a transcript-level accuracy or SOTA claim. A missing certificate or
local contradiction does not authorize filtering or splitting a transcript.

## Reference-free nomination

For a candidate with a retained primary path, the audit materializes its graph
core and locates that exact core in the final sequence. Prefix and suffix
boundaries outside the core are nominated, together with graph transitions
whose incoming or outgoing degree is greater than one. A core with no read or
pair support receives a midpoint checkpoint when no other site was nominated.
An unlocatable core remains an unresolved row.
Coordinates follow graph materialization: adjacent unitigs share exactly `k`
bases, so each next unitig advances the cursor by `next.len - k`.

For a candidate without a primary path, the audit nominates primary-k runs
absent from the graph and incomplete placements of overlapping `2 * k`
windows. Window placement prevents the primary threader's longest compatible
segment from hiding the other side. Fully placed windows also nominate primary
branch transitions. A midpoint checkpoint covers the remaining pathless
candidates. Adjacent intervals of the same nomination kind are merged.

These origin labels describe observable sequence/path relationships. A
pathless candidate may have come from low-k rescue or stitching, and a core
boundary may have been changed by more than one completion stage. Existing
output metadata does not preserve an exact mutation ledger, so the audit does
not assert a specific producer. Branchless, already witnessed graph interiors
outside nominated intervals are not covered by this prototype.

## Retrieval and joint placement

Both candidate flanks must occur uniquely in the candidate. Up to four rare
flank syncmers retrieve pair IDs by union, preserving mate closure and allowing
an error to obscure a seed in one flank. Queries do not require one physical
pair to contain every flank seed. All requested pages are inverted into
page-to-site requests; each page is decoded once. Seed uniqueness and final
placement uniqueness are local to the candidate context, not the transcriptome.

Passing the complete final candidate vector does not compare a pair against
all candidates. Each site independently maps its retrieved pairs only to that
site's candidate context. Complete co-optimal enumeration covers endpoints and
traces admitted by that context's seed-derived, bounded mapping model; it does
not establish an exhaustive edit-distance search or candidate-pool-wide
placement uniqueness. A same-score placement in another isoform, paralog or
candidate is untested. Consequently `compatible` cannot certify exclusive
assignment to that candidate, even when all candidate-vector rows were audited.
A separate diagnostic adapter must retain the complete candidate pool and prove
its competitor-retrieval scope before reporting competition elsewhere.
Initial raw recruitment is also scoped: the union of selected rare flank
syncmers is not a proof of retrieving every physical pair that could support a
site within an edit bound. Completeness of another candidate-pool search over
already retrieved mates cannot establish completeness of that first query.

Sites belonging to the same candidate share one exact seed index. Only the
union of their required context intervals is indexed; unused gaps and distant
sequence are excluded. Long unions are processed in bounded chunks with
`seed_k - 1` bases of overlap, so each complete seed start is selected once.
Each mapper then admits only complete seeds inside its original site context.
Sharing storage does not widen a site's placement or fragment-span bounds.

Raw left reads apply the explicit left RC flag. Raw mate 2 is normalized once
to inward FR orientation, matching primary v2 paired evidence independently
of the right counting/correction flag. Both sequence and quality are reversed
together. The physical store format and raw records remain unchanged.

Exact syncmers propose at most 16 candidate diagonals per read. Mapping uses
an edit-distance band, complete reads, and up to two substitutions/short indels
by default. It has no soft clipping or free terminal gaps. Both mates and both
FR views are considered before choosing a minimum-edit joint placement.
The DP preserves all equal-cost predecessors. It initially retains the former
preferred traceback and the full traceback DAG for a tied endpoint. Only score
levels that could span both flanks are expanded, stopping at the first level
with actual high-quality flank anchors. Every tied trace of each selected
endpoint is retained, including traces that lose an anchor. Discarding those
traces would conceal a competing critical interpretation. Non-optimal traces
cannot consume the alternative limit before an unambiguous optimal fragment
is considered. Seed order and DP cell work remain unchanged; traceback expansion
does not rerun DP. `joint_minimum_changed_pairs` explicitly detects any difference
between preferred-trace flank eligibility and complete-trace eligibility.
Reads outside this mapping model remain unresolved; they are not negative evidence.

Co-optimal physical endpoints or traces never supply positive fragment,
start-bin, or raw-transition votes. Their effects on other confirmed physical
fragments are classified by local scope:

- `ambiguous_outside_site_pairs`: all alternatives have the same critical trace,
  or all are background placements with no critical-footprint intersection.
  Background endpoint, phase and geometry differences cannot explain this site.
- `ambiguous_same_critical_pairs`: raw offsets differ, but every alternative has
  the same inward FR view, both high-quality flank anchors, and the same
  per-mate target/raw-base, quality-threshold, gap and transition explanation.
- `ambiguous_conflicting_pairs`: alternatives change critical intersection,
  FR spanning/phase, an anchor, or critical raw-base/quality/gap/transition support.
- `ambiguous_limited_pairs`: the complete relevant alternative set cannot fit
  the trace or joint-alternative bound. A retained prefix is never evidence of
  equivalence.

Only the first two classes cease vetoing otherwise sufficient confirmed local
support. The latter two remain unresolved. Identical target/base explanations
are compared directly, without a hash-only equality shortcut. Pair counts are
pair-to-site associations, not distinct pairs across the entire audit.

The critical footprint is the union of bases in required `k + 1` transitions.
For a site `[start, end)`, transition starts run from `start - k` to `end - 1`,
and the footprint is `[start - k, end + k)`, clipped at candidate boundaries.
The independent anchor intervals are `[start - flank_bases, start)` and
`[end, end + flank_bases)`. Schema 2 reports `critical_start`, `critical_end`,
`left_flank_start` and `right_flank_end`; missing flank coordinates mean the
candidate lacks that complete flank. These are candidate coordinates, with
half-open intervals, and do not come from a reference alignment.

A local certificate requires all of the following:

- full high-quality observed bases across both unique candidate flanks;
- one unambiguous joint inward placement with bounded fragment span;
- at least three distinct fragment start/end coordinates and two start bins;
- every primary `k + 1` transition through the nominated interval observed in
  at least two independent physical fragments;
- no retrieved pair with an unresolved placement/enumeration limit or conflicting
  co-optimal critical explanation.

Different pair IDs with identical start/end coordinates count once. Each
transition receives at most one vote from a physical fragment, even when mates
overlap. A mismatch, gap, or low-quality critical base cannot supply a raw
transition by borrowing the read's average quality.

Three independently placed, high-quality fragments with locally incompatible
FR geometry and no compatible fragment produce `local_contradiction`. This
describes the retrieved local evidence; unresolved competition elsewhere and
retrieval/model limits prevent treating it as a verified false join.

## Bounds and output

The options bound site count, context/span, pairs/pages per query, global pair
associations, decoded page bytes, context indexes, posting scan upper bounds,
alignment cells, read length and placement alternatives. Trace expansion is
bounded at 64 co-optimal traces per read endpoint and 4,096 joint alternatives
per pair. These limits bound traceback work and retained alternatives separately
from edit-distance cell work. Default global budgets are
one million pair associations, 256 MiB decoded raw payload, 64 MiB context
indexes, 64 million posting entries, and 100 million banded alignment cells.
These are work/payload limits, not a whole-process RSS prediction.

`context_index_bytes` charges each candidate's retained seed vector capacity
and shared header once, together with site-model slots and per-site transition
counters. The cap is checked before allocating a long union index. Summary
fields separately report indexed candidates, union bases, seed entries and
retained seed capacity bytes. Overlapping sites do not pay for duplicate seed
vectors. This accounting describes retained index payload and bookkeeping;
temporary construction buffers, output rows and allocator overhead are outside
that metric.

Local context, query, read or placement limits produce unresolved reasons.
Global budgets fail the audit instead of publishing a prefix as a complete
audit. Effective budgets and deterministic reason counts are included in the
summary. The row and summary writers declare schema version 2, observational
mode, nominated-site scope and unchanged assembly semantics. Row
`candidate_index` is zero-based in the final candidate vector; it corresponds
to the one-based FASTA candidate identifier minus one.

## Development diagnosis and validation

For the 2026-10-02 DRR016127 development assembly, SHA-256
`bda8a59cb696ad572011694e7ea5771e18e113f6adbb762934dbb4b588c0c7e0`,
the existing reference-based diagnostic labels contain 77 chimera candidates:
45 retained primary paths have unsupported transitions, 17 retained paths have
none, and 15 candidates have no primary path. Six are high tier. Two genome
split intervals lie inside exact contiguous primary unitig sequence, showing
that checking only reported unsupported branches cannot cover every cause.
The labels and genome split coordinates are used only for diagnosis.

The saved `h0/candidate.paf` covers 80,446 post-inference candidates, while the
emitted assembly contains 66,674 records. Both recover 462 expressed bi90
transcripts; all-reference bi90 differs (584 candidate-pool vs 582 emitted).
None of the 77 diagnostic sequences contributes bi90 recovery even in the
larger pool. Removing the oracle list is prohibited. Candidate-pool screens
that retain only zero unsupported transitions, high tier, or zero
non-dominant transitions lose 29, 469, and 136 all-reference recoveries,
respectively; these are not exact emitted or expressed filter-loss counts.

Truth-known fixtures cover normal FR pairs, explicit left RC, both right-flag
values, PCR duplicates, clipped-read impostors, wrong mate geometry, a
sequencing substitution/indel away from the join, low-quality/mismatched
critical bases, repeated flanks, placement limits, local query limits and
global payload/alignment budgets. A test-only former per-site index provides
an oracle for shared-index retrieval, candidate diagonals, complete audit rows
and alignment-cell work. Overlapping and disjoint contexts include a remote
matching seed block, proving that shared storage cannot admit evidence from
outside a site's range. Chunk-boundary and ambiguous-base fixtures verify
selection equivalence. The next production step is to measure
reason counts and physical evidence at nominated sites. Applying a change
requires a verified cause, preserved parent hypotheses where appropriate,
unchanged recovery of the existing 462 expressed transcripts, no new chimera
candidates, and separate resource measurements.

Additional ambiguity fixtures use actual raw pairs with tied substitution/indel
endpoints outside or inside the critical footprint. Six indistinguishable
homopolymer insertion traces are all retained while DP cell work remains
identical. Tests cover irrelevant background pairs, background phase/geometry
changes versus one-sided critical intersection, equivalent local raw-base
explanations, conflicting FR phase, trace/joint enumeration limits, and repeated
ambiguous pairs that cannot supply a missing third independent fragment.
With a one-trace cap, three unambiguous edit-zero pairs still supply their
original votes; a fourth tied pair remains unresolved. Row/schema tests verify
the explicit critical coordinates and partitioned non-voting ambiguity counts.

## Observed 100k mechanism audit, frozen v4

The frozen `mintx-refinements-v4` binary, SHA-256
`959cf7a54f62fffc1f3866ff4ef271ab0aad441139ec13e235e40540ff9cb2db`,
completed the DRR016127 100k audit with explicit limits of five million pair
associations and twenty billion alignment cells. All other limits retained
their defaults. The default association limit failed at 1,000,002 attempted
references; the default alignment limit subsequently failed at 100,000,001
attempted cells. Neither failed experiment published partial audit or assembly
outputs.

All eight assembly, confidence, graph and tier artifacts match the baseline
hashes exactly. Non-time report values match except for declared raw-store
metadata and fragment-audit fields. The assembly FASTA SHA-256 remains
`c5cafaf43398b78ed5ff4a14950fea1cac3e43ad2f4d35dee159e6375e8d2274`.

| Population | Candidates | Nominated candidates | Sites | Locally compatible | Locally contradictory | Unresolved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Final candidate vector | 11,102 | 10,979 | 46,707 | 250 | 0 | 46,457 |
| Emitted assembly | 9,407 | 9,284 | 36,076 | 191 | 0 | 35,885 |

The shared context index retains 41,581,872 bytes, below the unchanged 64 MiB
cap. Mapping uses 2,629,919 pair associations and 12,276,776,507 alignment
cells. The full command, input/binary hashes, failures and final summary are in
`work/sota-20261002/fragment-audit-100k-v4-pairrefs5m-cells20b/` and sibling
default-bound run directories. This is a mechanism experiment; concurrent
work and raised work budgets preclude performance claims.

Among emitted sites, 16,994 lack sufficient two-sided context, 9,531 have an
ambiguous joint placement, 7,757 lack enough independent fragments, and 418
lack transition support. There are 3,639 ambiguous sites with otherwise enough
confirmed fragments, start bins and transition coverage; the v4 blanket
ambiguity veto leaves them unresolved. The 191 compatible
sites belong to 189 emitted candidates and do not certify those candidates in
full. Zero locally contradictory sites provide no basis for a false-join
filter. The audit changes neither recovery nor chimera counts and does not
establish SOTA.

## Observed 100k local-scope audit, frozen v5

The frozen v5 binary, SHA-256
`316d0ca912794cb44c1703e87576d29bbc1d9b858f38423c72f219480f467f40`,
completed the same 100k inputs with the same explicit five-million association
and twenty-billion cell limits. All eight assembly artifacts match the baseline
and v4 hashes. Non-time report differences are restricted to declared store and
fragment-audit fields. The same 46,707 nomination keys and 12,276,776,507 DP
cells are preserved. This concurrent mechanism run makes no resource claim.

| Population | Sites | v4 locally compatible | v5 locally compatible | Newly compatible | Previous compatible lost | v5 unresolved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Final candidate vector | 46,707 | 250 | 4,970 | 4,720 | 0 | 41,737 |
| Emitted assembly | 36,076 | 191 | 3,626 | 3,435 | 0 | 32,450 |

Of v4's otherwise sufficiently supported ambiguous sites, 4,720 of 5,019
all-candidate sites and 3,435 of 3,639 emitted sites now have operational local
certificates. The remaining 299 and 204 still have conflicting critical
explanations. No site gains positive fragment votes: the all-candidate total
falls from 75,636 to 75,427 as complete alternatives expose previously hidden
ties. Ambiguous pairs remain non-voting. The 3,626 emitted compatible sites
belong to 1,190 candidates with at least one certified site; this does not
certify those candidates in full. Confidence TSV rows cover the complete
candidate vector; emitted counts select actual assembly FASTA identifiers.

There are 49,815 outside-site ambiguous pair-to-site associations, no distinct
same-critical-explanation associations, 1,562 conflicting associations, and
185 enumeration-limited associations. The limits leave 65 sites unresolved,
including 51 emitted sites. Comparing full trace eligibility with the former
preferred trace finds 152 joint-minimum differences in 84 sites, including
119 associations in 57 emitted sites. Every such site remains unresolved;
none changes positive fragment support or supplies a new certificate. Thus
unchanged DP work must not be described as an unchanged preferred-trace score
in every pair.

The full command, input/binary hashes, strict output comparisons, ambiguity
partition checks and site-level v4/v5 comparison are saved in
`work/sota-20261002/fragment-audit-100k-v5-pairrefs5m-cells20b/`.
`v4_v5_comparison.json` and `local_scope_details.json` retain both populations
and the scope of the newly exposed minima. Locally contradictory sites remain
zero. The audit has changed neither candidate sequences nor biological
recovery/chimera measurements, provides no false-join filter, and does not
establish SOTA. A 1M audit has not been run.

## Bounded posthoc candidate-pool pilot

A work-only six-site pilot over the frozen v6 1M candidate pool completed with
the complete 124,081-record pool retained. Its genome-screen intervals select
observations only. Five selected-key queries recruited 23 raw pairs; one query
remained unresolved at its local bound. The three-piece full-mate seed closure
scanned every candidate and occurrence conditional on those pairs. Eighteen
pairs have complete alternatives under the frozen full-read mapping model;
five remain unresolved at placement/association bounds. No site gained a
certificate, no global positive votes were assigned, and cross-candidate
critical-trace equivalence was not proved.

This is not exhaustive raw1M recruitment, a dense whole-candidate audit, or a
biological fusion decision. The strict FR/full-read model also does not resolve
unknown trimming boundaries. [Pilot report](../work/sota-20261002/candidate-competition-pilot/result_report.md)
and [machine summary](../work/sota-20261002/candidate-competition-pilot/pilot-v1/interpreted_summary.json)
preserve the bounds, incomplete scopes, fixture checks and immutable provenance.
