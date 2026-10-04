# Cycle 1005: queryable local-refinement substrate

Cycle 1005 implements the first production-facing vertical slice of the
assembly-native local-refinement design. It does not claim a new assembly
accuracy result and does not modify the graph or emitted transcripts.

The implementation has two opt-in outputs:

- a deterministic, queryable paired-read page store; and
- an observational terminal active-region TSV built from exact queries
  against that store.

Both features are disabled by default. Enabling them must leave the primary
FASTA, confidence table, tier FASTAs, and primary GFA byte-identical.

## Queryable paired-read store

`mintx-store` retains raw paired records losslessly:

- stable input-order pair ID;
- both record IDs;
- both sequences, including ambiguous bases; and
- both optional quality strings.

Reads are divided into independently checksummed pages. Exact canonical
closed-syncmers form a sparse resident-on-disk dictionary whose postings are
pair IDs, so every hit has mate closure by construction. Queries support
set union (`Any`) and intersection (`All`) and return pair IDs already grouped
by page. Before the terminal audit, the requested sparse seed entries are
resolved in one sequential dictionary scan. Region queries are then inverted
into page-to-region requests, so every referenced read page is decoded once
for the whole audit and released before the next page is read.

The planning phase has a hard one-million pair-region-association budget in
addition to the per-region pair and page limits. Exceeding the global budget
fails the audit instead of silently omitting a region, because a skipped
region could hide cross-region ambiguity and make another certificate
unsound.

Posting construction uses bounded sorted runs and bounded-fan-in merge. The
exact seed key is retained as a `u128`; a hash is never accepted as sequence
identity. Repeated seeds within one pair are deduplicated.

The store is assembled in a unique hidden sibling directory. Data files and
the manifest are flushed, checksummed, and directory-synced before the whole
directory is atomically renamed into place. An existing destination is never
overwritten. A failed or dropped builder removes its unpublished staging
directory.

## v2 integration boundary

Standalone flags:

```text
--read-store DIR
--active-regions TSV
--read-store-seed-k 21
--read-store-syncmer-s 11
--read-store-page-bytes 1048576
--read-store-max-read-len 100000
```

The main `mintx assemble --engine v2` interface exposes the corresponding
`--v2-*` flags.

The builder observes immutable raw pairs in the primary evidence reader loop,
before worker dispatch and before the existing left-mate orientation
transformation. This has four useful properties:

1. pair count and normalized pair-ID validation are shared with production
   evidence threading;
2. pair IDs remain independent of worker scheduling;
3. no additional FASTQ/gzip scan is introduced; and
4. the store cannot feed data back into count, graph, evidence, inference, or
   output selection.

The current store is persistent rather than an automatically managed cache.
Its destination must not exist. It currently supports paired short-read input;
long-read and unpaired namespaces remain future work.

## Assembly-native terminal witnesses

The active-region audit operates on the final primary unitig graph after weak
tip and optional observed-edge pruning. For every oriented terminal it:

1. walks backward only through a unique nonbranching corridor;
2. requires at least `max(2 * primary_k, 2 * seed_k)` exact terminal context;
3. intersects two distinct terminal closed-syncmer postings;
4. verifies every candidate in base space;
5. normalizes raw pairs into only the two valid directed fragment views,
   `(L', RC(R))` and `(R, RC(L'))`, where `L'` applies the explicit left-input
   RC flag once and `R` is the stored raw right mate;
6. requires a carrier read whose last uniquely placed graph k-mer is exactly
   the terminal k-mer and which has at least one primary-k overhang;
7. requires its mate to occur uniquely upstream in the same unique corridor
   with bounded, non-dovetail fragment geometry;
8. deduplicates by physical pair and rejects pairs supporting multiple
   regions or both directions;
9. requires at least three pairs, two fragment-start bins, basewise dominant
   consensus, no substantial competing patch, high-quality extension bases,
   no low-complexity extension, and no extension k-mer already present
   elsewhere in the graph.

This orientation contract matches primary v2 paired evidence. The right-input
RC flag affects counting and correction; paired FR geometry automatically
normalizes raw mate 2, so the audit does not apply that flag a second time.
The store retains both raw records without either orientation transformation.

Rows are deterministic and include unresolved, witnessed-but-uncertified, and
`certified_active` outcomes. The TSV declares:

```text
audit_mode=observational
assembly_semantics_changed=false
scope=post_weak_tip_post_observed_edge_primary_unitig_graph
```

Even `certified_active` means an exact sequence-and-mate-geometry certificate,
not proof of a biological transcript end and not permission to mutate the
assembly.

## Safety and validation

The tests cover:

- store round-trip of IDs, sequences, qualities, pair order, and mate closure;
- exact canonical seed queries in both orientations;
- ambiguity boundaries and repeated-seed deduplication;
- bounded external sorting and deterministic artifact bytes;
- page and posting corruption detection;
- repeatable sparse seed prefetch and failure-atomic cache behavior after a
  corrupt prefetch;
- non-overwrite and atomic publication behavior;
- explicit RC handling with quality reversal;
- a synthetic graph-prefix case in which three independent inward-facing
  fragments certify the missing suffix;
- true end/no-overhang rejection at the exact predicate boundary;
- low-complexity rejection;
- a hard failure when the global candidate-association budget is exceeded;
- direct, normalized, symlink, hardlink, and parent-path output alias checks;
  and
- byte identity of assembly, confidence, tier, and GFA outputs with the
  sidecars disabled versus enabled on the v2 smoke fixture.

## Fixed 100k real-RNA gate

The opt-in path was measured on the repository's fixed 100,000 paired-read
pilot with the balanced profile and four threads. These are single-run
engineering measurements, not an accuracy benchmark.

| Metric | Sidecars off | Store + audit |
| --- | ---: | ---: |
| Assembly SHA-256 | `c5cafaf4…d2274` | `c5cafaf4…d2274` |
| Emitted transcripts | 9,407 | 9,407 |
| MinTx total | 46.626 s | 53.320 s |
| Wall time | 47.26 s | 53.98 s |
| Maximum RSS | 581,312,512 B | 604,483,584 B |

The store contains 100,000 pairs in 45 pages, 996,739 distinct seeds,
2,566,776 postings, and 100,189,689 bytes. Observation plus finalization took
1.550 s. The active audit examined 55,601 oriented terminals, queried 36,297,
and finished in 0.763 s; 174 regions had a proper-mate witness and none passed
all certification gates.

The initial region-major materializer spent 92.267 s repeatedly decoding the
same pages. Sparse seed prefetch plus page-major materialization reduced that
stage to 0.763 s while preserving the active-region TSV byte-for-byte.

## Fixed 1M real-RNA gate

The final release binary was also measured with sidecars off and on over the
fixed one-million-pair panel, using the balanced profile and eight threads:

| Metric | Sidecars off | Store + audit | Delta |
| --- | ---: | ---: | ---: |
| Assembly SHA-256 | `bda8a59c…c7e0` | `bda8a59c…c7e0` | identical |
| Emitted transcripts | 66,674 | 66,674 | 0 |
| MinTx total | 344.112 s | 364.140 s | +5.8% |
| Wall time | 344.55 s | 365.05 s | +5.9% |
| Maximum RSS | 2,801,840,128 B | 3,076,452,352 B | +9.8% |

The one-million-pair store occupies 727,976,169 bytes and contains 445 pages,
4,149,977 distinct seeds, and 26,047,473 postings. Building it took 17.845 s.
The active audit processed 244,751 oriented terminals, queried 123,323, and
queued 248,912 pair-region associations—well below the one-million hard
limit—in 3.436 s. It found proper-mate witnesses in 1,264 regions but again
certified none.

This validates bounded behavior and assembly identity at the current fixed
gate, but it does not justify enabling the feature in the balanced profile:
the store and audit currently add time, RAM, and disk while remaining
observational.

## What this changes—and what it does not

This cycle supplies the missing late-materialization substrate: a graph-native
region can retrieve a bounded, mate-closed raw evidence set without rescanning
or retaining the full read collection in RAM.

It does not yet improve transcript recovery. The first audit is deliberately
limited to one-sided terminal counterexamples; it does not reconstruct an
internal weak interval between two unique flanks, create a local multi-k
graph, or admit a patch into the primary graph.

The next accuracy gate is:

1. snapshot bounded internal weak intervals before destructive pruning;
2. require unique left and right graph anchors;
3. retrieve only the relevant store pages;
4. construct local smaller-k and larger-k alternatives;
5. certify exact flank agreement, pair geometry, and absence of an equally
   supported competitor; and
6. apply accepted patches behind a separate experimental flag while retaining
   unresolved alternatives as a graph sidecar.

The next performance gate is to replay correction, observed-edge, evidence,
and terminal passes from the page store, eliminating repeated FASTQ
decompression, followed by fused external count-to-compaction work. Until
those gates are measured on the fixed real-RNA panels, SOTA has not been
demonstrated.

The subsequent application experiment and fixed-panel rejection result are
recorded in
[Cycle 1006](cycle1006_benchmarkable_terminal_refinement.md).
