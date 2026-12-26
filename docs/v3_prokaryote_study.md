# Overlapping bacterial transcription units in short-read v3

**Keep the current default.** An exact overlap rule removed just 11 of
37,037 full records (0.030%) and five of 26,626 representatives (0.019%).
Every full catalog retained its expressed CDS IDs. The Streptomyces
representatives lost one. No duplicated complete marker became single,
and no species had fewer expressed CDS with multiple witnesses.

## Results at five million pairs per species

Cells show baseline → candidate. One value means both measurements
agree. CDS counts use the fixed expressed ID set. Short means <300 bp.
The final three columns give native complete and duplicated complete
marker counts out of 116, and the number of chimera candidates.

| Species and run | Catalog | Records | Bases | CDS | Short CDS | C | D | Flags |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| E. coli SRR32251897 | Full | 9,172 → 9,165 | 28,863,987 → 28,777,532 | 3,926 | 395 | 111 | 74 | 1 |
| | Rep | 7,767 → 7,762 | 20,771,469 → 20,716,470 | 3,888 | 390 | 109 | 34 | 1 |
| B. subtilis DRR191208 | Full | 3,507 | 21,826,700 | 3,157 | 422 | 110 | 100 | 3 |
| | Rep | 1,847 | 13,777,103 | 3,152 | 421 | 109 | 48 | 3 |
| Synechocystis SRR14352896 | Full | 14,588 → 14,587 | 10,390,834 → 10,382,746 | 2,169 | 296 | 100 | 75 | 1 |
| | Rep | 13,418 | 8,223,090 | 2,161 | 295 | 100 | 71 | 0 |
| Streptomyces SRR24874357 | Full | 9,770 → 9,767 | 57,199,450 → 57,167,223 | 6,460 | 481 | 110 | 104 | 6 |
| | Rep | 3,594 | 13,528,685 → 13,525,191 | 6,423 → 6,422 | 476 | 110 | 31 | 1 |
| All four | Full | 37,037 → 37,026 | 118,280,971 → 118,154,201 | 15,712 | 1,594 | 431 | 353 | 11 |
| | Rep | 26,626 → 26,621 | 56,300,347 → 56,241,854 | 15,624 → 15,623 | 1,582 | 428 | 184 | 5 |

Across the 17,808 eligible CDS, including 1,756 short ones, the only ID
change was the representative loss below. No individual marker changed
status. The full and representative catalogs lost 0.107% and 0.104% of
bases respectively. No output shorter than 300 bases was added or lost.

### Why shared sequence gave little room for removal

Of 10,718 baseline full records recovering multiple CDS, 9,478 shared
at least one recovered CDS with another record. Among these, 441 were
also the **only** witness for a different CDS. Among representatives
the corresponding counts were 3,975, 1,749 and 296. A shared gene
alone is a poor deletion criterion.

The GFA audit counted distinct walks visiting each segment, ignoring
orientation and collapsing repeated visits on the same walk. Of 10,458
multi-CDS walks longer than 600 bases with at least two segments,
only 669 (6.4%) shared every segment with another walk. That test still
ignores sequence order, orientation, qualifying stops, extension evidence
and protected witnesses. For example, 136 B. subtilis multi-CDS walks
shared every segment. The candidate removed none. A private graph
segment need not imply a unique biological sequence.

Six full records had an exact single witness and five required two
overlapping witnesses. The independent FASTA check confirmed coverage
of all eleven. Seven recovered multiple CDS. Full record–CDS pairs fell
from 94,542 to 94,460, yet the number of IDs with multiple records stayed
at 8,671. Among representatives the corresponding figures were 42,963
to 42,928 pairs and 839 duplicated IDs in both builds.

### A failure after representative selection

Streptomyces lost `cds-WP_161270218.1` (3,264 bases). The baseline
representative `tx2084` (5,705 bases) recovered four eligible CDS and
was the sole representative witness for this one. It went to the
candidate's `incomplete` stream. Its former group member `tx3442`
appeared as `tx3440` (2,211 bases) in the new representative FASTA.
That exchange left the record count unchanged.

Three candidate full records still recovered the CDS. All three
(`tx1017`, `tx5872`, `tx6069`) mapped directly to `tx114`, which missed
it. Thus preserving full-catalog coding intervals did not protect the
representative set. This is the sole removed representative sequence
without full local coverage in the new representatives. All five
removed E. coli representatives retained that coverage. Any future
attempt should test which intact intervals survive selection in addition
to checking overlap in the full set.

## What the experiment tests

A long bacterial walk can recover several expressed CDS. Two walks can
share most of their sequence while each contributes a different intact
gene at one end. Even the absence of a private graph segment gives no
guarantee that one other record spans a gene crossing the join.

The [previous redundancy study](v3_redundancy.md) compared entire walks
against single retained witnesses. This experiment tests an additional
case. Can two retained records cover a third one without breaking up a
coding interval? No reference, marker, expression cutoff or library ID
enters the assembler.

[Experimental code](../crates/mintx-v3/src/prokaryote.rs) runs in the
private candidate build after whole-walk decisions and before their
stable retain pass. The [driver](../bench/v3_prokaryote_study.py) wires
it into that copy only. The shipped module is compiled for unit tests.
The existing paired short-read gate excludes long reads and
`--keep-short-fragments`. Eukaryotes bypass the experiment. Neither
grouping mode, its hub cutoff, the rank order, nor the map format changes.

1. Protect explicit rescues and every witness used by the original
   filter. Examine surviving original walks with at least two segments
   and more than 600 bases, shortest first and then in input order.
   At each terminal segment index up to 64 surviving placements in input
   order. Repeats can hide a match at this cap.
2. Spell exact prefixes and suffixes into the candidate, in relative
   orientation, with the actual bridge offsets. A match to the entire
   sequence is `contained`. Otherwise require two distinct surviving
   witnesses, at least one continuing past the corresponding end. The
   exact prefix and suffix must overlap by at least 600 bases.
3. Require a definite bacterial code 11 stop in each of the six frames
   inside that intersection. An uninterrupted coding interval crossing
   both boundaries would have to translate through one of those stops.
   This protects overlapping and internal ORFs on either strand, with
   no minimum length or ranking by a single longest ORF. Record the
   continued walk as `incomplete`. Pin both witnesses and exclude rejected
   walks from every later decision. No sequence is synthesized.
4. Retain survivor order and publish diagnostic rejections through the
   normal filter. Recompute representatives on the new full catalog.
   This can alter group membership and which coding intervals survive
   selection, even if every local sequence remains in the full catalog.

The 600 bases use the graph walker's local context scale. This is a
heuristic. Neither the overlap nor the stop check proves that long-range
linkage, transcript boundaries, read-through products, frameshifts or
rare strain combinations are dispensable. Other translation tables are
outside the study. The experiment deliberately leaves an internal SNP,
a private terminal base or a junction that breaks exact coverage alone.
The original weak-variant and other filters remain in both builds.

## Measurement

The [table](evidence/v3_prokaryote_study.tsv) and
[manifest](evidence/v3_prokaryote_study.json) compare fresh locked
release builds of 0.7.0 from the supplied
`8caa3acb645383693e9000ba5ee1f82608b8a643` copy. The copy lacked Git
metadata. We copied the source before editing and recorded the
`phase1_plan.source_hash` for both measured trees. The public counterpart
is `02bded409c88d8f3ef0ac430b7b2621d8487b31f`. Its Cargo and Rust files
match the measured baseline byte for byte. Main has since advanced.

The original builds ran in order with a shared Cargo target. Cargo
recompiled the changed crate and executable for the experiment. A later
check switching back to older sources reused the candidate executable.
The reproducer uses separate targets to avoid that reuse. We reran the
candidate tests and default release build with fresh targets. On E. coli
the clean default build matched the baseline's full and representative
FASTAs, map, confidence, GFA, filtered FASTA and non-time report fields.

Only the four bacterial QC and corresponding Mintx trial receipts were
read. The read-only Phase 1 helpers checked them against published
digests, verified the archive members and commands, and checked raw
mates, ordered nested 1M and 5M samples (seed 20261221), eligible IDs,
genomes and BEDs. Local worker and scoring module hashes matched the
frozen inputs. Each build used the same uncompressed five million pairs
per species, three threads, prokaryote, genetic code 11, auto high depth
and auto fragment storage. Every baseline full FASTA, representative
FASTA, map and confidence file matched the
[fragment study](evidence/v3_fragment_recovery.json). Streptomyces has
an exploratory sample to reference match. This is a reused panel.
E. coli and B. subtilis graph paths informed the experiment.

### Fixed scoring and independent checks

* Follow the [Phase 1 definitions](phase1_completeness.md) for expressed
  CDS and chimeras. Align each catalog independently with minimap2
  2.31-r1302 `-x asm5 -c --eqx -t 2`. Thread counts respect the local
  computation limit. Require a continuous alignment with ≥90% coverage
  and ≥95% identity inside a CDS, allowing the frozen circular-origin
  join. Count recovered eligible IDs once. Short CDS have length <300 bp.
  Flags count nonoverlapping ≥200 bp alignments to different replicons
  or opposite strands. Same-strand distant joins can escape this screen.
* Separately count each distinct record–CDS pair under those rules.
  Require the union to match the frozen score's sorted recovered-ID
  digest. Compare actual ID sets per species and catalog, including
  the short subset. The manifest records all gains and losses.
  `multi` counts records recovering at least two eligible CDS.
  `overlapping_multi` requires at least one of these also recovered on
  another record. `essential_multi` additionally requires at least one
  recovered only on this record. `duplicate_cds` counts IDs with two
  or more witnesses. None of these counts establishes operon boundaries.
* Use the same unmodified baseline executable for both sides. Recount
  native Mintx v2 estimates for every FASTA independently with code 11.
  C includes D. The pinned bacteria_odb12 archive dated 2026-05-22
  declares OrthoDB 12.1. Its 116 HMM and cutoff IDs, archive and
  generated index match Phase 1. This importer accepts 12.1 directly.
  The older Phase 1 scorer used 0.5.1 and a separate importer.
  For all eight baseline catalogs the genome PAF, recovered-ID digest,
  summary and marker files matched the 0.7.0 fragment study.
  Historical calls do not enter the paired comparison. D can include
  real diversity. These are native estimates, distinct from BUSCO.
* Verify ordered FASTA subsets and maps, graph identity outside P rows,
  survivor paths, sequences, confidence and order, and the complete
  filtered FASTA by reason and sequence against report counts. A second
  check searches the final sequence strings on both strands for every
  lost record, without graph anchors. It checks containment or a
  600-base intersection with all six stops. It reports representative
  gaps separately. Record numbers can change.

### Timing protocol

Measurements used a shared 12-core Apple M2 Max, 64 GiB RAM,
macOS 27.3.1, Rust/Cargo 1.100.1 and Python 3.14.7. Times cover one
assembly including both catalogs, map, confidence, report, filtered
FASTA and GFA. Only full rows carry timing and process peak RSS bytes.
Scoring and post-run validation are separate. Initial baselines
interleaved with input preparation and development. Some transfers
overlapped initial runs. There was no cache reset. After the initial
passes a warm pair ran back to back on each library, candidate first
for E. coli and Synechocystis. Compare both input digests and binary,
all deterministic output bytes and non-time report fields on repeat.
The manifest includes stage times and one-minute load averages at
process start and finish.

| Species | First wall s | Warm wall s | Warm CPU s | Warm inference s |
|---|---:|---:|---:|---:|
| E. coli | 146.13 → 215.28 | 79.13 → 71.88 | 85.87 → 87.08 | 46.23 → 44.15 |
| B. subtilis | 150.76 → 119.54 | 51.43 → 63.70 | 73.33 → 74.35 | 4.81 → 8.90 |
| Synechocystis | 80.43 → 33.39 | 37.28 → 33.06 | 44.08 → 42.86 | 4.43 → 5.75 |
| Streptomyces | 52.18 → 26.65 | 18.81 → 23.03 | 28.71 → 31.01 | 4.96 → 5.70 |

Initial wall totals were 429.50 → 394.86 s (−8.1%). The warm
comparison reversed direction at 186.66 → 191.67 s (+2.7%). Warm
CPU totals were 231.99 → 235.30 s (+1.4%) and maximum warm RSS
1.523 → 1.460 GiB. Every first-in-pair warm build finished sooner.
One-minute load averages sampled across runs ranged from 39 to 184.
Of the 12.27 s warm increase in B. subtilis, 6.23 s came from unchanged
graph construction and 4.08 s from inference. In Streptomyces,
construction accounted for 3.86 of the 4.22 s increase. The extra
sequence comparisons cost work, but one warm pair per species under
this load cannot isolate that cost. There is no reliable speed gain.
Both builds used disk storage throughout. All repeats reproduced the
six deterministic files and every non-time report field.

## Reproduce

### Historical evidence and public inputs

The [manifest](evidence/v3_prokaryote_study.json) keeps the measured
`baseline_commit`, driver, lock, source, binary and result hashes.
`public_replay.changes` pairs the old and public SHA-256 values by path.
The recorded [redundancy manifest](evidence/v3_redundancy.json) digest
comes from the original driver's input check. The history rewrite changed
commit IDs, private paths and host aliases, with consequent changes to
script hashes and the Phase 1 lock referenced by that manifest.

The unchanged [bacterial panel](evidence/phase1_bacteria.json) records
the measured lock
`5da7e964e0896f5f323c39652d00178d0b4829373bddda19403111fb44654f9f`.
The public redundancy manifest and [lock](evidence/phase1_lock.json)
must agree on
`dd5fb7fe02c9908d6addf1b25e0c1fd50e6f4ff3e72dcdd7aba01710b7773151`.
The driver checks the exact public manifest and lock, the unchanged
panel and worker, and the frozen reference and scoring files. The
integrated driver uses the Phase 1 `benchmark-compute` alias and
`benchmark_work` directory. Its new source checks share the
[output driver's](../bench/v3_output_study.py) export verifier,
identified by `source_helper_sha256`.

### Check both trees without building

Run from the public project root with Python 3.11 or newer and a fresh
private scratch directory outside the checkout. Use a separate directory
for each study. The temporary index exports the public commit without
changing checked-out files. A shallow clone can fetch the pinned commit
if absent. For offline use, replace the Git commands with a copy of the
exact five-path export at `$work/base`.

```sh
set -eu
umask 077
work=$(mktemp -d)
work=$(cd "$work" && pwd -P)
driver=bench/v3_prokaryote_study.py
pin=02bded409c88d8f3ef0ac430b7b2621d8487b31f
git --no-replace-objects cat-file -e "$pin^{commit}" 2>/dev/null ||
    git fetch --no-tags --depth=1 origin "$pin"
(
    export GIT_INDEX_FILE="$work/replay.index"
    git --no-replace-objects read-tree "$pin"
    git ls-files -z -- Cargo.lock Cargo.toml crates src tests > "$work/paths"
    git --no-replace-objects checkout-index --prefix="$work/base/" -z --stdin < "$work/paths"
)
python3 -BS "$driver" sources "$work"
```

Expect these original `phase1_plan.source_hash` values.

| Tree | SHA-256 |
| --- | --- |
| base | `bee01994ae69c4c38812755e21c210615943ef9616911968d3d6713a71ca5fb3` |
| candidate | `d165a5ef7156babb52f7e0b53ee668020ba0c954805b481c12394b101d536952` |

The first check also covers the [complete export](v3_output_study.md#export-the-pinned-rust-snapshot),
including tests. The driver copies that base into `$work/candidate`,
adds only the pinned `crates/mintx-v3/src/prokaryote.rs` from this checkout
and activates it in the copied baseline's `redundancy.rs`. Each edit
must match exactly once. Both files must match `candidate_files` in
the manifest, and every other digest must equal the baseline's.
An existing candidate is checked in place. Stop on any mismatch.

### Replay with verified inputs

Continue in the same shell with an offline Cargo cache. For offline replay retain
`<run>/{input.json,eligible.json,cds.bed,genomic.fna.gz,reads/5000000_{1,2}.fq}`
for each run under `$work`. The optional `prepare` command retrieves
inputs instead and needs authorized read access to the Phase 1 stores.
Keep both pinned archives in the work directory.
The public sources are
[minimap2 v2.31](https://codeload.github.com/lh3/minimap2/tar.gz/refs/tags/v2.31)
and [bacteria_odb12](https://busco-data.s3.amazonaws.com/lineages/bacteria_odb12.2026-05-22.tar.gz).
Verify their hashes against the manifest before extraction.

```sh
export TMPDIR="$work" CARGO_NET_OFFLINE=true
export CARGO_BUILD_JOBS=2 RUST_TEST_THREADS=2 RAYON_NUM_THREADS=2
python3 -BS "$driver" build "$work"
# Uncomment only for authorized retrieval in place of saved inputs.
# python3 -BS "$driver" prepare "$work"
# Use the pinned minimap2 v2.31 source tarball as mm.tar.gz.
# Also supply bacteria_odb12.2026-05-22.tar.gz unchanged.
(cd "$work" && printf '%s\n' \
  'bff334a0e4512644e2f3e29944aeec408f49450f4f74dc39fe89e5273869255b  mm.tar.gz' \
  '8e727319e5692650c9998416458bd2b69f432b8658f9eb4e5a1aef623b7150a6  bacteria_odb12.2026-05-22.tar.gz' \
  | shasum -a 256 -c -) || exit 1
tar -C "$work" -xzf "$work/mm.tar.gz"
make -C "$work/minimap2-2.31" -j2 aarch64=1
for step in assemble repeat score report; do
    python3 -BS "$driver" "$step" "$work" || exit 1
done
```

The make flag is for Apple silicon. The first measurements here ran
one library at a time as each input became available. Replay starts
with all inputs ready. `build` checks both trees again and uses separate
fresh Cargo targets. `report` rechecks the trees, saved measurements and
scores offline. New reports use the public commit, the exported Cargo.lock
and the actual driver, helper, lock and redundancy manifest hashes. Compare
catalogs, recovery, marker calls and turnover with the historical evidence.
Rebuilt binary hashes, timing and memory use can vary.
The private run directories retain first outputs, PAFs, recovered IDs,
per-record hits, marker files and both reports. Verified redundant
repeat outputs are discarded after digest comparison.
