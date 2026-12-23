# Low-expression coverage across gaps in MinTx v3

**Prioritize a bounded retry of already selected fragment bridges for a
later A/B.** The 90% base union detects 218 of 236 positive controls
(92.4%), up from 36 (15.3%) for a continuous exact run. It finds **1,083**
of 62,218 no-edge targets (1.74%), including the original 27. All **1,056**
additional misses already lack a continuous 90% chain of complete reference
transitions at construction. Successful alignments often have breaks too.
The broader evidence weakens the case for making a pruning exception first.
No assembler change or A/B was run.

## Calibration and gaps

| Group | Low | With edge | Without edge | 90% union with / without | Two-pair union with / without |
|---|---:|---:|---:|---:|---:|
| Arabidopsis, 11 | 52,392 | 104 | 52,288 | 98 / 726 | 64 / 123 |
| Drosophila, 4 | 10,062 | 132 | 9,930 | 120 / 357 | 96 / 128 |
| All | 62,454 | 236 | 62,218 | 218 / 1,083 | 160 / 251 |

The [15 sample rows](evidence/v3_low_expression_coverage.tsv) include two
libraries with no raw passes. SRR11214545 and SRR27930027 supply 475 of
1,083 misses and 158 of 218 passing controls. These are pooled counts.
Depth, read length and isoform sharing vary across libraries.

| Raw rule | With edge / 236 | Without edge / 62,218 |
|---|---:|---:|
| Earlier continuous 90% screen | 36 | 27 |
| Base union ≥85% | 235 | 2,326 |
| Base union ≥90% | 218 | 1,083 |
| Base union ≥95% | 125 | 337 |
| 90%, no internal uncovered bases | 81 | 145 |
| 90%, longest internal gap ≤5 bases | 128 | 235 |
| 90%, longest internal gap ≤k bases | 165 | 449 |
| 90% with ≥1 catalog-unique word | 168 | 791 |
| 90% with ≥1 unique word seen in ≥2 pairs | 31 | 183 |
| 90% using only catalog-unique words | 0 | 2 |
| 90% using only unique words seen in ≥2 pairs | 0 | 1 |

With the five-base cap **213 misses and 96 controls** pass despite failing
the continuous screen. Conversely, five of the original 27 have a separate
covered island beyond a gap longer than five bases. The two rules overlap.
Even requiring two pairs throughout the 90% union leaves 90 of 251 misses
with no unique observed word. Only 62 of 251 have even one unique word
supported by multiple pairs. Coverage can pool incompatible isoforms.
The near-zero sensitivity of unique-only coverage also makes it a poor veto.

## Where continuity changes

The following counts are conditional on passing the 90% raw union. The
chain columns are mutually exclusive. The last column is a separate union.

| Group | IDs | Built union short | Built union passes, chain short | Chain lost at ratio | Lost later | Chain remains | Final sparse union passes |
|---|---:|---:|---:|---:|---:|---:|---:|
| Controls | 218 | 21 | 163 | 7 | 6 | 21 | 194 |
| Arabidopsis misses | 726 | 214 | 498 | 2 | 0 | 12 | 448 |
| Drosophila misses | 357 | 100 | 249 | 4 | 0 | 4 | 241 |
| All misses | 1,083 | 314 | 747 | 6 | 0 | 16 | 689 |

All have testable transitions. Of the 1,056 additional misses, 313 fall
short even on built union and 743 have enough dispersed spans. Counting
positions directly gives the following fixed-denominator comparison.

| Group | Possible steps | Built | After ratio | After all pruning | IDs with ≥90% of steps, same order |
|---|---:|---:|---:|---:|---:|
| Controls | 133,579 | 120,544 | 120,480 | 119,882 | 154 → 154 → 144 |
| Misses | 587,813 | 507,495 | 507,347 | 502,672 | 294 → 292 → 240 |

The ratio pass removes 148 reference steps across 109 misses, yet all
769 passing built **base unions** still pass immediately afterward. A
single removed step can break a chain without exposing any uncovered bases.
Later pruning removes 4,675 more positions across 621 misses and lowers
the passing union count by 80. Of those 80, 78 are new to this audit.
Thus simplification does affect dispersed support, chiefly **after** the
ratio pass by this measure. The only six misses losing a qualifying chain
at pruning are the six in the exact report. They include two of the 183
misses with multiply supported unique evidence.

Of the passing controls, 184 already lack a qualifying built chain and
13 lose one during simplification. Chain failure alone cannot establish
the cause of a miss. Conversely a surviving chain leaves path selection,
sequence ends and alignment reporting open. Among the 1,083 misses, **19**
have a single high-identity alignment covering ≥90% of the reference but
<90% of its emitted record, including 15 additional cases. Another 700
pass on the query alone, 153 have only shorter coverage on both, and
211 have no reported identity/length-qualified hit. A short query can
also match a shared exon of another transcript.

## Which change merits a trial?

**Defer the two-nearby-edges exception.** Across the 15 complete graphs,
2,421,030 physical edges met the ratio rule. Of these, 546,114 had count
≥2 and varied starts and 196,638 (8.1% of all nominations) had a partner
under the bounded search below. This would be a substantial intervention
for a small observed intersection.

| Among raw passes | Any ratio deletion | Touch a paired edge | Both edges on the reference path |
|---|---:|---:|---:|
| 218 controls | 50 | 4 | 1 |
| 1,083 misses | 109 | 12 | 2 |
| Six misses losing the chain at ratio | 6 | 0 | 0 |

The two misses are SRR11214545 `AT5G60120.5` and SRR15294172
`AT1G70580.4`. Their longest built chains cover 977/2,431 and 1,675/1,929
bases. The latter has pairs at 671/685 and 1,279/1,282. The control is
SRR27930027 `FBtr0310029`. None establishes a rescue opportunity on its
own. As a sensitivity check, ignoring degree, revisit and search budget
limits gives **nine** misses with two varied, count ≥2 ratio deletions
within 2k left-start distance on the same built chain. To reproduce,
pair the `cuts` offsets meeting these conditions and require all ones
in `built_mask` from the first through the second index in `seeds`.

One of those nine is the original SRR4733601 `FBtr0310371`. Counts
2/476 and 8/506 at offsets 37 and 64 qualify locally. At offset 37
I measured outdegrees **6 and 11** on opposite strands, excluding it
under the degree-eight bound. Its built union stays at 449/478 through
pruning while the longest chain drops from 449 to 381. The two breaks
have one and seven votes. Five other original ratio losses each involve
a single count-one edge. Relaxing the guard to capture one discovery
case would expose still more high-degree branches.

**Prefer testing one extra seed per unused, already selected bridge.**
Among raw misses 587 have a break flanked by distinct segments linked by
≥2 fragment votes. In 374 the supported adjacency is absent from all
final paths for at least one such break, versus 23 of 218 controls.
Many of these links can skip intervening sequence. Restrict attention to
flanks the existing [bridge selection](../crates/mintx-v3/src/paths/bridges.rs)
actually joined. Then 326 misses and 38 controls have at least one such
bridge. **52 of 326** misses have an unused one, versus **0 of 38**
controls. This is an exploratory contrast with a small control group.

Those 52 misses span nine libraries (41 plant and 11 fly), all newly
detected. There are 58 break observations on 52 distinct library-specific
bridges after collapsing reverse-equivalent pairs. Of these bridges, 38
have two votes, 11 have three and three have four. Of the 52 targets,
39 are query-only, 30 have a unique word, five have one supported by
multiple pairs, and just two pass the two-pair union. Every one has
at least five separate runs of post-pruning transitions. One retry may
leave other breaks, retrace a rejected walk or follow a shared exon.
These counts are **not** predicted gains.

For example DRR016127 `AT2G17830.1` has 1,478/1,557 covered bases,
1,440 from unique words. At 802, segments `116300+` and `46991+` have
three votes and a selected but unused bridge. The two misses passing
the two-pair union are SRR27930027 `FBtr0302722` and SRR5285482
`AT4G31480.2`. To list all 52 from the broader misses, keep a target
if any `links` tuple has distinct segment numbers, votes ≥2, bridge 1
and emitted flag 0.

For a future reference-free test, inventory unused oriented bridge pairs
after ordinary path inference while links are live. Require ≥2 votes and
distinct segments, deduplicate reverse equivalents, and seed the existing
two-sided [walk](../crates/mintx-v3/src/paths.rs) once per pair. Preserve
cycle, length, depth and rejection checks, suppress duplicate sequences
and count how often the retry simply repeats a failed proposal. This uses
existing overlaps and avoids inferring missing bases from a mate link.
Keep baseline records and compare against independent low90, losses of
existing edges, all-expressed one-to-one F1, split alignments, extra
records, runtime and peak memory. Check independent libraries before
adoption. The size of the graph-wide retry set and its benefit are unknown.

## What the screens measure

The unit is one library and reference ID with **1 ≤ Salmon TPM < 5**.
I used all 15 ordinary paired-end libraries and species cDNA catalogs from
[`libraries()` and `REFS`](../bench/orf_default_comparison.py). The current
release default has ORF branch paths on and extension off. No ORF switches
were passed. The baseline is the **branch** mode of the
[frozen comparison](evidence/v3_orf_default_comparison.tsv).

A positive has at least one qualifying emitted-record alignment, including
secondary hits. Thus the 233 independently matched low IDs and three lost
to competition all enter the 236 controls. A negative has no such edge.
These are controls for agreement with the recovery metric. A quantification
or a reported edge does not establish the biological source of the reads.

**Raw coverage.** Slide by one base through each original mate separately
at the release report's k (23, 25 or 31). Ambiguous bases interrupt words.
Use the exact canonical key on either strand. Each supported start i in
the reference contributes [i, i + k). Add only bases beyond the previous
rightmost endpoint. The threshold is 10 × covered bases ≥ 9 × reference
length, including uncovered ends in the denominator. There is no length
floor on this union. Two overlapping or touching islands of observed
words can cover every base despite many missing starts. A gap counts
uncovered bases strictly between covered intervals, excluding the two ends.

The [sample table](evidence/v3_low_expression_coverage.tsv) gives separate
`positive` and `negative` denominators. Columns ending in `_pos` and `_neg`
count IDs in those groups. `raw` accepts one observation per word. `twice`
requires two different pair ordinals per word, pooling repeats and both mates
within a pair. PCR duplication and shared isoforms remain possible. `unique`
requires exactly one occurrence of the word across the complete species
catalog, counting within-ID repeats and reverse complements. `unique2`
requires both conditions on the **same words**. Each uses its own 90% union.
Among raw passes, `any_unique` and `any_unique2` require one such word anywhere,
`gap0`, `gap5` and `gapk` cap the largest internal gap at 0, 5 and k bases,
and `exact` retains the earlier ≥100-base continuous 90% screen.

**Transitions.** For every raw pass and every positive, enumerate the same
full-reference closed syncmers (s = k − 8) on three snapshots. For each
consecutive pair ≤8 bases apart look for its actual oriented edge with the
exact gap. Both endpoint words overlap, fixing the intervening sequence.
Larger spacings break chains and are excluded from the transition denominator.
Every repeated occurrence is scored at its reference position. The coordinates
must agree across snapshots, and deleted steps cannot reappear.

Among raw passes, `built`, `fraction` and `simplified` count 90% base unions of
present transition spans [left start, right start + k) immediately before
pruning, after the [20-fold ratio pass](../crates/mintx-v3/src/simplify.rs)
and after the other simplifications. I separately measure the longest run
of **consecutive** present transitions, including the k bases of its first
seed. The following six counts partition raw passes within each cohort.

| Bin | Observation at 90% of reference length |
|---|---|
| `unknown` | No testable transition |
| `sparse` | Even the union of built spans falls short |
| `broken` | Built union passes, longest built chain falls short |
| `ratio` | Built chain passes, chain after the first pruning pass falls short |
| `later` | Chain passes the first pass and falls short after subsequent pruning |
| `intact` | A chain still passes after all sparse simplification |

A chain here ends at complete seeds. The [exact-walk audit](v3_low_expression_attrition.md)
allows partial terminal steps and separately measures compaction, bridges,
proposals and emission. Its stages remain independent. A missing reference
step can reflect read ends, sequence differences, preprocessing or insufficient
coverage. It need not split the graph into disconnected components. Pruning
can still remove additional steps in an already interrupted chain.

**Pruning and links.** `graph_weak` counts distinct physical graph edges
nominated at either oriented fork (count ≤15 and ≤1/20 of the local maximum).
`graph_varied` further requires count ≥2 and varied start signatures, which
include orientation and mate flags. `graph_paired` counts distinct endpoints
of eligible pairs found anywhere in that library, once per edge. This is
a read-only census of the earlier proposal. It uses no IDs or reference
sequence to find pairs. From each candidate in each orientation, search
depth first up to 2k between left seed starts, trying at most 64 extensions
per oriented start. Reject repeated vertices or degree >8 on either side
of any visited vertex. A reverse discovery counts too. The search can miss
pairs at its work limit.

Among raw passes `weak` counts IDs with any first-pass deletion, `touch`
requires at least one deleted edge in the paired set, and `nearby` requires
both endpoints **and the intervening discovered path** on the same reference.
I check all first-pass nominations against actual removals. At each internal
break after simplification I translate the nearest retained edges through
compaction. `link2` counts IDs with at least two existing fragment votes across
one such break between different segments. `unused2` also requires that
direct oriented adjacency to be absent from final paths. Support can come
from one read or both mates and can skip intermediate segments. A vote does
not imply a direct overlap, a unique partner or a permissible join.

**Emission.** Use the same minimap2 2.30 `-x asm5 -c --secondary=yes -N 20`
PAF. Require ≥95% identity and block length ≥100 before testing coordinate
coverage on each sequence. A positive requires ≥90% of both in one alignment.
Among raw negatives the four counts are exclusive in priority order.
`ref_only` has a hit spanning ≥90% of the reference with query coverage <90%.
`query_only` passes on the query alone, `partial` has a hit below both
thresholds, and `none` has no reported hit passing identity and length.
Within a class maximize the smaller coverage, then reference coverage,
query coverage and identity. Different hits are never combined. Reporting
limits can conceal matches.

## Reproduction and file guide

Run from this project copy on arm64 macOS with the supplied inputs,
minimap2, gzip, patch, Python 3.14.7 and Rust 1.94.0. The drivers build
the unmodified release and an instrumented source copy in separate
temporary Cargo targets with `--release --locked --offline -j4 --bin mintx`.
They use four threads and one library at a time. All instrumentation is
confined to the copy. The driver removes its intermediate files. Keep
the optional large listings in temporary storage.

```sh
export PATH="$HOME/miniforge3/envs/biased-coin-rust-arm64/bin:$PATH"
py="$HOME/miniforge3-arm64/bin/python3"
out=$(mktemp -d)
"$py" -BS bench/low_expression_coverage.py --targets "$out/all.tsv" > "$out/panel.tsv"
cmp docs/evidence/v3_low_expression_coverage.tsv "$out/panel.tsv"
"$py" -BS bench/low_expression_coverage.py --sample SRR4733601 \
    --targets "$out/fly.tsv" > "$out/one.tsv"
awk 'NR==1 || $1=="SRR4733601"' "$out/panel.tsv" | cmp - "$out/one.tsv"
awk 'NR==1 || $1=="SRR4733601"' "$out/all.tsv" | cmp - "$out/fly.tsv"
"$py" -BS bench/low_expression_attrition.py --sample SRR4733601 \
    --supported "$out/exact.tsv" --targets "$out/detail.tsv" > "$out/summary.tsv"
awk 'NR==1 || $1=="SRR4733601"' docs/evidence/v3_low_expression_attrition.tsv | cmp - "$out/summary.tsv"
awk 'NR==1 || $1=="SRR4733601"' docs/evidence/v3_low_expression_supported.tsv | cmp - "$out/exact.tsv"
"$py" -BS -m unittest bench.test_low_expression_coverage bench.test_low_expression_attrition \
    bench.test_low_expression_paths bench.test_one_to_one_recovery bench.test_orf_default_comparison
rustfmt --edition 2021 --check bench/low_expression_attrition.rs \
    bench/low_expression_stages.rs bench/low_expression_coverage.rs
```

- [This report](v3_low_expression_coverage.md), [sample TSV](evidence/v3_low_expression_coverage.tsv),
  [coverage driver](../bench/low_expression_coverage.py),
  [read-only transition and pair census](../bench/low_expression_coverage.rs)
  and [coverage tests](../bench/test_low_expression_coverage.py) form the follow-up.
- The [original driver](../bench/low_expression_attrition.py),
  [raw scanner](../bench/low_expression_attrition.rs) and
  [stage probe](../bench/low_expression_stages.rs) add the coverage mode.
  They reuse the [temporary patch](../bench/low_expression_probe.patch),
  [exact joins](../bench/low_expression_stages.py) and
  [original tests](../bench/test_low_expression_attrition.py).
  The [exact report](v3_low_expression_attrition.md) gives full-panel
  reproduction for the [original table](evidence/v3_low_expression_attrition.tsv)
  and [27 supported IDs](evidence/v3_low_expression_supported.tsv).

The new `--targets` file includes every low ID. Filter for `edge=0` and
`10*covered >= 9*length` for the broader misses. `assignment`, `stage` and
`raw` come from the exact analysis, with `raw` in bases. `covered`,
`replicated`, `specific` and `both` are the four base unions. `holes`
and `max_gap` refer to the first. Missing data use a dot. Coordinates are
zero-based. For graph observations `seeds` lists offsets, `transitions`
counts eligible spacings and each `mask` marks adjacent pairs in that order
(1 present, 0 absent, x ineligible). `hits` counts present positions,
`bases` their union, `runs` connected stretches and `chain` the longest
stretch in bases. An empty mask has no steps.

`cuts` lists first-pass deletions as comma-separated tuples with colon fields
for offset, count, competing maximum, varied flag, paired flag and later
on-reference partner offsets joined by + (empty if none). `weak`, `touch`
and `nearby` count deleted positions, paired positions and left positions
with such a partner. `links` lists gap start, oriented flanking segments,
fragment votes, selected bridge flag and emitted adjacency flag.
`link2` and `unused2` count breaks. `record` gives the selected FASTA ID,
query span/length and reference span/length.

To extract the 52 exploratory targets and see the votes for each unused
bridge, run this after producing `all.tsv`.

```sh
"$py" -BS - "$out/all.tsv" <<'PY'
import csv
import sys
with open(sys.argv[1]) as source:
    for r in csv.DictReader(source, delimiter="\t"):
        if r["edge"] != "0" or 10*int(r["covered"]) < 9*int(r["length"]) or r["links"] == ".":
            continue
        hits = []
        for item in r["links"].split(","):
            pos, a, b, n, bridge, used = item.split(":")
            if a[:-1] != b[:-1] and int(n) >= 2 and (bridge, used) == ("1", "0"):
                hits.append(item)
        if hits:
            print(r["sample"], r["target"], *hits, sep="\t")
PY
```

## Checks performed

The full coverage command produced 15 sample rows and 62,454 detail rows.
The driver verified SHA-256 of the frozen table, minimap2, both compressed
catalogs and each R1 + R2 + quantification byte stream. All release
and probe FASTA digests, counts (233,492 records including 153 appended),
k comparisons and direct byte checks passed. Release match90, match95 and
independent low90 agreed with the frozen panel. The driver compared both
original evidence tables by sample byte for byte, including all 27 supported
records. Snapshot coordinates, deletion masks, gap flanks and the graph-wide
nomination count versus the reported first-pass removals also checked out.
I checked all 62,454 ID pairs against the quantifications, reaggregated the
four raw unions from target rows and independently recomputed graph base
sets and longest chain spans from the masks for all 1,301 raw passes.
The bridge extraction above yielded 52 IDs and 58 observations.

The separate SRR4733601 coverage command matched both the sample row and
all 4,371 detail rows byte for byte. The original sample command reproduced
its exact summary and six supported records and wrote 4,371 detail rows.
The five focused modules passed 47 tests, including three Rust fixtures
run inside two Python tests. All three diagnostic Rust sources passed rustfmt.

For the degree spot check I reran the disposable SRR4733601 probe with
the same coverage targets and an empty exact watch list. To repeat the
observation, log the following in the temporary coverage module inside
`snapshot` immediately before `mask.push`, and inspect offset 37 in the
sample run's stderr. The extra logging preserved the release digest.

```rust
if census.is_some() && a != Handle::NONE {
    eprintln!("degree {name} {} {} {}", w[0].pos, g.outgoing(a).count(), g.outgoing(a.rev()).count());
}
```
