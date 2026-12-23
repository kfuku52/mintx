# Local multi-k rescue at paired transcript ends

## Decision

**Keep the current default.** The local k−4 pass found 82 compatible
walks missed at native k, but just one additional all-expressed 90%
target exclusive to this arm. It also missed one reached exclusively
by the native control. Both passes added **13** one-to-one matches at
90% and **three** at 95%. Neither improved independent low-expression
matching. Neither gave a qualifying edge to **any of the 18 earlier
gains or the 1,083 screened misses**, even at the relaxed pair threshold.
The short pass added 43% to measured panel wall time as a separate
process. The main limitation for the low-expression objective was
finding two emitted flanks linked by reads before choosing local k.

### Recovery on the 15 paired libraries

Totals use 15,761,789 pairs, 234,507 expressed library–transcript IDs
and 62,454 low IDs. All arms retain the 233,492 baseline records.
The primary comparison requires ≥2 distinct coordinate pairs. The
last two rows include the one-coordinate extras as a sensitivity check.

| Output | Records | Match90 | Match95 | Low90 | Low95 | Precision90 % | F1 90 % | Precision95 % | F1 95 % |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Release | 233,492 | 11,116 | 4,760 | 233 | 98 | 4.76076 | 4.75044 | 2.03861 | 2.03419 |
| Native ≥2 | 233,606 | 11,129 | 4,763 | 233 | 98 | 4.76400 | 4.75483 | 2.03890 | 2.03498 |
| Short ≥2 | 233,628 | 11,129 | 4,763 | 233 | 98 | 4.76356 | 4.75461 | 2.03871 | 2.03488 |
| Native ≥1 | 233,711 | 11,132 | 4,764 | 233 | 98 | 4.76315 | 4.75505 | 2.03841 | 2.03495 |
| Short ≥1 | 233,775 | 11,135 | 4,765 | 233 | 98 | 4.76313 | 4.75568 | 2.03828 | 2.03510 |

Primary all-expressed recall rose from 4.74016% to 4.74570% at 90%
and from 2.02979% to 2.03107% at 95%. F1 at 90% increased in six
libraries at native k and five at short k, stayed flat in four in
each arm and fell in the rest. Each arm gained 13 first edges at
90% and three at 95%, counting newly reached IDs. All old query edges
and the original matching sizes on the prefix were preserved. None
of the 236 old low90 positives lost an edge or changed assignment.
There were no new low90 or low95 positives in the primary outputs.

| Group | Attempts | Walks native / short | Added native / short | Match90 gains native / short |
|---|---:|---:|---:|---:|
| Arabidopsis, 11 libraries | 4,750 | 192 / 250 | 88 / 114 | 9 / 10 |
| Drosophila, 4 libraries | 1,446 | 49 / 54 | 26 / 22 | 4 / 3 |
| k 23 → 19, 2 libraries | 2,286 | 100 / 131 | 50 / 57 | 4 / 3 |
| k 25 → 21, 8 libraries | 3,099 | 106 / 136 | 52 / 67 | 5 / 6 |
| k 31 → 27, 5 libraries | 811 | 35 / 37 | 12 / 12 | 4 / 4 |

Species and k are alternative groupings. The shared 105 extra sequences
alone raise match90 to 11,128. Of 31 short-only primary additions,
one brought a new expressed target on SRR5285482. Of nine native-only
additions, one did so on SRR11541883. Even where aggregate counts
tie, shortening changes which targets qualify. Most of the small
benefit is reproducible with the same rescue at ordinary k.

### Where the local rule stopped

Of 466,984 physical ends, 380,567 had a usable unique seed and
285,143 recruited a read. Of 1,487,089 recruited pairs, 158,351
had both reads anchored. Of these, 147,277 were on the same record
and one was too far apart. The other 11,073 votes defined 6,322
links. Rejecting 20 crowded and 106 competing links left the same
6,196 attempted neighborhoods in both arms. Only 2,350 had at least
two initial votes.

| Outcome per attempted link | Native | Short |
|---|---:|---:|
| Endpoint edge absent | 1,107 | 1,069 |
| Disconnected within bound | 4,434 | 4,211 |
| Cycle / search cap | 76 / 7 | 113 / 11 |
| Multiple solutions | 62 | 108 |
| Excess overlap / parent disagreement | 213 / 56 | 275 / 105 |
| **Compatible walk** | **241** | **304** |
| ↳ No passing placement | 22 | 21 |
| ↳ One distinct placement | 105 | 147 |
| ↳ Two or more, emitted | 114 | 136 |

All 82 short-only walks came from native disconnections (77) or missing
endpoint edges (5). All 19 native-only walks encountered a cycle (15)
or multiple solutions (4) at short k. These are measured first failures
of the local procedure. A connection does not establish the correctness
of a transcript. The native walks had 500 exact pairs, 486 after coordinate
collapse. Short had 595 and 579. There were no exact/RC duplicate
rejections or duplicate outputs. The primary records added 165,741
and 185,030 bases respectively to 168,343,109. Only nine native and
13 short records spanned a positive gap. The rest overlapped or abutted,
with the same read-derived walk requirement throughout.

### Tracing the earlier misses

For the [prior screen](v3_low_expression_coverage.md), freeze ≥90%
raw base union at ordinary k among low IDs without an edge. To assess
whether rescue reached plausible parents, associate each ID with any
baseline query aligned for ≥100 columns at ≥95% identity, allowing
partial placements. Count a link if either parent is in this set.
Also count links with **both** parents in it. These are post hoc
associations, without requiring that the alignments reach the joined
ends or agree in order and orientation. They can overstate opportunities.
Unreported or very short alignments can hide real ones.

* Of 1,083 misses (726 plant, 357 fly), 872 had any such parent.
  Links touched 123 and attempts touched 119. Only **81** had an
  attempted pair of aligned parents. Walks touched seven IDs at native
  k and eight at short k. Primary emissions touched three in each arm,
  SRR27930027 `FBtr0304904`, SRR8270463 `FBtr0334887` and SRR5262995
  `AT3G28715.2`. None reached reciprocal 90%.
* Of the [18 previous whole-library short-k gains](v3_low_expression_short_k.md),
  17 had some aligned parent. Just two had a link touching one. Both
  parents aligned for the two attempts touching SRR5285482 `AT1G71920.2`
  and the one touching SRR15294172 `AT3G11560.3`. No compatible walk
  survived in either arm. This test cannot recreate changes in whole
  paths, trimming, coverage or single-ended extensions from global k.

The small target file gives counts per ID and mode. `parents` counts
aligned baseline records. `links`, `attempts`, `walks`, `kept` and `one`
count incident links through the funnel. `both` and `both_tried` require
both parents. `edge` and `matched` are primary low90 outcomes, `edge1`
uses ≥1 placement. In the sample table `screen_` counts IDs with
each observation. `prior` is the previous gain count and `recovered`
and `recovered1` count those regaining an edge. Use `--details` for
all 2,166 ID and mode rows.

### Extra record quality

| Queries | Records | q90 | Reciprocal expressed 90 | Split | Split5 | Conflict |
|---|---:|---:|---:|---:|---:|---:|
| Baseline | 233,492 | 190,530 | 15,717 | 1,594 | 956 | 3,518 |
| Native primary extras | 114 | 102 | 13 | 3 | 2 | 0 |
| Short primary extras | 136 | 121 | 13 | 4 | 3 | 0 |
| Native one-coordinate only | 105 | 88 | 3 | 4 | 2 | 0 |
| Short one-coordinate only | 147 | 126 | 6 | 5 | 2 | 0 |

Of the primary extras 109 native and 131 short had any qualifying
catalog placement. All primary q90 extras had a spanning placement, but only
15 in either arm were reciprocal at 90% against any catalog ID.
None of the 13 with an expressed edge hit exclusively old targets.
Split flags affected 2.63% and 2.94% of primary additions against
0.68% of baseline. The denominators are small. The modest all-expressed
gains, additional warnings and reread cost give little reason to
adopt this pass for low-expression rescue. This panel motivated the
experiment and supplies no independent validation.

### Costs on the same host

Each round ran one four-thread assembly then both serial postprocessors
on that FASTA. Warm all three once per library. Alternate which local
pass goes first by frozen library index and reverse each round. Measure
four rounds on each library below and one on each of the other 13.
Keep every observation. Values are medians, with panel sums for time
and maximum library medians for memory. The two local columns are
incremental. The scan is a subset of local wall time.

| Workload | Metric | Release | Native | Short |
|---|---|---:|---:|---:|
| SRR15294172 | Wall s | 5.247 | 3.388 | 3.394 |
| | CPU s | 13.549 | 3.382 | 3.387 |
| | Peak MiB | 740.3 | 237.0 | 237.2 |
| SRR27930027 | Wall s | 6.179 | 3.576 | 3.427 |
| | CPU s | 16.819 | 3.537 | 3.418 |
| | Peak MiB | 607.7 | 130.2 | 131.6 |
| Panel | Wall s | 78.516 | 34.511 | 34.043 |
| | CPU s | 183.777 | 34.279 | 33.862 |
| | Peak MiB | 1,499.1 | 237.0 | 237.2 |
| | Read scan s | — | 26.956 | 26.701 |

Adding one pass gives 113.027 s (+44.0%) or 112.559 s (+43.4%)
and +18.7% or +18.4% CPU. Separate peaks do not add. Launch-to-wait
includes FASTA, report or trace and sensitivity I/O. Darwin wait4
reports user + system CPU and RSS bytes divided here by 2²⁰. Exclude
builds, validation, reference work and scoring. Rereading both FASTQs,
decompression, placement and binning took 78% of local wall in each
arm. On four libraries each pass cost more wall than the assembly.
No idle gate. SRR27930027 assembly wall ranged from 5.74 to 12.09 s.
Short versus native wall differences there ranged from −9.13% to
+0.01%, versus −1.41% to +0.70% on SRR15294172. Cache and host
variation limit speed comparisons. These timings cannot predict
integrated cost or peak memory.

## Rule fixed before scoring

Use only ordinary transcript FASTA and the two raw mates for rescue.
Treat an emitted end as a potential stall. Use exact high-complexity
21-base seeds sampled every eight bases in the terminal 320, unique
at all positions in the entire assembly on either strand. Scan offsets
0–7 of the mate. Require ≥28 bases on the flank and exact agreement
through the read or the end. Mask Q<10. Index both physical ends.
Retain pairs with either mate anchored, including the opposite read.
Reject overloaded ends (>256 pairs) and competing partners, even a
single alternative. Consider different records in inward geometry
only. One unordered pair of physical ends defines one attempt.

Build a separate directed de Bruijn graph of observed read k-mers
(both strands, no parent edges) per attempt, with nodes of length k−1.
Use either the ordinary auto k or k−4. Walk from just before the last
32 bases on the left to just after the first 32 on the right. Allow
up to 32 bases overlap or 200 intervening bases. Reject ambiguity,
cycles or search exhaustion (8 forks per path, 4,096 visits).
Require the reconstructed sequence to preserve both parents exactly.
Require two distinct pairs of outer coordinates in inward orientation
with complete exact reads, ≥28 unshared bases per flank and span
between the longer read length and 600 bases inclusive. Count either
mate order once per coordinate pair. Score ≥1 as a nested sensitivity.
Suppress exact and reverse-complement duplicates. No chaining,
interpolation, voting from references or panel-specific thresholds.

### Implementation details and scope

The postprocessor gets k, the release FASTA, R1, R2 and a new output
directory. It has no reference or expression inputs. Parents must be
ordered tx records of ≥150 ACGT bases. A broken end here means a possible
continuation suggested by another emitted record and paired evidence.
There is no claim that the assembler stopped at a missing graph edge.
There is no way to target a completely absent second flank in this trial.

* The standalone Rust example uses the project's FASTQ reader in lockstep.
  Check pair IDs by first token with optional /1 and /2, order, counts,
  sequence and quality lengths, printable Phred+33 and 1–512 base reads.
  Use normalized ACGTN. A seed needs at least three copies each of at
  least three bases. Sample from either tip at offsets 0, 8, … with the
  entire seed inside the window. Count occurrences of the canonical word
  over the **whole** FASTA, including other positions on the same parent.
  A matching seed can face either end. Reject inconsistent placements.
  Require the read to start inside the parent, ≤320 bases from the tip.
  The whole on-parent part must agree. Unknown or masked bases break
  words and cannot support an exact placement.
* A pair with two anchors on different records votes for their physical
  ends unless even 32 bases of overlap would give span >600. Canonicalize
  by parent order, orient the first read forward and the second reverse
  on the joined sequence. Either R1 or R2 can come first. A competing
  end vetoes the link before graph or coordinate checks. Crowding is
  checked first. A graph sees the union of the two bins with pair ordinals
  deduplicated, at most 512 pairs. An unplaced mate can contribute edges.
* Enumerate walks from the k−1 bases immediately before the left rim to
  the k−1 bases immediately after the right rim. Each directed edge
  spells a whole observed k-mer. One observation suffices. Follow all
  choices in ACGT order, stopping at the first arrival per path. Reject
  a second solution, any visited directed cycle on the current path,
  or exceeding a search cap even on a dead branch. Stop extending at
  k−1 + 64 + 200 steps. Reject too much overlap or any contradiction
  with the two parents. Thus even an exact parental overlap requires a
  graph traversal. A positive gap must be spelled by reads.
* On that sequence recheck **both full reads** of each voting pair and
  the inferred span. Collapse equal left-start, exclusive-right-end
  coordinates. Different starts or ends are evidence for distinct
  fragments, without molecular barcodes. A paired fragment need not
  sequence the entire gap. Single-observation edges can encode errors,
  shared sequence can mislead placement and sparse exact anchoring can
  miss real links. The fixed span bound is a proxy for library geometry.
* Keep original bytes and append consecutive tx IDs in sorted link order.
  Exact/RC collapse checks base and accepted records. Process the primary
  set before the one-coordinate extras. The latter have separate disjoint
  IDs and a separate FASTA. Neither becomes input to another attempt.

### Reading the evidence

Each row reports **baseline plus primary additions** unless prefixed
`base_`, `added_`, `pe1_` or `one_`. Resource fields without a prefix
refer to the incremental standalone pass. Use one row per library for
the common baseline. `ends` counts physical ends with a unique seed
in range, `seeded` those recruiting a read. `recruited` counts pairs
anchored on either end, `two` those anchored on both mates. Subtract
`same` and `far` to get `votes`. `links` groups votes by unordered ends.
`attempts` excludes `crowded` and `competing`. `multi` counts attempts
with ≥2 votes before the final placement and coordinate checks.

For each attempt count the first rejection or success. `absent` lacks
the necessary outgoing or incoming edge. `disconnected` has both but
no bounded path. `cycle`, `complex` (visit or fork cap), `multiple`,
`overlap` and `discordant` reject unsafe reconstructions. `walks` counts
unique, length-compatible, parent-preserving walks. These partition into
`unsupported`, `duplicate`, `one` and `added`. `exact` and `distinct` total
passing pairs before and after coordinate collapse. `gaps` counts primary
emissions with positive gap. `only_walk` and `only_kept` count links
succeeding only in this arm at those two stages. `other` gives the opposite
arm's outcomes for the exclusive walks. `shared` counts shared primary
extra sequences on either strand and `shared90` rematches just these plus
baseline. `only_hits` counts expressed IDs with a new edge at 90% exclusive
to this arm. `pe1_` rematches the primary graph plus all one-coordinate
extras. `one_` warnings concern only the latter.

### Scoring

Use [libraries(), REFS and the frozen scoring code](../bench/orf_default_comparison.py).
Use the [branch rows](evidence/v3_orf_default_comparison.tsv) for
verification. Run unflagged MinTx 0.3.11 from a disposable source copy
with the local program as a separate Cargo example. The baseline command is

```sh
mintx assemble -1 R1 -2 R2 -t 4 -o FASTA --report REPORT --scratch-dir TMP
```

The engine is v3 eukaryote with ORF branching on, extension off, minimum
length 150, code 1 and ATG starts. High-depth and fragment storage use
auto. The assembler keeps its ordinary syncmer s = k−8. The local graphs
use all observed words without syncmer selection. No full smaller-k
assembly is run.

Check SHA-256 of compressed R1 then R2 then Salmon quant.sf, both cDNA
catalogs, minimap2, the branch table and both earlier short-k tables.
Check release depth, settings, ORF count, record and base counts, IDs,
FASTA digest, eligible counts, baseline matching and warning counts.
Use the supplied `work/v2-fuzzy-gap-ab/tools/minimap2-2.30/minimap2`
2.30-r1287, index each species with `-t 4 -x asm5` and align with
`-t 4 -x asm5 -c --secondary=yes -N 20`. Align the full release and
each full primary FASTA independently. Check the release FASTA and PAF
are byte prefixes, and the original expressed and low edge sets per
query are unchanged. Map nonempty one-coordinate extras separately.

Count an edge for a single reported alignment, including secondaries,
with block ≥100, identity ≥95% and coordinate span ≥90% (or ≥95%)
on **each** sequence. Use maximum one-to-one matching within library,
independently for Salmon TPM ≥1 and 1 ≤ TPM <5. Cross-check with the
original three scores. Counts pool across libraries. `gain_` counts IDs
obtaining a first edge regardless of matching. `low_reassigned` checks
old low90 membership under the [lexical tie rule](../bench/low_expression_stages.py).
For all-expressed M matches, E eligible and O outputs, precision is
M/O, recall M/E and F1 is 2M/(O+E). Incomplete catalogs, estimates near
TPM cutoffs and limited secondary placements can affect these proxies.

Use the [previous query audit](../bench/low_bridge_retry.py) at the same
identity and block floors. `aligned` means any qualifying catalog hit,
`q90` also covers ≥90% of the query, `bi90` requires both spans and
`expressed` further requires TPM ≥1. `old_only` restricts the latter
to extras hitting only IDs already hit. `span` requires a q90 alignment
reaching 28 bases past both sides of the gap or overlap. `conflict`
flags q90 hits to multiple genes (catalog tag or ID before the first
dot). `split` requires two placements on different genes or strands,
each spanning at least max(100, min(200, floor(query length / 4))) on
the query with overlap ≤25% of the shorter span. `split5` requires
both MAPQs ≥5. These flag risks and cannot establish an error rate.

## Reproduction and files

Use the supplied project root, supplied input triples and local offline
Cargo cache. This comparison used Darwin arm64, macOS 27.0.1, Python
3.14.7 and Rust/Cargo 1.94.0. The driver makes temporary sources,
targets and per-library scratch. It builds with
`cargo build --release --bin mintx --locked --offline -j4 --example local_multi_k`.
For the panel I built these two executables in advance and used the
driver's `run` function with them. The CLI combines these steps.

```sh
export PATH="$HOME/miniforge3/envs/biased-coin-rust-arm64/bin:$PATH"
py="$HOME/miniforge3-arm64/bin/python3"
out=$(mktemp -d)
export CARGO_TARGET_DIR="$out/target"
"$py" -BS -m unittest bench.test_local_multi_k
rustfmt --edition 2021 --check bench/local_multi_k.rs
"$py" -BS bench/local_multi_k.py --sample SRR15294172 > "$out/one.tsv"

"$py" -BS bench/low_expression_coverage.py --targets "$out/coverage.tsv" > "$out/check.tsv"
cmp "$out/check.tsv" docs/evidence/v3_low_expression_coverage.tsv
"$py" -BS bench/local_multi_k.py --coverage "$out/coverage.tsv" \
    --targets "$out/gains.tsv" --details "$out/full.tsv" > "$out/panel.tsv"
cmp "$out/gains.tsv" docs/evidence/v3_local_multi_k_targets.tsv
"$py" -BS - "$out" <<'PY'
from pathlib import Path
import sys
from bench.local_multi_k import rows
def stable(p):
    return [{k:v for k,v in r.items() if not any(x in k for x in
             ("wall_s", "cpu_s", "rss_mib", "scan_s"))} for r in rows(p)]
d = Path(sys.argv[1])
saved = stable("docs/evidence/v3_local_multi_k.tsv")
assert stable(d/"panel.tsv") == saved
assert stable(d/"one.tsv") == [r for r in saved if r["sample"] == "SRR15294172"]
PY
```

Without `--coverage`, the driver recompiles the original raw scanner
and rederives the screen on the requested libraries. With it, the driver
requires the SHA-256 of the complete frozen 62,454-row listing. Both
paths check the original per-library screen sizes, eligibility, old
positives and inclusion of all earlier gains. Assembly has no access
to the evaluation tables through its arguments.

The eight delivered files are

* [This report](v3_local_multi_k.md), [30 sample and mode rows](evidence/v3_local_multi_k.tsv)
  and [the earlier gains in both modes](evidence/v3_local_multi_k_targets.tsv)
* [Driver](../bench/local_multi_k.py) and [tests](../bench/test_local_multi_k.py)
* [Standalone Rust program](../bench/local_multi_k.rs),
  [recruitment](../bench/local_multi_k_reads.rs) and [graph search](../bench/local_multi_k_graph.rs)

### Verification

The panel passed 36 release runs, 72 local passes, 45 full alignments
and 22 single-coordinate mappings. Warmup and measured FASTA, counts
and trace hashes agreed within each arm. The regenerated coverage
summary was byte identical and its detail digest matched. I checked
2,166 target rows and the sample totals. A fresh SRR15294172 CLI run
without cached coverage reproduced all 107 non-timing fields per mode
and 290 target rows. Executable hashes varied across temporary builds.
Panel SHA-256 values were
`27343abe4b1d76b24513325d1a12c1697b10f6bc8b11edfde73f5be30cd5a047`
for MinTx and
`bc503365ee3f061b080f932ee02b06258b108c15e279d30f8bbddc90106ea6b4`
for rescue.

The 13 focused Python tests and 11 Rust tests passed, including a
synthetic 40-base gap with only 20 bases of read overlap. k=21
recovered it in all parent orientations and gained a synthetic low90
match, while k=25 stayed disconnected. The seven earlier focused
modules also passed 65 tests. Rust formatting and checksums of 128
pre-existing project files passed. The copy has no Git metadata.
