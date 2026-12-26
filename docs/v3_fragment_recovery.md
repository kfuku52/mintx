# Recovering transcripts through crowded junctions

Across eight 5M-pair eukaryote libraries, the new default raised mean
bi90 F1 from **11.576% to 11.702%**, with **167 more one-to-one matches**
and 677 fewer partials. It helped most in Salpingoeca and Dictyostelium.
The small increase in total chimera candidates (1,339 to 1,342) and the
individual target losses below are reasons to inspect joins.

## Where the paths broke

Development used Salpingoeca and Naegleria. The Rust source and executable
were frozen before testing the other six eukaryotes, including rice and
Chlamydomonas. The holdout applies only to this change. Other Mintx
studies used these libraries.

The [diagnosis](evidence/v3_fragment_diagnosis.tsv) starts with full-catalog
queries covering ≥90% of themselves at ≥95% identity over ≥100 aligned bases
against an eligible RNA. Any bilateral hit removes the query from the partial
set, including assignment ties. A partial is redundant here if **all** of
its eligible hits passing the query test are to targets with a bilateral
hit elsewhere. An open end has a GFA successor. A simple exit has exactly
one successor and at least two fragment votes to it. Neither identifies the
correct isoform by itself.

For targets without a bilateral hit, the analysis paired distinct partials
that added bases on opposite sides. It maximized the union of their target
intervals, then outer span and matches. Each target contributes at most
once. The target strand orients each path for diagnosis only. A positive gap counts bases
between alignments, including alignment clipping effects. It does not prove
that the reads lack those bases.

|Baseline full catalog|Salpingoeca|Naegleria|
|---|---:|---:|
|Partial queries|11,300|6,852|
|Redundant / multiple targets (can overlap)|474 / 253|1,134 / 114|
|Remaining with open end / supported simple exit|4,165 / 443|933 / 128|
|Missed targets with partials|5,235|2,518|
|With complementary pieces|2,703|1,079|
|Best pair spans ≥90% / covers ≥90% by union|469 / 307|443 / 285|
|Of those spanning ≥90%, positive gap|286|303|
|Shared oriented segment / reachable in ≤8 links / neither|22 / 109 / 338|24 / 8 / 411|
|Reachable with ≥4 fragment votes across the ends|90|5|
|Two dead ends / any votes / unique partner|259 / 36 / 17|391 / 63 / 10|
|Unique with compatible depth / also ≥6 exact overlapping bases|15 / 1|10 / 0|

Reachability starts at the left path's last segment, includes existing
bridges and stops above 4,096 frontier segments. Longer routes may exist.
A unique partner here means reciprocal dead ends with ≥2 linking fragments
and no other dead end getting ≥2 in either direction. Both segment depths
must be ≥1.5 and within threefold. Only 6 and 16 dead-end pairs respectively
had compatible depth and ≥16 exact terminal bases in common even without
requiring votes. Filling gaps or relaxing overlaps had little direct support.

### Choosing a route

For the same spanning pairs, the screen looked for long flanks (graph
span greater than k) within the last 12 segments at each facing end.
In Salpingoeca, 138 pairs had ≥3 fragment votes between flanks, and 123
also passed the local depth test. In Naegleria the counts were 13 and 8.
From each flank the screen traced the highest-voted exit at each step
(≥3 votes, ≤64 exits, ≤12 steps), requiring the same route in reverse
and agreement with both existing ends.
In Salpingoeca, forbidding any rival vote left 26 routes. Requiring the
winner to have twice the runner-up's votes gave 50, and four times gave
49. Of the latter, 44 crossed a fork with >8 arms, versus zero in
Naegleria. The fourfold threshold gave an extra margin at the cost of one
route. This screen omits the walker's additional vetoes below.
It cannot predict seed order or the effect of extending past the far flank.
Of the 469 Salpingoeca targets, 46 acquired a bilateral hit, all from the
131 shared or reachable cases, including 43 of the 44 screened crowded
cases. None of the 443 in Naegleria did. A seed can also extend into
sequence missing from the initial output, without a second emitted piece.

The new default applies to the initial paired eukaryotic walk without a
long-read library or `--keep-short-fragments`. It runs only when the existing
continuation stops at a junction with more than eight arms on either side.
It tries one route from the most recent long flank to the next long flank.

* Follow at most 12 transitions and 180 internal bases. Every step needs
  at least three fragment votes from that same flank, at least four times
  the runner-up and at least two votes across the adjacent segments.
  Each fragment contributes at most once to an oriented link. Counts do
  not distinguish a mate crossing from a read spanning a junction.
* Require the same route from the opposite flank, with a fork in each
  direction. Reject degrees above 64, repeated segments, segments supported
  only by repeated starts, and additions revisiting the seed path. Require
  at least two adjusted observations at each facing edge and local depths
  within threefold. This compares the two flanks, since depth inside a
  shared repeat can be much higher.
* The route must include the entire existing suffix. Only its new steps
  consume the remaining extension budget. Normal walking resumes at the
  far flank. No bases, edges or votes are synthesized. Regular path spelling,
  coverage, filtering, phasing, ORF passes, representative selection and
  quantification use the resulting walk. The rule sees no references,
  accessions, target IDs or alignments.

## Matched study

Changes below are final minus baseline. F1 changes are percentage points.
Matches are one-to-one. Gains and losses count distinct eligible IDs with
any bilateral hit and can differ from assignment changes.

|Eukaryote|Full ΔF1|Δmatches|Δpartials|Δchimera|IDs +/−|Representative Δmatches|
|---|---:|---:|---:|---:|---:|---:|
|Rice|+.0234|9|−9|−1|61/52|8|
|Chlamydomonas|+.0233|5|−16|0|5/0|5|
|Salpingoeca|+.5379|84|−443|−1|122/38|73|
|Tetrahymena|+.0025|1|0|0|1/0|1|
|Dictyostelium|+.3759|54|−140|−1|62/5|50|
|Emiliania|+.0207|8|−35|4|11/2|5|
|Guillardia|+.0287|6|−37|2|11/5|7|
|Naegleria|−.0019|0|3|0|0/0|0|

Full bi95 F1 rose from 6.601% to 6.700%. Excluding Salpingoeca left
+0.0675 points and 83 matches. Excluding both largest contributors left
+0.0161 points and 29 matches. The six outside development gained 0.0791
points. The matched-reference subset gained 0.0857 points. The
reserved pair gained 0.0233 points and 14 matches. Chlamydomonas,
Salpingoeca, Emiliania and Streptomyces have exploratory reference labels.

Of 273 newly covered IDs, 243 had baseline partials and 130 had several.
There were 102 losses. At twice the cost per loss the balance is +69
overall but −38 on the reserved pair. All 52 rice losses exchanged IDs
with 52 gains among 510 identical 3,383-base RNAs. The same three query
sequences hit this family in both runs. Counting distinct reference
sequences instead gives 218 gains and 50 losses overall, 14 and zero
on the reserved pair. This check leaves the frozen scoring intact.
Outside rice all 50 lost IDs still had ≥90% target coverage but fell short
on query coverage, consistent with overextension. Such joins could obscure
real transcript ends even when the chimera screen is negative.

Representative mean F1 rose from 13.512% to 13.654%, with 149 more matches
and 605 fewer partials. Neither catalog changed a library's short-hit,
complete or duplicated marker count. No catalog contained an exact
duplicate including reverse complements. All bacterial FASTAs, maps,
confidence tables, non-timing report fields, CDS and marker digests
matched between builds. These controls and the gains in both F1 and recovery
supported keeping the rule on by default.

### Full catalogs

[All 48 cells](evidence/v3_fragment_panel.tsv). Percentages are equal-species
means within each domain. Counts are sums. E and B denote the eight
eukaryotes and four bacteria.

|Tool|E F1 %|Matches|Partials|E chimera %|E C/D|B CDS %|CDS|B C/D|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|Mintx final|11.70|25,094|86,094|0.45|690/298|86.67|15,712|431/353|
|TransLiG|12.25|17,878|41,561|7.22|676/185|83.00|15,038|417/243|
|rnaSPAdes|10.73|20,745|78,336|0.54|677/65|83.86|15,262|427/175|
|RNA-Bloom|10.36|22,091|114,315|0.81|645/229|80.31|14,716|423/329|

TransLiG led on mean full F1. Mintx covered more targets with many more
partials and duplicated markers. Eukaryotic short hits are unavailable
for archived competitors.

### Representatives and longest subsets

[All 36 selections](evidence/v3_fragment_selected.tsv). Graph representatives
and longest-per-group picks answer different questions. RNA-Bloom lacks
this archived grouping. No subset gets a separate resource measurement.

|Selection|E F1 %|Matches|Partials|E chimera %|E C/D|B CDS %|CDS|B C/D|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|Mintx representatives|13.65|22,151|68,029|0.38|681/30|86.20|15,624|428/184|
|TransLiG longest|12.36|16,283|39,433|7.24|664/114|82.04|14,838|401/189|
|rnaSPAdes longest|10.56|19,770|77,363|0.41|662/23|80.80|14,663|383/89|

The [archived comparison](phase1_completeness.md) supplied competitor
rows only. The driver checks table hashes, receipts, trials, QC, reference
hashes, denominators and native inventories. Their SHIROKANE timings
and sampled process-group RSS differ in host and accounting from local
warm Mintx measurements. They cannot establish a relative speed or memory
advantage. The archived native scorer used 0.5.1 and the same estimator.

### Independent Arabidopsis check

SRR5285482, SRR11214545 and SRR15294172 played no role in tuning this rule.
The check followed the
[Arabidopsis protocol from the redundancy study](v3_redundancy.md#independent-arabidopsis-validation).
Both mates and the Salmon file for each library matched the
[recorded input hashes](evidence/recovery_inputs.tsv). Both source digests
matched the corresponding 12-species builds exactly.

Pairs show baseline → final. Counts are sums across the three libraries.
Mean bi90 F1 gives each library equal weight.

|Metric|Full|Representatives|
|---|---:|---:|
|Records|60,975 → 60,980|52,132 → 52,136|
|Partials|48,799 → 48,798|43,270 → 43,272|
|bi90 one-to-one matches|3,311 → 3,313|3,015 → 3,016|
|bi95 one-to-one matches|1,046 → 1,047|941 → 942|
|Mean bi90 F1 (%)|5.2380 → 5.2412|5.1369 → 5.1387|
|union90|4,299 → 4,301|4,039 → 4,040|
|One-to-one matches at 1 ≤ TPM < 5|78 → 78|72 → 72|

The changes were small. Unchanged low-expression counts can hide gains
and losses of individual transcripts.

## Measurement and limits

The [local table](evidence/v3_fragment_recovery.tsv) compares two 0.7.0
release builds. The benchmark included unrelated I/O edits committed later,
so the recorded `supplied_head` alone cannot reproduce the measured tree.
The [manifest](evidence/v3_fragment_recovery.json) records both
`phase1_plan.source_hash` values, the baseline file hashes and the reverse
edits. It retains the original `measured_driver_sha256` separately from
`driver_sha256` for the writer that puts `records` last in all three catalog
tables. No historical Mintx scores enter either comparison. A separate
baseline probe exported the compact graph's directed fragment links and
local depths. Its two FASTAs, confidence and map were byte-identical to
the baseline run in both development cases.

The 66-receipt Phase 1 cutoff, frozen package, QC and command records,
raw mate digests, nested 1M and 5M samples (seed 20261221), references
and eligible IDs were checked with the read-only helpers. Each execution
used identical uncompressed 5M pairs, four threads, auto high depth and
fragment storage, and the panel organism. Assembly used code 1 for
eukaryotes and 11 for bacteria. Each map and ordered FASTA subset passed
`phase1_representatives.subset`. The same baseline binary scored both
catalogs against the pinned native v2 inventories, 125 eukaryotic and
116 bacterial markers. Tetrahymena uses code 6 for scoring only. C includes
D. These estimates are distinct from official BUSCO calls.

Scoring follows [the frozen definitions](v3_redundancy.md#measurement).
Minimap2 2.31-r1302 aligned each catalog separately. bi90 adds ≥90% target
coverage to the query test above. F1 (%) is 200 times maximum one-to-one
matches divided by records plus eligible targets. bi95 raises both coverage
thresholds to 95%. Bacterial CDS recovery uses the original expressed ID
set, BED and circular origins. Short outputs are <300 nt, short hits use
separate bi90 matching on RNA <500 nt or CDS recovery below 300 nt.
Chimera percentages and partial percentages use all records as denominator.
Chimera candidates are a proxy. Blank fields are unavailable or inapplicable.

Local wall seconds and process peak RSS bytes include both catalogs and
their output files, reported once on the full row. After the two initial
runs, one warm pair ran back to back per library with final first at odd
one-based panel positions. Every repeat rechecked both input digests and
all deterministic outputs. The shared Apple M2 Max had 64 GiB RAM, macOS
27.3.1, Rust/Cargo 1.100.1 and Python 3.14.7. Initial measurements include
development and transfers. Transfers could overlap some repeats.
There was no cache reset. Auto chose disk throughout. Warm wall totals
were 316.3 and 291.9 s, peak RSS 1.602 and 1.599 GiB. Median paired
changes were −6.2% and −0.03%. Wall changes ranged from −36.7% to +30.3%.
Guillardia took 3.07 s longer, including 2.25 s in unchanged graph
construction. Naegleria inference took 5.06 versus 3.61 s. One warm pair
cannot resolve a small timing effect.

## Replication

The two Python test suites run offline in a current checkout. They check the
evidence and exercise restoration on a small fixture. To replay the measured
builds, start at the repository root with `HEAD` at the revision containing
this evidence. Use a temporary directory outside any Git worktree. Export
the source with the measured I/O changes, apply only the fragment recovery
changes to the crates and tests there, then add the scripts and evidence.

The `build` action checks the candidate source digest before restoring the
baseline. It verifies the baseline digest and the complete file map, including
`tests/`, before compiling. Separate Cargo target directories prevent stale
binary reuse. Use Python 3.14 and a populated offline Cargo cache.

```bash
set -euo pipefail
umask 077
scratch=$(mktemp -d)
tree="$scratch/source"
work="$scratch/work"
mkdir "$tree" "$work"
git archive 1adbb6c8e2647ee2baa454973a4b0e80994e466e Cargo.toml Cargo.lock crates src tests |
  tar -xf - -C "$tree"
git diff 5fa1d39568273b967afffcf277242253ad48a286^ 5fa1d39568273b967afffcf277242253ad48a286 -- crates tests |
  (cd "$tree" && git apply -)
git archive HEAD bench docs | tar -xf - -C "$tree"
cd "$tree"
export TMPDIR="$work" CARGO_TARGET_DIR="$work/build" CARGO_BUILD_JOBS=4 RUST_TEST_THREADS=4
cargo fmt --all -- --check
cargo test --locked --offline --workspace --all-targets
python3 -BS bench/test_v3_fragment_recovery.py
python3 -BS bench/test_v3_redundancy.py
driver=bench/v3_fragment_recovery.py
python3 -BS "$driver" build "$work"
```

For the full panel, continue in the same shell. Follow
[the pinned downloads and build](v3_redundancy.md#reproduce-the-eight-species-panel)
through the `make` step for both BUSCO archives and minimap2 in `$work`.
The `init` and `run` actions require authorized read-only Phase 1 access.
Run sequentially, reserving 50 GiB of scratch and keeping at least 18 GiB free.

```bash
python3 -BS "$driver" init "$work"
python3 -BS "$driver" run "$work" SRR9945457 SRR32097004
python3 -BS "$driver" run "$work" SRR32251897 DRR191208 SRR14352896 SRR24874357
python3 -BS "$driver" run "$work" SRR10584696 SRR31059543 SRR26924267 SRR6475615
python3 -BS "$driver" run "$work" SRR8306012 SRR12023559
python3 -BS "$driver" report "$work"
```

The driver writes tables in `$work`. The recorded runs used the same verified
inputs in batches. Raw and nested reads were retired after checks and each
5M pair was released after scoring. Development baseline scoring and
probe runs preceded the freeze. A three-thread development trial reproduced
the final four-thread catalogs, maps and RNA PAFs. The first two baseline
RNA alignment sets were replayed to retain the PAFs, checking SHA-256
equality. The driver retains the scored PAF directly. Build paths, times,
RSS and binary digests can differ across replays.
