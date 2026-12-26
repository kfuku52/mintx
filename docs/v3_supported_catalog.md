# A conservative supported catalog for short-read assembly

On four libraries this opt-in FASTA kept every measured full-catalog
RNA match and removed 107 records (0.14%). It rescued 773 bi90 matches
over ordinary representatives. The small reduction and noisy timing
measurements limit the practical gain. Six omissions lost
[k-mers seen in multiple read pairs](#raw-read-evidence-lost-to-pruning).

## Usage

```sh
mintx assemble -1 r1.fq -2 r2.fq --threads 2 -o full.fa \
  --representatives rep.fa --supported-catalog supported.fa.gz \
  --representative-map map.tsv --report report.tsv
```

`--supported-catalog FASTA` requires `--representatives`. It adds a third file,
with the same path checks, per-file atomic publication and optional gzip as
the other FASTAs. Use separate paths. Every representative appears in the
supported catalog. Both are in full assembly order, with original IDs, headers
and sequences. IDs can have gaps. Choose one catalog for downstream use.
Concatenating the files would duplicate records.

Without the option there is no extra selection, file or report field.
When enabled, `supported_records` equals `representative_records` plus
`supported_rescued` and also `output_records` minus `supported_pruned`.
The group map, representative quantification, annotation and completeness
keep their existing meanings. The map still assigns rescued transcripts to
their original groups. Confidence, graph and primary abundance estimates
still refer to the full catalog. The optional filtered FASTA covers assembly
filters only. For a new fit on just the supported records use `mintx quant`
separately. The new file costs nearly another full FASTA in storage.

## Decision and evidence

Start with the final chosen representatives, after grouping and any marker
assessment. Compare each alternative with just its own retained representative.
Keep every path at least as long in bases as that representative and every path
with a complete ORF in the existing map (minimum 100 amino acids, configured
code and starts). For a shorter alternative without such an ORF, try matching
from either end on both relative strands, reversing order and flipping handles
together. Omit it only in one of two cases.

1. Its entire oriented segment path is an exact prefix or suffix of the
   representative. There is no additional graph segment or step.
2. All but one terminal segment match in this way, with at least two consecutive
   shared segments (one shared transition). At that fork the alternative
   goes to a graph dead end.
   Its span (segment length minus k) is at most 4k, its graph mass equals
   its span, and the representative's exit has at least two observations at
   its start. Both exits must start at the same graph vertex. The divergent
   tip cannot be a separate fragment bridge.

This rescues different internal paths even for a one-base difference, as well
as longer or repeatedly observed new arms. A supported arm here is unique
relative to the retained representative in path context. Read-derived graph
mass sums edge observation counts weighted by syncmer spacing, with unit
mass per completed terminal base. A mass equal to span is the floor. It
doesn't establish that exactly one physical read supported the whole arm.
The 4k guard limits how much new low-depth sequence can be discarded. No
transcript-wide expression threshold, alignment to a reference, new read pass,
or fragment remapping enters this decision. After representative selection
the scan takes linear time in candidate path steps with a Boolean per record
plus output writing. It uses the compact graph after fragment links have
been released.

This is intentionally conservative. A path can be redundant across groups,
or carry sequencing errors, and still be rescued. A genuine low-expression
end can look like a contained fragment or a singleton tip. Even a complete
shared path can differ biologically in termination. Support counts can include
repeated reads. No molecule-level phasing, isoform identity or abundance is
established by this rule.

### Development

SRR5285482 and SRR11214545 were development libraries. SRR15294172 and
SRR27930027 were initially held aside. The fly run informed one revision
below. SRR15294172 did not guide either rule but its first-pass scores were
already visible at revision time. All four were used in prior assembler
studies. The samples cover two species and offer limited evidence of
generalization.

In an exploratory pass on the development GFAs I seeded a set of segment
IDs with the representatives, then considered longer alternatives first
(break ties by full ID number). Omitting alternatives with no new ID removed
92 and 84 records. This lost a bi95 target on SRR11214545. Even carrying
oriented three-segment windows across retained records still lost
`AT1G69840.6`. The 1,154-base `tx5103` combined a 28-base-span internal
branch with an end found on another path. Neither the 1,241-base
representative nor a 1,204-base alternative preserved the whole combination.
This prompted the single-witness rule. Also, simply allowing a terminal
arm of mean depth below two when the rival had greater mean depth lost a
bi90 match on that run (`tx10786`, 55-base span at about 1.6). The shipped
rule preserves repeated evidence on that arm. These explorations used
original IDs and serve only to explain the design.

### Why require a shared transition?

An initial release build accepted even a single shared segment before a weak
tip. It removed 195 records (11, 112, 30 and 42 in manifest order). Both
label controls retained every bilateral edge but lost two individual fly
targets on the secondary union-of-partials measure.

|Target|TPM|Omitted query|Union bases with / without query|Target bases|
|---|---:|---|---:|---:|
|FBtr0078523|2.017498|tx13069|1,834 / 832|2,018|
|FBtr0347540|17.138911|tx13721|7,462 / 7,052|7,916|

Both queries had just two segments. Their representatives shared a stem
but could not supply the same qualifying intervals. For example, tx3607
aligned over 923 of 1,071 bases, below the query coverage requirement.
One shared segment can be a common exon and provides no evidence of shared
path order. Requiring one shared transition before discounting a novel tip
protects both cases. An exact contained end still needs no tip test.
The final release comparison was run again after this change. The first
build's six timing repeats per arm are excluded from the final numbers.

## RNA evaluation

The [input manifest](evidence/recovery_inputs.tsv) covers 5,143,493 pairs.
The replay checks SHA-256 of both mates, reference cDNA and Salmon table,
plus the count and digest of eligible IDs and the number of reads in each
assembly report. The manifest's historical full assemblies and genomes
aren't inputs here. All comparisons use fresh full catalogs from the
specified snapshot. No genome, BUSCO or external assembler comparison
was performed.

As in [the output study](v3_output_study.md), use all cDNA IDs with Salmon
TPM ≥1, without a nuclear mask. Use cDNA lengths for coverage. Minimap2
2.31-r1302 maps each full catalog twice with
`-x asm5 -c --secondary=yes -N 20 -t 2`. Original uses the published FASTA.
Stable uses sorted uppercase oriented sequences and
`s<SHA256>_<zero-based occurrence>` labels, with a reversible occurrence
map back to parent IDs. No copies collapse. For each labeling, all three
scores use **the same full PAF** filtered by original ID after checking
the map and byte-identical ordered subset records. No subset is realigned.

[Scores](evidence/v3_supported_catalog.tsv) include unaligned records in N.
Each qualifying alignment needs ≥100 aligned block bases, ≥95% identity,
and ≥90% (bi90) or ≥95% (bi95) coverage on both sides. Both strands,
secondary hits and all MAPQs count. `hits90` and `hits95` count eligible
target IDs with at least one such edge. `matches` and `matches95` are
independent maximum one-to-one counts. F1 at each cutoff is
200 × matches / (N + eligible targets), in percent.

* Rematch bi90 independently for targets with 1 ≤ TPM < 5 (`low`), targets
  <500 nt (`short`), queries <500 nt (`short_query`) and queries of mean
  graph depth <5 (`depth_lt5`). The TSV gives each population size.
  These subsets overlap. Low graph depth and low TPM are distinct.
* For the [within-gene audit](selection_recovery.md), exclude queries
  with bi90 hits to multiple eligible genes. Rematch separately within each
  cDNA `gene:` tag. `genes` counts genes with a match, `multi` those with
  at least two and `extra` all matches beyond one per gene. Denominators
  count eligible genes, genes with multiple eligible targets, and eligible
  targets beyond the first per gene, respectively.
* Count `partial` queries with a qualifying ≥90% query-covering eligible
  hit but no bi90 hit. Residual = N − matches − partial includes competition.
  `union90` counts eligible targets covered to ≥90% by the union of these
  query-covering intervals including bilateral hits. None of these is an
  assembly error count.
* For each graph the replay checks maximum cardinality against
  `one_to_one_recovery.matching_size`. It also tracks individual IDs,
  preferring earlier target IDs lexicographically on assignment ties.
  `lost_*` and `edges*_lost/gained` compare against full under the same
  labeling. `tie_edges*` compares each catalog to itself under original
  labels. The scratch `turnover.json` lists lost and gained IDs and changes
  in individual gene counts. A change of assignment alone needn't imply loss
  of target coverage. Changing mapper labels can alter which tied secondary
  hits are reported before any matching.

## Results on the four libraries

With original IDs, the supported catalog preserved **all 5,984 bi90 and
2,698 bi95 matches**. It removed only 107 of 77,183 records (0.139%)
and 64,289 of 68,456,980 bases (0.094%). Of 13,028 alternatives absent
from ordinary representatives, it rescued 12,921. Use it when even a
small reduction is useful and keeping recall matters more than compactness.
Ordinary representatives are substantially smaller.

|Catalog|Records|bi90|bi95|F1_90 %|F1_95 %|Low|Short target|Genes|Multi|Extra|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|Full|77,183|5,984|2,698|8.7856|4.2421|200|105|5,430|447|533|
|Representatives|64,155|5,211|2,299|8.5599|4.1075|173|94|5,201|2|2|
|Supported|77,076|5,984|2,698|8.7914|4.2449|200|105|5,430|447|533|

Counts sum over libraries. F1 gives each library equal weight. Denominators
are 76,336 eligible targets, including 20,978 at low TPM and 1,049 short
targets. There are 62,318 eligible genes, 11,077 with multiple eligible
transcripts and 14,018 possible extra matches. Short-query matches were
116 / 101 / 116 and low-depth matches 890 / 857 / 890 in table order.

For each library below the numerators are **representatives → supported**.
The latter also equals full in every recall column. The last three columns
give eligible denominators after the slash.

|Run|Removed vs full|bi90|bi95|Low|Multi|Extra|
|---|---:|---:|---:|---:|---:|---:|
|SRR5285482|9|810 → 895|242 → 280|9 → 12 / 6,768|0 → 22 / 2,136|0 → 25 / 2,446|
|SRR11214545|59|1,143 → 1,276|362 → 396|43 → 46 / 5,858|0 → 79 / 3,558|0 → 86 / 4,380|
|SRR15294172|21|1,062 → 1,141|339 → 372|20 → 20 / 5,690|0 → 39 / 3,147|0 → 44 / 3,716|
|SRR27930027|18|2,196 → 2,672|1,356 → 1,650|101 → 122 / 2,662|2 → 307 / 2,236|2 → 378 / 3,476|

**Individual losses.** Within each labeling and library the final subset
lost zero bi90 or bi95 edges, zero hit or matched target IDs in the tracked
graphs, zero per-gene matches and zero union90 targets relative to full.
Ordinary representatives lost 485 distinct bi90 hit IDs and 288 bi95 hit
IDs summed across runs under original labels. The fly library accounts
for 21 of the 27 recovered low-TPM matches. These alignments are proxies
for recovery and isoform diversity. They cannot validate the biological
identity of each sequence.

**Partial sequences.** Of the omissions, 23 were exact sequence prefixes
or suffixes of the representative allowing reverse complementation.
The other 84 had a different end. Partial queries fell from 59,050 to
58,998, residuals from 12,149 to 12,094. Of the 107 omissions, 83 had
mean depth below five and 52 were shorter than 500 nt (overlapping).
Those losses matter for fragment-oriented use even though union90 held
at 7,681. Retain the full assembly for such analyses.

**Label ties.** Stable labels added one fly edge at each cutoff to each
catalog, recovering FBtr0307760 and its gene FBgn0002781. No bilateral edge
disappeared or changed on plants. Stable bi90 / bi95 totals were
5,985 / 2,699 for full and supported, 5,212 / 2,300 for representatives.
Low, short, multi and extra counts were unchanged. The mean stable F1_90
was 8.7874% full, 8.5620% representatives and 8.7932% supported. This
mapper tie effect gives no credit to selection.

## Raw read evidence lost to pruning

The [audit](evidence/v3_supported_catalog_audit.tsv) checks the graph
approximation without retuning. At each reported k, take distinct ACGT
k-mers in full absent from **every** retained sequence. Use the lesser
of each word and its reverse complement. Check unique paired FASTQ IDs.
Count each raw pair once per k-mer across positions, strands and mates,
without trimming or joining mates.

**Supported lost 5,826 k-mers** summed across runs. Of these, 754 were
absent from raw reads, 5,048 appeared in one pair and 24 in two to six.
Of 107 omissions,
24 lost no k-mer, none lost only unseen k-mers (`records_zero`), 77
peaked at one pair per lost k-mer and six at ≥2. Counts below bin lost
k-mers for supported by pair count. Fractions give records losing a
repeated k-mer over all omissions.

|Run|k|Zero|One|≥2|Supported records|Rep records|
|---|---:|---:|---:|---:|---:|---:|
|SRR5285482|25|0|128|0|0/9|3,302/3,382|
|SRR11214545|25|370|3,163|7|3/59|3,010/3,473|
|SRR15294172|23|154|667|14|2/21|1,873/1,986|
|SRR27930027|31|230|1,090|3|1/18|3,702/4,187|

Each k-mer lost by supported and each of 95 positive pairs implicated
just one omitted record within the full catalog.
For representatives, 112,646 of 673,931 repeated lost k-mers occurred on
multiple omissions. Of 186,163 positive pairs, 84,446 implicated several
records via shared or different k-mers. Of 11,887 records losing repeated
evidence, 10,970 lost a repeated k-mer private to that record.

Requiring one occurrence per counted pair with all bases ≥Q20 (Phred+33)
left 2,923 of 5,826 k-mers with support and 11 with multiple pairs on two
SRR15294172 records. Errors can create unique words even at high quality.
Correction or inferred joins can leave words unseen. Loci share sequence,
pairs can be duplicates and overlapping windows miss linkage and some end
differences. Minimum graph mass can hide repeated evidence. These counts
establish neither distinct molecules nor isoform truth.

**Assignment competition.** Under both labelings the verified scores show
zero bilateral queries or bi90/95 edges removed by supported. All 1,523
excess bi90 queries (bilateral minus matches) remain. Representatives
removed 2,208 bilateral queries, losing 773 matches and cutting competition
by 1,435. Ties affect which queries go unmatched.

## End-to-end cost

[Individual trials](evidence/v3_supported_catalog_timing.tsv) ran serially
on a shared 12-logical-CPU Darwin 27.3.0 arm64 host with two assembly
threads, Rust/Cargo 1.100.1 and Python 3.14.7. Base is the unmodified
locked offline 0.7.1 release. Off and on use the revised release with
the option omitted and enabled, respectively. All write uncompressed
full and representative FASTAs, map, component confidence and report.
Only on adds the supported FASTA. Quantification is off. Assembly defaults
are eukaryotic, automatic high depth and automatic storage (memory here).
k was 25, 25, 23 and 31 in manifest order.

Each library had one warmup per setting (trial 0) then four measured
triplets. Starting order rotates by library and block. Each second triplet
reverses the preceding one. Wall time includes process startup, assembly
and publication. CPU is child user plus system, peak RSS is per process
from `wait4` in MiB. Hashing and scoring are outside the timer.
Across all 60 runs the four common output hashes and all report entries
apart from timings and new counts agreed within each library. All supported
FASTA hashes repeated exactly.

Each cell gives **base / off / on** medians. The final row sums the time
columns and takes the maximum of library medians for peak RSS.

|Run|Wall s|CPU s|Peak RSS MiB|
|---|---:|---:|---:|
|SRR5285482|15.61 / 17.32 / 14.25|12.16 / 12.40 / 11.97|492.4 / 484.9 / 492.0|
|SRR11214545|25.90 / 26.95 / 32.05|14.20 / 14.89 / 14.70|565.6 / 564.9 / 564.9|
|SRR15294172|13.01 / 14.66 / 12.66|13.04 / 13.28 / 13.07|555.6 / 554.5 / 556.2|
|SRR27930027|18.16 / 18.23 / 15.22|15.97 / 15.39 / 15.91|461.0 / 460.0 / 463.2|
|Summary|72.68 / 77.16 / 74.19|55.37 / 55.96 / 55.65|565.6 / 564.9 / 564.9|

Against base, on changed summed median wall by +2.1%, CPU by +0.5% and
maximum median RSS by −0.1%. With the feature off, changes were +6.2%,
+1.1% and −0.1%. The largest observed RSS among measured trials was
565.8 / 565.7 / 568.4 MiB. Small throughput differences remain unresolved,
including possible default regression. One-minute load at start ranged
from 35 to 104. Across 16 matched repetitions, on vs base wall changes
ranged from −52.6% to +71.0% (median +3.9%). The largest slowdown was
SRR11214545 trial 4. Its graph build alone rose from 12.45 s to 20.94 s,
before selection, accounting for 8.48 s of the 9.90 s difference. CPU and
RSS are much closer overall. These observations don't establish a speedup
or guarantee unchanged performance on other hosts or larger graphs.

## Code and replay

Changes to the assembler are in `src/assembler.rs`,
`crates/mintx-v3/src/lib.rs`, `crates/mintx-v3/src/supported_catalog.rs`
and `crates/mintx-v3/src/output.rs`. Existing Rust entry points retain their
signatures. The new `mintx_v3::assemble_with_catalogs` accepts the additional
optional output path. Regression tests are in `tests/cli_supported_catalog.rs`.
The offline study uses `bench/v3_supported_catalog.py`,
`bench/v3_supported_catalog_metrics.py` and `bench/test_v3_supported_catalog.py`.

Use the project root with an offline Cargo cache. Set `BIN` to the directory
containing Python, Cargo and rustc, and `DATA` to the public input root used
by `bench/v3_output_study.py:libraries`. The [manifest](evidence/v3_supported_catalog.json)
records both source and executable hashes. Source digests use
`phase1_plan.source_hash` (Cargo manifests and lock, crates and src, excluding
top-level tests). Release executable digests may vary by build environment.

First build the unmodified snapshot
`d8db0f4eaecb20305f67f6b5e0167534c57027f8` before applying these changes.

```sh
set -eu
umask 077
work=$(mktemp -d)
work=$(cd "$work" && pwd -P)
export PATH="$BIN:$PATH" TMPDIR="$work" CARGO_TARGET_DIR="$work/target"
export CARGO_BUILD_JOBS=3 RUST_TEST_THREADS=2
py="$BIN/python3"
export MINTX_TEST_MINIMAP2="$DATA/next-20261222/minimap2-2.31/minimap2"
"$py" -BS -c 'from bench import phase1_plan as p
p.require(p.source_hash(p.source_files()) == "39a6396e49fd37255d7c458765ea32a69a19b3b93ada22dd4b92f7e15c124e48", "wrong baseline")'
cargo build --release --locked --offline
cp "$CARGO_TARGET_DIR/release/mintx" "$work/base"
```

With the changes applied, continue in the same shell. The study driver
takes the two prebuilt binaries. Keep both fixed. Use fresh study and
results directories. All mapping and temporary data stay under private
scratch. To replay just the scoring use another new results directory.

```sh
cargo build --release --locked --offline
driver=bench/v3_supported_catalog.py
"$py" -BS "$driver" assemble "$work/study" "$DATA" "$work/base" \
  "$CARGO_TARGET_DIR/release/mintx" --repeats 4
"$py" -BS "$driver" align "$work/study" "$DATA" "$MINTX_TEST_MINIMAP2"
"$py" -BS "$driver" results "$work/study" "$DATA" "$work/results"
cmp "$work/results/v3_supported_catalog.tsv" docs/evidence/v3_supported_catalog.tsv
cargo fmt --all -- --check
cargo test --workspace --locked --offline
"$py" -BS -m unittest discover -s bench -p 'test_v3*.py'
```

Compare the output hashes, PAF hashes and turnover digest in the manifest
before discarding scratch. The extra turnover file is a local audit for
inspecting target IDs. Host details, timings and their digest can vary.

### Replay the raw read audit alone

With `BIN` and `DATA` as above, assemble once per library on the final
source. The audit rechecks hashes and ordered subsets.

```sh
set -eu
umask 077
work=$(mktemp -d)
export PATH="$BIN:$PATH" TMPDIR="$work" CARGO_TARGET_DIR="$work/target"
export CARGO_BUILD_JOBS=3
cargo build --release --locked --offline
tool=bench/v3_supported_catalog_audit.py
"$BIN/python3" -BS "$tool" assemble "$work/raw" "$DATA" "$CARGO_TARGET_DIR/release/mintx"
"$BIN/python3" -BS "$tool" audit "$work/raw" "$DATA" "$work/audit.tsv"
cmp "$work/audit.tsv" docs/evidence/v3_supported_catalog_audit.tsv
```

Discard scratch after comparison. The rebuilt executable hash differed.
Source, lock, all FASTAs, maps, confidence tables, static reports and
supported counts matched the manifest.
An independent scan of each mate file grouping hits by read ID reproduced
all 20 raw evidence fields per supported row.

### Verification on this snapshot

Formatting passed. The locked offline workspace suite passed 631 tests
with none ignored, and the v3 Python suite passed 111 tests including
the live mapper control. The unrelated Python suite requires Git and
is outside this isolated run. All 12 original-label rows agreed with
`bench/selection_recovery.py` on its fields at the published precision.
Repeating the results stage with `PYTHONHASHSEED=913` reproduced both
tables, the manifest and individual ID audit byte for byte. The full
FASTA and PAF hashes also agreed between the initial and revised runs.
