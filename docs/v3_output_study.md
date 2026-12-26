# What remains after one-to-one recovery and partials?

**The eight-species difference is exactly 84,231 records.** The retained Mintx
default has 185,697 residual records and TransLiG has 101,466. Both counts
include queries that align well but compete for the same reference IDs.
Neither count measures assembly errors. The archived summaries cannot tell us
which kinds of sequence explain the difference.

## Recount of the eight full catalogs

For each library let **R = N − M − P**. N counts all assembly records. M is
the size of the maximum one-to-one matching to eligible RNA IDs at bi90.
P counts queries with an eligible hit covering ≥90% of the query but **no**
eligible bilateral hit. A qualifying hit needs a block of ≥100 bases and
identity ≥95%. Bilateral coverage is ≥90% on each side of one alignment
(≥95% for bi95). Secondary hits count. If B queries have bilateral hits,
R = (B − M) + (N − B − P). The first term counts competition. The second
lacks eligible query coverage. A particular maximum matching need not be
unique.

[Rejoined counts](evidence/v3_output_study_panel.tsv) use one 5M-pair
library per species, 118,807 nuclear targets with Salmon TPM ≥1 in total.
F1 is the mean across species of 200 M / (N + targets). Counts are sums.
The last column subtracts each row's R from the retained default.

|Full catalog|N|M|P|R|Mean F1 %|Default R − row R|
|---|---:|---:|---:|---:|---:|---:|
|Mintx 0.7.0 retained termination (`candidate`)|296,967|25,135|86,135|185,697|11.7230|0|
|Mintx before termination (`current`)|297,024|25,094|86,094|185,836|11.7020|−139|
|Phase 1 Mintx 0.3.11 (`mintx-v3`)|304,394|24,962|89,066|190,366|11.3856|−4,669|
|TransLiG 1.3|160,905|17,878|41,561|101,466|12.2469|84,231|
|rnaSPAdes 4.3.0|278,573|20,745|78,336|179,492|10.7319|6,205|
|RNA-Bloom 2.0.1|299,358|22,091|114,315|162,952|10.3635|22,745|

Mintx emitted 136,062 more records than TransLiG. The difference consists
of **7,257 more matches, 44,574 more partials and 84,231 more residuals**.
For rnaSPAdes the corresponding identity is 18,394 = 4,390 + 7,799 + 6,205.
Against RNA-Bloom it is −2,391 = 3,044 − 28,180 + 22,745. A larger R can
coexist with fewer records. Before termination the TransLiG difference was
84,370. Termination changed N by −57, M by +41 and P by +41, reducing R
by 139. Using Phase 1 Mintx throughout would instead give 88,900.

All differences below are retained Mintx minus TransLiG. R is higher in
all eight species. The two largest contributions sum to 33,085. Asterisks
mark exploratory reference labels, which contribute 30,136 in total.

|Species and accession|ΔN|ΔM|ΔP|Mintx R|TransLiG R|ΔR|
|---|---:|---:|---:|---:|---:|---:|
|Rice SRR12023559|21,259|2,962|7,549|25,297|14,549|10,748|
|Chlamydomonas* SRR8306012|19,086|395|10,733|13,347|5,389|7,958|
|Salpingoeca* SRR9945457|12,293|827|6,889|13,501|8,924|4,577|
|Tetrahymena SRR26924267|19,251|236|3,531|30,126|14,642|15,484|
|Dictyostelium SRR31059543|8,301|1,335|5,978|8,954|7,966|988|
|Emiliania* SRR10584696|21,970|485|3,884|39,086|21,485|17,601|
|Guillardia SRR6475615|16,291|534|2,180|32,000|18,423|13,577|
|Naegleria SRR32097004|17,611|483|3,830|23,386|10,088|13,298|

### Which Mintx?

[Termination](v3_termination.md) retained `df1f5ce2` (rewritten as
`79b557c8`). Its [table](evidence/v3_termination.tsv) calls it **candidate**.
The row called **current** is the earlier crowded-junction build. The
subsequent outer-depth guard was **rejected**. It lost 16 full matches
(25,119) and reduced partials by 23 (86,112). Those deltas alone do not
supply a new N. Mintx's [terminal_shift](../crates/mintx-v3/src/termination.rs)
has the depth change, inner-support limit and competing-exit checks without
that additional veto. [paths.rs](../crates/mintx-v3/src/paths.rs) calls
termination before walk removal.

This is an archival recount. The script checks the shared Phase 1 snapshot
and package, [lock](evidence/phase1_lock.json), scorer hashes, QC identifiers,
ordered mate, eligible-ID and reference digests through the [fragment
manifest](evidence/v3_fragment_recovery.json) and [termination
manifest](evidence/v3_termination.json). It joins the [Phase 1 full
trials](evidence/phase1_completeness.tsv) and [fragment panel](evidence/v3_fragment_panel.tsv)
by run, checking FASTA hashes and counts for the three external tools and
pre-termination Mintx. See [Phase 1](phase1_completeness.md),
[fragment recovery](v3_fragment_recovery.md) and [redundancy](v3_redundancy.md)
for sampling (seed 20261221), eligibility and scoring. The original jobs
and later local four-thread replays used different builds and machines.
The archived tables lack the eight sets of FASTAs and alignments. They
establish no fresh speed comparison or per-query pairing across assemblers.

All eight retained Mintx rows report zero exact excess copies after reverse
complement normalization. Comparable duplication counts are absent for the
other tools. Genome chimera flags across **all** records total 1,338 for
Mintx and 10,797 for TransLiG. These can overlap matches and partials. The
termination audit's 22,828 earlier overhangs are reference sequences from
another comparison. Neither those counts nor duplicated marker counts can
be subtracted from R.

## Fresh sequence study on four other libraries

The study used Mintx revision `8caa3acb645383693e9000ba5ee1f82608b8a643`.
Its `phase1_plan.source_hash` is
`bee01994ae69c4c38812755e21c210615943ef9616911968d3d6713a71ca5fb3`,
different from the archived post-freeze source (`7089fbd0…`).
One locked offline Mintx 0.7.0 release binary generated all four assemblies.
Each representative map and ordered sequence subset passed
`phase1_representatives.subset`. I scored both catalogs separately.
Representatives overlap the full catalog and must never be added to it.

The [input manifest](evidence/recovery_inputs.tsv) covers three complete
*Arabidopsis thaliana* runs (TAIR10, Ensembl Plants 63) and the first
million pairs of *Drosophila melanogaster* SRR27930027 (BDGP6.54).
Both mate files, cDNA, Salmon `quant.sf`, pair counts and eligible counts
and digests matched for all four runs. The ID digest uses the UTF-8 bytes
of Python's default `json.dumps(sorted(ids))` without a newline. Only fly
used a genome, also verified. The manifest's `full` column describes
[older assemblies](selection_recovery.md). This replay uses fresh outputs.
References enter scoring only.

These runs use all cDNA targets with Salmon TPM ≥1, without the panel's
separate nuclear mask. Of 48,359 plant and 31,168 fly reference IDs, 91
and 887 respectively have no Salmon row. Each has the same oriented sequence
as a quantified ID. For 14 plant and eight fly IDs, the cDNA extends past
the Salmon length by A bases only. Alignment coverage uses cDNA lengths.
No TPM is imputed. Ambiguous isoforms limit what library-specific
expression estimates can tell us about presence or absence.

### A diagnostic partition

The [classifier](../bench/v3_output_study_classify.py) reuses
[one-to-one recovery](../bench/one_to_one_recovery.py) and
[transcript output](../bench/transcript_output.py), checking both match
counts on each realignment. It uses every reported cDNA alignment, including
secondary hits. The following rules explain the
[partition table](evidence/v3_output_study_partition.tsv).

1. Keep M and P intact. For an exact-copy diagnostic only, group uppercase
   sequences with their reverse complements within one catalog. Collapse
   the B bilateral queries to G such groups, union their edges and rematch
   to get U. Attribute G − U to assignment competition and
   (B − G) − (M − U) to excess bilateral copies. This credits copies that
   can support additional matches. It chooses no particular losing ID.
2. Among the remaining N − B − P queries, count as excess every copy of
   an already covered group, otherwise all but one per group. Pool evidence
   within each remaining group. The score itself always retains all copies.
3. For a ≥100-base block at ≥95% identity, ≥90% query coverage against
   an ineligible cDNA gives **low** (0 < TPM < 1), **zero** or **missing**.
   An eligible hit with ≥90% target and <90% query coverage gives **apparent
   extension**. This can reflect different ends or annotation, a real longer
   isoform or a misassembly. It gives no cut site.
4. **Split** takes two such high-identity RNA alignments to different gene
   labels, each spanning ≥100 bases and ≥25% of the query, overlapping by
   ≤25% of the shorter span. Repeats and ambiguous placements can satisfy
   this proxy. For fly full only, also count the frozen
   [genome chimera rule](../bench/evaluate_real_rnaseq_assemblies.py)
   on the original assembly, carrying its flags by unique sequence across
   remappings. It requires MAPQ ≥5 and separated alignments to incompatible
   loci or strands. Other catalogs lack this measurement. A flag does not
   establish a chimera.
5. **Mixed** preserves multiple distinct explanations, including different
   below-threshold bins. **Unresolved** has a qualifying block without a
   diagnostic pattern. **Weak** has only sub-threshold alignments and
   **no PAF** has no reported RNA alignment, after the split check.
   Neither category rules out a real transcript.

The twelve unprefixed bins after R sum to R. `flag_*` columns overlap.
Unless marked `covered`, they count evidence on the N − B − P records
before grouping. `below` is the union of the three ineligible bins,
`multiple` marks more than one explanation and `both_split` the intersection
of RNA and genome flags. Covered flags refer to B + P. Blank means
unmeasured. No category is a deletion recommendation.

### What the actual sequences show

The [unmodified scores](evidence/v3_output_study_scores.tsv) reproduce the
retained build's four-library follow-up in the termination study. These are
**full** catalogs. Each library is counted independently.

|Run|N|B|M|P|R|B − M|Other residual|
|---|---:|---:|---:|---:|---:|---:|---:|
|SRR5285482|15,036|1,348|895|11,507|2,634|453|2,181|
|SRR11214545|24,809|1,469|1,276|19,726|3,807|193|3,614|
|SRR15294172|21,134|1,285|1,141|17,567|2,426|144|2,282|
|SRR27930027|16,204|3,405|2,672|10,250|3,282|733|2,549|
|Total|77,183|7,507|5,984|59,050|12,149|1,523|10,626|

Of the 7,507 bilateral queries, 1,104 hit multiple eligible IDs. There
were 6,408 eligible IDs with at least one bilateral hit, also 6,408
distinct oriented sequences summed within libraries. Competition is a
property of this graph. Even two queries with one hit each can compete.

|Exclusive contribution to R|Full|Representatives|
|---|---:|---:|
|Exact excess, bilateral / other|0 / 0|0 / 0|
|Competition|1,523|88|
|Ineligible only, low / zero / missing|22 / 87 / 0|19 / 58 / 0|
|Apparent extension only|423|251|
|Split only|276|177|
|Mixed|231|152|
|Unresolved|4,008|2,300|
|Weak only|612|267|
|No PAF|4,967|4,224|
|**R**|**12,149**|**7,536**|

Both label conventions gave the same partition for each original catalog.
Among the 10,626 full records outside B and P, 176 had a query-covering
ineligible hit (58 low, 152 zero, five missing, with overlaps). Another
23,604 queries had such evidence **and** eligible coverage. Labeling every
low-TPM hit as an explanation of R would therefore be misleading.
620 showed apparent extension and 430 met the RNA split rule, before
resolving overlaps. Of 16 genome flags across the entire fly full catalog,
14 were outside B and P, including four also flagged by RNA. Thus
430 + 14 − 4 = 440 records had some split evidence, 276 of them split only.

Together, unresolved, weak and absent RNA support account for 9,587 of
12,149 full residuals (78.9%). These can include short or
divergent sequence, untranslated ends, missing annotations, contaminants
or assembly artifacts. This study cannot distinguish those causes. The
libraries were used in earlier development, cover only two species, and
lack paired TransLiG sequences. **No fraction here estimates a component
of the eight-species gap.**

## Sensitivity to query labels

The legacy evaluation sees the input query IDs. Minimap2 can use
query names when breaking ties. With a secondary limit, the *set* of
reported targets can change before matching starts. Sorting a PAF or
choosing a deterministic maximum matching cannot recover omitted edges.

I remapped each full and representative catalog under both methods.

- `original` keeps IDs and order. `swap` reverses the list of IDs while
  leaving sequence positions fixed, swapping the first and last names
  and so on. `order` reverses complete records while keeping each ID
  attached to its sequence. Fly `pair` exchanges only `tx1962` and `tx1963`.
- `legacy` uses those names and that order. `stable` sorts uppercase
  **oriented** sequences and names each occurrence
  `s<SHA-256 of sequence>_<zero-based copy index>` before mapping.
  All copies remain separate query vertices. This preserves multiplicity
  even if repeated sequences can match distinct IDs. Copy indices cannot
  identify particular original molecules.
- Both arms use the same reference order, prebuilt asm5 index and
  `-x asm5 -c --secondary=yes -N 20 -t 2`. Each transformed input is
  independently written, aligned and scored. All eight original controls
  reproduced the direct cDNA-versus-untouched-assembly PAF hashes. Within
  each catalog all auxiliary FASTAs, PAFs, scores, evidence profiles and
  partitions agreed across permutations. This fixes one tie convention.
  It cannot guarantee that all valid hits are reported, or invariance to
  reference changes, different mapper versions or reverse complementation.

For the 1,344-base fly sequence originally called `tx1962`, the two-label
swap replaced four of 21 reported targets. All had 1,341 matches in a
1,344-base block and MAPQ 0. The new list included `FBtr0307760`
(134.586656 TPM, 1,344/1,363 target bases). The sequence moved from partial
to bilateral. The [manifest](evidence/v3_output_study.json) records its
digest and both sets of changed IDs.

|Fly full / representatives|bi90 matches|bi95 matches|Partials|R|union90|
|---|---:|---:|---:|---:|---:|
|Legacy original or reversed order|2,672 / 2,196|1,650 / 1,356|10,250 / 8,132|3,282 / 1,689|3,380 / 3,027|
|Legacy reversed IDs|2,673 / 2,197|1,651 / 1,357|10,250 / 8,132|3,281 / 1,688|3,380 / 3,028|
|Legacy two-ID swap|2,673 / 2,197|1,651 / 1,357|10,249 / 8,131|3,282 / 1,689|3,381 / 3,028|
|Auxiliary, all permutations|2,673 / 2,197|1,651 / 1,357|10,249 / 8,131|3,282 / 1,689|3,381 / 3,028|

Across the four full libraries, auxiliary versus original changed bi90
5,984 → 5,985, bi95 2,698 → 2,699 and mean bi90 F1 8.7856% → 8.7874%.
Representative totals changed 5,211 → 5,212 and 2,299 → 2,300, with
8.5599% → 8.5620% F1. In each catalog type one bilateral edge, target ID
and target sequence appeared and none disappeared. A name-dependent
match is no evidence of improved assembly. Separate bi90 matchings
restricted to targets <500 nt (105 / 94) or 1 ≤ TPM < 5 (200 / 173)
were unchanged. These counts can overlap. `union90` counts eligible
targets covered to ≥90% by the union of qualifying query-covering hits.

The score table compares each arm to the same catalog's legacy original.
`alignment_changes` counts changed query alignment lists, comparing sorted
PAF payloads including tags after removing query names. `profile_changes`
compares bilateral, partial and residual evidence sets. These comparisons
use oriented sequence multisets, so repeated copies count. Edge differences
count bi90 sequence-to-ID edges with multiplicity. ID and sequence turnover
refer to any eligible bi90 hit before matching. Reversing complete records
changed none of these measures. Reversing IDs changed alignment lists on
1,827, 4,384 and 3,998 full plant queries respectively, with no change to
their bi90 edges or profiles. On fly it changed 3,766 lists and two
profiles. Reassigning names can therefore change R even at fixed output.

### Contention and cost

On a shared 12-logical-CPU arm64 Darwin 27.3.0 host, the four assemblies
took 133.38 wall seconds (55.77 process CPU seconds) combined, once each.
Automatic high depth was enabled, fragment storage chose memory and k was
25, 25, 23 and 31 in manifest order. Mintx quantification was off. These
are workload costs. The four-thread archived panel used different libraries
and disk storage.

I ran each pair serially against the same local asm5 index with two
mapping threads. First method alternated by library, catalog and treatment.
One-minute load at mapping start ranged from 51.44 to 193.64. The first
pair per catalog serves as warmup. The other 18 pairs repeat the sequence
multiset with the specified label or order changes. This measures the
evaluation workloads, including any effect of ordering on mapping cost.

|Seconds summed over the 18 pairs|Original scorer input|Auxiliary input|
|---|---:|---:|
|FASTA preparation wall|0.24|0.99|
|Mapping wall|229.76|245.54|
|Mapping CPU, user + system|140.05|140.60|

Preparation plus mapping wall time rose 7.2% in aggregate. Per-pair
changes ranged from −39.2% to +38.4% (median +9.2%). Mapper CPU rose 0.4%.
Including first pairs gives 321.22 → 335.99 wall seconds (+4.6%).
These times exclude common assembly, loading source catalogs, index
construction, checksums, genome work, control replays and downstream
scoring. Sorting and hashing add preparation work and require retaining
the catalog. Large load changes and treatment-dependent times leave the
underlying speed difference unresolved.

## Reuse and replay

For a different catalog, import `bench.v3_output_study_classify`. The
[experiment driver](../bench/v3_output_study.py) also exports these helpers
as `bench.v3_output_study`. Pass a FASTA path
to `queries`, optionally apply `canonical`, then write and map those exact
ID–sequence pairs. Pass that dictionary, its PAF path and the first three
results of `reference(cdna, quant)` to `classify`. The reference reader
expects Ensembl-style `gene:` labels. Alternatively supply separate
ID-to-sequence, ID-to-gene and ID-to-TPM dictionaries. Use `.score` for
the benchmark counts, `.bins` for the partition and `.overlay` for
overlapping evidence. Run separately for each library. Rewriting query
names after alignment cannot undo name-sensitive hit selection.

### Historical evidence and public inputs

The [manifest](evidence/v3_output_study.json) retains the recorded `inputs`,
`scripts`, assembly, mapper and table hashes. Its `public_replay.changes`
pairs the exact recorded and public SHA-256 values by path. Unlisted
inputs and scripts must still match the recorded bytes. The public history
rewrite changed the evaluator's executable paths, the Phase 1 plan's commit
ID and the representative helper's storage paths and host aliases. Those
changes propagate into the lock and the fragment manifest, including the
latter's Phase 1 and scoring script hashes. The new driver entry covers
the replay checks described here.

[Phase 1 completeness](evidence/phase1_completeness.json) still identifies
the measured lock
`5da7e964e0896f5f323c39652d00178d0b4829373bddda19403111fb44654f9f`.
The public [lock](evidence/phase1_lock.json) must hash to
`dd5fb7fe02c9908d6addf1b25e0c1fd50e6f4ff3e72dcdd7aba01710b7773151`,
also recorded in the public fragment manifest. The recount checks both
pins in their respective roles, the shared snapshot and package, and
the original table and library joins. Run the recount from the project
root with Python 3.11 or newer. It needs neither reads nor Git.

```bash
set -eu
umask 077
work=$(mktemp -d)
work=$(cd "$work" && pwd -P)
driver=bench/v3_output_study.py
python3 -BS "$driver" panel "$work/recount.tsv"
cmp "$work/recount.tsv" docs/evidence/v3_output_study_panel.tsv
```

### Export the pinned Rust snapshot

Continue from the project root in the same shell. Use the current public
Python files and the byte-identical Cargo and Rust files from
`02bded409c88d8f3ef0ac430b7b2621d8487b31f`, the public counterpart of
`8caa3acb645383693e9000ba5ee1f82608b8a643`. Main has advanced. The temporary
index exports only the five required paths and leaves the checkout alone.
The fetch is for a shallow clone missing the commit. For offline use,
place an existing exact export at `$work/base` and
run only the final `sources` command below.

```bash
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

`sources` must print `base` with
`bee01994ae69c4c38812755e21c210615943ef9616911968d3d6713a71ca5fb3`.
This is the historical `phase1_plan.source_hash`, which omits `tests/`.
The additional `base_files_sha256` covers all 99 files, including tests,
using SHA-256 of `phase1_plan.encode` on the path-to-digest map in sorted
path order. Both checks run again before Cargo. Stop on any mismatch.

### Replay the four libraries

Use a populated offline Cargo cache. Set `$DATA` to the public input root
used by `libraries()` and `$BIN` to the directory containing Python and
Cargo. Rust and Cargo were 1.100.1, Python 3.14.7. The local mapper was
2.31-r1302 like the panel, but its binary digest differs. Run serially.
The driver builds only in the pinned export with a fresh target directory.
`assemble` checks the build receipt against the source and executable.

`panel` requires a new TSV path. `report` checks all three TSV paths and
the JSON manifest in the output directory before writing any of them.
Both commands create each final file exclusively and reject existing
files and symlinks, including dangling links. Use a new output directory
to repeat a report on saved mappings. Intermediate files in the scratch
directory can be rewritten.

```bash
export PATH="$BIN:$PATH"
export TMPDIR="$work" CARGO_TARGET_DIR="$work/target" CARGO_BUILD_JOBS=2
py="$BIN/python3"
mm="$DATA/next-20261222/minimap2-2.31/minimap2"
"$py" -BS "$driver" build "$work"
"$py" -BS "$driver" assemble "$work" "$DATA" "$CARGO_TARGET_DIR/release/mintx"
"$py" -BS "$driver" align "$work" "$DATA" "$mm"
"$py" -BS "$driver" report "$work" "$DATA" "$work"
cmp "$work/v3_output_study_partition.tsv" docs/evidence/v3_output_study_partition.tsv
export MINTX_TEST_MINIMAP2="$mm"
"$py" -BS -m unittest discover -s bench -p 'test_v3*.py'
```

Compare [scores](evidence/v3_output_study_scores.tsv), including query
and alignment hashes, by run, catalog, change and method, excluding `prep_s`,
`wall_s`, `cpu_s` and `load1`. Timings, system information and rebuilt
binary hashes can vary. A new report records the public revision and the
actual replay script and input hashes. Keep it separate from the archival
manifest. Inspect the checks before discarding the private
scratch directory. The script only writes study files in the requested
output and scratch locations.

### Reproducibility checks

The original driver (SHA-256
`5d6381edbb5d41525a409647ce4cbd7ec903d8c5c58b1db9473e322d2416f883`)
reproduced all four evidence files byte for byte when rerunning `report`
on the saved mappings with `PYTHONHASHSEED=9121`. Before integration,
the manifest was updated to hash the separate driver and classifier and
the reordered panel and partition columns. Its `scripts` field preserves
that split version. All measurements are unchanged.

The live test in [the study suite](../bench/test_v3_output_study.py) uses
`MINTX_TEST_MINIMAP2` or `minimap2` on PATH. It maps two identical queries,
their reverse complement and 300 Ns against 27 identical 600-base targets,
more than one primary and 20 secondary slots. The original, swapped and
reordered inputs must give byte-identical canonical FASTAs and PAFs within
the same mapper version, three matches to distinct IDs and one unaligned
record. The test leaves the choice of tied target IDs to the mapper.
