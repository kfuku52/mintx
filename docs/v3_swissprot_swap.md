# Can Swiss-Prot improve recovery by replacing representatives?

**Yes on these six eukaryotes, with small gains. No across the four
bacteria.** The balanced Swiss-Prot rule gained 17 eukaryotic coding
spans and lost five. Duplicated coding spans and native duplicated
complete markers stayed unchanged in every eukaryote. The same rule
lost one bacterial CDS on balance. Its bacterial duplication counts fell.
There is no consistent advantage over sequence alone. Keep replacement
experimental.

The [60-catalog table](evidence/v3_swissprot_swap.tsv) gives species-level
counts, changes from rep, hashes and times. The
[manifest](evidence/v3_swissprot_swap.json) lists gained, lost and
newly duplicated IDs, short-ID changes, marker transitions, input digests
and both trials. The two panels have different assemblies and expression
criteria. Read their totals separately. Across both, the strict and
balanced rules increased neither duplication count in any library.

## Bacteria at 5 million pairs

**No fixed rule increased total expressed CDS recovery.** Every swap rule
kept both duplication counts flat or lower in each species. The best Swiss
totals still lost one CDS on balance, including a net loss of two short
CDS. All four original and repeated assemblies matched the prior full,
rep, map, confidence, filtered and graph hashes and all non-time report
fields. The two baseline scores per species also reproduce the previous
measurements, including the recovered-ID and witness-set hashes.

| Catalog | Records | Δ bp | CDS | Gained / lost | Short CDS | Duplicated CDS | C / D | Flags |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Full | 37,037 | +61,980,624 | 15,712 | 88 / 0 | 1,594 | 8,671 | 431 / 353 | 11 |
| Rep | 26,626 | 0 | 15,624 | 0 / 0 | 1,582 | 839 | 428 / 184 | 5 |
| orf | 26,626 | −35,972 | 15,621 | 2 / 5 | 1,579 | 811 | 428 / 183 | 5 |
| strict | 26,626 | −6,749 | 15,623 | 2 / 3 | 1,580 | 832 | 428 / 183 | 5 |
| balanced | 26,626 | −15,851 | 15,623 | 2 / 3 | 1,580 | 824 | 428 / 178 | 5 |
| relaxed | 26,626 | −58,578 | 15,609 | 6 / 21 | 1,579 | 805 | 431 / 177 | 5 |
| Prior additive Swiss | 26,766 | +1,086,684 | 15,667 | 43 / 0 | 1,585 | 1,380 | 430 / 207 | 5 |

The denominator is 17,808 expressed CDS. The last row is from the
[earlier augmentation](v3_swissprot_study.md). Adding 140 records
retained every previous witness and raised the duplicated CDS count
by 541 and D by 23. Here, none of the four swap rules introduced a
newly duplicated CDS ID on the bacterial panel. The balanced rule
converted six D markers to single complete calls. The relaxed rule
converted seven and recovered three more complete markers, despite
its larger CDS loss.

| Species | Rep CDS / duplicated / D | orf Δ | strict Δ | balanced Δ | relaxed Δ |
|---|---:|---:|---:|---:|---:|
| *E. coli* | 3,888 / 156 / 34 | −1 / −9 / 0 | −1 / −2 / 0 | −1 / −2 / 0 | +2 / −10 / −1 |
| *B. subtilis* | 3,152 / 234 / 48 | −1 / −2 / 0 | 0 / −3 / −1 | 0 / −11 / −6 | −1 / −16 / −6 |
| *Synechocystis* | 2,161 / 27 / 71 | −1 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| *Streptomyces* | 6,423 / 422 / 31 | 0 / −17 / −1 | 0 / −2 / 0 | 0 / −2 / 0 | −16 / −8 / 0 |

Strict and balanced recovered the same two previously missing IDs
(`cds-NP_416490.1` and `cds-NP_391944.1`) and lost the same three
(`cds-NP_415369.1`, `cds-YP_588445.1` and `cds-YP_009514014.1`).
Relaxed gained four and lost two in *E. coli*, gained one and lost two
in *B. subtilis*, and gained one and lost **17** in *Streptomyces*.
The latter library illustrates the risk of using reviewed subjects
as a substitute for all coding intervals. Replacing `tx5247` (23,633 bp,
18 eligible CDS) with `tx7850` (6,711 bp, five eligible CDS) removed
witnesses of eight IDs lost from the catalog. Across bacteria, 67 of
75 relaxed replacements each carried multiple eligible CDS. All
bacterial swap arms lost short CDS and none gained a short ID.

### Exploratory bacterial follow-up with short ORF protection

**The veto kept neither gain.** It restored two of the three lost IDs
and left one short CDS unrecovered. Duplicated CDS and D stayed flat or
fell relative to rep in every species. Their totals were ten and five
higher, respectively, than with balanced alone.

Two of the three balanced losses were short. After seeing that result,
we fixed one [sequence veto](../bench/v3_swissprot_swap_short.py) for
all 27 accepted bacterial swaps. We replayed balanced from the saved
hits and allowed no substitute proposals. Accession checks cover only
searched peptides. An invariant peptide omitted from the variable-only
DIAMOND search may share an accession.

Protect every outgoing peptide ≥30 aa in six frames, regardless of
annotation. Take the first ATG/GTG/TTG after each boundary through the
next stop, ambiguous codon or record end. Also protect the initial open
segment in each frame even without a start. Compare code 11 internal
translations throughout (GTG gives V, TTG gives L). Require one exact,
continuous stretch covering ≥90% of each peptide in one frame of one
surviving record, including incoming members. Revert failures together
and repeat until stable, without reinstating rejected swaps. This can
protect incidental reading frames and cannot establish locus identity.

| Species | Kept / proposed | Δ bp vs rep | CDS | Gained / lost vs rep | Short CDS | Duplicated CDS (short) | C / D | Flags |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| *E. coli* | 1 / 7 | −127 | 3,887 | 0 / 1 | 389 | 156 (31) | 109 / 34 | 1 |
| *B. subtilis* | 1 / 14 | −1,981 | 3,152 | 0 / 0 | 421 | 231 (48) | 109 / 47 | 3 |
| *Synechocystis* | 0 / 4 | 0 | 2,161 | 0 / 0 | 295 | 27 (9) | 100 / 71 | 0 |
| *Streptomyces* | 2 / 2 | −1,307 | 6,423 | 0 / 0 | 476 | 420 (40) | 110 / 31 | 1 |
| Total | 4 / 27 | −3,415 | 15,623 | 0 / 1 | 1,581 | 834 (128) | 428 / 183 | 5 |

Ten of the 23 vetoes involved only missing peptides under 100 aa.
These included both gain-producing swaps, which failed on 31–66 aa
peptides. Neither outgoing record had a qualifying hit on a searched
ORF under 100 aa. Reverting the *B. subtilis* swap restored the short
`cds-YP_009514014.1` and forfeited `cds-NP_391944.1`. In *E. coli*,
separate reversals restored `cds-NP_415369.1` and forfeited
`cds-NP_416490.1`.

After scoring, we traced the remaining loss, `cds-YP_588445.1`, to
replacement of `tx74` by `tx7325`.
The new record covered only 204 of 276 bp. Both `tx75` and `tx142`
retained the exact 91 aa peptide but aligned to other loci.

Both passes selected identical ordered FASTA subsets with one record
per original group (26,626 total). The veto including translation and
writing took 32.88 and 34.68 s wall, excluding balanced replay and
validation. We froze all four FASTAs before rerunning the unchanged
bacterial scorer (16.50 s). Chimera IDs were unchanged. The separate
[evidence](evidence/v3_swissprot_swap_short.json) includes decisions,
unmatched peptide lengths, hashes and changes from both controls.
After the offline replay below, run once in the same environment.

```sh
for stage in freeze score report; do
    python3 -BS bench/v3_swissprot_swap_short.py "$stage" "$work"
done
python3 -BS -m unittest -v test_v3_swissprot_swap_short test_protein_redundancy
```

## Eukaryotic coding spans and RNA recovery

Of 84,657 expressed RNA accessions, 76,158 passed the exploratory CDS
filters, including 2,183 short CDS. These spans represent 74,587 distinct
coding sequences and 74,413 annotated parent genes summed by species.
Of the accepted spans, 38,476 have partial RNA or exon ends. The
historical 5M expression panel had 90,447 eligible RNAs. This comparison
uses the supplied lower-depth expression calls on the 5M assemblies.
All 12 baseline native C/D and chimera counts match the historical table.

| Catalog | Records | Δ bp | CDS | Gained / lost | Short CDS | Duplicated CDS | C / D | Flags |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Full | 229,861 | +86,833,122 | 36,445 | 817 / 0 | 1,339 | 14,074 | 516 / 213 | 976 |
| Rep | 164,944 | 0 | 35,628 | 0 / 0 | 1,283 | 119 | 513 / 24 | 597 |
| orf | 164,944 | +114,884 | 35,659 | 39 / 8 | 1,285 | 119 | 514 / 24 | 599 |
| strict | 164,944 | +13,079 | 35,638 | 11 / 1 | 1,286 | 119 | 513 / 24 | 597 |
| balanced | 164,944 | +9,957 | 35,640 | 17 / 5 | 1,286 | 119 | 513 / 24 | 597 |
| relaxed | 164,944 | −8,370 | 35,639 | 43 / 32 | 1,286 | 121 | 513 / 24 | 596 |

The following deltas use the same order as in the bacterial table.
The first two numeric columns distinguish the historical RNA denominator
from the current eligible RNAs and validated coding spans.

| Species | Historical → current RNA | CDS targets | Rep CDS / duplicated / D | orf Δ | strict Δ | balanced Δ | relaxed Δ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Rice | 24,854 → 22,803 | 17,948 | 11,658 / 14 / 19 | −1 / 0 / 0 | +2 / 0 / 0 | +2 / 0 / 0 | −5 / +1 / 0 |
| *Chlamydomonas* | 8,431 → 8,197 | 8,184 | 3,346 / 61 / 0 | +5 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | +1 / 0 / 0 |
| *Salpingoeca* | 10,374 → 10,105 | 9,975 | 3,565 / 10 / 2 | +16 / 0 / 0 | +6 / 0 / 0 | +7 / 0 / 0 | +10 / 0 / 0 |
| *Tetrahymena* | 14,478 → 14,187 | 14,024 | 8,974 / 10 / 2 | +9 / 0 / 0 | +1 / 0 / 0 | +2 / 0 / 0 | 0 / +1 / 0 |
| *Dictyostelium* | 9,795 → 9,196 | 9,077 | 3,708 / 1 / 0 | +1 / 0 / 0 | +1 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| *Emiliania* | 22,515 → 20,169 | 16,950 | 4,377 / 23 / 1 | +1 / 0 / 0 | 0 / 0 / 0 | +1 / 0 / 0 | +5 / 0 / 0 |

Strict gained three short IDs and lost none. Balanced gained four and
lost one. Both kept every marker status and duplicated-CDS identity
unchanged. Balanced recovered more coding spans in four species. Even
where its count was flat, the IDs changed. For example, in *Dictyostelium*
it gained `XM_633523.1` and lost `XM_630009.1`. Relaxed newly duplicated
`XM_066305331.1` in rice and `XM_001030102.3` in *Tetrahymena* despite
unchanged D. Its lower total flag count includes one more flag in
*Chlamydomonas* and one fewer each in *Tetrahymena* and *Dictyostelium*.

| Catalog | RNA bi90 | RNA bi95 | Mean F1 90 (%) | Mean F1 95 (%) | Genes witnessed | Genes with ≥2 witnesses |
|---|---:|---:|---:|---:|---:|---:|
| Full | 18,302 | 9,869 | 11.0218 | 5.8350 | 35,140 | 13,199 |
| Rep | 16,322 | 8,662 | 12.3806 | 6.4627 | 34,470 | 118 |
| orf | 16,312 | 8,656 | 12.3706 | 6.4566 | 34,505 | 118 |
| strict | 16,319 | 8,662 | 12.3774 | 6.4622 | 34,480 | 118 |
| balanced | 16,323 | 8,665 | 12.3808 | 6.4644 | 34,482 | 118 |
| relaxed | 16,318 | 8,665 | 12.3777 | 6.4639 | 34,489 | 120 |

F1 averages give species equal weight. The gene columns use coding
witnesses. In rice the sequence control lost one coding span on balance
but gained three parent genes. A transcript tally alone can obscure
that distinction.

**What did Swiss-Prot contribute?** Nine of the balanced rule's 17 gains
were absent from the sequence control's gains. The control found 31
other gains. It made 564 swaps versus 47, gained more CDS overall and
recovered one additional complete marker in *Chlamydomonas*. It also
lost ten bi90 matches and six bi95 matches, and added a flag in each of
*Salpingoeca* and *Tetrahymena*. Balanced gained one bi90 match and
three bi95 matches with no flag increase. On bacteria both strict and
balanced gained exactly the two IDs found by the control. The comparisons
do not isolate an annotation effect at equal swap volume. Balanced
closed just 12 of the 817 eukaryotic coding-span deficit on net. Seven
of those 12 came from *Salpingoeca*, an exploratory reference match.

## What the comparison isolates

This is an opt-in postassembly experiment on the source export at
`40689ee2e899eda8597ca9a08f23dd2cac10c646`. There are no assembly, map,
CLI or default-selection changes. The build manifest retains the older
Swiss study's source label because its pinned Cargo export matches this
copy exactly. Each choice is a whole unmodified record
from the same original group. The [driver](../bench/v3_swissprot_swap.py)
checks complete map coverage, self-maps, lengths and the original subset.
It re-reads each output, checking headers, wrapping, bases, order, the
swap list and exactly one member per group. It compares hashes across
independent extractions, searches, decisions and FASTA writes. The primary
question is whether a single rule increases the number of expressed CDS
recovered while **both** the count with two or more distinct witnesses and
native D stay flat or lower. Check each species as well as the panel sum.
Record count alone gives no protection against extra copies.

All libraries have 5 million input pairs per assembly. The bacteria are
new 0.7.1 runs with three threads, code 11, auto high depth and auto
fragment storage, using the same ordered nested samples (seed 20261221)
and [baseline driver](v3_swissprot_study.md) as before. The six eukaryotes
use the [historical standard groups](representative_selection.md) and 0.6.0
FASTAs, originally assembled on four threads. Both FASTAs per species
match the published SHA-256, counts and bases. The maps pass the full
ordered-subset checks, and the reports confirm the input counts, organism,
genetic code and ATG starts. Code 6 applies to *Tetrahymena* and code 1 to
the other five. Native scoring uses the same 0.7.1 build for both panels.

The supplied local Salmon tables have the TPM ≥1 counts from the
[1M comparison](v3_low_depth_2026-12-22.md), smaller than the original
5M expression sets in every species. We use these lower-depth targets
throughout the fresh eukaryotic comparison, including full and rep.
Matching counts alone cannot establish identity of the underlying reads.
The manifest gives the new quantification and eligible-ID digests, plus
historical denominators and scores. The reference matches for *Streptomyces*,
*Chlamydomonas*, *Salpingoeca* and *Emiliania* are exploratory.

## Rules fixed before scoring

The [extractor](../bench/v3_swissprot_swap.rs) enumerates complete ORFs
of at least 30 residues in all six frames, including internal and overlapping
intervals. Take the first allowed start after a boundary, ambiguity or stop
and require a definite stop. Use Mintx translation, ATG only for eukaryotes
and ATG/GTG/TTG for bacteria. Translate the initiator as M. Retain every
occurrence with strand and half-open coordinates excluding the stop.
Count each distinct peptide once per record. Multiple CDS on the same
transcript travel together.

Search each distinct peptide varying in presence within at least one
group once per library. Invariant peptides cannot trigger a substitution.
Track occurrences of queried peptides across **all** members, including
singletons. Use local reviewed Swiss-Prot, DIAMOND 2.2.6 blastp, query
indexing (`--algo 1`), three threads, up to 25 subjects and E ≤ 1e−5.
The [prior HSP filter](../bench/v3_swissprot_study_select.py) requires
≥40% identity, ≥80% query and ≥90% subject coverage. Take the largest
tuple of minimum coverage, identity, bits and then subject string.
This is a proxy for protein identity. An invariant but different peptide
hitting the same subject can be invisible to this proxy.

The [selector](../bench/v3_swissprot_swap_select.py) uses only catalog
sequences, original group membership, order and optional hits. Run IDs,
taxa, annotations of the evaluation references, expression, support counts,
marker calls and scores play no role. Rank incoming members by the number
of new top subjects relative to all representatives, then the best new
hit's coverage, identity and bits, then fewer sampled nucleotide words and
finally earlier full FASTA order. Recheck each proposal against the live
catalog, updating all counts after each acceptance. Each group can change
once. Every Swiss arm requires a still-new subject, preserves every last
subject witness and monitors both subject and protected exact-peptide
copies. Protected peptides are those ≥120 aa or with qualifying support.

- **strict** requires preservation of every last protected peptide and
  forbids adding a new witness of an already represented protected peptide
  or subject. It also applies the shared sequence test below.
- **balanced** allows loss of an exact variant if its reviewed subject
  occurs on the incoming member. Unsupported peptides ≥200 aa must retain
  a witness. No previously single protected peptide or subject may become
  duplicated. Apply the same shared sequence test.
- **relaxed** allows turnover of duplicated identities within a swap.
  The numbers of duplicated subjects and duplicated protected peptides
  must each stay flat or fall. No further sequence test applies.
- **orf** uses the strict rule with exact peptides ≥120 aa as both the
  evidence and the protected set, ranking by new count and then maximum
  new length before the same tie-breaks. It reads no search results.

The shared sequence test samples roughly 1/32 of canonical DNA 31-mers
by a fixed multiplicative hash, ignoring ambiguous windows. Compare each
record's distinct sampled words against the remaining representatives
after excluding the outgoing member. The incoming shared count may not
exceed the outgoing one. This catches some partial copies beyond called
ORFs. Neither shared words nor top subject identity can guarantee flat
biological duplication. Different loci may have identical proteins, a
small variant can change the top hit, and alternative isoforms can be real.

All selection rules and catalogs for all ten libraries were locked before
alignment and marker scoring. One exploratory scoring correction was
necessary after the initial freeze, described below. The earlier bacterial
development pair was *E. coli* and *B. subtilis*, with *Synechocystis*
and *Streptomyces* held out in
that study. These are familiar panels with published results. This tests
transfer of fixed rules with no species-specific choice or score tuning.
It supplies no independent validation cohort.

## Independent outcomes

For bacteria the unchanged [Phase 1 protocol](phase1_completeness.md)
scores each FASTA independently with minimap2 2.31-r1302
`-x asm5 -c --eqx -t 2`. Use the frozen expression targets, BED, primary
alignment, mapping quality and circular join rules. The original scorer
and [all-witness recount](../bench/v3_prokaryote_study.py) must agree on
the recovered-ID digest and short count.

For eukaryotes verify the three compressed references against the panel
pins, every quantification ID and length against the RNA FASTA, and that
the pinned nuclear set includes all RNAs. Align full once with two threads,
restrict PAFs to exact subset members and call the frozen
`phase1_worker.euk_metrics` for each catalog. RNA options are
`-x asm5 -c --secondary=yes -N 20` and genome options are
`-x splice:hq -u b -C5 -c --secondary=yes -N 20`. The bi90 and bi95
counts are one-to-one RNA matches at ≥95% identity over ≥100 bp and
≥90% or ≥95% coverage of both sequences. F1 (%) is 200 times matches
divided by records plus eligible RNAs. Chimera counts are the respective
Phase 1 split-alignment flags, an incomplete screen for erroneous joins.

The [exploratory coding metric](../bench/v3_swissprot_swap_cds.py) uses
a separate RNA alignment with the same options plus `--eqx`. Its unit
is a coding span **per eligible RNA accession**, including the stop.
Require one mRNA, one parent gene, one CDS ID, consistent chromosome and
strand, no partial CDS or flagged exception, nonoverlapping exons and exact
agreement of spliced genomic sequence with the RNA. Project each CDS
piece through a containing exon, reversing coordinates on the minus
strand. Require contiguous pieces, valid GFF phases, ≥100 unambiguous
bases, a multiple of three, ATG, a code-specific terminal stop and no
internal stop. The manifest reports exclusions and distinct CDS sequences.

**Correction during measurement.** The first exploratory pass mistakenly
rejected partial RNA or exon ends as well as partial CDS. It stopped on an
empty denominator in *Dictyostelium*. All 9,196 eligible mRNAs there have
partial RNA or exon annotations, while only 73 have a marked partial CDS.
The corrected filter tests partiality on CDS features and still requires
the entire spliced RNA to agree and its coding span to pass every sequence
and phase check. We applied this correction uniformly across species.
The manifest counts accepted coding spans on partial RNAs. We repeated
both selection passes and rescored all catalogs. All 240 outputs across
the two passes matched the initial freeze byte for byte, including all
hits and decisions. Only the exploratory coding scorer changed. For
the four eukaryotes scored before the stop, every previously accepted
span and its record witnesses were preserved. Their RNA and genome
PAFs, native summaries and marker calls matched as well. The original
freeze SHA-256 was
`424736e19228683892e813503739d8bf7401b022672cbf66b970580fcec830f9`.

Require ≥90% of that span covered and ≥95% identity in CDS columns in
one alignment. The frozen CIGAR contribution function charges deletions
and internal insertions. Include secondary RNA hits to allow shared
isoforms, with the 20-secondary cap and no mapping-quality filter.
A record contributes at most one witness per target. This measures coding
sequence coverage, without requiring UTR recovery or proving an intact
translated assembly ORF. RNA expression does not establish translation.
One record may witness several related transcripts and multiple targets
may share a CDS. The additional gene columns collapse by GFF parent,
counting each record once per parent across its isoforms. Neither measure
establishes genomic copy number.

For both panels short CDS are <300 bp, while `short` describes FASTA
records <300 nt. C includes D. Native Mintx v2 estimates use the verified
116-model bacteria_odb12 (2026-05-22) and 125-model eukaryota_odb12.2
(2026-05-13) archives, with per-marker recounts. These are separate from
official BUSCO scoring. Counts sum over libraries. A duplicate is a target
with ≥2 distinct record witnesses, regardless of additional copies.
`incidences` counts all record–CDS pairs. `multi` counts records matching
multiple eligible targets, which can reflect shared isoforms as well as
multi-CDS units.

## Cost on these catalogs

| Panel | Rule | Swaps | First wall s | Repeat wall s | Repeat CPU s | Peak MiB |
|---|---|---:|---:|---:|---:|---:|
| Bacteria | orf | 88 | 5.12 | 4.87 | 4.62 | 421 |
| Bacteria | strict | 19 | 23.98 | 24.64 | 55.00 | 717 |
| Bacteria | balanced | 27 | 24.05 | 24.71 | 54.98 | 717 |
| Bacteria | relaxed | 75 | 24.16 | 24.82 | 54.98 | 717 |
| Eukaryotes | orf | 564 | 11.08 | 10.13 | 9.73 | 585 |
| Eukaryotes | strict | 21 | 57.31 | 53.39 | 124.86 | 916 |
| Eukaryotes | balanced | 47 | 56.79 | 53.78 | 125.11 | 916 |
| Eukaryotes | relaxed | 163 | 56.75 | 53.91 | 125.25 | 916 |

These are incremental postassembly costs from the final replay.
The bacterial extraction found 942,467 ORF occurrences and 230,200
distinct peptides. Of 65,196 variable peptides searched, 3,990 had
qualifying support. The eukaryotic counts were 1,142,457 occurrences,
750,421 distinct peptides, 190,788 searched and 6,054 supported.
Deduplication is per library.

Keeping rep takes no extra selection step. Sum the timed extractor,
search for a Swiss arm, and that arm's
selection process including file I/O and output validation. Charge shared
stages once **per comparison**. Do not add rows to estimate batch cost.
The repeat reverses the four postprocessing steps. Searches alone took
19.32 and 42.54 s respectively on repeat. CPU is user plus system, RSS
the largest repeat child peak. Preflight, cross-run checks and scoring are
excluded. The one-off private index of 575,503 entries took 10.67 s wall
and 9.95 s CPU and occupied 294,051,894 bytes.

The fresh bacterial assemblies used disk fragment storage and took 207.21
then 246.66 s wall (232.80 then 242.33 s CPU). Relative to repeat
assembly the strict rule cost 10.0% more wall and 22.7% more CPU. This
ratio is sensitive to contention. One-minute load ranged from 39 to 66
during assembly and 18 to 37 during selection. These were serial stages
on a shared arm64 macOS 27.3.1 host, Rust/Cargo 1.100.1 and Python 3.14.7,
without cache flushing. The small differences between Swiss arms do not
support a speed ranking. No new eukaryotic assembly was timed.

## Offline replay

Use a fresh mode-0700 absolute directory `$work` outside the project, a
private offline Cargo home with the locked crates and registry index,
and the read-only inputs below. Use Python 3.11+, Rust and make. No Git
metadata, remote access or credentials are needed for replay.

1. Supply the four bacterial directories from the
   [prior offline recipe](v3_swissprot_study.md#reproduce-offline)
   with `input.json`, `eligible.json`, `cds.bed`, `genomic.fna.gz` and
   `reads/5000000_{1,2}.fq` per run. Use the same pinned `mm.tar.gz`,
   compressed Swiss-Prot (`$swiss`), DIAMOND (`$diamond`) and bacterial
   archive. Supply the [second pinned lineage](v3_redundancy.md) too.
2. For each of the six eukaryotes put the historical unmodified
   `base/{full.fa,rep.fa,map.tsv,report.tsv}` under `$work/<run>/`.
   Place `quant.sf`, `rna.fna.gz`, `genomic.fna.gz` and `genomic.gff.gz`
   alongside `base/` there. Use the exact quantification, map and reference
   digests and accessions in the [manifest](evidence/v3_swissprot_swap.json).
3. From the repository root run the following serially. The make flag
   targets Apple silicon. Set `PYTHONPATH` because the commands use
   `-BS`. The prior build invokes locked offline release Cargo and
   creates a private Swiss-Prot index. The additional extractor is a
   standalone benchmark binary.

```sh
set -eu
umask 077
: "${work:?}" "${CARGO_HOME:?}" "${swiss:?}" "${diamond:?}"
export TMPDIR="$work" CARGO_TARGET_DIR="$work/target" PYTHONPATH="$PWD/bench"
export CARGO_NET_OFFLINE=true CARGO_BUILD_JOBS=2 RUST_TEST_THREADS=2 RAYON_NUM_THREADS=2
(cd "$work" && shasum -a 256 -c <<'HASHES'
bff334a0e4512644e2f3e29944aeec408f49450f4f74dc39fe89e5273869255b  mm.tar.gz
8e727319e5692650c9998416458bd2b69f432b8658f9eb4e5a1aef623b7150a6  bacteria_odb12.2026-05-22.tar.gz
6267f7b111fe7826e0d9f2a3dcd2e01d5b3bb0c6e54476e3d1b08dcba96424ce  eukaryota_odb12.2.2026-05-13.tar.gz
HASHES
)
tar -C "$work" -xzf "$work/mm.tar.gz"
make -C "$work/minimap2-2.31" -j2 aarch64=1
python3 -BS bench/v3_swissprot_study.py build "$work" --diamond "$diamond" --swiss "$swiss"
rustc --edition=2021 -O bench/v3_swissprot_swap.rs -o "$work/extract"
python3 -BS bench/v3_swissprot_study.py assemble "$work"
for stage in select freeze score report; do
    python3 -BS bench/v3_swissprot_swap.py "$stage" "$work"
done
```

The two per-library stages `select` and `score` also take `--run ACCESSION`.
Complete every selection before `freeze`. Use fresh output paths. The
[report](../bench/v3_swissprot_swap_report.py) can be rerun against saved
files. The scratch root contains `build.json`, `freeze.json` and the final
TSV and JSON with the document's stem. Per run, `first/` and `warm/` hold
the queries, interval table, word sets, hits, decisions, selected FASTAs
and times. `scores.json` links the outputs to the frozen panel. Next to
each scored FASTA are PAFs, native summaries, individual marker calls and
`.sets.json` files with the recovered IDs, short subset and all witnesses.
Eukaryotic `spans.json` gives the coding intervals and RNA-to-gene mapping.
The public TSV uses rep as the origin of every delta. Blank cells are
inapplicable or unmeasured. Rebuilt binary hashes and machine timings can vary.

Run the offline checks with the same environment.

```sh
export MINTX_TEST_MINIMAP2="$work/minimap2-2.31/minimap2"
rustfmt --edition 2021 --check bench/v3_swissprot_swap.rs
for m in study swap; do
    rustc --edition=2021 --test "bench/v3_swissprot_$m.rs" -o "$work/$m-tests"
    "$work/$m-tests"
done
python3 -BS -m unittest -v test_v3_swissprot_swap test_v3_swissprot_study \
    test_v3_prokaryote_study test_v3_redundancy test_v3_redundancy_study \
    test_v3_output_study test_phase1_completeness test_phase1_panel \
    test_phase1_representatives test_phase1_longest test_sample_nested_pairs \
    test_prokaryotic_recovery test_one_to_one_recovery test_representative_audit \
    test_evaluate_real_rnaseq_assemblies
```
