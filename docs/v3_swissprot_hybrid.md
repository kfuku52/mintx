# Can selective Swiss-Prot searches improve CDS recovery without extra copies or RNA losses?

**No. The fixed hybrid reduced search cost but missed the joint recovery
and quality goal.** Relative to rep it recovered no additional bacterial
CDS. Across six eukaryotes it gained three coding spans without losing
any, added one duplicated short CDS and lost two whole-RNA matches at
each threshold. Both prior controls already found all three gains. The
hybrid took 40% less warm wall time than broad balanced search on bacteria
and 54% less on eukaryotes. It still cost 2.90× and 2.53× the prior ORF
rule, respectively. Keep replacement experimental.

The [70-row TSV](evidence/v3_swissprot_hybrid.tsv) gives counts, deltas
from rep, hashes and timings per species and method. The compact
[JSON](evidence/v3_swissprot_hybrid.json) gives panel sums, input and
method pins, both trials, rejection counts, gained, lost and newly
duplicated IDs, short subsets and marker changes. In the TSV, `short`
counts FASTA records under 300 nt and `short_hits` counts recovered
CDS under 300 bp. Blank cells are inapplicable. Interpret the panels
separately.

All four fresh bacterial assemblies and repeats matched the prior
non-time fields and sequence, map, confidence, filtered and graph digests.
The six stored eukaryotic full and rep FASTAs, maps and reports passed
historical checks. The
20 selection trials reproduced all prior extraction, broad hit, orf
and balanced decision and FASTA hashes. All repeated files agreed across
trials except measurements. Across **40 control catalogs** (full, rep,
orf, balanced) every score and scored-file hash matched, including
witness sets. In a post-score audit the independent reduced searches
agreed with broad on qualifying top rank and subject, including absent
hits, for all 5,487 common peptides. Differences arise from the rules
and scope of evidence.

## Bacteria

**No CDS gain in any species.** The 17,808 expressed targets include
1,756 short CDS. All eight verified swaps preserved the recovered,
short and duplicated ID sets and every marker status. The two prior rules
traded some recovery for fewer duplicates. The hybrid retained 15 more
duplicated CDS and six more D calls than balanced.

| Method | Swaps | CDS | Gained / lost | Short | Duplicated (short) | C / D | Flags |
|---|---:|---:|---:|---:|---:|---:|---:|
| Full | — | 15,712 | 88 / 0 | 1,594 | 8,671 (808) | 431 / 353 | 11 |
| Rep | 0 | 15,624 | 0 / 0 | 1,582 | 839 (129) | 428 / 184 | 5 |
| orf | 88 | 15,621 | 2 / 5 | 1,579 | 811 (125) | 428 / 183 | 5 |
| balanced | 27 | 15,623 | 2 / 3 | 1,580 | 824 (127) | 428 / 178 | 5 |
| confident | 0 | 15,624 | 0 / 0 | 1,582 | 839 (129) | 428 / 184 | 5 |
| unverified | 147 | 15,623 | 0 / 1 | 1,582 | 839 (129) | 428 / 184 | 5 |
| hybrid | 8 | 15,624 | 0 / 0 | 1,582 | 839 (129) | 428 / 184 | 5 |

| Species | Rep and hybrid CDS (short) | Duplicated | C / D | Flags | Δ CDS orf / balanced / confident / unverified / hybrid |
|---|---:|---:|---:|---:|---:|
| E. coli | 3,888 (390) | 156 | 109 / 34 | 1 | −1 / −1 / 0 / 0 / 0 |
| B. subtilis | 3,152 (421) | 234 | 109 / 48 | 3 | −1 / 0 / 0 / 0 / 0 |
| Synechocystis | 2,161 (295) | 27 | 100 / 71 | 0 | −1 / 0 / 0 / 0 / 0 |
| Streptomyces | 6,423 (476) | 422 | 110 / 31 | 1 | 0 / 0 / 0 / −1 / 0 |

The sole loss without validation was `cds-WP_003977632.1`. Replacing
`tx240` with `tx6946` in Streptomyces retained 7,833 of 7,884 bases
by length. A 51 bp deletion inside the 981 bp CDS left 930 matching
columns (94.8%), below the 95% identity floor despite local peptide
protection. None of its three candidate peptides qualified. Rejecting
this swap avoided the loss. Keeping rep would have done the same.

## Eukaryotes

Of 76,158 eligible spans, 2,183 were short. Hybrid's three gains
were `XM_004991364.1` and `XM_004992281.1` in
Salpingoeca and `XM_633523.1` in Dictyostelium. None was short.
All three also appear among unverified's gains. The 81 confident swaps
alone contributed **no CDS turnover**. Adding eight reviewed swaps to
that baseline gained three CDS, introduced one duplicate, and cost two
bi90 and one bi95 matches. Compared with accepting all uncertain swaps,
validation avoided all 36 losses but also dropped 33 gains. The latter
comparison includes a large change in swap count.

| Method | Swaps | CDS | Gained / lost | Short (+ / −) | Duplicated (short) | C / D | Flags |
|---|---:|---:|---:|---:|---:|---:|---:|
| Full | — | 36,445 | 817 / 0 | 1,339 (56 / 0) | 14,074 (453) | 516 / 213 | 976 |
| Rep | 0 | 35,628 | 0 / 0 | 1,283 (0 / 0) | 119 (25) | 513 / 24 | 597 |
| orf | 564 | 35,659 | 39 / 8 | 1,285 (2 / 0) | 119 (25) | 514 / 24 | 599 |
| balanced | 47 | 35,640 | 17 / 5 | 1,286 (4 / 1) | 119 (25) | 513 / 24 | 597 |
| confident | 81 | 35,628 | 0 / 0 | 1,283 (0 / 0) | 119 (25) | 513 / 24 | 597 |
| unverified | 2,552 | 35,628 | 36 / 36 | 1,283 (1 / 1) | 120 (26) | 513 / 24 | 597 |
| hybrid | 89 | 35,631 | 3 / 0 | 1,283 (0 / 0) | 120 (26) | 513 / 24 | 597 |

| Method | bi90 | bi95 | Parent genes | Genes with ≥2 witnesses |
|---|---:|---:|---:|---:|
| Full | 18,302 | 9,869 | 35,140 | 13,199 |
| Rep | 16,322 | 8,662 | 34,470 | 118 |
| orf | 16,312 | 8,656 | 34,505 | 118 |
| balanced | 16,323 | 8,665 | 34,482 | 118 |
| confident | 16,322 | 8,661 | 34,470 | 118 |
| unverified | 16,308 | 8,678 | 34,478 | 119 |
| hybrid | 16,320 | 8,660 | 34,473 | 119 |

| Species | Hybrid CDS (short) | Duplicated | C / D | Flags | Δ CDS orf / balanced / confident / unverified / hybrid | Hybrid Δ bi90 / bi95 |
|---|---:|---:|---:|---:|---:|---:|
| Rice | 11,658 (324) | 14 | 112 / 19 | 72 | −1 / +2 / 0 / −17 / 0 | −2 / −2 |
| Chlamydomonas | 3,346 (253) | 62 | 38 / 0 | 228 | +5 / 0 / 0 / +3 / 0 | +1 / +1 |
| Salpingoeca | 3,567 (136) | 10 | 104 / 2 | 76 | +16 / +7 / 0 / +6 / +2 | −1 / 0 |
| Tetrahymena | 8,974 (186) | 10 | 101 / 2 | 54 | +9 / +2 / 0 / +8 / 0 | −1 / 0 |
| Dictyostelium | 3,709 (199) | 1 | 75 / 0 | 42 | +1 / 0 / 0 / +2 / +1 | 0 / 0 |
| Emiliania | 4,377 (185) | 23 | 83 / 1 | 125 | +1 / +1 / 0 / −2 / 0 | +1 / −1 |

Hybrid left C, D, flags and short recovery unchanged in each species.
Only Dictyostelium gained CDS while meeting the duplication and RNA
criteria. The unverified panel's flat CDS count hides a net loss of 17
in rice and gains elsewhere. Its unchanged flag total hides two extra
flags in Chlamydomonas offset by one fewer each in Dictyostelium and
Emiliania. The higher bi95 count alongside lower bi90 reflects different
turnover at the two cutoffs. In rice alone bi95 rose nine while bi90
fell twelve.

### Where the safeguards failed

* In Chlamydomonas, hybrid replaced `tx25790` with `tx29169`, newly
  duplicating the 297 bp CDS `XM_001703136.2` and its parent gene.
  The outgoing alignment covered only 244 CDS bases. The new one spans
  the CDS with one mismatch. `tx12053` already covered it perfectly.
  The two 98 aa peptides have distinct IDs (`q98352`, `q74025`).
  Both have top subject `Q92365` in the broad control. Only the former
  was queried by hybrid because the latter belonged to a retained
  witness outside the proposal. Exact-peptide novelty and unchanged
  marker D both missed the second copy.
* In rice, two confident swaps lengthened `tx2834` and `tx48970` by
  67 and 299 bp. Their replacements `tx39017` and `tx48845` still
  matched at 100% identity but only 88.9% and 85.1% of the new queries
  aligned to `NM_001422443.1` and `XM_015761414.2`. These were the
  two lost bi95 query matches. At bi90 three losses and one gain gave
  the same net change. A preference for longer sequence can hurt
  bilateral coverage even with perfect local identity.

These explanations use the frozen decisions, witness lists and full
alignments after scoring. Neither example was used to revise the rule.

## Search volume and postassembly time

After sequence filters, 209 bacterial and 3,052 eukaryotic alternatives
qualified. Resolving conflicts left 147 and 2,552. The latter included
81 confident choices. No bacterial swap met the confident rule. Counts
below are per pass. Confident and verified counts refer to swaps.
Search counts are distinct peptides, including competitors. Times are warm
wall seconds for complete arms.

| Library | Confident | Verified / uncertain | Reduced / broad | orf | balanced | hybrid |
|---|---:|---:|---:|---:|---:|---:|
| E. coli | 0 | 1 / 18 | 43 / 14,247 | 1.25 | 4.93 | 3.02 |
| B. subtilis | 0 | 7 / 40 | 93 / 11,925 | 0.94 | 5.50 | 4.09 |
| Synechocystis | 0 | 0 / 15 | 43 / 5,717 | 0.54 | 3.29 | 2.78 |
| Streptomyces | 0 | 0 / 74 | 236 / 33,307 | 2.01 | 9.11 | 3.85 |
| **Bacteria** | **0** | **8 / 147** | **415 / 65,196** | **4.74** | **22.84** | **13.74** |
| Rice | 11 | 1 / 597 | 1,209 / 60,531 | 3.18 | 23.21 | 6.38 |
| Chlamydomonas | 2 | 1 / 183 | 406 / 17,857 | 2.26 | 7.23 | 6.16 |
| Salpingoeca | 13 | 3 / 224 | 463 / 22,860 | 1.17 | 7.17 | 3.89 |
| Tetrahymena | 20 | 2 / 424 | 920 / 48,703 | 2.60 | 14.34 | 4.92 |
| Dictyostelium | 3 | 1 / 127 | 240 / 5,918 | 0.94 | 5.09 | 3.30 |
| Emiliania | 32 | 0 / 916 | 1,834 / 34,919 | 2.34 | 10.77 | 6.89 |
| **Eukaryotes** | **81** | **8 / 2,471** | **5,072 / 190,788** | **12.49** | **67.83** | **31.54** |

Hybrid queried 210 added and 205 displaced bacterial peptides, and 3,061
added and 2,011 displaced eukaryotic peptides. The supported-loss veto
rejected 35 and 238 proposals respectively. Another 104 and 2,225 had
no qualifying gain. The repeated-subject veto never fired.

| Panel | Method | First s | Warm s | Warm search s | Warm CPU s | Peak MiB |
|---|---|---:|---:|---:|---:|---:|
| Bacteria | orf | 5.53 | 4.74 | 0 | 4.59 | 421 |
| | balanced | 25.45 | 22.84 | 17.61 | 53.13 | 727 |
| | confident | 6.63 | 6.01 | 0 | 5.83 | 425 |
| | unverified | 6.58 | 6.02 | 0 | 5.82 | 425 |
| | hybrid | 14.77 | 13.74 | 7.11 | 24.55 | 850 |
| Eukaryotes | orf | 11.17 | 12.49 | 0 | 10.86 | 592 |
| | balanced | 61.55 | 67.83 | 52.01 | 140.05 | 917 |
| | confident | 14.27 | 15.24 | 0 | 12.92 | 596 |
| | unverified | 14.19 | 15.23 | 0 | 12.95 | 596 |
| | hybrid | 30.36 | 31.54 | 15.15 | 49.18 | 838 |

Warm hybrid saved **40%** and **54%** of balanced wall time respectively
(first pass 42% and 51%), but still cost **2.90×** and **2.53×** orf.
The reductions in query count (99.36% and 97.34%) overstate time savings.
DIAMOND still loads the database and builds reference histograms on each
invocation. The warm shortlist and query export alone cost 3.27 and
8.59 seconds. Peak RSS even rose on bacteria. Shared-host load ranged
from 18 to 42 during selection. Some warm passes took longer than first
passes. Two trials support the broad cost ordering here, with little
precision for small differences between arms.

The fresh 575,503-sequence index matched the previous digest and occupied
294,051,894 bytes. Its one-time build took 3.79 s wall and 9.41 s CPU.
Bacterial disk-backed assemblies took 122.74 then 113.75 s wall. We
did not time new eukaryotic assemblies. These measurements used arm64
macOS 27.3.1, Python 3.14.7 and Rust/Cargo 1.100.1.

## Fixed experiment

This is an offline postassembly study on the supplied `7ae7cfad` export.
The [driver](../bench/v3_swissprot_hybrid.py) reuses the
[swap comparison](v3_swissprot_swap.md) and its pinned Cargo export. Its
older build label identifies the same source and tests. No assembly option,
map, product or default changed.

Each library has **5 million pairs**. We reassembled the four ordered
Phase 1 bacterial samples twice with Mintx 0.7.1, seed 20261221 for sampling,
three assembly threads and the prior automatic settings. We used the six
stored 0.6.0 standard eukaryotic full and representative catalogs, maps and
reports. Their supplied Salmon tables have the **lower-depth** TPM ≥1
denominators from the [1M study](v3_low_depth_2026-12-22.md). That gives
84,657 eligible RNA accessions versus the historical 90,447. Counts alone
cannot prove read identity. All methods here use the same targets. Reference
matches for Streptomyces, Chlamydomonas, Salpingoeca and Emiliania are
exploratory. These are familiar panels with published scores.

The primary comparison asks for more recovered expressed CDS at unchanged
or lower duplicated CDS and native D, preserving short CDS and eukaryotic
whole-RNA matches. Check each species as well as each panel. Full is a
diagnostic ceiling for CDS witnesses. Rep is the unchanged starting point.
Every selection keeps exactly one unedited member per original group in
full FASTA order, including headers and wrapping. The driver validates the
ordered map, self-maps, record lengths, membership, output bytes and swap
list. It locks both trials of **all ten libraries** before any independent
scoring. We fixed one rule before scoring, with no species-specific choices.

### What goes to Swiss-Prot

Use the prior [six-frame extractor](../bench/v3_swissprot_swap.rs) for
all arms. Count distinct complete peptides ≥30 aa once per record, first
allowed start to next definite stop. Use the original translation settings
(code 11 and ATG/GTG/TTG, or code 1 or 6 and ATG). The broad peptide FASTA
contains every sequence varying within any group. Both prior controls use
the [original selector](../bench/v3_swissprot_swap_select.py) unchanged.
**orf** uses exact peptides ≥120 aa. **balanced** searches the entire
variable set and trades some exact variants for top-subject support.

The [new rule](../bench/v3_swissprot_hybrid_select.py) takes only sequence,
group membership, input order and optional reviewed hits. It uses no taxon,
expression, marker, reference alignment or evaluation annotation.

1. Require an added complete peptide ≥60 aa. Reject any added peptide
   already present in rep, including shorter ones. Each outgoing complete
   peptide must stay on the incoming member or have a continuous exact
   match covering ≥90% of its length in one added peptide. This applies
   to every called ORF, including short and overlapping ones.
2. Keep 95–150% of the original nucleotide length and ≥75% of its distinct
   sampled canonical 31-mers (the same fixed 1/32 sample, nonempty).
   Against all other representatives, the number of shared words cannot
   rise. This limits context loss and some partial copies.
3. Call a proposal **confident** if it retains every exact old peptide,
   adds one ≥150 aa, retains ≥90% of sampled words and has 100–120% of
   the original length. Rank confident first, then longer maximum added
   peptide, fewer changed words and earlier full order. Reserve one
   proposal per group. Skip conflicts on any added peptide or changed
   word with earlier reservations. Any subset preserves those copy checks.
4. **confident** alone and **unverified** (all reservations) bracket the
   validation step without search. **hybrid** keeps confident decisions,
   then searches only the remaining reservations' added peptides ≥60 aa
   and all displaced exact peptides as competitors. Deduplicate within
   library. No fallback candidate or second search. A fresh DIAMOND
   blastp invocation reads this reduced FASTA only. Empty sets cost no search.
5. Use the same reviewed database, DIAMOND 2.2.6, three threads, query
   indexing, 0.4 block size, ≤25 subjects and E ≤1e−5 as balanced. Require
   ≥40% identity, ≥80% query and ≥90% subject coverage in one HSP. Rank
   by minimum coverage, identity, bits then subject string. Reject a
   supported displaced peptide, no supported addition, or reuse of any
   added top subject from an earlier verified swap. The subject check
   cannot detect homologs outside these searches. Peptide retention cannot
   ensure locus identity, preserve uncalled fragments or guarantee RNA ends.

### Independent outcomes and timing

The [frozen methods](v3_swissprot_swap.md#independent-outcomes) apply
unchanged. For bacteria, use Phase 1 expressed CDS, BED, independent
minimap2 asm5 alignments and the original primary, circular and short-ID
checks. For eukaryotes, restrict full RNA and genome alignments by exact
member ID and use the original one-to-one metrics. bi90 and bi95 require
≥95% identity over ≥100 bp and respectively ≥90% or ≥95% coverage on both
sides. F1 in the TSV is a percentage. Use the separate eqx RNA alignment
with secondaries for the 76,158 validated projected coding spans. Require
≥90% coverage and ≥95% identity in CDS columns on one alignment. Count
one target per eligible RNA accession and also collapse by parent gene.
Neither count proves an intact translated ORF. A duplicate has ≥2 distinct
record witnesses. Short CDS are <300 bp. Native complete markers C include
duplicated D (116 bacterial or 125 eukaryotic models per run). Chimera flags
are a split-alignment screen. Native calls are Mintx estimates.

We ran one serial pass per library and a warm repeat with reversed
selection order, without flushing caches. The [report](../bench/v3_swissprot_hybrid_report.py)
charges each arm for extraction, any shortlist and reduced FASTA creation,
its own search if applicable, selection, process startup, I/O, decisions,
output and validation. Shared stages count once per arm. Keeping rep costs
no extra selection. Exclude preflight, cross-trial audits, assembly and
evaluation. First and warm are wall seconds. CPU includes user and system,
RSS is the largest warm child peak. These timings compare policies with
different outputs. Only repeat trials of the same arm must agree exactly.

## Offline replay

Use an empty private absolute directory `$work` outside the project.
Supply the [four nested samples](v3_swissprot_study.md#reproduce-offline)
and the [six stored inputs](v3_swissprot_swap.md#offline-replay) exactly
as in those recipes. For each bacterium supply `input.json`, `eligible.json`,
`cds.bed`, `genomic.fna.gz` and `reads/5000000_{1,2}.fq` under its run ID.
For each eukaryote supply `base/{full.fa,rep.fa,map.tsv,report.tsv}`,
`quant.sf`, `rna.fna.gz`, `genomic.fna.gz` and `genomic.gff.gz`. The
[prior manifest](evidence/v3_swissprot_swap.json) pins these inputs. Use
the three archives below and local `$diamond` and compressed `$swiss` from
the same recipe, Python 3.11+, make and Rust with the locked crates cached.
Run from the project root. The make flag is for Apple silicon.

```sh
set -eu
umask 077
: "${work:?}" "${swiss:?}" "${diamond:?}"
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
    python3 -BS bench/v3_swissprot_hybrid.py "$stage" "$work"
done
python3 -BS -m unittest -v test_v3_swissprot_hybrid
```

Only `select` and `score` accept `--run ACCESSION`. Use fresh destinations.
Each run retains `first/` and `warm/` including `plan.json`, the broad
files, separate `reduced/` queries and hits, decisions and `trial.json`.
`freeze.json` binds these to the build, inputs and code. `scores.json`
links the frozen catalogs to PAFs, native marker files and `.sets.json`
witness lists. To recheck saved files and regenerate both evidence files,
run `python3 -BS bench/v3_swissprot_hybrid.py report "$work"`.
Independent rebuilds can differ in binary hashes and measured times.

## Exploratory follow-up on the frozen hybrid swaps

The two failures above motivated this **post hoc** check on the same ten
libraries. The primary rule, 70 catalogs, scores and timings stand unchanged.
This follow-up tests two fixed, nested vetoes with no replacement candidates
beyond the original hybrid winners. It provides no independent validation
of either threshold.

1. **guard** checks each occurrence of every added driver (a called peptide
   ≥60 aa absent from the outgoing member). Take the actual DNA from
   `full.fa` at the extractor's zero-based half-open interval, excluding
   the stop, and reverse complement negative-strand slices. Compare against
   *all* equal-length called ORFs on other groups' original representatives
   and accepted hybrid replacements, including invariant and singleton ORFs.
   Reject on ≥95% ungapped nucleotide identity over the entire interval.
   The comparison pool stays fixed even if either side is vetoed.
   Peptide IDs identify additions only.
2. **guard+length** also requires the shorter whole transcript to be at
   least 95% as long as the longer one. A veto restores the original
   representative. Neither step can revive a rejected swap.

The [driver](../bench/v3_swissprot_hybrid_guard.py) selects using only
frozen sequences, groups, ORF intervals and hybrid decisions. It validates
unedited records in full order, one per original group. It locks decision and
FASTA hashes across two trials of both arms for all libraries before scoring.
We ran the same independent bacterial alignments and native marker calls,
restricted the frozen full eukaryotic RNA and genome alignments by member
ID, and recounted coding witnesses from the full eqx alignment. The 5M
catalogs, lower-depth eukaryotic targets and reference caveats above apply.

### What each veto changed

**Guard removed the extra short duplicate and retained all three CDS
gains. It left both RNA deficits unchanged.** Adding the length veto
eliminated all three gains. It recovered one net bi90 match relative to
hybrid but cost another bi95, leaving deficits of one and three versus rep.
Neither follow-up met the joint goal.

Both arms retained all eight bacterial swaps and returned the same FASTAs
as hybrid. No bacterial CDS, short, duplicate or marker ID changed versus
either baseline. The four methods also agreed on bacterial chimera counts.
The eukaryotic DNA test vetoed just one of 89 swaps. The additional length
test vetoed 40 of the remaining 88.

The tables give absolute counts. **R** is rep, **H** is primary hybrid,
**G** is guard and **L** is guard+length. Short recovery, every native
marker status and chimera counts agree across all four in each library.
The duplicated CDS column applies to R, G and L. H differs only in
Chlamydomonas, with **62 (8 short)** there and **120 (26 short)** on the
eukaryotic panel.

| Species | CDS R, L | CDS H, G | Short | Duplicated (short) R, G, L | C / D | Flags |
|---|---:|---:|---:|---:|---:|---:|
| E. coli | 3,888 | 3,888 | 390 | 156 (31) | 109 / 34 | 1 |
| B. subtilis | 3,152 | 3,152 | 421 | 234 (49) | 109 / 48 | 3 |
| Synechocystis | 2,161 | 2,161 | 295 | 27 (9) | 100 / 71 | 0 |
| Streptomyces | 6,423 | 6,423 | 476 | 422 (40) | 110 / 31 | 1 |
| **Bacteria** | 15,624 | 15,624 | 1,582 | 839 (129) | 428 / 184 | 5 |
| Rice | 11,658 | 11,658 | 324 | 14 (1) | 112 / 19 | 72 |
| Chlamydomonas | 3,346 | 3,346 | 253 | 61 (7) | 38 / 0 | 228 |
| Salpingoeca | 3,565 | 3,567 | 136 | 10 (2) | 104 / 2 | 76 |
| Tetrahymena | 8,974 | 8,974 | 186 | 10 (4) | 101 / 2 | 54 |
| Dictyostelium | 3,708 | 3,709 | 199 | 1 (0) | 75 / 0 | 42 |
| Emiliania | 4,377 | 4,377 | 185 | 23 (11) | 83 / 1 | 125 |
| **Eukaryotes** | 35,628 | 35,631 | 1,283 | 119 (25) | 513 / 24 | 597 |

| Species | bi90 / bi95 R | bi90 / bi95 H, G | bi90 / bi95 L | Genes R, L | Genes H, G | Duplicated genes R, G, L | Duplicated genes H |
|---|---:|---:|---:|---:|---:|---:|---:|
| Rice | 7,498 / 4,520 | 7,496 / 4,518 | 7,497 / 4,519 | 10,574 | 10,574 | 15 | 15 |
| Chlamydomonas | 1,483 / 1,004 | 1,484 / 1,005 | 1,483 / 1,004 | 3,291 | 3,291 | 59 | 60 |
| Salpingoeca | 1,456 / 837 | 1,455 / 837 | 1,456 / 837 | 3,554 | 3,556 | 10 | 10 |
| Tetrahymena | 2,571 / 756 | 2,570 / 756 | 2,571 / 756 | 8,974 | 8,974 | 10 | 10 |
| Dictyostelium | 1,966 / 872 | 1,966 / 872 | 1,966 / 872 | 3,700 | 3,701 | 1 | 1 |
| Emiliania | 1,348 / 673 | 1,349 / 672 | 1,348 / 671 | 4,377 | 4,377 | 23 | 23 |
| **Eukaryotes** | 16,322 / 8,662 | 16,320 / 8,660 | 16,321 / 8,659 | 34,470 | 34,473 | 118 | 119 |

The complete CDS turnover and the alignment explanations below come from
the saved decisions and post-score witness files.

* In Chlamydomonas the reverse-strand driver on `tx29169[1062:1356]`
  matched 293 of 294 bases on forward-strand `tx12053[60:354]`. Both
  arms restored `tx25790`, removing the second witness for
  `XM_001703136.2` while retaining recovery. No other duplicate status
  changed and neither arm added a duplicate versus rep.
* G retained the gains of `XM_004991364.1` and `XM_004992281.1` in
  Salpingoeca and `XM_633523.1` in Dictyostelium, with zero losses
  versus rep. The three incoming transcripts grew from 3,549 to 4,977,
  2,588 to 3,662 and 2,394 to 3,430 nt, respectively. L rejected all
  three, returning to rep's exact recovered set. There was no other CDS
  turnover or change in short recovery.
* In rice L restored `tx48970` but kept the 1,566 to 1,633 nt replacement
  of `tx2834`. The lengths agreed within 5%, yet only 88.9% of the incoming
  sequence aligned to `NM_001422443.1`. In Emiliania L dropped a bi95 gain
  on `XM_005783602.1` and retained two swaps where bilateral coverage
  fell from 95.2% to 93.8% and 94.1% on `XM_005772007.1` and
  `XM_005769218.1`. Transcript lengths alone cannot ensure aligned
  coverage. The DNA screen also cannot detect unequal-length or uncalled
  copies, and can reject real paralogs.

### Additional postassembly cost

Warm wall seconds below include the original hybrid work. Each pair gives
the incremental filter cost and the resulting total. Keeping rep costs
zero. Panel sums use unrounded measurements.

| Library | Swaps H / G / L | H | G added / total | L added / total |
|---|---:|---:|---:|---:|
| E. coli | 1 / 1 / 1 | 3.02 | 0.86 / 3.88 | 0.78 / 3.80 |
| B. subtilis | 7 / 7 / 7 | 4.09 | 0.41 / 4.50 | 0.42 / 4.52 |
| Synechocystis | 0 / 0 / 0 | 2.78 | 0.40 / 3.18 | 0.44 / 3.22 |
| Streptomyces | 0 / 0 / 0 | 3.85 | 0.99 / 4.85 | 0.54 / 4.39 |
| **Bacteria** | 8 / 8 / 8 | 13.74 | 2.66 / 16.40 | 2.18 / 15.93 |
| Rice | 12 / 12 / 7 | 6.38 | 1.06 / 7.44 | 0.94 / 7.32 |
| Chlamydomonas | 3 / 2 / 0 | 6.16 | 0.82 / 6.98 | 0.75 / 6.91 |
| Salpingoeca | 16 / 16 / 9 | 3.89 | 0.63 / 4.53 | 0.57 / 4.46 |
| Tetrahymena | 22 / 22 / 15 | 4.92 | 0.99 / 5.91 | 0.99 / 5.91 |
| Dictyostelium | 4 / 4 / 1 | 3.30 | 0.43 / 3.72 | 0.46 / 3.76 |
| Emiliania | 32 / 32 / 16 | 6.89 | 0.68 / 7.57 | 0.64 / 7.53 |
| **Eukaryotes** | 89 / 88 / 48 | 31.54 | 4.60 / 36.14 | 4.35 / 35.89 |

| Panel | Arm | First wall s added / total | Warm CPU s added / total | Warm wall vs orf | Warm wall vs balanced |
|---|---|---:|---:|---:|---:|
| Bacteria | G | 3.42 / 18.19 | 1.82 / 26.37 | 3.46× | 0.72× |
| Bacteria | L | 2.59 / 17.36 | 1.76 / 26.31 | 3.36× | 0.70× |
| Eukaryotes | G | 4.84 / 35.20 | 3.98 / 53.15 | 2.89× | 0.53× |
| Eukaryotes | L | 4.28 / 34.64 | 3.76 / 52.94 | 2.87× | 0.53× |

We timed separate serial child processes in G, L order and then L, G.
Each reads the frozen hybrid decisions, map, FASTAs and occurrence table,
checks the input catalog, runs its own vetoes and writes and validates its
own output, even for zero swaps. L includes the DNA check once. Add each
child's wall and CPU cost to the corresponding complete original hybrid
pass, including its search and FASTA write. No extra queries or index
builds were needed. Preflight, repeat audits and scoring remain outside
these totals.

These are sums of separate measurements. One-minute load averages ranged
from 154 to 167 during filtering versus 18 to 42 originally. Even with the
extra check L sometimes finished sooner. The similar CPU costs, different
output sizes and only two trials give little evidence for a speed difference
between filters. Neither estimate measures an integrated implementation.

### Replaying the exploratory comparison

Start from the completed primary replay, with the same environment, a
fresh `$work/guard` destination and the original files in place. No
reassembly, extraction or DIAMOND pass is needed.

```sh
python3 -BS bench/v3_swissprot_hybrid_guard.py freeze "$work"
python3 -BS bench/v3_swissprot_hybrid_guard.py score "$work"
python3 -BS bench/v3_swissprot_hybrid_guard.py report "$work"
python3 -BS -m unittest -v test_v3_swissprot_hybrid
```

Repeat just the `report` command to regenerate
[`v3_swissprot_hybrid_guard.json`](evidence/v3_swissprot_hybrid_guard.json)
byte for byte from the saved measurements. The JSON contains panel sums,
per-library rows, gained and lost IDs against both baselines under
`changes`, marker changes, filter measurements and hashes. Under
`guard/<run>/`, both `first/` and `warm/` retain decisions with interval
witnesses for DNA vetoes and the additional length veto list. The
`scores.json` for each run links both evaluations to `guard/freeze.json`.
