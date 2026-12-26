# Can Swiss-Prot protect bacterial CDS during representative selection?

**Keep Swiss-Prot opt-in.** It recovered **43 of 88** expressed CDS missing from
representatives (49%), including **3 of 12** missing short CDS. That is
+0.24 percentage points across 17,808 eligible IDs. It retained every
original representative and lost no recovered ID. Most of the gain came
from the development pair. Query-indexed search and selection added
**6.6% wall time and 11.0% CPU** in a back-to-back pass under high
load, but **21.4% wall time** in Streptomyces. A separate warm comparison
gave 16.0% overall. A 10% wall-time budget looks plausible on some
libraries and unreliable across the panel.

## What changed at five million pairs per library?

The fresh 0.7.1 assemblies reproduced all four earlier full and
representative FASTAs, maps, confidence files, filtered FASTAs and GFAs
byte for byte. These results use new paired scores for all 24 catalogs.
The following table compares the original rep with its Swiss-Prot
augmentation. C includes D. Flags are chimera candidates. The flag IDs
were unchanged.

| Library | Full CDS | Rep → Swiss CDS | Short CDS | C / D | Flags | Added records | Added bp |
|---|---:|---:|---:|---:|---:|---:|---:|
| E. coli SRR32251897 | 3,926 | 3,888 → 3,917 | 390 → 391 | 109 / 34 → 111 / 42 | 1 → 1 | 45 | 415,306 |
| B. subtilis DRR191208 | 3,157 | 3,152 → 3,157 | 421 → 422 | 109 / 48 → 109 / 53 | 3 → 3 | 36 | 274,033 |
| Synechocystis SRR14352896 | 2,169 | 2,161 → 2,164 | 295 → 295 | 100 / 71 → 100 / 72 | 0 → 0 | 40 | 126,802 |
| Streptomyces SRR24874357 | 6,460 | 6,423 → 6,429 | 476 → 477 | 110 / 31 → 110 / 40 | 1 → 1 | 19 | 270,543 |
| Total | 15,712 | 15,624 → 15,667 | 1,582 → 1,585 | 428 / 184 → 430 / 207 | 5 → 5 | 140 | 1,086,684 |

The representative catalog grew from 26,626 to 26,766 records (**0.53%**)
and from 56,300,347 to 57,387,031 bp (**1.93%**). Keeping everything would
add 10,411 records and 61,980,624 bases. Redundancy rose appreciably.
CDS with multiple witnesses went from 839 to 1,380, and 23 single
complete markers became duplicated. The two new complete calls in
E. coli were previously missing and fragmented, respectively.

**How much did annotation add over length alone?** At the same 2%
limits the ORF-only control gained 23 IDs (one short) in 144 records
and 1,118,683 bp. Of these, 22 were also Swiss-Prot gains. Swiss-Prot
found 21 more and missed one E. coli gain found by length. At the
tighter matched limits the control gained 21 IDs in 125 records and
1,055,802 bp. The development pair gained 34 of 43 missing IDs with
Swiss-Prot versus 20 by length. The held-out pair gained 9 of 45
versus 3. These are small, strongly species-dependent counts.

Of 140 additions, 102 recovered multiple eligible CDS. **16 of the 43**
gains overlapped a triggering ORF on the coding strand by the positional
test below (9, 4, 2 and 1 in table order). Ten of those 16 were absent
from the ordinary length control’s gains. None of the three short gains
passed that positional test. The catalog gains are real under the frozen
score, but a recovered neighbor on a long unit is weak evidence for direct
annotation of that CDS.

### Sensitivity to the source species

| Library | Novel queries | Qualifying | Triggers with same-species support / all | Only that species | CDS gained by length / matched | Swiss / excluding genus |
|---|---:|---:|---:|---:|---:|---:|
| E. coli | 1,634 | 135 | 45 / 45 | 15 | 20 / 20 | 29 / 7 |
| B. subtilis | 770 | 122 | 36 / 36 | 15 | 0 / 0 | 5 / 0 |
| Synechocystis | 1,018 | 40 | 15 / 40 | 2 | 3 / 1 | 3 / 3 |
| Streptomyces | 7,215 | 232 | 19 / 19 | 6 | 0 / 0 | 6 / 6 |
| Total | 10,637 | 529 | 115 / 140 | 38 | 23 / 21 | 43 / 16 |

Across libraries, 466,463 dropped ORF occurrences yielded 96,535
distinct peptides before checking the representatives. Of the 10,637
searched, 5,997 were short (under 99 residues, allowing three bases for
the stop) and 59 of these qualified. Deduplication is per library.

We counted any qualifying Swiss-Prot OS label with the same first two
words, or Synechocystis with PCC 6803. This text match can miss aliases.
Excluding the entire genus dropped the gain from 43 to 16 with
116 additions and 1,070,077 bp. This test includes reranking, can remove useful relatives,
and cannot recover a more distant hit hidden by the 25-target limit.
It measures sensitivity to database composition. It cannot isolate
species identity as the cause. The held-out libraries kept the same
nine gained IDs even with that exclusion.

### Incremental time and memory

The [paired pass](../bench/v3_swissprot_study_pair.py) reassembled each
library and immediately ran query-indexed extraction, search and selection
on those outputs. It deferred hashing until both stages finished.
All deterministic assembly files, non-time report fields, query batches,
indexed hits, triggers and selected FASTAs matched the scored runs.

| Paired pass | Assembly s | Search alone s | All extra s | Extra wall | Extra CPU |
|---|---:|---:|---:|---:|---:|
| E. coli | 128.672 | 3.188 | 5.165 | 4.0% | 7.9% |
| B. subtilis | 88.628 | 2.695 | 4.812 | 5.4% | 6.0% |
| Synechocystis | 59.283 | 1.756 | 2.186 | 3.7% | 9.4% |
| Streptomyces | 40.399 | 6.415 | 8.653 | 21.4% | 31.8% |
| Total | 316.982 | 14.054 | 20.817 | 6.6% | 11.0% |

One-minute load averages were 134–149. Assembly wall time more than
tripled compared with the earlier repeat. Its CPU total rose from 183.25
to 244.38 s. Indexed postassembly CPU changed less, from 26.29 to
26.88 s. Slow assembly makes the wall-time fraction look favorable.
The paired peaks were 1,461 MiB for assembly and 896 MiB for selection.
In Streptomyces selection exceeded the assembler’s 640 MiB peak.

The one-off index of **575,503 reviewed entries** (208,906,902 residues)
took 4.71 s wall, 9.47 s CPU and 392 MiB peak RSS. The .dmnd file was
294,051,894 bytes. All per-library figures exclude this step.

| Separate stages, seconds | Assembly | ORF | Swiss default | Swiss query-indexed | Indexed search alone | Reuse hits |
|---|---:|---:|---:|---:|---:|---:|
| E. coli repeat | 28.38 | 2.89 | 26.24 | 6.08 | 3.59 | 1.75 |
| B. subtilis repeat | 41.79 | 0.80 | 21.08 | 3.10 | 2.24 | 0.98 |
| Synechocystis repeat | 15.85 | 0.52 | 20.49 | 2.02 | 1.65 | 0.43 |
| Streptomyces repeat | 14.95 | 1.12 | 13.57 | 4.99 | 3.81 | 1.36 |
| First wall total | 103.36 | 4.32 | 76.79 | 16.71 | 12.13 | 4.42 |
| Repeat wall total | 100.97 | 5.33 | 81.38 | 16.18 | 11.29 | 4.53 |
| Repeat CPU total | 183.25 | 3.23 | 136.01 | 26.29 | 23.08 | 3.31 |
| Largest repeat process RSS, MiB | 1,500 | 163 | 916 | 894 | 894 | 163 |

DIAMOND chose double indexing by default. Forcing query indexing gave
identical selected records and trigger decisions and cut repeat search
time from 75.97 to 11.29 s. The indexed run also spent 4.37 s extracting
queries, 0.007 s saving cache metadata and 0.52 s checking and writing
the result. Default-mode hits were reused in a separate timed pass,
regenerating the queries (4.04 s) and checking hits, selecting and
writing the FASTA (0.49 s). This saves time only for an identical query
batch. A new assembly may require a new search.

The separate-stage repeat overheads were about 81% default, 16% indexed,
4.5% cached and 5.3% for length alone. Interpret cautiously. One-minute
loads ranged from 11 to 28 during assembly and 24 to 122 in the final
selection block. Even unchanged assembly graph construction varied
from 24.4 to 17.0 s in E. coli and 18.2 to 26.0 s in B. subtilis.
The indexed CPU increment was 14.3%. The difference between cached and
length-only wall totals is smaller than the variation in their common
extraction stage.

Measurements ran serially on a shared arm64 macOS 27.3.1 host with
Rust and Cargo 1.100.1 and Python 3.14.7. No cache flush was attempted.
All assemblies used disk fragment storage. Each stage includes process
startup and its input and output I/O. Incremental times sum extraction,
optional search and cache writes, and the selection process that writes
the augmented FASTA. The length-only total charges the same extraction
as the default run. Hits are keyed by query-batch, database and DIAMOND
binary hashes, exact search options and the saved hit-file hash. The
offline preflight verifies the database and tools separately. Timing
excludes preflight, scoring, diagnostics and cross-run checks. CPU is
user plus system time. RSS is the largest individual child peak per
strategy, excluding the driver. No memory figures are summed.

## Study design

This [opt-in driver](../bench/v3_swissprot_study.py) runs **after** unmodified
Mintx 0.7.1 has written both catalogs. Assembly never sees protein hits.
Each candidate is an ordered subset of the full FASTA containing every
original representative, with unchanged names, sequence, wrapping and
orientation. The benchmark adds whole records. It neither edits the
representative map nor changes Mintx.

We reused the four 5M-pair libraries from the
[overlap study](v3_prokaryote_study.md). E. coli and B. subtilis were the
development pair. Synechocystis and Streptomyces were reserved for the
second pair. Historical results for all four were already public, so this
split tests transfer within a familiar panel. The Streptomyces sample to
reference match is exploratory.

### What can trigger an addition?

1. [Enumerate peptides](../bench/v3_swissprot_study.rs) on the **dropped**
   records in all six frames, including internal intervals. Use Mintx’s
   code 11 table, the first ATG, GTG or TTG after a boundary or stop, a
   definite terminating stop and at least 30 residues. Break on ambiguity.
   Translate the initiator as M. Keep every occurrence of each distinct
   peptide, including reverse-strand coordinates, in a private table.
2. Exclude a peptide if a single open frame in any representative,
   including a partial frame, contains an exact contiguous match covering
   ≥90% of its residues after the initiator. A central eight-residue seed
   must occur in such a match. Extend it both ways on the same record.
   Two partial witnesses cannot jointly suppress a query. This sequence
   filter can miss synonymous locus differences and short extensions.
   A single internal substitution can also make an existing gene look new.
3. Search the remaining distinct peptides once per library with local
   DIAMOND blastp against the pinned reviewed Swiss-Prot FASTA. Keep
   up to 25 targets per query, E ≤ 1e−5. Require ≥40% identity, ≥80%
   query and ≥90% subject coverage in one HSP. Rank by the smaller
   coverage, then identity, then bit score, all descending. The main
   selection ignores taxonomy. Neither the accession nor a marker,
   expression label, genome or sample ID determines equivalence.
4. [Select](../bench/v3_swissprot_study_select.py) the shortest complete
   record carrying each ranked peptide unless a previous addition already
   carries it. Ties use first occurrence in assembly order. A record can
   supply several peptide witnesses at once. Skip a record that does not
   fit. Cap additions independently at floor(2% of representative records)
   and floor(2% of representative bases) per library. These are experimental
   volume limits, separate from the question about 10% runtime overhead.

The **orf** control uses exactly the same novel intervals and budgets,
ranked by peptide length alone. It needs no database. **matched** repeats
that rule using the records and bases actually spent by **swiss** as
upper bounds. Discrete record sizes can leave slack. **cross** repeats
Swiss-Prot selection after removing hits whose first organism word matches
the sample genus. This retrospective sensitivity check is the only arm
that uses a sample taxon. All other ranking inputs come from the FASTAs
and, for Swiss-Prot, the local search. No scoring output enters any arm.
The rules were fixed before recovery scoring. The genus diagnostic was
rerun after correcting a species label containing Markdown emphasis.
An initial search-only comparison prompted the full query-indexed timing
experiment. The table uses the final reruns of both engines.

This screen misses truncated ORFs, starts outside the three common
codons, alternative starts within a frame and peptides below 30 residues.
Exact peptide identity can conflate distinct loci. Weak, divergent or
unreviewed proteins can lack qualifying hits. A qualifying match does
not establish that the sample expresses the ORF.

### Independent scoring

Recheck the public panel, worker, scoring modules, sample digests,
eligible IDs, BEDs and genomes via the current
[Phase 1 helpers](../bench/v3_prokaryote_study.py). Score **each FASTA**
independently with minimap2 2.31-r1302 `-x asm5 -c --eqx -t 2`.
The [frozen definitions](phase1_completeness.md) require ≥90% CDS
coverage and ≥95% identity in one continuous alignment or an allowed
circular-origin join. Short means <300 bp. Recount record–CDS pairs,
verify the union against the recovered-ID digest, and compare the
actual ID sets, including short IDs. Flag nonoverlapping ≥200 bp hits
to different replicons or opposite strands. This screen misses some
same-strand joins. Recount native Mintx v2 complete (C, including D)
and duplicated complete (D) markers against the verified 116-model
bacteria_odb12 index dated 2026-05-22. Duplication can reflect real
diversity. These are native estimates.

For attribution only, project each triggering ORF through the witness’s
PAF CIGAR, respecting strand and indels. Count a gained ID as overlapping
if one such interval spans ≥80% of its BED bases in aligned columns
on the coding strand of one hit. This is a positional check. It cannot
establish the correct start or protein function. Other genes on the same
transcript can be recovered incidentally.

## Reproduce offline

Use the supplied `d290bbf3b1feb8923383d146798ac47ef105e8a1` source
snapshot plus these benchmark files. Run from its root, with a fresh
private absolute directory outside the tree, Python 3.11+, Rust, make,
the locked crates cached offline, and three available CPU threads.
The [panel adapter](../bench/v3_swissprot_study_panel.py) verifies both
the historical source-hash convention and the complete five-path Cargo
export including tests. No Git metadata, credential or live service is
needed for replay.

Supply the stored Phase 1 inputs for SRR32251897, DRR191208, SRR14352896
and SRR24874357. Each `$work/<run>/` must contain `input.json`,
`eligible.json`, `cds.bed`, `genomic.fna.gz`, and
`reads/5000000_{1,2}.fq` from the
[verified nested samples](v3_prokaryote_study.md#replay-with-verified-inputs).
These are the ordered 5M subsets with seed 20261221. Only input preparation
used the earlier read-only receipt helper. The offline driver rechecks
these files with the public lock and current helpers. The reads, private
receipts and local databases are external prerequisites.

Place the pinned minimap2 v2.31 source archive and bacteria_odb12 archive
in `$work` as below. Set `swiss` to the local compressed Swiss-Prot FASTA
and `diamond` to a locally runnable DIAMOND 2.2.6 binary. It must also
run when copied to scratch. The study builds its own .dmnd index.
Use a private Cargo home populated with the locked crates and registry
index, and point `CARGO_HOME` at it. Only the scratch area receives run
outputs. Allow space for reads, diagnostic FASTAs, PAFs and repeat data.

```sh
set -eu
umask 077
: "${work:?}" "${swiss:?}" "${diamond:?}" "${CARGO_HOME:?}"
chmod 700 "$work"
mkdir -p "$work/tmp"
export TMPDIR="$work/tmp" CARGO_TARGET_DIR="$work/target"
export CARGO_NET_OFFLINE=true CARGO_BUILD_JOBS=2 RUST_TEST_THREADS=2 RAYON_NUM_THREADS=2
(cd "$work" && printf '%s\n' \
  'bff334a0e4512644e2f3e29944aeec408f49450f4f74dc39fe89e5273869255b  mm.tar.gz' \
  '8e727319e5692650c9998416458bd2b69f432b8658f9eb4e5a1aef623b7150a6  bacteria_odb12.2026-05-22.tar.gz' \
  | shasum -a 256 -c -)
printf '%s  %s\n' b774748a050fd3de0bf2ad49b359ed59a2c2b02c89df3fe0679fafa446751794 "$swiss" \
  | shasum -a 256 -c -
tar -C "$work" -xzf "$work/mm.tar.gz"
make -C "$work/minimap2-2.31" -j2 aarch64=1
driver=bench/v3_swissprot_study.py
python3 -BS "$driver" build "$work" --diamond "$diamond" --swiss "$swiss"
for stage in assemble select score report; do
    python3 -BS "$driver" "$stage" "$work"
done
python3 -BS bench/v3_swissprot_study_pair.py "$work"
```

The make flag targets Apple silicon. The driver uses
`cargo build --offline --locked --release --bin mintx -j2` and
`rustc --edition=2021 -O`. The three per-library stages also accept
`--run ACCESSION`. Run each once in a fresh directory. Assembly uses
three threads, prokaryote, code 11, auto high depth and auto fragment
storage. It writes full, rep, map, confidence, report, filtered and GFA
outputs. Both search engines run twice, reversing order on repeat.
The second uses the same options with `--algo 1`. The driver rejects a
change in the selected FASTA, triggers or interval inventory between
engines. Only equivalent catalogs share scores. Rerun `report` to verify
saved measurements without assembling, searching or realigning.

The [table](evidence/v3_swissprot_study.tsv) uses the original rep as
the origin for every delta, including the full-catalog opportunity.
`short` counts FASTA records under 300 bp. `short_hits` counts expressed
CDS under 300 bp. Full rows carry the cost of assembly including both
catalogs. ORF and Swiss rows carry incremental costs. The indexed
columns on Swiss rows measure the same selection with query indexing.
CPU and process RSS columns describe the repeat. Blank timing cells
are shared or diagnostic runs. The [manifest](evidence/v3_swissprot_study.json)
records both passes by stage, exact options, hashes, ID differences
and marker transitions. The [paired pass](evidence/v3_swissprot_study_pair.json)
binds its outputs to that manifest. Rebuilt tools, timings and RSS can vary.
Local query, interval, hit and trigger files remain under each run’s
`first/` and `warm/` directories, with query-indexed results under
`indexed/`. The score files include the recovered sets, individual
witnesses and marker calls.

To try just the length control without Swiss-Prot or DIAMOND, point
`base` at any paired Mintx `full.fa` and `rep.fa` directory. Use a fresh
output directory. The result is `$out/orf.fa`.

```sh
base="$work/SRR32251897/base"
out="$work/length-only"
mkdir "$out"
rustc --edition=2021 -O bench/v3_swissprot_study.rs -o "$out/orfs"
"$out/orfs" "$base/full.fa" "$base/rep.fa" "$out/query.faa" "$out/occ.tsv" "$out/counts.tsv"
python3 -BS bench/v3_swissprot_study_select.py "$base" "$out" orf
```

Run the offline checks from the project root.

```sh
export MINTX_TEST_MINIMAP2="$work/minimap2-2.31/minimap2"
PYTHONPATH="$PWD/bench" python3 -BS -m unittest -v \
  test_v3_swissprot_study test_v3_prokaryote_study test_v3_redundancy \
  test_v3_redundancy_study test_v3_output_study test_phase1_completeness \
  test_phase1_panel test_phase1_representatives test_phase1_longest \
  test_sample_nested_pairs test_prokaryotic_recovery
rustc --edition=2021 --test bench/v3_swissprot_study.rs -o "$work/orf-tests"
"$work/orf-tests"
```
