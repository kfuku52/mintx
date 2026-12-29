# Native transcriptome marker completeness

By default, `mintx completeness` and assembly scans write `mintx-completeness-v4-estimate` in the `estimator` column of both the summary and marker reports. The cache format remains `mintx-completeness-v2`. Valid v2 indexes need no rebuild.

`mintx completeness` estimates how many conserved markers a transcript FASTA contains and how representative selection changes the result. You can also request the same estimates during assembly. The estimates use BUSCO lineage data and a MinTx alignment model. Use the official BUSCO workflow when a comparison requires BUSCO scores.

Recovered complete hits can change [marker-aware selection](#marker-aware-selection-and-replay). The default `standard` selection is independent of completeness.

## Run an estimate

Choose a versioned lineage appropriate for the organism. The first command below prepares the cache for offline use. It is optional when the analysis can download a missing lineage.

```bash
mintx db ensure completeness --lineage embryophyta_odb12.2 --db-dir db
mintx completeness -i transcripts.fa.gz --representatives representatives.fa.gz \
  --lineage embryophyta_odb12.2 --db-dir db --no-auto-download-db \
  --genetic-code 1 -t 4 --max-memory 2G \
  -o summary.tsv --marker-out markers.tsv.gz
```

The assembly example also writes `markers.tsv.gz`. Save the reports together before reusing that path.

For a **sensitivity check**, repeat the scan with `--no-codon-rescue` and separate outputs.

```bash
mintx completeness -i transcripts.fa.gz --representatives representatives.fa.gz \
  --lineage embryophyta_odb12.2 --db-dir db --no-auto-download-db \
  --genetic-code 1 -t 4 --max-memory 2G --no-codon-rescue \
  -o orf.summary.tsv --marker-out orf.markers.tsv.gz
```

Only standalone `mintx completeness` accepts this flag. It skips overlapping-codon realignment and records `mintx-completeness-v4-orf-estimate` in both reports. All six reading frames, open reading frame (ORF) retries and fragment handling remain active, including during map replay. Assembly keeps codon rescue enabled.

Interrupted coding sequences can lose support, and marker-aware replay can change winners. A difference alone cannot confirm a frameshift or establish which call is correct.

Run the [codon rescue audit](evidence/completeness_v4_codon.md) from the repository root to compare both scans of the full catalog.

```sh
python3 -B bench/audit_codon_rescue.py \
  --summary summary.tsv --markers markers.tsv.gz \
  --orf-summary orf.summary.tsv --orf-markers orf.markers.tsv.gz \
  --fasta transcripts.fa.gz
```

Add `--per-marker` for details. For `--set representatives`, keep the subset fixed across both scans and use `--fasta representatives.fa.gz`. Optionally add `--busco full_table.tsv` from a BUSCO 6 transcriptome run on the same FASTA and lineage release.

If a BUSCO download times out, replace the lineage name after `--lineage` with the path to a verified local `.tar.gz` archive or lineage directory. This works offline with an empty cache for both `assemble` and `completeness`. An earlier DRR016127 run at commit `a2cc1e75` used the archive below after a timeout.

```bash
mintx completeness -i transcripts.fa.gz --lineage ./embryophyta_odb12.2.2026-05-13.tar.gz \
  --db-dir db --no-auto-download-db -t 4 -o summary.tsv.gz
```

* After checking for path conflicts, `mintx completeness` checks `-i` and any `--representatives` or `--representative-map` path before opening any input or loading the lineage. It follows symlinks and reports missing paths or directories without waiting for a FIFO writer or creating the cache. [Map replay](#marker-aware-selection-and-replay) requires a regular file for `-i` because it reads the FASTA twice.
* Use nucleotide FASTA, plain or gzip. The first whitespace-delimited token is the ID. Each file must be nonempty and have unique IDs and nonempty sequences. IUPAC ambiguity codes are allowed. Bases are uppercased and U is read as T.
* Omit `--representatives` for a single catalog. Otherwise every representative must have the same ID and normalized sequence as a full transcript. Order and header descriptions can differ. MinTx compares SHA-256 sequence digests, scans the full input once and reclassifies the labeled subset. A separate run on that FASTA should give the same marker calls.
* Choose one [NCBI genetic code](v3.md#genetic-codes) for the input. The default is table 1. All six reading frames are considered. Ambiguous codons break exact seeds.
* `-t` sets a positive worker budget, default 4. The input is batched by record and base count. Workers reuse translation and alignment buffers within each batch. Each alignment keeps two rows sized to the active band.
* `--max-memory` uses cooperative RSS checks during index preparation and analysis and can reduce worker and batch counts. The decoded index, lookup tables, per-ID evidence, subset digests, input batch and worker buffers must fit. RSS can exceed the budget between checks.
* Both outputs are TSV. A final `.gz` selects gzip. MinTx finishes each output in a temporary file before replacing that destination.

## During assembly

```bash
mintx assemble -1 R1.fq.gz -2 R2.fq.gz -o full.fa.gz \
  --representatives reps.fa.gz --representative-map groups.tsv.gz \
  --lineage embryophyta_odb12.2 --db-dir db --no-auto-download-db \
  --completeness-out summary.tsv.gz --marker-out markers.tsv.gz -t 4
```

Supply `--lineage` and `--completeness-out` together. MinTx scores the final primary catalog in memory once and uses the same evidence for the selected subset. Without these options assembly skips marker scoring and lineage access. The index and evidence must fit alongside the assembly. They are released before short-read quantification.

After checking for output conflicts, `assemble` checks `--lineage` metadata before looking up public reads or creating a run cache. Local paths, including symlinks, must resolve to a directory or regular file. Only a valid versioned name with no local entry permits a managed lookup. Use `./embryophyta_odb12.2` to require a local path. MinTx checks lineage contents and loads the database later.

Short and hybrid assemblies assess the full `-o` catalog by default, even when they automatically write a representative FASTA. Explicit `--representatives PATH` adds the final subset to both reports. Choosing `--representative-selection marker-aware` also assesses both sets, even with an inferred representative path. Hybrid estimates exclude the separate `--long-resolved` and `--long-combined` catalogs. Long-only assembly estimates the final consensus after any polishing and has no graph representatives. An empty catalog cannot be assessed.

For public runs the [ENA nuclear code](read_inputs.md#nuclear-genetic-code-for-public-runs) applies even with ORF passes disabled. Supply `--genetic-code ID` to override it or resolve conflicting run codes. Marker scoring does not require an ORF start.

**DRR016127 trial.** The [README command](../README.md#sra-accession-workflow) caches both complete ENA FASTQs. With `--max-reads 2000000`, assembly and quantification use the [same read prefix](quantification.md#choosing-the-read-prefix) of 1,000,000 paired fragments. The command ran once with the cap and once without it. [Both runs](evidence/completeness_v4_integrated.tsv) used the same MinTx build (`40d6c50e`), four threads (`-t 4`), `--lineage embryophyta_odb12.2` and native Swiss-Prot search. They ran without external executables on the same M2 Max under concurrent load with warm ENA, lineage and Swiss-Prot caches.

The capped run took 2 min 45 s and produced 15,253 transcripts. Of the 13,264 representatives, 10,437 had Swiss-Prot hits. The full run processed all 12,516,488 pairs in 13 min 03 s and produced 47,291 transcripts. Of the 29,445 representatives, 22,325 had Swiss-Prot hits.

### Adding Swiss-Prot annotation

With `--annotation-out swissprot.tsv`, MinTx searches the full primary FASTA unless you explicitly supply `--representatives PATH`. With that option it searches only the final representatives. For example, marker-aware selection with an automatic representative path compares both sets for completeness and searches the full assembly for Swiss-Prot hits. Annotation runs afterwards, uses the assembly thread budget (`-t`) and genetic code, and leaves assembly, selection and marker calls unchanged. Use `--annotation-out swissprot.tsv.gz` to compress the hits independently of the marker reports.

The default `--annotation-mode diamond` requires DIAMOND. Use `--annotation-mode native` for built-in alignment with an in-memory index. Both `--db-dir` and `--no-auto-download-db` apply to the lineage and Swiss-Prot. For the offline example above, first cache Swiss-Prot with `mintx db ensure swissprot --db-dir db` or supply `--swissprot-fasta PATH`. See [search methods and limitations](protein_search.md).

## Marker-aware selection and replay

The default `standard` choice uses [graph overlap, ORFs and depth](v3.md#representative-transcripts). To change winners, add `--representative-selection marker-aware` to an assembly with representatives enabled and a lineage. To try it on an existing catalog, use the original full FASTA and its MinTx group map.

```bash
mintx completeness -i full.fa.gz --lineage embryophyta_odb12.2 \
  --db-dir db --no-auto-download-db --genetic-code 1 \
  --representative-map groups.tsv.gz --representative-selection marker-aware \
  --representatives-out reranked.fa.gz --representative-map-out reranked.tsv.gz \
  -o reranked.summary.tsv.gz --marker-out reranked.markers.tsv.gz
```

* Replay takes a regular FASTA file and a four-column MinTx map in place of a subset FASTA. Each ID must occur once with its correct length, and every representative must map to itself. Rows may be shuffled. Replay keeps the saved `orf_aa` values. Use the original translation table and lineage release for comparable scores.
* MinTx scans the catalog once for evidence, then streams it again to copy the chosen records in FASTA order with their original headers, bases and wrapping. It retains IDs, lengths, sequence digests and group assignments in memory. Use `standard` in the replay command to reproduce the saved choices.
* Keep the map header. MinTx checks each saved longest ORF length (`orf_aa`) without recomputing it. Valid integers range from zero through `floor(transcript length in bases / 3)`. On the second pass, MinTx checks record count, ID order and the SHA-256 of every normalized sequence, including unselected records. A mismatch stops replay before MinTx replaces any output.
* Assembly and replay keep one original transcript per group. MinTx visits groups in the FASTA order of their original representatives. A marker counts as a gain only if no current representative has a complete hit and the candidate's complete hit passes the [copy rule](#which-copies-count) against the full catalog's best complete hit for that marker.
* Fragments never earn gains. They can block a gain only if the candidate's longest ORF is **strictly shorter** than the current representative's. For that marker, the outgoing representative's fragment must tie or beat the incoming raw score to block the gain. A fragment on another selected representative blocks it at 80% or more of that score. Other gains can still justify a switch.
* MinTx protects the last complete hit for each marker, counting even weak copies. If the sole hit passes the full catalog's copy rule, its replacement must also pass. A candidate cannot add a complete hit for a marker covered by another representative unless the outgoing representative also had one. MinTx rejects switches that create a new D call by dropping or replacing a hit and exposing weaker copies.
* The largest safe gain wins. Zero keeps the original choice and equal positive gains favor the earliest FASTA record. MinTx updates complete and fragment support immediately. This greedy rule can miss gains that need several coordinated changes.
* The full catalog, full abundance fit and group totals stay fixed. The representative FASTA, map, group name, representative's TPM share and subset report follow the final winner. To quantify after replay, pass the new map with the **full** FASTA to `mintx quant`.

To update the protein matches after replay, [annotate the new representatives](guide.md#optional-swiss-prot-annotation) with the original Swiss-Prot release and genetic code. For DIAMOND, replace `--mode native` with `--mode annotate` (the standalone default).

The offline command requires [Swiss-Prot cached in `db`](#adding-swiss-prot-annotation).

```bash
mintx swissprot annotate --query reranked.fa.gz --mode native \
  --db-dir db --no-auto-download-db --genetic-code 1 --threads 4 \
  --evidence-out reranked.swissprot.tsv
```

**Selection bias.** Scoring the same markers used to select representatives is circular. A higher estimate shows retention of that evidence. Use independent evidence to assess biological accuracy and report the selection mode alongside the lineage.

The [v4 replay results](evidence/completeness_v4_selection.md) compare marker gains with independent cDNA and protein checks.

## Reading the reports

The summary always includes a `full` row. During assembly, a `representatives` row appears only with explicit `--representatives PATH` or `--representative-selection marker-aware`. Automatic representative output alone leaves the summary at one row. Standalone `mintx completeness` adds the subset row for a supplied representative FASTA or a group map replay in either selection mode. Counts and `_pct` percentages use the entire lineage inventory `n` as the denominator.

| Field | Meaning |
| --- | --- |
| C | Complete markers, S + D |
| S | One credible complete transcript |
| D | Two or more distinct transcript IDs with credible complete hits |
| F | At least one fragment passes the score floor and no complete hit is present |
| M | No accepted evidence |

S + D + F + M equals n. Several transcripts can reflect isoforms, alleles or assembly redundancy. D alone cannot establish genomic duplication. Each row records the estimator, MinTx version, lineage name, creation date, source SHA-256, translation table and number of transcripts.

The 16 `X_to_Y` counts compare the full call X with the row's call Y. The full row has only diagonal counts. In the subset row, `D_to_S` shows resolved duplication, `complete_lost` counts S or D changing to F or M, and `to_missing` counts all previously detected markers changing to M. These last two counts overlap.

The optional marker table has one row per `marker_id`, sorted by ID. Each set has a status and parallel semicolon-separated lists of `hit_ids`, `coverage` and `score`, ordered by decreasing score then ID. Missing markers have empty lists. In IDs, `%25` represents a percent sign and `%3B` a semicolon. Coverage is the fraction of profile match columns paired to a known residue. Scores are native log-odds sums with gap penalties. Compare them within one profile. The table shows the hits supporting the call.

## Lineages and cache

The shared root follows `--db-dir`, then `MINTX_DB_DIR`, then the MinTx XDG or home cache. Indexes under `completeness/mintx-completeness-v2/` store the validated fragment floor for each marker. MinTx checks the embedded `mintx-completeness-v2` tag on load. It leaves v1 caches intact and builds a separate v2 index. For offline use, supply the local lineage directory or archive if you have only a v1 index.

A valid cached named lineage is reused without a network check. To evaluate a newer release under the same name, use a fresh cache root or specify the new archive. Local sources have separate content keys. Keep passing the directory or archive path so MinTx can check it for changes.

If a named lineage is missing, MinTx uses its built-in HTTPS client to fetch [file_versions.tsv](https://busco-data.ezlab.org/v5/data/file_versions.tsv) and the corresponding `lineages/NAME.DATE.tar.gz` under the same base URL. It verifies the published MD5, name and date. `--no-auto-download-db` prevents both requests. Marker evaluation requires no BUSCO, HMMER or DIAMOND executable.

After an interrupted transfer, rerun online with the same lineage and cache. Keep the hidden `.part` file and its `.part.resume` checkpoint if present. MinTx fetches the current version table again. Even a complete `.part` cannot serve as an offline index.

* If the whole `.part` is within the download size limit and matches the current MD5, MinTx skips the archive request even if the checkpoint is stale or missing. It still validates the archive, lineage name and date.
* Otherwise MinTx can reuse only a verified prefix. The checkpoint must match the lineage, dated URL and MD5 and include the server's total size. MinTx verifies the SHA-256 of the saved prefix and checkpoint fields. MinTx discards any unchecked tail and starts over if no prefix qualifies. If the server refuses to resume or the resumed archive fails its MD5 check, MinTx can restart once.

A directory contains `dataset.cfg`, `scores_cutoff`, `ancestral`, optional `ancestral_variants` and `hmms/*.hmm`. The `lengths_cutoff` table is optional for `_odb12` and required for `_odb12.2`. MinTx validates it whenever present. An archive may contain these files directly or beneath one root. MinTx streams selected entries without extracting paths and rejects links and unsafe names. It checks the marker inventory, model lengths, amino acid order, cutoff formats and profile identities. The HMM filename supplies the marker ID, since the internal NAME may omit the taxon suffix.

When present, `OrthoDB_version` must be `12`, `12.0` or `12.1` for an `_odb12` lineage and `12.2` for `_odb12.2`. The 2026-05-22 `bacteria_odb12` archive reports 12.1 and omits `lengths_cutoff`. It uses the existing legacy fallback of 80% of the model length, rounded up.

The source digest covers the compressed bytes for archives and the sorted relevant files with names and lengths for directories. MinTx checks the index format, SHA-256 checksum and structural bounds on load. A damaged regular index file can be rebuilt from a local source or downloaded again when permitted.

A kernel lock serializes builders. Before atomically installing the temporary index, MinTx rechecks the lock and the `.idx` path. It rejects a missing or replaced lock, a symlink, FIFO or other nonregular destination, or a file that appeared at a previously empty path. If any check fails, MinTx reports an error, removes the temporary index and leaves the destination untouched.

During repair, MinTx also checks that the damaged file still exists and that its size and modification time (when available) match those recorded under the lock. On Unix, the device, inode and status change time (ctime) must also match. These checks are best effort. They can miss edits that leave the metadata unchanged or occur after the final check.

Starting with MinTx 0.5.1, reads and writes stream the same v2 cache format through a 64 KiB buffer. MinTx computes the checksum as the bytes pass through the buffer, so it no longer holds a second copy of the whole index in encoded form.

Before reading a cached index, MinTx compares the remaining `--max-memory` budget with a conservative estimate based on file size. It allows for decoded IDs, profile matrices, seeds, marker headers and read buffers. It also reserves room for the larger of two costs that occur at different times. Growing the seed array can temporarily keep the old allocation alive. Building the lookup tables then needs prefix offsets and, for large indexes, a membership bitmap. A budget failure stops the run without rebuilding or downloading the index. Building from the original lineage can require more memory than loading its cache. RSS checks continue during analysis.

## How MinTx estimates a hit

1. Consider stop-delimited peptides with at least 20 residues and five distinct known amino acids. Match exact six-residue words from ancestral proteins, variants and profile consensus. Ignore words with fewer than three distinct residues or over 32 indexed occurrences. Each query position votes at most once per marker for an offset (query position minus projected profile position).
2. Shortlist up to six markers per stop-delimited peptide. Candidates with at least three votes within 32 residues rank first and undergo banded affine-gap Smith–Waterman alignment. Match emissions come from the profile's negative log probabilities and background amino acid frequencies. MinTx scores alignments in eighths of a log2 unit and reports the score divided by eight.
3. Three to nine clustered votes give a band of ±36 residues. With ten or more, the half-width is a quarter of the profile length, bounded by 64 and 384 residues. Projecting ancestral positions linearly onto profile columns can misplace the band. V4 can retry failed, partial or insertion-supported alignments in a wider band.

    Remaining shortlist slots go first to split votes (at least two spanning 6–64 residues), then to single votes supported by both flanking words on profiles over 64 columns. Both routes require enough residues for a complete hit and use only the wider search. For a single vote, MinTx can adjust the position by up to 32 columns. The word and both flanks must be unambiguous. Each flank must score positively. The word and the combined flanks must each average at least one bit per residue.

4. MinTx probes up to eight evenly spaced 12-residue profile segments. Two ordered, nonoverlapping matches must each start with a positive emission and average at least one bit per residue. At least one must fall outside any previously searched band. The probes contribute no score or coverage. The retry spans at most one profile length on either side of the vote, capped at ±384 residues and restricted to diagonals that allow enough paired residues. MinTx skips widening if the original band covers that range. A retry must yield a single complete ORF alignment that outscores any prior hit and clears the [fragment floor](#fragment-calibration).
5. Two other ORF retries require every profile column paired, at least 50% normalized score and the fragment floor.
    * On profiles of at most 64 columns, at least three clustered votes with no accepted hit allow a retry at ±384 residues.
    * For longer profiles, if no shortlisted hit wins, MinTx can try one consensus word with a favorable substitution and support on both sides. This alternative must have a unique placement and no exact index entry. It must average at least two bits per residue, including at least one bit at the substitution. The marker must lack exact votes. Each of seven overlapping quarter-length windows of the profile must contribute at least half a bit per column in one unambiguous ORF.
6. Keep the highest-scoring hit per ORF and check for a long insertion. For each marker on each strand, prefer complete hits, then higher scores. Below 93% coverage, the default scan can retry once on that strand if the transcript has at least three bases per residue of the uncapped length minimum. This **codon rescue** aligns overlapping codons in a band and allows up to two one-base frame changes at 12 bits each. It must improve the score and preserve any complete call. Separate fragments are never pooled.
7. After codon rescue and deduplication across strands, keep at most one hit per marker per transcript, preferring complete hits. Discard surviving fragments below the floor. A weak partial match from the original band can still seed a complete rescue.

**Score and coverage.** Divide the penalized score by the sum of the best emissions across **all** profile columns to get the **normalized score**. Use the same units for both. Ordinary gaps cost 7 bits to open and ⅞ bit per additional residue. Gaps, ambiguous residues and stops add no pairs. Ordinary hits need at least 20 paired residues, 28 bits and 18% normalized score. Complete hits normally need sufficient pairs and 36% normalized score. They must also meet the fragment floor unless the normalized score reaches 50% or coverage reaches 93%.

**Length.** For four-column `odb12` tables, subtract two standard deviations from the mean. For three-column `odb12.2` tables, subtract three times the spread from the median. Use at least 60% of the mean or median and round up. Cap the required pair count at 80% of profile length rounded up. Without an `odb12` length table, use this cap for both the pair count and the codon rescue length check.

**Insertions.** A partial alignment meeting the floor with ≥75% coverage and ≥30% normalized score can qualify as complete by span. The unambiguous ORF must be at least as long as both the profile and the uncapped length minimum. Leaving room for both unaligned ends must reproduce the score and pair count. Pairs plus insertions must span ≥93% of the profile and meet the length test. Adding back ⅞ bit per inserted residue must bring the normalized score to at least 36%. Reports and copy comparisons keep the penalized score and actual pairs.

MinTx can retry the winning ORF hit with one long insertion if the hit lacks pairs or fails only the floor. This requires ≥50% coverage and room for 30 extra residues beyond the required pairs. The insertion costs 28 bits to open and ⅛ bit per additional residue. The new path must improve the score, meet the floor and be complete with ≥93% coverage and ≥20 pairs on each side of the insertion.

### Which copies count

MinTx compares hits per marker independently in each set. Complete hits take priority. Let `s` be the reported score and `best` the highest score in the same class and set.

* For complete hits, set `b` to the smaller of 28 bits and the fragment floor. Keep hits with `s − b ≥ 0.8 × (best − b)`.
* With fragments alone, keep hits with `s ≥ 0.8 × best`.

Removing a stronger transcript can expose weaker copies in a subset. The fragment floor applies equally to both sets.

### Fragment calibration

V2 introduced the profile-specific fragment floor. Relative to v1 it could change weak fragments to missing while preserving complete evidence and representative choices. V3 kept the v2 score, length and copy thresholds. V4 also uses the floor to check marginal complete hits.

For a marker with published `scores_cutoff` value `c`, a fragment must score **at least 1.10 × c** in native log2 units. The integer threshold is `ceil(44 × c / 5)` eighths. For example, a cutoff of 95 admits a score of 104.500 and excludes 104.375. Each profile must have one positive, finite cutoff whose scaled threshold fits a positive signed 32-bit integer.

The factor is an empirical approximation. It assumes that a profile's published cutoff helps distinguish weak local matches from real fragments. Native alignment scores and HMMER bit scores use different models and are not interchangeable. Four public Arabidopsis transcriptomes informed the factor. It may exclude genuine short fragments, and its accuracy on other lineages is uncertain.

**Weak fragment fallback.** If no hit survives on either strand after rescue and filtering, MinTx can retain one rejected initial alignment as a fragment. This fallback cannot seed rescue. The unambiguous ORF must be too short for the required pairs and have at least ten clustered votes. The path needs ≥20 pairs, ≥1 bit per pair on average and ≥56 bits above the floor. It may miss the 18% threshold by at most 56 bits. Each ORF third must contribute ≥28 bits after subtracting the best flanking scores in the same band.

Across both strands, a tie for best fallback score between markers yields no hit. For the same marker, a tie favors more pairs. In [six development runs](evidence/completeness_v4_fragments.md) before the tie fix, four M calls changed to F, each on the transcript BUSCO identified. Missed fragments fell from 17 to 13. Four extra F calls remained. This test covered two lineages with no held-out data.

Sparse seeds, divergence, short domains, stops, large indels and repetitive sequence can still hide matches. The [development diagnosis](evidence/completeness_diagnosis.md) traces two bacterial misses. The initial band was already wider than the 27-column profile for `9805455at2`. For `9809052at2`, neither of two separated matches supplied enough aligned pairs on one path. Homologous domains or close paralogs may yield extra hits. Assess changes with the same lineage release, translation table and estimator version.

## Completeness across full assemblies

On [19 full MinTx assemblies from 16 species](evidence/completeness_v4_pairs.tsv), **v4 reduced C disagreements with BUSCO from 99 to 65 and D disagreements from 60 to 43**. The comparison used the same FASTAs and official BUSCO 6.0.0 transcriptome calls for v3 and v4. Disagreements count misses plus extras across 2,339 run–marker pairs. Mean absolute error (MAE) in C% fell from **1.87 to 1.24 percentage points**, weighting each assembly equally.

![Complete markers per full assembly, MinTx v4 versus official BUSCO by lineage](assets/completeness_v4.svg)

Four bacterial runs accounted for most of the MAE improvement. The absolute C% gap widened on five runs as misses and extras offset each other less. The **MinTx D total** rose from 912 to 921, moving farther from BUSCO's 914. Supporting transcript IDs differed on 326 of 896 shared D calls.

Six runs guided development. Earlier results were known for the ten reserved runs. The v3 and BUSCO outcomes for three additional animal assemblies were known when scoring rules were fixed. V4 calls for those three were evaluated afterward. These comparisons cannot establish accuracy on independent data. The [v4 validation](evidence/completeness_v4_validation.md) also covers related inputs, including two with more C disagreements in v4 (rice SRR34539098 baseline and DRR186133 full).

### Compare a representative set with BUSCO

Use the reports from the [first standalone scan](#run-an-estimate). Run BUSCO 6 in transcriptome mode on `representatives.fa.gz` with the same lineage release and genetic code. From the repository root, supply its `full_table.tsv` and that same FASTA.

```sh
python3 -B bench/compare_completeness.py --summary summary.tsv --markers markers.tsv.gz \
  --busco full_table.tsv --set representatives --fasta representatives.fa.gz \
  --support-ties --per-marker
```

For the default full set, use `--set full --fasta transcripts.fa.gz` and the BUSCO table for that FASTA. `--fasta` checks the selected transcript count and both tools' hit IDs, including fragments.

`--support-ties` counts extra complete IDs matching a shared ID's reported MinTx score and coverage at any rank on the same marker. It also flags shared complete calls with no common ID and MinTx-only D calls where every extra ID ties (at least one required). Matching IDs or scores cannot verify sequence identity.

`--per-marker` prints one TSV row per marker. Omit it for totals. For C disagreements add `complete_missed` and `complete_extra`. For D add `duplicate_missed` and `duplicate_extra`.

### Historical v3 comparison

The v3 reports used `mintx-completeness-v3-estimate`.

The [v3 pairs](evidence/completeness_v3_pairs.tsv) cover 16 full MinTx transcript assemblies from 14 species. [Phase 1](phase1_completeness.md) contributed 12 runs (8 eukaryotic species and 4 bacteria, 5 million read pairs each, assembler 0.3.11). Four existing [hold runs](selection_recovery.md#four-hold-runs) used assembler 0.7.0 (3 Arabidopsis, 1 Drosophila).

The v2 (`f03317fd`) and v3 (`e4257e7b`) estimator binaries both reported MinTx 0.7.2 at test time. Each scored the same unchanged FASTAs. Both comparisons use the same official BUSCO 6.0.0 calls (offline transcriptome mode), matching lineage releases and genetic codes (1 for most eukaryotes, 6 for Tetrahymena, 11 for bacteria). See the historical [v2 plot](assets/completeness_comparison.svg) and [v2 pairs](evidence/completeness_pairs.tsv).

![Complete markers per full assembly, MinTx v3 versus official BUSCO by lineage](assets/completeness_v3.svg)

Each point represents one run. Arabidopsis suffixes show the last digits of run IDs. Drosophila and Guillardia tie at 81/125 complete markers by BUSCO and 83/125 by MinTx v3, so their points overlap.

For each run, the signed difference is MinTx C% minus BUSCO C% (**C = S + D**). The mean signed difference and mean absolute error (MAE) give each run equal weight within its lineage. All differences are in percentage points (pp).

| Lineage | Runs | Markers | Mean signed difference (pp), v2 → v3 | MAE (pp), v2 → v3 |
| --- | ---: | ---: | ---: | ---: |
| `eukaryota_odb12.2` | 12 | 125 | −4.33 → −0.80 | 4.60 → 1.47 |
| `bacteria_odb12` | 4 | 116 | −4.31 → −3.66 | 4.31 → 3.66 |

BUSCO calls can depend on the setup. An independent local check of Chlamydomonas SRR8306012 found 55/125 complete markers with BUSCO 6.1.0 versus 44/125 with 6.0.0. The MetaEuk split memory limit also differed, so the cause is unclear.

**Marker agreement.** Six runs guided development. The ten reserved for this change include six Phase 1 runs and all four original hold runs. Their v2 scores were already known. The [paired comparison](evidence/completeness_v3_comparison.tsv) counts each run and marker ID once. Arrows show v2 → v3. C errors count missed and extra complete calls relative to BUSCO.

| Runs | BUSCO C | MinTx C, v2 → v3 | Missed C | Extra C | C errors | Exact S/D/F/M calls |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 6 development | 603 | 558 → 588 | 53 → 23 | 8 → 8 | 61 → 31 | 643 → 674 |
| 10 reserved | 828 | 788 → 814 | 63 → 38 | 23 → 24 | 86 → 62 | 1,088 → 1,114 |

Across the 16 runs, C errors fell from 147 to 93. V3 recovered 55 BUSCO C calls and lost no C calls. The one new MinTx-only C was Tetrahymena `5002334at2759` (BUSCO M).

All 30 [new D classifications](evidence/completeness_v3_changes.tsv) agreed with BUSCO D. Missed D calls fell from 58 to 28 and the 25 extra D calls persisted. A shared D label can mask large differences in support. For Bacillus DRR191208 marker `9782003at2`, MinTx reported 36 supporting transcript IDs and BUSCO reported 3.

**Arabidopsis cross-check.** The tables also cover 15 archived full assemblies from three Arabidopsis runs × five assemblers. With `embryophyta_odb12.2` (1,658 markers), C errors fell from 459 to 426 and per-assembly MAE from 0.25 to 0.18 pp. D errors stayed at 196, with one correction and one new extra D. The three runs also contributed to the hold cohort and v2 fragment calibration, so these observations are not independent.

**Cached scan time.** The [timings](evidence/completeness_v3_timing.tsv) cover seven selected inputs on a Mac with an M2 Max and Rust 1.100.1. Each binary used a local cached index and `-t 4`, with one warmup per input followed by four paired repetitions in alternating order. Each binary reproduced its own reports across repetitions. Summing per-input medians gave 8.575 → 8.666 s wall time (+1.1%) and 18.711 → 19.498 s process CPU time (+4.2%). Per-input wall times changed by −3.4% to +9.2%. The small overall difference is inconclusive given the noise.

Generate the v3 plot in PNG, SVG and PDF from the repository root with Matplotlib and NumPy.

```sh
python3 -B bench/plot_completeness.py --input docs/evidence/completeness_v3_pairs.tsv --out comparison
```

## The v2 marker estimator and BUSCO on DRR186133

These historical counts and timings apply to the cited v2 builds.

MinTx `98cca69e` assembled 100,000,000 reads from Arabidopsis run DRR186133 (50 million pairs, 2 × 150 bp). The table compares the v2 marker estimator in MinTx 0.4.4 (v3 assembler, commit `93f0630b`) with official BUSCO 6.0.0 in transcriptome mode. Both used `embryophyta_odb12.2` dated 2026-05-13 and translation table 1. Exact agreement counts identical S/D/F/M calls by marker ID across all 1,658 markers.

| Set | Transcripts | Native C | Native S/D/F/M | BUSCO C | BUSCO S/D/F/M | Exact agreement |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full | 67,886 | 1,596 (96.26%) | 543/1,053/36/26 | 1,616 (97.47%) | 577/1,039/25/17 | 1,533/1,658 (92.46%) |
| Standard representatives | 34,846 | 1,579 (95.24%) | 1,530/49/45/34 | 1,603 (96.68%) | 1,552/51/34/21 | 1,617/1,658 (97.53%) |
| Marker-aware representatives | 34,846 | 1,596 (96.26%) | 1,547/49/36/26 | 1,610 (97.10%) | 1,559/51/30/18 | 1,622/1,658 (97.83%) |

The marker-aware FASTA used by BUSCO on NIG was identical to the standalone replay output. Scanning the standard representatives alone reproduced the native subset marker rows from the joint scan. Marker rows also matched with one and four threads.

### Effect of representative selection

Relative to the full catalog, standard selection changed 994 native calls from D to S and lost complete support for 17 markers. [Marker-aware replay](#marker-aware-selection-and-replay) changed the winner in 17 of 34,846 groups. Native C rose by 17 (9 F to S and 8 M to S) and D stayed at 49.

Switching from standard to marker-aware representatives changed only 10 official BUSCO calls (5 F to S, 3 M to S, 1 S to M and 1 M to F). BUSCO C rose by 7 (+0.42 percentage points) and D stayed at 51. Both evaluations use the same markers that guided selection, which biases the comparison.

An independent check aligned the full catalog once to all 48,359 TAIR10 cDNAs with minimap2 2.30 (`-x asm5 -c --secondary=yes -N 20 -t 4`). After filtering alignments by selected IDs, `bench/one_to_one_recovery.py` computed a maximum one-to-one matching for each set, requiring at least 95% identity and 100 bp. At ≥90% coverage of both query and target, matches fell from 8,880 (standard) to 8,876 (marker-aware). At ≥95% coverage they fell from 4,490 to 4,487. Higher marker completeness does not establish better overall transcript recovery.

### Calibration and scope

DRR186133, SRR5285482, SRR11214545 and SRR15294172 informed [fragment calibration](#fragment-calibration). On the full SRR11214545 assembly, the v2 estimator called 389 fragments, compared with 617 in v1 and 385 in BUSCO.

Across 12 additional assemblies of the last three runs by four other assemblers, mean exact agreement with BUSCO was 95.37%. The largest absolute difference in C was 0.54 percentage points. These assemblies reuse the Arabidopsis calibration samples and cannot establish accuracy in other species. See `docs/evidence/v3_shirokane_busco_2026-12-20.json` for comparison data.

### Runtime and memory

**Standalone scan on macOS arm64.** MinTx 0.4.4 (`93f0630b`) was built with Rust 1.94.0 (`cargo build --release --locked`). Building the v2 index from a local `.tar.gz` took 4.93 s, excluded from scan times. The cached scan used four threads to process the full catalog and standard representatives together and wrote both reports as gzip files.

```bash
mintx completeness -i full.fa.gz --representatives reps.fa.gz \
  --lineage ./embryophyta_odb12.2.2026-05-13.tar.gz --db-dir db \
  --no-auto-download-db --genetic-code 1 -t 4 --max-memory 2G \
  -o summary.tsv.gz --marker-out markers.tsv.gz
```

After one warmup, three cached runs had a median wall time of 22.46 s and peak RSS of 261.4 MiB. A separate interleaved comparison used one warmup and three timed runs per estimator version. Median wall times were 20.16 s for v2 (17.39–29.80 s) and 22.36 s for v1 (19.86–37.67 s). Run-to-run variation precludes a speedup claim.

**End-to-end run on NIG.** The `93f0630b` release build ran `mintx assemble` on four CPUs with the existing DRR186133 SRA file, `--max-reads 100000000`, `--representative-selection marker-aware` and `--lineage` pointing to the local archive. All outputs used gzip (`-o`, `--representatives`, `--representative-map`, `--completeness-out`, `--marker-out`, `--quant-out` and `--representative-quant`). All other assembly and quantification settings were defaults.

Wall time was 16 min 38.05 s, excluding 4.10 s for index preparation. GNU `time -v` reported a maximum RSS of 7.69 GiB and Slurm reported a batch `MaxRSS` of 14.00 GiB. MinTx assigned 36,017,251 of 50,000,000 fragments. After decompression, the full FASTA and quantification were identical to the `98cca69e` outputs. The representative FASTA, group map and both native reports matched standalone replay.

## Source map

| Area | Files |
| --- | --- |
| Assembly options and run translation tables | `src/assembler.rs`, `src/main.rs`, `src/accession.rs` |
| Download recovery | `src/http/download.rs` |
| Lineage cache, reports and map replay | `src/db.rs`, `src/completeness.rs`, `src/completeness_replay.rs` |
| Sequence normalization for replay | `crates/mintx-io/src/lib.rs` |
| Profile import and index format | `crates/mintx-v3/src/completeness_profile.rs`, `crates/mintx-v3/src/completeness_index.rs` |
| Alignment, fragment filtering and ranking | `crates/mintx-v3/src/completeness_scan.rs`, `crates/mintx-v3/src/completeness.rs` |
| Short and hybrid assembly and representative choices | `crates/mintx-v3/src/lib.rs`, `crates/mintx-v3/src/representatives.rs` |
| Long-only consensus | `crates/mintx-v3/src/long.rs`, `crates/mintx-v3/src/long/denovo.rs` |
| Integration tests | `tests/cli_completeness.rs`, `tests/cli_reads.rs` |
| BUSCO comparison and plots | `bench/compare_completeness.py`, `bench/plot_completeness.py` |
| Documentation | `docs/completeness.md`, `docs/read_inputs.md`, `docs/guide.md`, `docs/v3.md` |
