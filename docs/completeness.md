# Native transcriptome marker completeness

`mintx completeness` estimates how many conserved markers a transcript FASTA contains and how representative selection changes the result. You can also request the same estimates during assembly. The estimates use BUSCO lineage data and a MinTx alignment model. Use the official BUSCO workflow when a comparison requires BUSCO scores.

## Run an estimate

Choose a versioned lineage appropriate for the organism. The first command below prepares the cache for offline use. It is optional when the analysis can download a missing lineage.

```bash
mintx db ensure completeness --lineage embryophyta_odb12.2 --db-dir db
mintx completeness -i transcripts.fa.gz --representatives representatives.fa.gz \
  --lineage embryophyta_odb12.2 --db-dir db --no-auto-download-db \
  --genetic-code 1 -t 4 --max-memory 2G \
  -o summary.tsv --marker-out markers.tsv.gz
```

For a local directory or an existing archive, pass its path directly. This works offline with an empty cache.

```bash
mintx completeness -i transcripts.fa --lineage ./embryophyta.tar.gz \
  --db-dir db --no-auto-download-db -t 4 -o summary.tsv.gz
```

* Use nucleotide FASTA, plain or gzip. The first whitespace-delimited token is the ID. Each file must be nonempty and have unique IDs and nonempty sequences. IUPAC ambiguity codes are allowed. Bases are uppercased and U is read as T.
* Omit `--representatives` for a single catalog. Otherwise every representative must have the same ID and normalized sequence as a full transcript. Order and header descriptions can differ. MinTx compares SHA-256 sequence digests, scans the full input once and reclassifies the labeled subset. A separate run on that FASTA should give the same marker calls.
* Choose one [NCBI genetic code](v3.md#genetic-codes) for the input. The default is table 1. All six reading frames are considered. Ambiguous codons break exact seeds.
* `-t` sets a positive worker budget, default 4. The input is batched by record and base count. `--max-memory` uses cooperative RSS checks during index preparation and analysis and can reduce worker and batch counts. The index, per-ID evidence, subset digests and largest record must fit. Loading an index also needs temporary space in memory for its serialized bytes. RSS can exceed the budget between checks.
* Both outputs are TSV. A final `.gz` selects gzip. MinTx finishes each output in a temporary file before replacing that destination.

## During assembly

```bash
mintx assemble -1 R1.fq.gz -2 R2.fq.gz -o full.fa.gz \
  --representatives reps.fa.gz --representative-map groups.tsv.gz \
  --lineage embryophyta_odb12.2 --db-dir db --no-auto-download-db \
  --completeness-out summary.tsv.gz --marker-out markers.tsv.gz -t 4
```

Supply `--lineage` and `--completeness-out` together. MinTx scores the final primary catalog in memory once and uses the same evidence for the selected subset. Without these options assembly skips marker scoring and lineage access. The index and evidence must fit alongside the assembly. They are released before optional quantification.

Short and hybrid assemblies can report both sets. Hybrid estimates cover `-o` only, excluding the separate `--long-resolved` and `--long-combined` catalogs. Long-only assembly estimates the final consensus after any polishing and has no graph representatives. An empty catalog cannot be assessed.

For public runs the [ENA nuclear code](read_inputs.md#nuclear-genetic-code-for-public-runs) applies even with ORF passes disabled. Supply `--genetic-code ID` to override it or resolve conflicting run codes. Marker scoring does not require an ORF start.

## Marker-aware selection and replay

The default `standard` choice uses [graph overlap, ORFs and depth](v3.md#representative-transcripts). To change winners, add `--representative-selection marker-aware` to the assembly example with `--representatives` and a lineage. To try it on an existing catalog, use the original full FASTA and its MinTx group map.

```bash
mintx completeness -i full.fa.gz --lineage embryophyta_odb12.2 \
  --db-dir db --no-auto-download-db --genetic-code 1 \
  --representative-map groups.tsv.gz --representative-selection marker-aware \
  --representatives-out reranked.fa.gz --representative-map-out reranked.tsv.gz \
  -o reranked.summary.tsv.gz --marker-out reranked.markers.tsv.gz
```

* Replay takes a regular FASTA file and a four-column MinTx map in place of a subset FASTA. Each ID must occur once with its correct length, and every representative must map to itself. Rows may be shuffled. Replay keeps the saved `orf_aa` values. Use the original translation table and lineage release for comparable scores.
* MinTx scans the catalog once for evidence, then streams it again to copy the chosen records in FASTA order with their original headers, bases and wrapping. It retains IDs, lengths, sequence digests and group assignments in memory. Use `standard` in the replay command to reproduce the saved choices.
* Both paths keep exactly one original transcript per group. In original representative FASTA order, MinTx looks for the largest gain in previously uncovered complete markers. A gain requires a complete hit scoring at least 80% of the full catalog's best complete hit for that marker. Fragments cannot win a switch. Zero gain keeps the original choice. Equal positive gains favor earlier FASTA records.
* Each switch must preserve every previously covered complete marker. MinTx updates copy counts immediately, counts even weaker complete hits for protection and rejects extra copies of markers already covered by other groups. This greedy rule can miss gains that need several coordinated changes.
* The full catalog, full abundance fit and group totals stay fixed. The representative FASTA, map, group name, representative's TPM share and subset report follow the final winner. To quantify after replay, pass the new map with the **full** FASTA to `mintx quant`.

**Selection bias.** Scoring the same markers used to select representatives is circular. A higher estimate shows retention of that evidence. Use independent evidence to assess biological accuracy and report the selection mode alongside the lineage.

## Reading the reports

The summary contains a `full` row and, when requested, a `representatives` row. Counts and `_pct` percentages use the entire lineage inventory `n` as the denominator.

| Field | Meaning |
| --- | --- |
| C | Complete markers, S + D |
| S | One credible complete transcript |
| D | Two or more distinct transcript IDs with credible complete hits |
| F | Fragment evidence without a complete hit |
| M | No accepted evidence |

S + D + F + M equals n. Several transcripts can reflect isoforms, alleles or assembly redundancy. D alone cannot establish genomic duplication. Each row records the estimator, MinTx version, lineage name, creation date, source SHA-256, translation table and number of transcripts.

The 16 `X_to_Y` counts compare the full call X with the row's call Y. The full row has only diagonal counts. In the subset row, `D_to_S` shows resolved duplication, `complete_lost` counts S or D changing to F or M, and `to_missing` counts all previously detected markers changing to M. These last two counts overlap.

The optional marker table has one row per `marker_id`, sorted by ID. Each set has a status and parallel semicolon-separated lists of `hit_ids`, `coverage` and `score`, ordered by decreasing score then ID. Missing markers have empty lists. In IDs, `%25` represents a percent sign and `%3B` a semicolon. Coverage is the fraction of profile match columns paired to a known residue. Scores are native log-odds sums with gap penalties. Compare them within one profile. The table shows the hits supporting the call.

## Lineages and cache

The shared root follows `--db-dir`, then `MINTX_DB_DIR`, then the MinTx XDG or home cache. The index lives under `completeness/mintx-completeness-v1/`. A valid cached named lineage is reused without a network check. To evaluate a newer release under the same name, use a fresh cache root or specify the new archive. Local sources have separate content keys. Keep passing the directory or archive path so MinTx can check it for changes.

On a named cache miss, MinTx uses curl over HTTPS to read [file_versions.tsv](https://busco-data.ezlab.org/v5/data/file_versions.tsv) and the corresponding `lineages/NAME.DATE.tar.gz` under the same base URL. It verifies the published MD5, name and date. `--no-auto-download-db` prohibits both requests. Evaluation uses Rust and requires no BUSCO, HMMER or DIAMOND executable.

A directory contains `dataset.cfg`, `scores_cutoff`, `ancestral`, optional `ancestral_variants` and `hmms/*.hmm`. The `lengths_cutoff` table is optional for `_odb12` and required for `_odb12.2`. MinTx validates it whenever present. An archive may contain these files directly or beneath one root. MinTx streams selected entries without extracting paths and rejects links and unsafe names. It checks the marker inventory, model lengths, amino acid order, cutoff formats and profile identities. The HMM filename supplies the marker ID, since the internal NAME may omit the taxon suffix.

The source digest covers the compressed bytes for archives and the sorted relevant files with names and lengths for directories. A kernel lock serializes builders. Each installation uses a temporary file in the cache and atomic replacement. MinTx checks the index format, SHA-256 checksum and structural bounds on load. A damaged index can be rebuilt from a local source or downloaded again when permitted.

## How MinTx estimates a hit

1. Index six-residue words from ancestral proteins, available variants and profile consensus. Exclude low-diversity words and ignore very frequent postings. Vote for marker and diagonal using at most one vote per marker per query position.
2. For each stop-delimited peptide, align up to six candidates with banded affine-gap Smith–Waterman. Match emissions come from the profile's negative log probabilities and background amino acid frequencies. The native score uses eighth-unit precision internally. MinTx checks `scores_cutoff` for inventory consistency only.
3. A partial hit on a long enough transcript can trigger a single banded codon alignment on the same strand. The path can pay for up to two one-base frame changes. Gap positions, ambiguous residues and stop codons do not contribute to aligned length. Separate fragments are never pooled.
4. Require at least 20 paired residues, a score of 28 and 18% of the profile's maximum emission sum. Complete calls require at least 36% of that sum and sufficient length. For odb12 without a length table, use 80% of the HMM length rounded up for both aligned pairs and the DNA length check before codon rescue (three bases per residue). For legacy four-column odb12 tables, use the mean minus twice the standard deviation. The custom MinTx estimate for three-column odb12.2 tables uses the central length minus three times the reported spread. For either table, floor the result at 60% of the central length and round up. Use this minimum for the rescue length check and cap required aligned pairs at 80% of the model length rounded up.
5. Keep the strongest candidate per peptide, then at most one hit per marker per transcript, preferring complete hits. Within each set, prefer complete evidence and retain hits scoring at least 80% of the best in that class. The retained per-transcript evidence remains available before this comparison, so removing a stronger hit can expose a weaker one in a subset.

This is a fast heuristic. Divergence, very short coding regions, stops, large indels and repetitive sequence can hide matches. Homologous domains or close paralogs may yield extra hits. Assess changes with the same lineage release, translation table and estimator version.

## Calibration on DRR186133

This plant transcriptome informed calibration. Agreement on this sample does not measure accuracy on unseen organisms. The reference was the existing BUSCO `busco/comparison/markers.tsv`. The estimator only used FASTA inputs and the `embryophyta_odb12.2` archive dated 2026-05-13. All 1,658 marker IDs were matched once, including missing calls.

| Set | Transcripts | MinTx C | BUSCO C | MinTx D | BUSCO D | Exact S/D/F/M agreement |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full | 67,886 | 96.26% | 97.47% | 63.51% | 62.67% | 1,528 / 1,658 (92.16%) |
| Representatives | 34,846 | 95.24% | 96.68% | 2.96% | 3.08% | 1,611 / 1,658 (97.17%) |

In the native estimates 994 markers changed from D to S and 17 lost complete support. A separate scan of the representatives agreed exactly with all subset statuses, hit lists, scores and coverages.

To reproduce the workload, set `P` to the DRR186133 directory, `A` to the supplied `embryophyta.tar.gz` and `DB` to a fresh cache. Use the binary from `cargo build --release --locked`.

```bash
mintx db ensure completeness --lineage "$A" --db-dir "$DB" \
  --no-auto-download-db --max-memory 2G
mintx completeness -i "$P/transcripts.fa.gz" \
  --representatives "$P/busco/representatives.fa.gz" \
  --lineage "$A" --db-dir "$DB" --no-auto-download-db -t 4 --max-memory 2G \
  -o summary.tsv --marker-out markers.tsv
```

On macOS arm64 with Rust 1.94.0, index preparation took 4.2 s. After one warmup, two runs took 22.0 and 15.4 s with peak RSS up to 261 MiB. Timings include source and index validation, gzip input and both reports. Repeated outputs were byte-identical. Wall times vary with system load.

During optimization, an exact bitmap for seed membership reduced CPU time spent looking up absent words. With the same intermediate scoring settings, runs before and after adding it took 19.2 and 16.5 s versus 15.0 and 15.4 s. Both reports stayed byte-identical. The bitmap costs about 8 MiB. Timing variation limits conclusions about the size of the speedup.

Replaying the saved groups with marker-aware selection changed 17 of 34,846 winners on this catalog. Native complete calls rose from 1,579 to 1,596, including 12 previous fragments and five missing markers. D remained 49. These are within-lineage estimates subject to the selection bias above.

## Implementation map

| Area | Files |
| --- | --- |
| Assembly options and run translation tables | `src/assembler.rs`, `src/main.rs`, `src/accession.rs` |
| Shared assessment, reports and map replay | `src/completeness.rs`, `src/completeness_replay.rs` |
| Sequence normalization for replay | `crates/mintx-io/src/lib.rs` |
| Profile import, evidence and ranking | `crates/mintx-v3/src/completeness_profile.rs`, `crates/mintx-v3/src/completeness.rs` |
| Short and hybrid assembly and representative choices | `crates/mintx-v3/src/lib.rs`, `crates/mintx-v3/src/representatives.rs` |
| Long-only consensus | `crates/mintx-v3/src/long.rs`, `crates/mintx-v3/src/long/denovo.rs` |
| Integration tests | `tests/cli_completeness.rs`, `tests/cli_reads.rs` |
| Documentation | `docs/completeness.md`, `docs/read_inputs.md`, `docs/guide.md`, `docs/v3.md` |
