# Codon rescue in MinTx v4

Across 54 fixed transcript FASTAs, codon rescue reduced disagreements with official BUSCO 6.0.0 on complete markers from 2,208 to 1,714. Duplicate disagreements fell from 781 to 621 overall and rose from 153 to 235 on long reads.

Both [MinTx estimators](../completeness.md) search open reading frames (ORFs) in all six frames, retry searches and report fragments. The default (`mintx-completeness-v4-estimate`) can realign overlapping codons across interrupted reading frames. The ORF setting (`--no-codon-rescue`, `mintx-completeness-v4-orf-estimate`) disables only this realignment.

The [paired audit](completeness_v4_codon.tsv) and [long-read evidence](completeness_v4_rescue.tsv) used release build `02496a13` (0.7.6) with four threads. Its default reports were verified byte for byte against those from `869758ee`.

## Agreement with BUSCO

Each observation pairs one input with one lineage marker. Complete (C) includes single (S) and duplicated (D) calls. Disagreements count BUSCO-only plus MinTx-only calls separately for C and D. Arrows show ORF → default. A default C depends on rescue when the ORF call is fragmented (F) or missing (M). The last three columns split these calls by BUSCO status.

| Inputs | Observations (n) | C disagreements | D disagreements | Dependent C | BUSCO C | BUSCO F | BUSCO M |
|---|---:|---:|---:|---:|---:|---:|---:|
| 19 primary | 2,339 | 72 → 65 | 50 → 43 | 9 | 8 | 0 | 1 |
| 15 full archived plant | 24,870 | 444 → 395 | 259 → 182 | 67 | 58 | 8 | 1 |
| 9 archived subsets | 14,922 | 269 → 234 | 52 → 52 | 35 | 35 | 0 | 0 |
| 8 long-read | 13,264 | 1,344 → 966 | 153 → 235 | 1,446 | 912 | 429 | 105 |
| 3 DRR186133 | 4,974 | 79 → 54 | 267 → 109 | 39 | 32 | 7 | 0 |
| All 54 | 60,369 | 2,208 → 1,714 | 781 → 621 | 1,596 | 1,045 | 444 | 107 |

The 54 inputs span 22 sequencing runs (see [cohorts and methods](completeness_v4_validation.md)). The primary group includes six development, ten reserved and three animal assemblies. Three reserved Arabidopsis runs also supplied five archived assemblies and three subsets each. Two PacBio runs supplied four variants each. DRR186133 contributed the full set, standard representatives and v2-selected representatives. Reusing reads makes these observations correlated.

D rose from 2,487 to 3,145 calls. Across the 46 inputs excluding long reads, D disagreements fell from 628 to 386. BUSCO called D for 333 of 427 gains and none of the three losses. On long reads, BUSCO called D for 79 of 245 gains and three of 11 losses. Of those 245 new D calls, 84 also gained C and 161 changed from S to D. D alone cannot establish genomic copy number.

Rescue added 1,596 C calls and retained all 17,570 ORF C calls (19,166 total). For 17,543 retained calls, at least one transcript ID supported C in both MinTx runs. `shared_complete_markers` (`full_ID_overlap` in the paired audit) counts each such marker once per input. Overlap can be partial. Matching IDs and counts cannot verify sequence identity.

## Independent checks of long-read support

Of 2,887 default C calls, 1,446 depended on rescue. BUSCO called 912 of these complete, 429 fragmented and 105 missing. For 840 of the 912, at least one transcript ID supported C in both MinTx and BUSCO (`C_ID_shared`).

| Default C calls | Markers | Domain score | Score and 80% span | Score and 90% span | 90% reciprocal cDNA |
|---|---:|---:|---:|---:|---:|
| Dependent on rescue | 1,446 | 939 | 2 | 0 | 1,098 |
| Also C with ORF | 1,441 | 1,368 | 1,190 | 942 | 1,189 |

Both rows use all transcript IDs supporting default C. Each check counts a marker once per input if any supporting ID qualifies. [HMMER](completeness_v4_hmmer.tsv) tests whether one domain on a translated ORF reaches the lineage score cutoff. The span columns also require that domain to span at least 80% or 90% of model length on both model and peptide.

The [cDNA check](completeness_v4_long.tsv) requires a minimap2 alignment with ≥95% identity, ≥100 aligned bases and ≥90% coverage of both query and reference transcripts. Whole cDNA can align across an interrupted reading frame. A rescued marker can help identify a transcribed gene family. A high C count cannot guarantee a single intact coding domain per marker. These checks measure agreement and cannot establish which calls are correct.

## Reproduce one comparison

From the repository root, set `mintx` to the executable, `fa` to one fixed transcript FASTA and `code` to the sample’s genetic code. Set `archive` to the local lineage archive, `cache` to the database directory and `out` to an empty directory. Set `table` to the BUSCO 6 transcriptome `full_table.tsv` for that FASTA and lineage release. Match the [input hashes](completeness_v4_validation.tsv) and verify both marker hashes in the paired audit.

```sh
"$mintx" completeness -i "$fa" --lineage "$archive" --genetic-code "$code" \
  --db-dir "$cache" --no-auto-download-db -t 4 \
  -o "$out/default.summary.tsv" --marker-out "$out/default.markers.tsv"
"$mintx" completeness -i "$fa" --lineage "$archive" --genetic-code "$code" \
  --db-dir "$cache" --no-auto-download-db -t 4 --no-codon-rescue \
  -o "$out/orf.summary.tsv" --marker-out "$out/orf.markers.tsv"
python3 -B bench/audit_codon_rescue.py \
  --summary "$out/default.summary.tsv" --markers "$out/default.markers.tsv" \
  --orf-summary "$out/orf.summary.tsv" --orf-markers "$out/orf.markers.tsv" \
  --fasta "$fa" --busco "$table"
```

Omit `--busco "$table"` for MinTx counts alone. Add `--per-marker` for statuses, change indicators and shared ID counts (`shared_ids`). Compare each setting separately with BUSCO. Count markers where only one method calls C, then repeat for D.

The audit uses `--set full` by default. For `--set representatives`, add the same fixed `--representatives "$reps"` to both MinTx commands. Audit with `--fasta "$reps"` and the matching subset BUSCO table. Never rerank the two sets independently.
