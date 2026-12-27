# MinTx v4 completeness validation

On 19 full MinTx assemblies, **complete-marker disagreements with official BUSCO fell from 99 to 65** across 2,339 run–marker observations. Duplicate disagreements fell from 60 to 43. The mean absolute completeness gap narrowed from 1.87 to 1.24 percentage points.

Arrows show `before` (MinTx 0.7.5, `3d632e72`, v3 estimator) → `after` (0.7.6, `869758ee`, v4 estimator). Both used the same FASTA and official BUSCO 6.0.0 offline transcriptome calls for each `(run, assembler, split)`. Comparing these [MinTx estimates](../completeness.md) involved no assembly tuning and cannot establish accuracy on independent data.

## Comparing calls

The [primary pairs](completeness_v4_pairs.tsv) list v4 and BUSCO counts, species labels, versioned lineages and genetic codes for 16 species. Six runs guided development. Ten were reserved with prior results known. Three animal assemblies used MinTx 0.3.11 and five million read pairs each. Their v3 and BUSCO results were already available when scoring rules were frozen. V4 calls were evaluated afterward.

The [validation table](completeness_v4_validation.tsv) labels input products in `assembler`. Its 54 correlated inputs include the 19 primary assemblies, 15 archived full assemblies (three Arabidopsis runs × five tools), nine subsets from those runs, eight long-read plant variants and three fixed DRR186133 FASTAs (`full`, `standard` and representatives selected by v2).

Complete (C) includes single (S) and duplicated (D) calls. The other statuses are fragmented (F) and missing (M). Compute `100 × (MinTx C − BUSCO C) / n` using lineage size `n`. Average signed or absolute gaps in percentage points (pp), weighting each run or variant equally. Disagreements pool marker observations, adding misses (BUSCO only) and extras (MinTx only) separately for C and D.

| Inputs | Observations | Mean signed C gap (pp) | Mean absolute C gap (pp) | C disagreements | D disagreements |
|---|---:|---:|---:|---:|---:|
| 6 development | 732 | −2.06 → −0.39 | 2.06 → 1.21 | 31 → 15 | 21 → 13 |
| 10 reserved | 1,232 | −1.19 → −0.50 | 1.99 → 1.46 | 62 → 46 | 32 → 24 |
| 3 animals | 375 | −0.53 → −0.53 | 1.07 → 0.53 | 6 → 4 | 7 → 6 |
| 19 primary | 2,339 | −1.36 → −0.47 | 1.87 → 1.24 | 99 → 65 | 60 → 43 |
| 8 long-read | 13,264 | +1.70 → +1.39 | 1.71 → 1.42 | 991 → 966 | 251 → 235 |
| All 54 | 60,369 | −0.22 → +0.01 | 1.02 → 0.74 | 1,826 → 1,714 | 680 → 621 |

The four bacterial runs accounted for most of the drop in the run-weighted mean absolute C gap (3.66 → 1.08 pp, 19 → 5 C disagreements). For the 15 eukaryotic runs the gap fell from 1.39 to 1.28 pp (80 → 60 disagreements). Absolute gaps narrowed on nine runs, held steady on five and widened on five. In all five with wider gaps, fewer markers disagreed but misses and extras offset each other less. Averaging absolute gaps within species, then weighting all 16 species equally, gave 2.04 → 1.38 pp.

Primary C misses fell from 65 to 38 (27 recovered, none lost) and extras from 34 to 27 (eight removed, one added). D misses fell from 31 to 18 and extras from 29 to 25. Exact S/D/F/M matches rose from 2,140 to 2,180 on primary runs and from 56,803 to 56,952 across all inputs.

C disagreements fell on 45 inputs, held steady on seven and rose on two. The [304 status changes](completeness_v4_changes.tsv) include both regressions. Rice SRR34539098 `baseline` missed `222153at3193` (S → missing, BUSCO S), raising disagreements from 21 to 22. DRR186133 `full` added `653692at3193` (fragmented → S, BUSCO fragmented), raising them from 14 to 15.

V4 disagreed on C in 18 primary runs and on D in 16 (53 and 51 inputs overall). On primary SRR15294172 both methods counted 56 complete markers, yet two misses offset two extras. The primary D total moved farther from BUSCO’s 914 (912 → 921) even as the mean absolute D gap fell from 1.13 to 0.82 pp.

## Transcript support

The analysis strips BUSCO hit coordinates and compares distinct supporting transcript IDs per complete marker per input. Shared C or D means both methods made that call. A shared C with no common ID is disjoint. A MinTx-only ID ties if its reported score and coverage match those of a shared ID at any MinTx rank on that marker. Ties do not establish sequence identity.

| V4 inputs | Disjoint / shared C | Identical ID sets / shared D | Missed IDs | Tied / extra IDs |
|---|---:|---:|---:|---:|
| Primary eukaryotes | 0/1,271 | 494/520 | 95 | 0/67 |
| Primary bacteria | 1/447 | 76/376 | 13 | 15,699/16,331 |
| All primary | 1/1,718 | 570/896 | 108 | 15,699/16,398 |
| Long reads | 88/2,312 | 140/196 | 570 | 3/961 |
| All inputs | 97/18,237 | 2,016/2,727 | 1,388 | 15,709/18,374 |

The supporting ID sets differed on 326 of 896 shared primary D calls. Agreement on D does not establish genomic copy number. All 54 inputs had ID mismatches. Fifteen had disjoint C calls, including one primary run (Streptomyces SRR24874357). Four of 418 extra D calls had at least one extra ID and all extras tied.

## Long-read cross-checks

Arabidopsis SRR22719006 and rice SRR34539098 each contributed four historical PacBio assembly conditions. [Reference alignments](completeness_v4_long.tsv) used minimap2 2.30 `-x asm5 -c --secondary=yes -N 20 -t 2` against whole reference transcript sets. Hits required ≥95% identity, ≥100 aligned bp and ≥90% or ≥95% reciprocal coverage. `bi90` and `bi95` give whole-assembly one-to-one matching sizes. `*_bi90` and `*_bi95` count markers with any qualifying supporting transcript, without one-to-one matching.

The independent [single-domain check](completeness_v4_hmmer.tsv) used IDs supporting C in v3, v4 or BUSCO. Deduplicating by marker and nucleotide sequence across eight conditions yielded 3,508 pairs for 937 profiles. Easel 0.49 `esl-translate -l 20 -c 1` produced 261,080 ORFs in six frames. HMMER 3.4 `hmmsearch --max --seed 42 --cpu 0 -T 0 --domT 0 --noali` tested each ORF and one shuffled peptide per ORF. Count a marker per method if any domain on any supporting ID reaches the lineage `scores_cutoff`. Span columns also require that domain to span ≥80% or ≥90% of model length on both model and peptide.

Four disjoint categories cover 3,312 observations called complete anywhere. The first three compare v4 with BUSCO, showing each method’s support for the same `both` markers. Only v3 called the remaining 34 complete. Transition rows overlap these categories.

| Category | IDs tested | Markers | bi90 | bi95 | Score passed | Span 80% | Span 90% |
|---|---|---:|---:|---:|---:|---:|---:|
| `both` | v4 | 2,312 | 1,860 | 1,209 | 2,012 | 1,188 | 942 |
| `both` | BUSCO | 2,312 | 1,829 | 1,181 | 1,982 | 1,198 | 948 |
| `mintx_only` | v4 | 575 | 427 | 267 | 295 | 4 | 0 |
| `busco_only` | BUSCO | 391 | 274 | 179 | 154 | 22 | 13 |
| `v3_only` | v3 | 34 | 18 | 11 | 0 | 0 | 0 |

V4 lost 12 BUSCO matches and gained four. It added one extra and removed 34. Of those 34, 18 had a 90% reciprocal alignment but none passed the domain cutoff. No shuffled control passed. This check differs from BUSCO, can miss interrupted coding sequences and cannot establish ground truth.

## Follow-up on externally assembled animal FASTAs

The 19 primary assemblies already include the three historical MinTx 0.3.11 FASTAs. For each species, rnaSPAdes 4.3.0, TransLiG 1.3 and RNA-Bloom 2.0.1 assembled the [same five million read pairs](animal_assemblies.tsv). After the native scoring rules were fixed, official BUSCO 6.0.0 scored the nine additional FASTAs on SHIROKANE (job `137451068`, offline transcriptome mode, genetic code 1, `eukaryota_odb12.2` dated 2026-05-13).

The [animal results](completeness_v4_animals.tsv) compare MinTx estimators v3 (`3d632e72`) → v4 (`40d6c50e`). Mean absolute error (MAE) in C gives each FASTA equal weight. The [reuse benchmark](completeness_v4_reuse.md) reports timings separately.

| FASTAs | Observations | C disagreements | D disagreements | Exact S/D/F/M matches | C MAE (pp) |
|---|---:|---:|---:|---:|---:|
| 9 additional | 1,125 | 19 → 14 | 13 → 11 | 1,054 → 1,061 | 0.80 → 0.36 |
| All 12 | 1,500 | 25 → 18 | 20 → 17 | 1,406 → 1,415 | 0.87 → 0.40 |

Across all 12, **the D total moved farther from BUSCO’s 324 (328 → 329)** despite fewer D disagreements.

V4 matched BUSCO on all [nine changed calls](completeness_v4_animal_changes.tsv). Six involved just two markers. On DRR351377, `4940884at2759` went from S to M in the MinTx, rnaSPAdes and RNA-Bloom assemblies. On SRR32903297, `4986044at2759` went from F to D in MinTx and RNA-Bloom, and from F to S in rnaSPAdes. Reads, runs and marker IDs recur. Agreement with BUSCO on these correlated inputs cannot establish a general biological gain or rank assemblers.

## Recompute one row

Raw FASTAs and BUSCO tables are outside Git. Match `fa`, `archive` and `table` to the row’s FASTA, lineage and BUSCO table hashes. Set `code` from the row and `cache` to a local directory. From the repository root, score the fixed FASTA alone. Set `mintx` to each binary in turn with distinct `out` prefixes.

```sh
"$mintx" completeness -i "$fa" --lineage "$archive" --genetic-code "$code" \
  --db-dir "$cache" --no-auto-download-db -t 4 \
  -o "$out.summary.tsv" --marker-out "$out.markers.tsv"
python3 -B bench/compare_completeness.py --summary "$out.summary.tsv" \
  --markers "$out.markers.tsv" --busco "$table" --fasta "$fa" --support-ties
```

Check summary counts and marker hashes. Sum `complete_missed` and `complete_extra` for C disagreements and both `duplicate_*` counts for D. Add `--per-marker` to compare statuses by marker ID.

The [calibration](completeness_v4_calibration.md), [sensitivity](completeness_v4_sensitivity.md), [fragments](completeness_v4_fragments.md) and [performance](completeness_v4_performance.md) notes describe intermediate experiments.
