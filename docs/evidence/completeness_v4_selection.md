# Marker-aware selection in MinTx v4

With the default estimator, [marker-aware selection](../completeness.md#marker-aware-selection-and-replay) changed 33 of 449,538 group winners and added 33 complete calls. At both cDNA coverage thresholds, match counts fell in two catalogs, rose in one and remained unchanged in three.

`standard` remains the default because it uses graph overlap, open reading frames (ORFs) and depth independently of marker scores. `marker-aware` is opt-in for retaining lineage markers. Using the same markers for selection and evaluation is circular.

## Replay of saved groups

The [72 runs](completeness_v4_replay.tsv) replayed 18 fixed full catalogs with saved standard maps under both selections and both estimators (default and ORF with `--no-codon-rescue`). Release `02496a13` used three threads, a shared lineage cache and each row’s genetic code (6 for SRR26924267, 1 otherwise).

`eukaryota_odb12.2` covered ten non-nested catalogs (including hold inputs) and six nested catalogs. DRR351377, SRR2029856 and SRR32903297 each contributed 1M and 5M read-pair catalogs from MinTx 0.7.2. DRR016127 and DRR186133 used `embryophyta_odb12.2`. Rows are correlated through shared reads and catalogs.

Counts sum over catalogs. Complete (C) includes single (S) and duplicated (D) calls. F means fragmented and M means missing.

| Catalogs | Estimator | Groups | Changed winners | Standard C/D | Marker-aware C/D | F→S / M→S |
|---|---|---:|---:|---:|---:|---:|
| 10 non-nested | Default | 229,201 | 5 | 776/37 | 781/37 | 2/3 |
| 6 nested | Default | 156,046 | 1 | 481/5 | 482/5 | 1/0 |
| 2 Arabidopsis | Default | 64,291 | 27 | 2,727/78 | 2,754/78 | 18/9 |
| All 18 | Default | 449,538 | 33 | 3,984/120 | 4,017/120 | 21/12 |
| 10 non-nested | ORF | 229,201 | 11 | 765/36 | 776/36 | 7/4 |
| 6 nested | ORF | 156,046 | 3 | 478/5 | 481/5 | 3/0 |
| 2 Arabidopsis | ORF | 64,291 | 31 | 2,687/74 | 2,718/74 | 21/10 |
| All 18 | ORF | 449,538 | 45 | 3,930/115 | 3,975/115 | 31/14 |

For both estimators, group checks confirmed one representative record per group, identical membership and unchanged saved ORF lengths. Per-marker checks found no lost native C or new D.

Across estimators, standard maps matched and six marker-aware maps differed. [Isolating codon rescue](completeness_v4_codon.md) requires fixed representatives because reranking can change the subset.

## Longer-ORF guard

`83abb73f` prevented two of 35 initial switches in development (default estimator). Fragments can block a gain only when the candidate’s longest ORF is strictly shorter.

* DRR016127 kept `tx22232` (599 aa). For `650992at3193`, the fragment on another retained representative, `tx6898`, scored 83.79% of the complete hit on `tx947` (502 aa), above the 80% threshold.
* DRR186133 kept `tx13654` (417 aa). Its fragment for `325041at3193` scored 110.28% of the complete hit on `tx32416` (243 aa). The current winner’s fragment must tie or beat the candidate’s score.

## Official BUSCO checks on v4 representatives

Official BUSCO 6.0.0 ran offline in transcriptome mode on the same FASTAs as the native MinTx estimators. The [Arabidopsis results](completeness_v4_selection.tsv) include one row per fixed FASTA and native estimator. The v4 estimates used commit `40d6c50e`.

SHIROKANE job `137456860` evaluated the guarded Arabidopsis representatives against 1,658 markers from `embryophyta_odb12.2` per run. The table shows official BUSCO counts.

| Arabidopsis run | Standard C/D | Initial v4 C/D | Guarded v4 C/D |
|---|---:|---:|---:|
| DRR016127 | 1142/23 | 1155/24 | 1155/23 |
| DRR186133 | 1603/51 | 1611/51 | 1611/51 |

The [marker changes](completeness_v4_selection_changes.tsv) compare each selection with standard. Between initial and guarded v4, only `650992at3193` changed official status in DRR016127, from D to S. All official marker statuses stayed the same in DRR186133.

For [fly DRR351377](completeness_v4_animal_selection.tsv) at five million read pairs, job `137451696` used `eukaryota_odb12.2`. In the two authenticated BUSCO tables, only `5000371at2759` changed status, from F under standard selection to S under guarded v4. Official C rose from 98 to 99 and D stayed at 0.

Reusing the selection markers for evaluation limits what these counts can tell us about overall transcript recovery.

## Independent reference checks

[Reference checks](completeness_v4_selection_support.tsv) covered all six inputs with changed winners under the default estimator, including the 5M fly catalog. For each, minimap2 2.30 (`-x asm5 -c --secondary=yes -N 20 -t 2`) aligned the full catalog once to the entire cDNA reference before filtering by selected IDs.

Maximum one-to-one matching (`bench/one_to_one_recovery.py`, checked with SciPy) required ≥95% identity, ≥100 aligned bp and ≥90% (bi90) or ≥95% (bi95) coverage of both sequences. Pairs show bi90/bi95. Deltas compare guarded marker-aware selection with each baseline. Dashes mark unreported counts.

| Sample | Standard | Initial | Guarded | Δ vs standard | Δ vs initial |
|---|---:|---:|---:|---:|---:|
| DRR016127 | 4,695/2,027 | 4,693/2,026 | 4,694/2,026 | −1/−1 | +1/0 |
| DRR186133 | 8,880/4,490 | 8,876/4,487 | 8,877/4,487 | −3/−3 | +1/0 |
| SRR8306012 | 1,492/1,012 | — | 1,492/1,012 | 0/0 | — |
| SRR26924267 | 2,527/756 | — | 2,527/756 | 0/0 | — |
| SRR10584696 | 1,377/686 | — | 1,378/687 | +1/+1 | — |
| DRR351377-5000000 | 4,026/2,427 | — | 4,026/2,427 | 0/0 | — |

### Exact protein matches

Only the 29 initially switched Arabidopsis groups were tested. A representative matched if any of six frames (translation table 1) contained an entire unambiguous Arabidopsis Swiss-Prot protein (taxon 3702, ≥20 aa, 16,395 eligible) as an exact contiguous substring.

Matched groups (standard → initial → guarded) totaled 12→12→14, with 8→8→9 of 17 on DRR016127 and 4→4→5 of 12 on DRR186133. Distinct proteins numbered 8→8→9 and 4→5→6, respectively.

Initial selection gained matches and lost others, including `Q9LZD0` on DRR016127 and `Q9C8Y4` on DRR186133. Set comparisons confirmed the guard restored both standard matches. This subset cannot establish overall protein recovery.
