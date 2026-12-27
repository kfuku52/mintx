# Optional recovery in `mintx select`

[Recovery](v3.md#optional-recovery) stays off by default. With fragment counts, `balanced` produced smaller catalogs and higher mean F1_90 on both panels, but lost 45 RNA matches on the four hold runs. `sensitive` recovered more matches on both panels and increased marker duplication. **No choice met all four development goals.**

We developed the rules on the [previous six species](representative_selection.md#protocol-and-commands) at 5 million pairs each (`base`) and 1 million pairs each (`nested`, same 5M target sets, no counts). The `hold` panel was independent of recovery tuning, though used for other assembler work. The samples are not biological replicates. These comparisons establish neither statistical significance nor general superiority.

## RNA matches and markers

The [per-run results and output hashes](evidence/recovery_validation.tsv) compare the full assembly with two modes of `mintx select --coding-map` using standard groups and no caps. `protein` uses no counts. `supported` adds explicit `--fragment-counts quant.tsv`. In both modes, `off` means unchanged 0.7.0 protein filtering with `--recovery` omitted. The full assembly bypasses selection.

The Matches column gives the maximum number of one-to-one RNA matches at ≥95% identity over ≥100 bp with ≥90% coverage of both query and target (bi90). Per-run F1_90 (%) = 200 × matches / (all records + eligible targets), including unaligned sequences. The TSV's `matches95` and `F1_95` use a separate matching at ≥95% coverage on both sides (bi95).

| Tag | Mode | Recovery | Records | Matches | F1_90 | Short | Depth <5 | C | D | Chimera candidates |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| base | full | off | 229,861 | 18,907 | 11.112% | 161 | 1,350 | 516 | 213 | 0.427% |
| base | protein | off | 114,631 | 16,552 | 15.287% | 91 | 1,210 | 513 | 37 | 0.366% |
| base | protein | balanced | 111,171 | 16,573 | 15.674% | 93 | 1,207 | 513 | 37 | 0.373% |
| base | protein | sensitive | 128,182 | 17,549 | 15.141% | 101 | 1,247 | 515 | 116 | 0.386% |
| base | supported | off | 114,120 | 16,753 | 15.482% | 88 | 1,227 | 513 | 32 | 0.367% |
| base | supported | balanced | 109,018 | 16,781 | 16.035% | 90 | 1,214 | 513 | 37 | 0.375% |
| base | supported | sensitive | 126,317 | 17,570 | 15.283% | 98 | 1,255 | 515 | 111 | 0.385% |
| nested | full | off | 108,484 | 8,413 | 7.868% | 149 | 1,778 | 339 | 86 | 0.353% |
| nested | protein | off | 53,867 | 7,695 | 10.028% | 72 | 1,626 | 332 | 20 | 0.401% |
| nested | protein | balanced | 53,014 | 7,712 | 10.122% | 70 | 1,629 | 332 | 22 | 0.397% |
| nested | protein | sensitive | 57,584 | 7,952 | 10.056% | 76 | 1,661 | 332 | 44 | 0.403% |
| hold | full | off | 78,001 | 5,995 | 8.722% | 116 | 889 | 225 | 49 | 0.103% |
| hold | protein | off | 39,450 | 5,195 | 10.085% | 77 | 844 | 224 | 11 | 0.079% |
| hold | protein | balanced | 38,273 | 5,178 | 10.170% | 71 | 836 | 224 | 13 | 0.079% |
| hold | protein | sensitive | 41,952 | 5,526 | 10.408% | 77 | 856 | 224 | 29 | 0.075% |
| hold | supported | off | 39,569 | 5,267 | 10.218% | 77 | 849 | 224 | 11 | 0.084% |
| hold | supported | balanced | 37,579 | 5,222 | 10.337% | 71 | 837 | 224 | 14 | 0.083% |
| hold | supported | sensitive | 41,642 | 5,539 | 10.485% | 77 | 859 | 224 | 28 | 0.082% |

Counts sum over runs within each tag for each choice. Percentages give each run equal weight, including F1 and candidate chimera rates from split genome alignments. MinTx rescored each FASTA against the same 125 `eukaryota_odb12.2` markers per sample (750 per development tag, 500 on hold). Complete markers (C) include duplicated markers (D). These native MinTx estimates are separate from official BUSCO scores.

**Base with counts.** This comparison set provisional goals of F1_90 ≥16%, ≥17,500 pooled matches, C ≥68.4% and D ≤5%, separate from the [earlier goals](protein_selection.md#recovery-and-selection-time).

- Off met the marker goals only. Balanced met three goals but fell 719 matches short. It retained 5,102 fewer records than off, gained 28 matches and lost 13 low-depth matches. C stayed at 68.4% and D rose from 4.27% to 4.93%.
- Sensitive added 817 matches over off, including 619 in SRR12023559. It met the match and C goals (68.67% C), but mean F1_90 fell and D reached 14.8%. Short matches rose from 88 to 98, still well below 161 for the full assembly.

## Four hold runs

The [per-run gene counts](evidence/recovery_isoforms.tsv) use the `gene:` tags of eligible cDNA targets. We discarded queries with bi90 hits to multiple eligible genes, then computed a separate maximum one-to-one matching within each gene. RNA hits are proxies for transcript diversity and cannot confirm isoforms.

`genes` counts genes with ≥1 match, `multi` those with ≥2 and `extra` all matches after the first per gene. Of 62,318 eligible genes, 11,077 had ≥2 eligible transcripts (`eligible_multi`). Counts sum across runs, so a gene can count in several libraries. The low-TPM column uses an independent RNA matching across genes.

| Mode | Recovery | Genes | Multi | Extra | Low TPM matches |
|---|---|---:|---:|---:|---:|
| full | off | 5,426 | 454 | 548 | 200 |
| protein | off | 5,171 | 15 | 16 | 173 |
| protein | balanced | 5,129 | 40 | 41 | 174 |
| protein | sensitive | 5,230 | 248 | 281 | 190 |
| supported | off | 5,221 | 38 | 39 | 172 |
| supported | balanced | 5,138 | 74 | 77 | 174 |
| supported | sensitive | 5,257 | 240 | 268 | 189 |

Relative to off in the same mode, balanced increased the number of genes with multiple matches but covered fewer distinct genes in every library.

- With counts, `multi` rose by 36 and low-TPM matches by two. Balanced lost 83 genes, 45 total matches, six short matches and 12 low-depth matches.
- Without counts, `multi` rose by 25 and low-TPM matches by one. Balanced lost 42 genes, 17 total matches, six short matches and eight low-depth matches.

With counts, sensitive gained 36 genes and 272 matches over off. `multi` rose by 202 and short matches stayed at 77. **The fly run supplied 15 of the 17 net additional low-TPM matches** (99 to 114). The three plant runs changed by 0, +2 and 0. This concentration in one library gives little evidence of a consistent gain at low expression.

## Inputs and scoring

The [hold input manifest](evidence/recovery_inputs.tsv) records 5,143,493 pairs. Its SHA256 columns cover both mates (`r1`, `r2`), cDNA (`reference`), Salmon output (`salmon`), assembly (`full`), genome (`genome`) and eligible IDs (`eligible_sha256`).

| Run | Pairs | Eligible targets | Paired library and cDNA/genome reference |
|---|---:|---:|---|
| SRR5285482 | 1,335,786 | 20,555 | *Arabidopsis thaliana*, complete library, TAIR10 |
| SRR11214545 | 1,237,322 | 22,619 | *A. thaliana*, complete library, TAIR10 |
| SRR15294172 | 1,570,385 | 21,853 | *A. thaliana*, complete library, TAIR10 |
| SRR27930027 | 1,000,000 | 11,309 | *Drosophila melanogaster*, first million pairs, BDGP6.54 |

The plant cDNA came from Ensembl Plants 63. Reference targets required Salmon TPM ≥1. This reference fit is separate from MinTx fragment counts on the full assembly. Selection used no reference alignments, Salmon estimates, gene labels or marker scores.

We repeated maximum one-to-one matching independently on three bi90 subgraphs. The counts can overlap and cannot be added.

- `short` restricts queries to <500 nt.
- `depth_lt5` restricts queries to mean graph depth <5. Graph depth does not measure expression.
- `tpm1to5_matches` restricts eligible reference targets to 1 ≤ Salmon TPM <5. Only hold has TPM bins here. A dash in the TSV marks unavailable data.

## Commands and timing

For base and nested, follow the [six-species protocol](protein_selection.md#reproduction-and-cost) with ATG starts and code 6 for *Tetrahymena* or 1 otherwise. We assembled the hold libraries with MinTx 0.7.0 (`23498f1e`) and ran selection on all three tags with `861b67b8`. This example uses balanced recovery with counts on one hold library.

```sh
mintx assemble --threads 4 --organism eukaryote --genetic-code 1 --orf-starts atg \
  --high-depth auto --fragment-storage auto -1 r1.fq -2 r2.fq -o full.fa \
  --component-confidence confidence.tsv --representatives rep.fa \
  --representative-map map.tsv --report report.tsv --quant-out quant.tsv
mintx select --transcripts full.fa --support confidence.tsv --coding-map map.tsv \
  --assembly-report report.tsv --fragment-counts quant.tsv --recovery balanced \
  --ranking balanced.tsv -o balanced.fa
```

Use separate output paths for each choice. For sensitive, substitute `--recovery sensitive`. For off, omit `--recovery balanced`. Omit `--fragment-counts quant.tsv` for protein.

For all three tags, minimap2 2.31 aligned the full FASTA to the cDNA and genome. We restricted the full PAFs to identical query IDs and sequences, retaining secondary hits. The [RNA audit](../bench/selection_recovery.py) takes the full RNA PAF and a selected FASTA.

```sh
minimap2 -t 4 -x asm5 -c --secondary=yes -N 20 cdna.fa full.fa > full.rna.paf
minimap2 -t 4 -x splice:hq -u b -C5 -c --secondary=yes -N 20 genome.fa full.fa > full.genome.paf
python3 bench/selection_recovery.py --full full.fa --selected balanced.fa \
  --support confidence.tsv --paf full.rna.paf --salmon quant.sf --output balanced.json
```

Use the reference Salmon `quant.sf` for hold. For base and nested replace `--salmon quant.sf` with `--eligible eligible.json`, a JSON array of eligible target IDs.

On macOS arm64 (Apple M2 Max), we timed only the release build of `select`, including reading `--assembly-report` and writing uncompressed FASTA and `--ranking`. Timings exclude assembly, quantification and evaluation. Repeats and matching explicit translation flags reproduced the report-based FASTAs and rankings byte for byte.

For each base run and mode we rotated the three choices over five timed repetitions after one warmup. Summed per-run medians with counts were 1.642 s off, 1.665 s balanced (+1.4%) and 1.662 s sensitive (+1.2%). Nested and hold had one timed repetition after warmup. These local timings are descriptive.

## Prospective eukaryote panel

The [panel comparison](v3_multispecies_plan.md#次回の真核生物パネル) leaves the selection results above unchanged.
`legacy` lists the original six used for `base` and `nested`. The four [hold runs](#inputs-and-scoring) stay separate, including fly SRR27930027.
For `core`, mouse and fly replace *Salpingoeca* and *Emiliania*. The six include three multicellular species (rice, mouse and fly).
`extended` combines the [32 full assemblies](evidence/phase1_completeness.tsv) from eight [Phase 1 eukaryotes](evidence/phase1_lock.json) with 12 at 5M from a separate animal campaign.

We verified the public FASTQs and references for mouse SRR32903297, fly DRR351377 and zebrafish SRR2029856.
For each run, all four tools used the [same 5M passing pairs and nested 1M subset](evidence/animal_extension_status.tsv) (seed `20261221`).
The [animal assembly results](evidence/animal_assemblies.tsv) cover all 12 conditions at each depth.
Only `animals` supports a 1M summary because the earlier eight-species 1M experiment used a different MinTx build.

Both campaigns used [Phase 1 settings](phase1.md) with four slots and one observation per run, tool and depth.
Only rice had a warmup before trial 1. All other observations used trial 3 without a warmup.
These historical timings cannot establish a speedup or describe current releases.

| Tool at 5M, 11 species | Records | Matches | Precision | Recall | F1_90 | F1_95 |
|---|---:|---:|---:|---:|---:|---:|
| MinTx 0.3.11 | 474,866 | 45,242 | 9.13% | 22.62% | 12.91% | 7.74% |
| rnaSPAdes 4.3.0 | 463,385 | 36,143 | 8.52% | 18.36% | 11.50% | 6.75% |
| TransLiG 1.3 | 243,960 | 30,896 | 12.36% | 15.73% | 13.74% | 8.23% |
| RNA-Bloom 2.0.1 | 456,944 | 37,243 | 8.20% | 19.58% | 11.46% | 7.07% |

MinTx recovered 14,346 more one-to-one RNA matches than TransLiG and emitted 230,906 more records.
All outputs enter the F1 denominator. TransLiG had the highest mean F1_90.
On the three animals alone, mean F1_90 for MinTx and TransLiG was 16.96% and 17.72% at 5M, respectively, and 11.58% and 12.22% at 1M.

Counts sum over runs. Percentages weight runs equally. [RNA matching](#rna-matches-and-markers) uses 90% coverage on both sides, raised to 95% for F1_95, against nuclear targets with Salmon TPM ≥1 at each depth.
Strain differences and incomplete annotation can leave valid transcripts unmatched. The *Chlamydomonas*, *Salpingoeca* and *Emiliania* comparisons remain exploratory.
The TSV reports medians across species for assembler wall time and the runner's per-process peak RSS in MiB.

Run from the project root. At 5M, `core` and `legacy` also work. Omit `--summary` and its value to list runs or use `--json` for [panel](../bench/eukaryote_panel.tsv) metadata, GCFs and [ENA fields](v3_multispecies_candidates.tsv).

```sh
python3 -B bench/eukaryote_panel.py extended --summary 5000000
python3 -B bench/eukaryote_panel.py animals --summary 5000000
python3 -B bench/eukaryote_panel.py animals --summary 1000000
```
