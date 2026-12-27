# Residual sensitivity of the unreleased v4 estimate

The search recovered **one of ten** missed complete markers on the BUSCO
ID (`SRR9945457`, `4977163at2759`, `tx9509`, 144/144 pairs). Only that M → S
row and its summary changed. Native C rose from 599 to 600 against 603 BUSCO C.
The run already overcounted C, so mean absolute C percentage error **rose**
from 1.077 to 1.210 points despite the improved marker agreement.

## Search ceiling

The baseline reproduced all 12 `cal-scores` files for `9f4e50d5`. As in
[calibration](completeness_v4_calibration.md), C = S + D across 732
run-marker pairs. Compare 1,207 complete BUSCO 6 IDs within run and
marker after stripping coordinate suffixes.

For all 40 IDs behind the misses, we aligned the expected profile without
votes or bands across ORFs and overlapping codons on both strands.
Only one ID passed. Best peptide and codon scores and pairs agreed in
each row. Words count exact six-residue votes on the best ORF. Required
bits are 36% of profile maximum. Marker suffixes are omitted.

| Run | Marker | IDs | Words | Pairs / required | Bits / required |
| --- | ---: | ---: | ---: | ---: | ---: |
| SRR12023559 | 5017019 | 1 | 13 | 137 / 199 | 168.375 / 177.8 |
| SRR12023559 | 538952 | 3 | 82 | 240 / 249 | 429 / 231.1 |
| SRR32097004 | 4900375 | 1 | 1 | 170 / 137 | 81.625 / 116.8 |
| SRR32097004 | 5018803 | 4 | 8 | 349 / 346 | 151.625 / 308.7 |
| SRR8306012 | 288615 | 1 | 1 | 434 / 367 | 150.5 / 324.8 |
| SRR8306012 | 4837017 | 25 | 0 | 183 / 167 | 97.875 / 152.4 |
| SRR8306012 | 5014007 | 1 | 7 | 319 / 371 | 275 / 376.4 |
| SRR8306012 | 776280 | 2 | 1 | 204 / 268 | 87.375 / 235.2 |
| SRR9945457 | 288615 | 1 | 1 | 294 / 367 | 160.125 / 324.8 |
| SRR9945457 | 4977163 | 1 | 0 | 144 / 116 | 163.625 / 99.0 |

All 25 IDs for 4837017 lacked seeds. All four one-word misses fell below
the score cutoff. Insertion checks added no C. The long gap for 5017019
paired 225/248, below 93%, and 538952 spanned only 249/311. The ceiling
applies to these unrestricted optima. Other paths can have different coverage.

## Trials

Errors are missed/extra markers. IDs are matched/unmatched complete calls.
All anchor trials gave identical panel reports. A separate precision trial
removed an extra C but lost a correct D and three matching IDs.

| Trial | C errors | D errors | IDs |
| --- | ---: | ---: | ---: |
| Calibrated v4 | 10/6 | 4/9 | 1166/832 |
| Require full pairing below fragment floor | 11/5 | 5/8 | 1163/825 |
| Substitution anchors | 9/6 | 4/9 | 1167/832 |

The index substitutes the second-best residue in each interior column's
strongest consensus six-mer. Require one bit on the substitution, two per
residue on average, a unique placement, no exact posting and support from
both neighboring words.
After ordinary search fails, retry at most one marker without exact votes
in the ORF. Require a clean peptide, all columns paired on one path,
profile length >64, half the maximum score and the marker floor. Subtract
independently optimized flanks from the path score. Each overlapping
quarter, stepped by eighths, must still contribute ≥0.5 bit per column.

## Perturbations

Per run-marker, select the highest-scoring shared ID reproducing its
score with ≥93% pairing in a clean ORF. All 512 isolated ORFs stayed
complete. From either end, break each remaining exact word at its far
codon, preferring a random single-base substitution. The median edit
rate was 5% of codons. Of 1,024 variants, 275 had ungated full paths
meeting the score requirements. Count same-marker C before copy competition.

| Anchor selection and guard | C of 1,024 | New C on 25,600 controls |
| --- | ---: | ---: |
| Baseline | 0 | 0 |
| Strongest word per 12 starts, full pairing | 52 | 4 |
| Strongest word per substituted column, full pairing | 93 | 10 |
| Per column, 93% pairing and quarter checks | 323 | 8 |
| **Per column, full pairing and quarter checks** | **89** | **0** |

One window per profile recovered only 9 variants. One per 12 starts at
93% pairing recovered 233 but added two padded calls in the initial
screen. The larger set included whole shuffles, 70–78% regions padded
with shuffled codons, internal corruption, stops, ambiguity, frame changes
and truncation. Seven baseline C calls persisted. Four further rounds
of seed removal gave 0 → 170 C out of 2,048.

Choosing substitutions independently of the index gave 1,891 → 1,900 C
for every sixth codon across six phases and 2,777 → 2,778 for random
changes at probability 1/6, each out of 3,072. Their 6,144 padded or
corrupted controls stayed at 972 C. All 269 gains across the three
experiments matched unrestricted scores and pairs, spanning 58 markers.
These controls reuse both development lineages with no holdout.

## Cost and checks

Use the calibration command with `-t 4`, `--no-auto-download-db`, a temporary
`--db-dir`, the dated relative archives in `work/panel-add-20261226/db`
and codes 1 and 11 from `work/completeness-v4-3d632e72/cal-scores`. Only
`.fa` and `.busco` came from `dev`.

Only two of 6,462,261 screened ORFs triggered the added alignment. The
table reserves eight bytes per profile column (0.39 and 0.23 MiB here).
Cache preflight accounts for this reservation and the membership filter.
Both fresh v2 indexes matched byte for byte. Scoring 3,559 selected
transcripts separately reproduced all 732 subset rows. Marker-aware
replay matched rescanning with the resulting labels on all six subsets.

Exploratory builds without LTO took 12.95–13.69 CPU seconds and
38.95–43.31 MiB peak RSS in single passes under varying load.
For normal release builds on macOS arm64 (Rust 1.100.1), warm both
binaries and run four paired passes, baseline first on passes 1 and 4.
With compilation finished, sums of per-input medians were **13.318 →
12.214 s CPU** (user + system) and **24.683 → 21.882 s wall**. Wall
ranges overlapped (22.23–25.64 and 19.80–23.77 s). The largest per-input
median peak RSS rose from **39.22 to 40.06 MiB**. Every timed report
matched its build's reference. Costs on larger lineages remain unmeasured.
