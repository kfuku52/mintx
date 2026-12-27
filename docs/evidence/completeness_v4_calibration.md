# Calibrating the unreleased v4 completeness estimate

Against BUSCO 6 transcriptome, complete-marker errors fell from **25 to 16**
and duplicate errors from **19 to 13**. Seven missed C calls were recovered
and two extra C calls removed. No new C error or loss of a BUSCO complete
transcript ID occurred on the six development runs. These are estimates on
two lineages, with no held-out samples. This note updates the scoring and
copy rules for the same unreleased `mintx-completeness-v4-estimate`.

## Comparison

Candidate `1e0be0f5` reproduced every
`.tsv` and `.markers` file in `work/completeness-v4-3d632e72/pre-scores`.
Only FASTAs and official BUSCO tables came from the sibling `dev` directory.
Count each run and marker once, C = S + D. Compare complete transcript IDs
within each pair after removing BUSCO coordinate suffixes. MAE is the mean
absolute C percentage-point difference across runs, equally weighted.
Arrows show initial → revised v4. ID counts are matching/unmatched complete
IDs out of 1,207 reference run-marker-ID triples.

| Run | Markers | BUSCO C | Native C | C miss/extra | BUSCO D | Native D | D miss/extra | IDs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SRR12023559 | 125 | 121 | 120 → 120 | 2/1 → 2/1 | 60 | 60 → 60 | 1/1 → 1/1 | 215/4 → 215/4 |
| SRR14352896 | 116 | 103 | 102 → 104 | 2/1 → 0/1 | 75 | 77 → 77 | 1/3 → 0/2 | 225/171 → 228/156 |
| SRR32097004 | 125 | 110 | 107 → 109 | 5/2 → 2/1 | 70 | 71 → 72 | 3/4 → 1/3 | 254/11 → 261/7 |
| SRR32251897 | 116 | 116 | 115 → 116 | 1/0 → 0/0 | 89 | 89 → 90 | 1/1 → 0/1 | 271/640 → 274/656 |
| SRR8306012 | 125 | 44 | 41 → 40 | 4/1 → 4/0 | 5 | 3 → 3 | 2/0 → 2/0 | 44/1 → 44/0 |
| SRR9945457 | 125 | 109 | 109 → 110 | 3/3 → 2/3 | 31 | 33 → 33 | 0/2 → 0/2 | 143/9 → 144/9 |
| Total | 732 | 603 | 594 → 599 | 17/8 → 10/6 | 330 | 333 → 335 | 8/11 → 4/9 | 1152/836 → 1166/832 |

C errors fell in five runs and held steady in one. Offsetting errors made
the initial counts closer in SRR8306012 and SRR9945457. D precision rose
from 96.70% to 97.31%. The combined scorer gained 14 matching and 20
unmatched IDs and removed 24 unmatched IDs. ID precision rose from 57.95%
to 58.36%. Trials start independently from initial v4. D below counts
shared/extra/missed markers.

| Trial | C miss/extra | C precision | MAE | D | IDs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Initial v4 | 17/8 | 98.65% | 1.221 | 322/11/8 | 1152/836 |
| Short full-profile retry | 15/8 | 98.66% | 0.933 | 324/11/6 | 1157/856 |
| ORF span | 12/8 | 98.66% | 0.810 | 324/11/6 | 1161/836 |
| Floor for marginal matches | 17/6 | 98.99% | 1.487 | 322/10/8 | 1152/831 |
| Compare score above local support | 17/8 | 98.65% | 1.221 | 322/10/8 | 1152/817 |
| **Combined** | **10/6** | **99.00%** | **1.077** | **326/9/4** | **1166/832** |
| Require the floor for every C | 18/5 | 99.15% | 1.775 | 321/9/9 | 1149/824 |
| 85% copy threshold | 17/8 | 98.65% | 1.221 | 322/10/8 | 1150/801 |
| Prefer C over score within an ORF and on codon retry | 17/8 | 98.65% | 1.221 | 322/12/8 | 1152/839 |
| Wider codon retry from every candidate | 17/8 | 98.65% | 1.221 | 322/11/8 | 1152/836 |
| Cheaper insertion extension on realignment | 12/9 | 98.50% | 0.954 | 325/12/5 | 1163/839 |

## Accounting for the 17 misses

Temporary builds traced candidate selection, alignment endpoints and
unrestricted codon paths on both strands. Marker numbers omit taxon suffixes.

**Short domains.** SRR14352896 and SRR32251897 missed 9805455 because
the vote landed far from the domain. After ≥3 clustered votes and no hit
on a profile of ≤64 columns, retry within ±384. Require all columns, half
the maximum score and the marker floor. All five official IDs paired 27/27
across a six-residue insertion at 41.625–47.5 bits.

**Insertions.** Recheck a single path with ≥75% paired, ≥30% of maximum
and the marker floor in an unambiguous, stop-free peptide long enough for
the model and uncapped minimum. Require the same score and pairs with
room for both termini. Pairs plus inserted residues must span ≥93% of
the model. Discount only the linear insertion cost when checking the
36% score threshold. Keep actual pairs and penalized scores for reports
and competition. Keep widening eligible so SRR32251897 9807233 can improve
from 250 to 318 pairs. Extending insertions for 1/8 instead of 7/8 bit
during realignment added an extra C and three unmatched IDs.

| Recovered run | Marker | ORF pairs/model | Peptide span | Initial obstacle |
| --- | --- | ---: | ---: | --- |
| SRR14352896 | 9808773 | 145/172 | 167 | 31.3% of maximum |
| SRR32097004 | 4983000 | 428/463 | 493 | 32.3% of maximum |
| SRR32097004 | 5004118 | 135/172 | 169 | Needed 138 pairs |
| SRR32097004 | 288615 | 344/458 | 433 | Initial ORF had 123 pairs and codon retry 277. Widening enabled a long-gap retry to reach 450 on all four IDs |
| SRR9945457 | 776280 | 264/334 | 338 | Needed 268 pairs |

For 9808773, the BUSCO ID tx694 scored 103.75 bits. Once complete,
it outranked the 100-pair fragment tx735 at 140.75 bits. The change
comes from evidence within tx694, independent of which other IDs compete.

**Ten unresolved.** SRR32097004 4900375, SRR8306012 288615 and 776280,
and SRR9945457 288615 had one seed in the best ORF and scored below 36%
even unrestricted. SRR8306012 4837017 had no seed across 25 official IDs.
SRR9945457 4977163 lacked seeds despite an unrestricted 144/144 at 163.625 bits.

| Run | Marker | Limitation |
| --- | --- | --- |
| SRR12023559 | 5017019 | Initial 44 pairs. A permissive long gap recovered 225/248 but also promoted the same marker's BUSCO fragment in SRR9945457 |
| SRR12023559 | 538952 | 240/311 across only 249 residues |
| SRR32097004 | 5018803 | Initial 19 pairs. Unrestricted 349/432 at 151.625 bits against 308.7 required |
| SRR8306012 | 5014007 | Unrestricted 319/523 against 371 required |

## Extra C and copies

Below the fragment floor, require half the maximum score or 93% paired
in addition to ordinary C criteria. This removed SRR32097004 4987397
and SRR8306012 340246. Their best scores were 540.125 and 336.375 bits
against floors of 810.125 and 480.75.
An unconditional floor lost three BUSCO IDs for SRR32251897 9803954.
For paths with enough pairs, retry a long insertion only if the floor
demoted an otherwise complete hit. Retrying every incomplete path gave
identical panel reports at higher CPU cost.
Reversing ORF selection priority added three unmatched copies
of SRR8306012 340246. Wider codon retries changed five rows but no IDs.

Six extras remain. BUSCO F markers SRR12023559 760428, SRR32097004
540946 and SRR9945457 4908955 paired 363/380, 361/422 and 318/324.
BUSCO M markers SRR14352896 9803954 and SRR9945457 340246 and 5013042
paired 859/863, 445/448 and 301/359.

For complete hits, subtract the lower of 28 bits and the marker floor
from each score, then require 80% of the best adjusted score within
each set. Representative ranking uses this comparison. Fragments keep
the original raw-score rule. Subtracting 28 unconditionally lost the weaker
official short hit. The capped rule excluded 19 unmatched IDs on 16
markers. All 19 retained their scores and coverage when scanned alone.
Only SRR14352896 9807233 changed D to S (322.875 vs 400.125 bits).
All six original S-to-D disagreements included the official ID.

Five S-to-D disagreements remain. SRR14352896 9808036 has three full
paths. SRR32097004 530740 has two within two bits. SRR32097004 4843824 and SRR9945457
4985971 include one-shift alternatives. SRR32251897 9812702 has a
shorter 77/87 copy. All missed D calls are missed C. On shared C only
SRR9945457 4896098 tx18776 was missed. Its unrestricted 157 pairs
scored 215.25 bits, below even 80% of 279.25.

SRR32251897 9805455 had **23 distinct transcripts** sharing identical
coding DNA across the same 796-residue ORF, including the 33-residue
aligned span. Two disjoint six-residue words scored 18.875 and 17.125
bits. The three BUSCO IDs and 20 others all scored 47.5. SRR14352896's
two paths each had only one word in the span. For SRR32097004
4940884 eight distinct ORF DNA sequences shared the same aligned peptide
and all eight were official IDs. Equal evidence gives no reason to discard
a transcript. BUSCO D can reflect multiple loci. Neither count establishes
the number of loci.

## Controls and limits

We selected the highest-scoring eligible shared ORF per run-marker
with ≥93% paired and unambiguous coding DNA. We counted same-marker C
evidence per transcript before copy competition. Inserting shuffled codons
equal to one fifth of model length halfway through the alignment raised C from
481 to 489 across 508 cases. Gains spanned seven markers and three runs
with no losses. At one third of the alignment, insertions of one tenth
and one third of model length gave 502 → 504 and 459 → 463. All 508
originals stayed complete and no whole-ORF shuffle scored C. A single
inserted base gave 480 → 480. Flanking the central insertion with stops
gave 206 → 204, so disrupted sequences can still score C.

Using the ordinary length minimum for span plus a 28-bit margin over
the floor recovered 538952 but added 15 C calls on 75% prefixes padded
with shuffled codons. The retained rule gave 34 → 34 there. Four further
padding controls (75% suffix, 70% or 78% prefix, 75% middle) exposed
three new calls in 2,032 cases (131 → 134). These controls reuse
development sequences. Performance elsewhere is unknown.

## Reproduction and cost

Use `cargo build --offline --locked --release` and the dated archives in
`work/panel-add-20261226/db` matching each summary. Eukaryota odb12.2
(2026-05-13) used code 1 and bacteria odb12 (2026-05-22) used code 11.

```sh
mintx completeness -i "$fasta" --lineage "$archive" --genetic-code "$code" \
  --no-auto-download-db -t 4 --db-dir "$cache" -o "$summary" --marker-out "$markers"
```

Trials used incremental release builds without LTO. Timings used normal
release builds on macOS arm64 with Rust 1.100.1. Four paired passes per input
followed a warm-up, with the initial build first on passes 1 and 4.
Summed per-input medians rose from 10.224 to 10.327 s wall (+1.0%) and
12.150 to 12.599 s user plus system CPU (+3.7%). Wall time varied across
passes (9.33–11.11 s initially and 9.42–10.40 s after). Every timed report
matched its build's reference byte for byte. Both freshly built v2 indexes
matched the originals. Cold and warm caches and one and four threads gave
identical reports. Scoring 3,522 selected transcripts separately reproduced
all 732 subset rows, including 448 with different ID lists from their full sets.
