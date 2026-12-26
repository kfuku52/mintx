# Native completeness on six development assemblies

## Comparison

The comparison uses BUSCO 6.0.0 transcriptome calls, one observation per run
and marker ID, with C = S + D. FN and FP denote missed and extra native C
calls relative to BUSCO. Transcript comparisons omit BUSCO coordinate suffixes.

| Full assembly | n | BUSCO C | v2 C → v3 C | FN v2 → v3 | FP both | BUSCO D | v2 D → v3 D |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SRR12023559 | 125 | 121 | 113 → 120 | 9 → 2 | 1 | 60 | 57 → 60 |
| SRR14352896 | 116 | 103 | 100 → 100 | 4 → 4 | 1 | 75 | 77 → 77 |
| SRR32097004 | 125 | 110 | 91 → 106 | 21 → 6 | 2 | 70 | 59 → 71 |
| SRR32251897 | 116 | 116 | 111 → 113 | 5 → 3 | 0 | 89 | 86 → 87 |
| SRR8306012 | 125 | 44 | 39 → 41 | 6 → 4 | 1 | 5 | 3 → 3 |
| SRR9945457 | 125 | 109 | 104 → 108 | 8 → 4 | 3 | 31 | 32 → 33 |
| Total | 732 | 603 | 558 → 588 | 53 → 23 | 8 | 330 | 314 → 331 |

Mean absolute per-run C difference fell from 6.08 to 2.06 percentage points.
C classification errors fell from 61 to 31. The 30 gains (20 M, 10 F in v2)
matched all 55 BUSCO transcript IDs exactly. No C was lost. All 17 new D calls
were BUSCO D, including one S → D correction. The eight FPs (three BUSCO F,
five M) retained identical evidence. Six BUSCO singles still score D. For
example, SRR14352896 marker 9807233at2 gained the BUSCO transcript tx209
but retained two other competitive hits.

## Where hits were lost

We traced 117 BUSCO transcripts for 53 missed markers through v2. Each marker
counts at the furthest stage reached by any copy, using the highest surviving
score to distinguish final gates. A diagnostic run also searched both strands
with the native codon alignment without band limits.

| v2 drop-off | Misses | Pass v2 C gates without band limits | Recovered by v3 |
| --- | ---: | ---: | ---: |
| No three-vote cluster | 12 | 7 | 5 |
| Retrieved, below the initial 18% of profile maximum | 17 | 15 | 13 |
| Insufficient aligned pairs only | 11 | 5 | 5 |
| Insufficient pairs and score | 11 | 7 | 7 |
| Below the 36% complete score only | 2 | 0 | 0 |

The index projects ancestral positions linearly onto profile columns.
Extensions and insertions can move the true alignment outside even a
well-supported band. For SRR12023559 marker 2852757at2759, tx4284 had
18 votes, but the band centered at +122 with radius 66 yielded only 28
pairs and 14.75 bits. The unrestricted path and v3 both found 266 pairs
and 413.75 bits. For SRR32097004 marker 4843240at2759, both copies had
only two clustered votes. Both now cover 314 of 319 columns.

### Two bacterial markers still missing in both runs

Each target ranked first by clustered votes in the best-matching ORF of
every BUSCO transcript below. Neither marker lost to competition. Values
are per transcript, with native scores in bits.

| Marker | Run | Transcripts | Votes | Initial band | Pairs, bits → unrestricted pairs, bits |
| --- | --- | --- | ---: | ---: | --- |
| 9805455at2 | SRR32251897 | tx8004, tx8485, tx10248 | 32 | 99 ± 64 | 6, 10.375 → 27, 47.5 |
| 9805455at2 | SRR14352896 | tx72 | 18 | 104 ± 64 | 5, 12.25 → 27, 45.875 |
| 9805455at2 | SRR14352896 | tx137 | 8 | 245 ± 36 | 7, 10.625 → 27, 41.625 |
| 9809052at2 | SRR32251897 | tx168, tx6957 | 60 | 95 ± 73 | 162, 260.125 → unchanged |
| 9809052at2 | SRR14352896 | tx559 | 46 | 25 ± 73 | 162, 261.75 → unchanged |

For **9805455at2**, unrestricted paths started on diagonals 1–4, outside
the voted bands, and passed all C gates. Banded hits failed both initial
minima (20 pairs and 28 bits), so none seeded codon rescue. V3 skips
widening when the radius reaches the profile length (here 27 columns)
or the 384-residue cap.

For **9809052at2**, widening and codon rescue left scores and pair counts
unchanged. The best unrestricted ORF path paired the first 162 of 295
columns. A second local match (115–125 pairs) lay beyond 219–221 intervening
residues and eight profile columns. Only one path counts. Scores cleared
the C minimum (225.375 bits), but 162 pairs fell short of 236. The fragment
floor (274.875 bits) then removed all three hits, yielding M.

## Decision and limits

Both assembly and standalone reporting use `mintx-completeness-v3-estimate`
with the unchanged v2 index. Split votes spanning 6–64 residues can enter the
same top six behind ordinary candidates. Eight evenly spaced 12-residue
profile probes screen these and failed or incomplete candidates. Two ordered,
disjoint matches must each start with a positive emission and average at least
one bit per residue. At least one must lie outside any previously searched band.
The retry spans at most one profile length on either side of the vote, capped
at ±384 and clipped to diagonals that could supply enough aligned pairs.
Only a single, better-scoring complete ORF path clearing the marker's fragment
floor can win. The probes contribute no score or coverage.

A trial lowering the score requirement to 30% of maximum for hits clearing
the marker floor recovered the two score-only misses. That is little evidence
for recalibration. A broader anchor search on a 27-column profile added 20
unmatched transcript IDs in one run. V3 keeps v2's score, length and copy
thresholds. Short domains, sparse seeds and highly divergent sequences remain
limitations. These are development results on two lineages.

## Reproduction

Use the full FASTAs with the matching local eukaryota_odb12.2 (2026-05-13,
code 1) or bacteria_odb12 (2026-05-22, code 11) archive and a temporary copy
of the matching v2 indices. Build both versions offline with the locked
release profile. Run each from the project root with a relative archive path.

```sh
mintx completeness -i "$fasta" --lineage "$archive" --no-auto-download-db \
  -t 4 --db-dir "$cache" --genetic-code "$code" -o "$summary" --marker-out "$markers"
```

On macOS arm64 with Rust 1.100.1, warm each binary once per input, then run
four pairs in balanced order (v2 first, v3 first, v3 first, v2 first).
Summing per-input medians across 175,804 transcripts gave 8.85 → 8.94 s
wall time (+1.0%) and 11.67 → 12.30 s process CPU (+5.5%). Individual
wall-time changes ranged from −25% to +64%, so the small elapsed difference
is inconclusive. All repeats matched their binary's TSVs byte for byte.
V2 reproduced the frozen tables. For SRR32097004, selecting one transcript
per recovered marker gave the same 125 calls as scanning that subset alone.
