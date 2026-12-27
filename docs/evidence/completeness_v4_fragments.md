# Fragments in the unreleased v4 estimate

The comparisons, controls, test count and timings through
[Equivalence and cost](#equivalence-and-cost) predate the
[fallback tie fix](#fallback-ties).

**Four M calls became F on the BUSCO transcript.** The other 728 marker
rows matched b181da00 byte for byte, including 265 S and 335 D. On six
runs (175,804 transcripts), missed BUSCO fragments fell from 17 to 13.
Four BUSCO M markers still scored F. MinTx reported 55 → 59 F markers
and 73 → 77 F IDs. Exact BUSCO F ID matches rose from 47 to 51, leaving
26 unmatched in both builds. Only SRR8306012 5005217at2759 scored F in
both tools without a shared ID (tx13042 versus tx18772 and tx23111).

## Where the calls diverged

Match IDs within run and marker after removing BUSCO coordinates. For all
23 IDs below, a temporary probe aligned the expected profile without seeds
or band limits on both strands. The best stop-free peptide and overlapping
codon scores and pair counts agreed. All cleared 20 pairs and 28 bits.
Votes are the largest cluster of exact six-residue words on that peptide.
The last columns give bits above the native marker floor (110% of the
published cutoff) and above 18% of the profile maximum, both rounded up
to eighth-bits. Marker suffixes are at2759 except for 9804933at2.

| SRR | Marker | BUSCO F called M | Votes | Pairs | Bits | Δ floor | Δ 18% |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 14352896 | 9804933 | **tx4025** | 20 | 146 | 193 | +102.125 | −5.875 |
| 32097004 | 4977863 | tx509 | 7 | 198 | 109.75 | +15 | +2.125 |
| 32097004 | 5003205 | tx31173 | 5 | 690 | 447.125 | +195.375 | +55.625 |
| 32097004 | 5011777 | tx2022 | 2 | 232 | 191.375 | +126.625 | −40.625 |
| 32097004 | 5014007 | tx26257 | 6 | 395 | 193.625 | +34.5 | +5.375 |
| 32097004 | 5015742 | tx239 | 3 | 280 | 178.125 | −111.375 | +24.5 |
| 8306012 | 4843240 | tx291 | 0 | 146 | 68.5 | +12.125 | −43.375 |
| 8306012 | 4888252 | **tx3893** | 15 | 237 | 279.5 | +125.5 | −21.5 |
| 8306012 | 4900375 | tx16380 | 0 | 40 | 44.375 | +22.25 | −14.125 |
| 8306012 | 4970538 | tx12824 | 2 | 109 | 97.375 | +34.125 | −227.375 |
| 8306012 | 4977163 | tx9806 | 1 | 112 | 109.875 | +60.25 | +60.375 |
| 8306012 | 4983000 | tx1269 | 2 | 233 | 117.125 | −57.875 | −47.75 |
| 8306012 | 5011777 | **tx13970** | 12 | 106 | 177.75 | +113 | −54.25 |
| 8306012 | 727964 | tx8258 | 5 | 38 | 34.5 | +22.5 | −69.25 |
| 9945457 | 4843240 | tx7298 | 3 | 149 | 126.875 | +70.5 | +15 |
| 9945457 | 5003205 | **tx1645** | 23 | 331 | 373.125 | +121.375 | −18.375 |
| 9945457 | 5011777 | tx3880 | 6 | 315 | 186.625 | +121.875 | −45.375 |

Of five misses clearing both scores, tx9806 had only one vote. The
original bands scored 17, 268.125, 187.375 and 12.375 bits on tx509,
tx31173, tx26257 and tx7298 respectively. No wider search was added.

| SRR | Marker | BUSCO M called F | Votes | Pairs | Bits | Δ floor | Δ 18% |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 32097004 | 5006412 | tx27650, tx31918, tx5624 | 5 | 137 | 118.625 | +14 | +57.625 |
| 8306012 | 5004391 | tx7912 | 37 | 270 | 381.375 | +110.25 | +74.75 |
| 8306012 | 5005215 | tx18713 | 19 | 176 | 287.75 | +156.625 | +165 |
| 8306012 | 530740 | tx19383 | 29 | 80 | 155.25 | +122 | +49 |

The three tied IDs encode 570-residue peptides differing by at most one
residue. The other three score at least 110 bits above their marker floors.
BUSCO absence alone gave no reason to discard these hits.

## Trials and choice

We screened rejected alignments on transcripts without hits. Requiring
≥10 clustered votes, one bit per pair and the marker floor admitted the
four bold IDs. It also admitted tx5783 and tx9632 instead of tx31173, and
tx7926 alongside tx1645 before copy filtering. These three cleared the floor
by 28.25, 0.875 and 22.25 bits. Two shuffled controls with an intact motif
also qualified.

The fallback adds three safeguards. The open reading frame (ORF) must
be unambiguous and too short to complete the profile. The score must be
within 56 bits of the 18% gate and ≥56 bits above the marker floor.
Each ORF third must supply ≥28 bits after subtracting the best scores
outside it in the same band. The weakest thirds scored 57.125, 66.875,
35.625 and 64.625 bits in table order. Only one path supplies score and
coverage. Its fragment can be retained only if ordinary hits and rescues
leave the entire transcript empty.

All 2,073 complete and 439 fragment hits before copy filtering were
unchanged. Nine fragments were added, all matching unrestricted scores and
pair counts. Five were hidden by stronger calls and could surface in
subsets (SRR12023559 tx25242, SRR14352896 tx5388, tx7567 and tx13146,
SRR8306012 tx10868). They lack independent BUSCO ID confirmation.

## Controls and reproduction

Use `work/completeness-v4-3d632e72/dev/*.{fa,busco}` and the sibling
`sparse-scores` summaries and marker reports. The unchanged release reproduced
all 12 reference files byte for byte. Use each summary's genetic code
(1 or 11) and dated archive in `work/panel-add-20261226/db`.

```sh
export CARGO_TARGET_DIR="$tmp/target"
cargo build --locked --offline --release
"$CARGO_TARGET_DIR/release/mintx" completeness -i "$fa" --lineage "$archive" \
  --db-dir "$tmp/db" --no-auto-download-db --genetic-code "$code" \
  -t 4 -o "$summary" --marker-out "$markers"
cargo fmt --all -- --check
cargo test --locked --offline --workspace --all-targets
```

Compare hits before copy filtering on 665 real ORFs (longest on one
shared ID per complete marker, best on 65 BUSCO F and six extra F IDs).
With codon shuffling seeded at 20261227, 2,660 whole shuffles stayed empty.
No new hits on 1,330 shuffles preserving an 18-residue island, 1,330
shuffled-tail controls or 2,660 stop, ambiguity, split and short controls.
Unpadded quarter and half prefixes gained eight and two F hits, all on
the source marker. All four recovered ORFs also worked in reverse
complement. A further 412 controls on those ORFs (seed 1901) included
whole and single-third shuffles, padding, stops, ambiguity and truncation.
Two padded hits persisted and none were added. These are development
controls on two lineages, with no holdout.

## Equivalence and cost

Both builds agreed byte for byte between one and four threads. Fresh v2
indexes matched across builds. For `--representatives`, take every 50th
record starting with the first, all baseline and BUSCO F IDs, and the
last reported ID per baseline D. Scanning those 3,883 transcripts alone
reproduced all 732 subset rows, including 265 S, 77 D and the same four
fragment gains. Replay with `--representative-selection marker-aware`
on consecutive groups of eight (first ID as anchor) made the same 368
switches. All six maps and selected FASTAs matched byte for byte.
Formatting, the offline release build and 670 tests passed.

On macOS arm64, Rust 1.100.1, warm both releases on all inputs. With the
same cached indexes and four threads, pair the builds per input, baseline
first on pass one and second on pass two. All 48 timed files matched
their build's reference. Summing per-input medians gave **13.48 → 13.74 s
CPU (+1.9%)** and **63.35 → 67.70 s elapsed (+6.9%)**. The largest median
peak RSS was **37.62 → 37.20 MiB**. The fallback repeats the alignment on
eligible misses. Host load varied widely (7.69–18.16 s for the unchanged
SRR12023559 alone), so two passes cannot resolve a small slowdown.

## Fallback ties

The fallback can add one F only when ordinary hits and rescues leave the
transcript empty. Compare eligible scores in exact eighth-bits across all
ORFs on both strands. If different markers share the highest score, emit
no fallback, regardless of paired length. Repeats and weaker scores leave
the tie in place. A strictly higher score replaces the tie and can itself
be tied. For equal scores on the same marker, keep the single hit with the
most paired columns and its corresponding coverage. Reset the fallback
after every transcript, even when an ordinary hit survives.

The `short_orf` tests in `tests/cli_completeness.rs` use synthetic profiles.
Eight permutations of the same 46 residues each score 199.875 bits on their
own marker. Before the fix, all 28 opposite-strand pairs joined by `TAATTA`
switched markers on reverse complementation. Both orientations now give
no hit. Further cases cover repeated support for either marker, weaker and
stronger later ORFs, a new tie at the higher score, and equal scores with
46 and 48 pairs in both orders. One worker scans successive transcripts to
check that the tie clears and an ordinary fragment remains unchanged.

```sh
cargo test --locked --offline --test cli_completeness short_orf
```
