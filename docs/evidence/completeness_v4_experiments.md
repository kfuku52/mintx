# Transcript marker estimates on six development runs

V4 recovered six complete markers and all eight corresponding BUSCO transcript
IDs. Two missed duplicates became D. All other marker rows matched v3 apart
from the estimator label. Marker-level C precision went from 98.64% to
98.65%. Matching complete transcript IDs rose from 1,144 to 1,152, with
836 unmatched in both versions. These six runs cover just two lineages.
Performance on unseen samples remains unknown.

## Independent comparisons

Each trial used the same 175,804 transcripts and started from v3, which
reproduced the frozen marker tables byte for byte. BUSCO 6 transcriptome
reported 603 C (S + D) and 330 D in 732 run-marker pairs. MAE averages
absolute C percentage-point differences equally across runs. D counts are
shared/extra/missed. Added IDs are matching/unmatched complete transcript
IDs per run and marker after stripping BUSCO coordinate suffixes.
No variant lost a v3 complete call or ID.

| Scorer | C | Miss/extra | MAE | D | Added IDs | CPU s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| v3 | 588 | 23/8 | 2.062 | 320/11/10 | 0/0 | 18.37 |
| 1. Local seed placement | 589 | 22/8 | 1.918 | 320/11/10 | 1/0 | 18.33 |
| 2. One long insertion | 593 | 18/8 | 1.364 | 322/11/8 | 7/0 | 18.21 |
| 3. Ungapped short scan | 588 | 23/8 | 2.062 | 320/11/10 | 0/0 | 18.66 |
| **v4, 1 + 2** | **594** | **17/8** | **1.221** | **322/11/8** | **8/0** | 18.80 |
| Stored seed position only | 588 | 23/8 | 2.062 | 320/11/10 | 0/0 | 18.28 |
| Profile-wide sparse seed search | 589 | 22/8 | 1.918 | 320/11/10 | 1/0 | 24.98 |
| Two reprojected words | 589 | 22/8 | 1.918 | 321/11/9 | 3/20 | 20.42 |
| Short scan with one small gap | 590 | 21/8 | 1.775 | 322/11/8 | 5/20 | 18.60 |
| Insertion on all eligible candidates | 593 | 18/8 | 1.364 | 322/11/8 | 7/0 | 18.88 |
| Insertion requiring widening probes | 592 | 19/8 | 1.498 | 322/11/8 | 6/0 | 18.81 |
| 1 + probe-gated insertion + 3 | 593 | 18/8 | 1.354 | 322/11/8 | 7/0 | 19.20 |

**Placement.** For one six-residue seed on a profile longer than 64 columns,
search ±32 columns. Require positive seed endpoints, one bit per residue
on the seed and the same average across two positive flanks.
This candidate ranks last and still needs v3's ordered probes and a
complete alignment meeting the marker floor.
The recovered seed shifted one column. Checking only the stored column failed.
Keeping the original diagonal after checking local support gave identical
calls, so the evidence favors the context check. Searching the entire profile
cost more for the same gain.

**Insertion.** Retry only the winning partial with at least half the profile
paired, within a band of radius at most 384. One horizontal gap in the same
ORF can cost 224 + (length − 1) eighth-bits, cheaper from 30 residues.
Require 20 pairs per flank, ≥93% coverage, a higher score and the existing
complete and fragment thresholds. A broader retry before choosing an ORF
winner gave the same calls. Requiring the widening probes lost tx2108.

| Run | Newly complete markers and matching IDs |
| --- | --- |
| SRR14352896 | 9803017at2 tx70 (placement), 9809052at2 tx559 |
| SRR32097004 | 776280at2759 tx2108 |
| SRR32251897 | 9808348at2 tx36, tx9623 and 9809052at2 tx168, tx6957 |
| SRR9945457 | 4986044at2759 tx4901 |
| SRR12023559, SRR8306012 | No changes |

**Short profiles.** For shortlisted profiles of 20–64 columns, verify whole
peptide windows with a matching seed, ≥50% of maximum and one bit per residue
on each half. The missed 27-column profile needed a six-residue insertion.
Allowing one gap up to a quarter of profile length recovered 9805455at2 in
SRR14352896 (tx72, tx137) and SRR32251897 (tx8004, tx8485, tx10248), but
added 20 unmatched IDs with the same score in the latter. Reprojecting two
disjoint seeds across the profile recovered only the latter call with the
same excess. Both would overstate copy support.

## Reproduction and cost

Use relative paths to the full FASTAs and local eukaryota_odb12.2 (2026-05-13,
code 1) or bacteria_odb12 (2026-05-22, code 11) archive.

```sh
cargo build --offline --locked --release
mintx completeness -i "$fasta" --lineage "$archive" --genetic-code "$code" \
  --no-auto-download-db -t 4 --db-dir "$cache" -o "$summary" --marker-out "$calls"
```

On macOS arm64 with Rust 1.100.1, warm each binary per input, alternate
order and sum per-input medians. The table uses two passes with incremental
release builds, LTO off and 16 codegen units. Four paired runs with the
repository release profile gave v3 → v4 wall 8.18 → 8.37 s (+2.4%) and
process CPU 11.87 → 12.07 s (+1.7%). Elapsed ranges overlapped. All six
fresh v2 indices were byte-identical to those built by v3. V4 summaries and
marker tables matched across cold, warm and v3 caches and repeated runs.
