# Do translated terminal syncmers recover more plant and fly transcripts?

**Keep this translated rescue pass experimental.** Across 15 bulk
libraries it gained one 90% match in one plant library and cost one
in another. It changed no 95% or low-expression count. It left 23 more
records to evaluate and roughly doubled the time of the serial rescue
pass. The nucleotide control alone accounts for the entire pooled
recovery improvement over the frozen assemblies. Even that control
needs independent evidence that the joined ends belong together.
No product code or defaults changed.

## Recovery on the supplied libraries

All three rows use the same 234,507 expressed library–transcript pairs,
including 62,454 low-expression pairs. **Protein includes nt seeding.**
The last two rows score the originals plus the respective extra FASTA.

| Input to scoring | Outputs | Match 90 | Precision % | Recall % | F1 % | Match 95 | Low 90 |
|---|---:|---:|---:|---:|---:|---:|---:|
| ORF-both base | 233,481 | 11,131 | 4.76741 | 4.74655 | 4.75696 | 4,764 | 233 |
| Base + nt | 234,071 | 11,163 | 4.76907 | 4.76020 | 4.76463 | 4,774 | 234 |
| Base + protein | 234,094 | 11,163 | 4.76860 | 4.76020 | 4.76439 | 4,774 | 234 |

The nucleotide pass gained 32 matches at 90%, ten at 95% and one low
match against base. Its 90% F1 improved in nine libraries and fell in
six. Adding translation lowered pooled F1 by 0.00023 percentage points
relative to nt. F1 rose in two libraries, tied in four and fell in nine.
The median paired change in each matching count was zero. The low
gain over base came from SRR11214545 in both arms.

| Species | Libraries | Base 90 / 95 / low | Either pass 90 / 95 / low | Extras nt → protein | Unique / lost | F1 % nt → protein |
|---|---:|---:|---:|---:|---:|---:|
| *Arabidopsis thaliana* | 11 | 6,646 / 2,017 / 103 | 6,672 / 2,022 / 104 | 497 → 518 | 40 / 19 | 3.70592 → 3.70570 |
| *Drosophila melanogaster* | 4 | 4,485 / 2,747 / 130 | 4,491 / 2,752 / 130 | 93 → 95 | 2 / 0 | 8.27796 → 8.27781 |

### What changed when translated seeds were allowed?

| Step | nt | protein |
|---|---:|---:|
| Candidate placements | 3,425 | 5,165 |
| Pass nucleotide checks | 2,321 | 2,544 |
| Of those, nonidentical overlaps | 1,069 | 1,292 |
| Rejected for competing ends | 1,722 | 1,923 |
| Rejected as exact sequence duplicates | 9 | 8 |
| Emitted records | 590 | 613 |

Peptide anchors proposed 4,968 placements, 3,228 also found by nt.
Of the other 1,740, only 223 passed the nucleotide checks. All 223
had mismatches. After resolving competing ends and deduplicating,
571 extra sequences were common to both passes. Protein contributed
**42 unique sequences** across 12 libraries and displaced **19 nt
sequences** across eight. The same number of extras need not mean
the same sequences. SRR5285888 exchanged two for two.

| Emitted set | Exact | 1–2 mismatches | ≥3 mismatches | Query 90 | Spanning 90 | Mutual 90 |
|---|---:|---:|---:|---:|---:|---:|
| nt | 442 | 77 | 71 | 425 | 423 | 47 |
| protein | 431 | 73 | 109 | 431 | 429 | 47 |
| Protein-unique subset | 0 | 0 | 42 | 22 | 22 | 1 |

The observed overlap differences totaled 537/82,888 nt (0.65%) for
nt and 792/85,145 (0.93%) for protein. They could reflect assembly
errors, alleles, isoforms or related genes. These are differences
between assembled ends. No coding frame, synonymy or biological
variant was established for the real records.

* **Query 90** (`extra_q90`) counts extras with ≥90% query coverage
  on any catalogue transcript under the identity and block filters.
  **Spanning 90** (`span90`) additionally requires a single such
  alignment extending ≥30 nt beyond both sides of the overlap.
  Only 22 of 42 unique sequences met this check.
* **Mutual 90** (`extra_bi90`) counts extras with an eligible 90% edge
  before matching. Of the 47 in each mode, 18 hit only targets already
  covered by base (`old_only90`). Such queries can still resolve
  competition. Exact deduplication leaves possible redundant isoforms.
* A warning for possible fusions (`conflict`) counts extras without a
  spanning hit whose two parents each have query-90 hits to disjoint
  catalogue transcript sets. There were 16 in nt and 23 in protein.
  Alternative isoforms can also cause this pattern. Neither a missing
  alignment nor this warning proves a chimera.

### The two discordant libraries

Only one of the 42 protein-unique records added a match over the shared
set. The 19 nt-only records also supplied one. In each case, aligning
the complete concatenated FASTA independently reproduced all three
scores for each mode. The indicated target had no eligible 90% edge
in the other mode, and excluding the indicated query reduced the
winning matching by one.

| Library | nt → protein 90 | Decisive extra | Overlap | Target | Query / target span | MAPQ |
|---|---:|---|---|---|---|---:|
| SRR11214545 | 1,281 → 1,282 | protein `pilot_20369_34348_99` | 6 differences in 99 nt | AT1G48900.1 | 1,746/1,750 · 1,746/1,936 | 60 |
| DRR016127 | 665 → 664 | nt `pilot_20196_27114_170` | 170 nt exact | AT1G06640.3 | 1,156/1,157 · 1,155/1,272 | 0 |

Both clear 90% target coverage narrowly and fail 95%. The second
alignment has uncertain placement. The scoring protocol includes it.
Neither result establishes a validated new isoform.

### Limits of the decision

Do not integrate this pass into mintx on this evidence. These reused
500,000–1,570,385-pair subsets cover two species. The results apply
to a single bounded, ungapped pass on an ORF-enabled background.
They cannot predict effects inside the graph, on the unflagged
assembler, at greater depth or in deliberately divergent material.
Translation also increases seed density. A peptide-only candidate
could be found by a different nucleotide sampler. The pilot measures
the increment over this fixed control.

No fragment or long-read evidence confirms the joins. Input order
chooses the overlap donor, which can create a mosaic sequence.
The reference catalogue, the secondary-hit cap and Salmon estimates
can all change the apparent gain. Any follow-up should test both
arms on independent material with read support across both unique
flanks and truth for alternative isoforms and fusions.

## Cost of the separate process

These are medians of the 15 library medians. The paired row takes
the median of within-library differences. The frozen four-thread
assembler measurements are shown for scale. They were recorded
in stage one and were never retimed here.

| Process | Wall s | CPU s | Peak RSS MiB |
|---|---:|---:|---:|
| ORF-both assembler, previous run | 4.684 | 11.489 | 643.2 |
| nt postpass | 0.260 | 0.257 | 65.2 |
| protein postpass | 0.538 | 0.533 | 92.3 |
| Paired protein minus nt | +0.277 | +0.275 | +27.6 |

In all 60 paired rounds protein used more wall time, CPU and peak
RSS. Median within-library ratios were 2.08×, 2.09× and 1.43×,
respectively. Protein wall times were 12.8% of the frozen assembly
times at the median of paired ratios (0.7–52.9%). On SRR22878494,
even the 500k-pair input produced 21,676 records to scan. Peak RSS
is for the postpass alone. Serial process peaks do not sum.

| Library | Pass | Wall s | CPU s | Peak RSS MiB |
|---|---|---:|---:|---:|
| SRR22878494 | nt | 0.380 (0.377–0.394) | 0.376 (0.373–0.384) | 96.3 (96.3–96.5) |
| SRR22878494 | protein | 0.785 (0.782–0.797) | 0.780 (0.777–0.791) | 136.4 (135.2–137.5) |
| SRR27930027 | nt | 0.380 (0.379–0.382) | 0.377 (0.375–0.378) | 115.9 (114.8–116.0) |
| SRR27930027 | protein | 0.704 (0.701–0.710) | 0.701 (0.697–0.706) | 148.9 (147.9–149.9) |

Each cell gives the median and range of four runs. On one arm64 Mac
(macOS 27.0.1, Apple M2 Max per stage one), each mode received one
warm-up per library, then four measured rounds. Run nt first when
the sum of library and round indices is even, protein first otherwise.
Both indices start at zero, with −1 for warm-up. The TSV preserves individual
measurements in round order. All 30 warm-ups and 120 measured passes
agreed within library and mode on counts and exact output bytes by SHA-256.

Wall time runs from process launch to `wait4`, including reading the
base FASTA and writing extras and counters. CPU is child user plus
system. Darwin peak RSS is bytes divided by 2²⁰. Assembly, hashing,
indexing, mapping and scoring ran outside the timer. No overlapping
benchmark jobs, idle-load filter or outlier removal. Background load
was left alone. Median within-library wall range divided by median
was 2.1% for nt and 1.8% for protein, reaching 15.4% for protein on
SRR5304369. The direction of the cost is clear here. A precise
end-to-end slowdown on another workload cannot be inferred.

## Fixed experiment

The question is the marginal value of **amino-acid seeds** for ordinary
bulk mRNA assemblies. Both arms start with the identical post-outer-link
mintx v3 assembly using `--extend-orfs --orf-branches`. The
[stage-one measurements](v3_orf_default_comparison.md) remain frozen.
Those ORF flags are a controlled background here. The
[standalone Rust pass](../bench/protein_syncmer_pilot.rs) sees only the
assembled DNA. It never calls an ORF, checks for initiation, reads a
reference, or uses abundance or read information.

### Rule fixed before library evaluation

The Rust source used for all measurements had SHA-256
`890d054057b4a8bbe536baa6d81859d15209a9b2dda8ecfeb8417b2008b4a246`.

1. Use both orientations of each unambiguous record at least 135 nt
   long. Index at most 180 nt at either end, reserving 45 nt outside.
   Skip whole records containing ambiguous IUPAC bases.
2. In **nt**, find closed nucleotide syncmers with k = 27, s = 15.
   In **protein**, take the union of those candidates with candidates
   from closed amino-acid syncmers with k = 9, s = 3. Translate each end
   in all three frames in each orientation using the standard code.
   Stop codons split a frame. Neither a peptide word nor a pair of
   peptide anchors may cross a stop. Both seed types span 27 nt.
3. Pack words exactly. Rank each internal s-mer by multiplication by
   `0x9e3779b97f4a7c15` modulo 2⁶⁴. Select the word if either boundary
   attains the minimum. Discard keys with more than 16 indexed
   occurrences in their channel and ignore keys repeated within an
   oriented end. Require two nonoverlapping anchors in one channel
   on one suffix-to-prefix diagonal between distinct records. Peptide
   anchors must agree in phase. Collapse reverse-equivalent placements.
4. In either mode verify an ungapped 90–180 nt overlap with ≥92%
   nucleotide identity, ≤2 mismatches in each terminal 15 nt and
   ≥45 nt contributed outside the overlap by **each** parent. In
   each overlap copy at least three bases must each account for ≥10%.
   Reject all placements competing for either physical end, including
   different lengths. This uniqueness is among verified seeded placements.
5. Orient the earlier input record as the left parent and retain its
   entire overlap. Append the remaining right tail. Never chain joins.
   Suppress whole-sequence duplicates of base or earlier extras on
   either strand. Keep all base records. The output contains only
   extras, ordered by parent and length. In `pilot_A_B_N`, A and B
   encode twice the zero-based input index plus one for reverse.
   N is the overlap length. `via=aa` denotes a placement absent from the
   nucleotide candidate set. A shared placement carries `via=nt`.

### Synthetic checks

A deterministic 120 nt overlap encodes the same 40 residues after
eight synonymous substitutions spaced 15 nt apart. No exact shared
27-mer anchors it. The nt pass proposes nothing. The protein pass
recovers the designed 271 nt join with the expected bases in all
four input orientations despite the differences. Swapping parent order
also swaps the overlap donor. Changing every second codon instead
(20 substitutions) still gives a peptide candidate but fails nucleotide
verification. An exact overlap joins in both modes. Unrelated sequences,
a fork with two compatible partners and a reverse-complement duplicate
give no output. A translated competitor can also veto an nt join.
These tests demonstrate a mechanism. The substitutions are engineered
and provide no estimate of their frequency in these libraries.

## Measurement and checks

The [runner](../bench/protein_syncmer_pilot.py) uses stage one's explicit
15 input triples, verifies the digest of each and checks the release
binary, reference, minimap2 and saved score files. It regenerates only
the `both` FASTAs at four threads. It checks base bytes against the
[frozen TSV](evidence/v3_orf_default_comparison.tsv) and
[outer-link JSON](evidence/v3_orf_outer_links_2026-12-23.json), and
checks counts, depth, distinct IDs, Salmon groups and base matching.
After the postpasses it checks the unchanged base hash and independently
rebuilds each emitted join from its parents, including orientation,
mismatch, complexity, end reuse and duplicate checks.

Build one asm5 index per species. Map each base once and its actual
extras separately to the same index. Concatenate PAFs for disjoint
query IDs and recompute maximum one-to-one matching from scratch
for each combination. Check the results again with integer thresholds
and unioned query graphs. Include secondary hits on either strand.
Each edge requires a single block ≥100 columns, ≥95% identity and
both query and target span ≥90% (≥95% for `match95`). Use the original
Salmon TPM ≥1 targets. Independently rematch at 90% on 1 ≤ TPM < 5
for `low90`. Precision = M/O, recall = M/E and F1 = 2M/(O+E) for
90% matches M, total records O and eligible references E. TSV metrics
are fractions. Pool library counts before computing panel ratios.

In the [30-row TSV](evidence/v3_protein_syncmer_pilot.tsv),
`candidates` counts distinct placements before nucleotide verification.
`aa_candidates` includes shared placements. `aa_only`, `aa_verified`
and `aa_added` follow translated-only placements through filtering.
`variable_verified` counts all verified placements with nonidentical
overlaps. `nt_capped` and `aa_capped` count discarded high-frequency
keys. `ambiguous` counts vetoed placements. `duplicates` counts
subsequent exact duplicate rejections. The three `mm` bins partition
emitted joins by mismatch count. `mm_bp` and `overlap_bp` are their
total mismatches and aligned bases. `protein_unique` and `lost_nt`
compare actual sequence sets up to reverse complement. The `unique_`
scores count matches gained by adding protein-unique sequences to
base plus the shared extras. Comparing with the full nt run also
accounts for displaced nt extras.

The runner keeps two temporary indexes and one library at a time.
The largest logged scratch estimate was 372.2 MiB, summing the
indexes, working files and reported fragment spill. Disk use was
estimated once per library. All raw files are temporary.

## Reproduction

From the project root on the supplied arm64 machine with the original
`work/` tree, use Python 3.14.7, rustc 1.94.0, the supplied mintx
0.3.11 candidate and minimap2 2.30-r1287. The stage-one imports
require Python ≥3.10 for `itertools.pairwise`. The system Python 3.9
fails that import. No Cargo build, package installation or download
is needed. Run serially. The last command
writes the rerun to a temporary file and checks **every** non-resource
field against the saved rows, including both hashes. `added_sha256`
covers just the extra FASTA bytes, including headers and newlines.

```sh
set -eu
rustc="$HOME/miniforge3/envs/biased-coin-rust-arm64/bin/rustc"
py="$HOME/miniforge3-arm64/bin/python3"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"$rustc" --edition=2021 -O bench/protein_syncmer_pilot.rs -o "$tmp/pilot"
"$rustc" --edition=2021 -O --test bench/protein_syncmer_pilot.rs -o "$tmp/test"
"$tmp/test"
"$py" -BS -m unittest bench.test_protein_syncmer_pilot bench.test_orf_default_comparison \
  bench.test_low_expression_paths bench.test_one_to_one_recovery
"$py" -BS bench/protein_syncmer_pilot.py "$tmp/pilot" \
  --check docs/evidence/v3_protein_syncmer_pilot.tsv > "$tmp/rerun.tsv"
```

To generate a fresh TSV omit `--check` and its argument. The individual
steps below use the paths selected by the runner. Map each of the three
FASTA files in turn as `$query`.

```sh
work/outer-20261223/candidate assemble -1 "$R1" -2 "$R2" -t 4 \
  --extend-orfs --orf-branches -o "$tmp/base.fa" --report "$tmp/report" --scratch-dir "$tmp"
"$tmp/pilot" nt "$tmp/base.fa" "$tmp/nt.fa"
"$tmp/pilot" protein "$tmp/base.fa" "$tmp/protein.fa"
mm=work/v2-fuzzy-gap-ab/tools/minimap2-2.30/minimap2
"$mm" -t 4 -x asm5 -d "$index" "$reference"
"$mm" -t 4 -x asm5 -c --secondary=yes -N 20 "$index" "$query" > "$paf"
```

For the independent checks on SRR11214545 and DRR016127, repeat the
following for each input with its original `$quant` and plant index.
The first command after mapping reports the two overall matching
sizes. The second reports the independent low count as `low_one`.
To check the decisive query, omit its PAF rows and recompute.

```sh
for mode in nt protein
do
  cat "$tmp/base.fa" "$tmp/$mode.fa" > "$tmp/combined.fa"
  "$mm" -t 4 -x asm5 -c --secondary=yes -N 20 "$index" "$tmp/combined.fa" > "$paf"
  "$py" -BS bench/one_to_one_recovery.py --paf "$paf" --salmon-quant "$quant"
  "$py" -BS bench/low_expression_paths.py --paf "$paf" --salmon-quant "$quant"
done
```
