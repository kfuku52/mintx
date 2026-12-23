# Paired reads and terminal joins on the v3 default

**Keep the gates experimental.** Requiring one distinct fragment
kept 46 of 590 proposals and eight of 31 additional 90% matches.
Requiring two kept 16 proposals and just two additional matches.
Neither recovered another low-expression target by the independent
count. The extra read pass took a median 1.41 s per library. For
manual review the two-fragment subset is small and all 16 joins
have spanning catalogue hits. The evidence does not justify putting
either gate or the ungated joins into the assembler.

## Recovery and retention

The 15 libraries contain 15,761,789 read pairs. The denominator is
234,507 eligible library–transcript pairs, including 62,454 low.
Every comparison retains all 233,492 default records.

| Scored set | Outputs | Match 90 | Precision % | Recall % | F1 % | Match 95 | Low 90 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Default | 233,492 | 11,116 | 4.76076 | 4.74016 | 4.75044 | 4,760 | 233 |
| + nt | 234,082 | 11,147 | 4.76201 | 4.75338 | 4.75769 | 4,770 | 233 |
| + pe1 | 233,538 | 11,124 | 4.76325 | 4.74357 | 4.75339 | 4,763 | 233 |
| + pe2 | 233,508 | 11,118 | 4.76129 | 4.74101 | 4.75113 | 4,761 | 233 |

Compared with nt, pe1 retained 7.8% of extras, 25.8% of the 90%
gain and 30% of the 95% gain. Pe2 retained 2.7%, 6.5% and 10%,
respectively. These are differences in matching sizes. A maximum
matching can reassign targets. The figures do not establish that
the same isoforms were recovered. The highest pooled precision was
with pe1, the highest recall and F1 with nt.

| Mode | Plant extras | Plant gain 90 / 95 | Fly extras | Fly gain 90 / 95 | Libraries gaining 90 / 95 | F1 up / tied / down |
|---|---:|---:|---:|---:|---:|---:|
| nt | 497 | 25 / 5 | 93 | 6 / 5 | 10 / 5 | 8 / 0 / 7 |
| pe1 | 43 | 7 / 2 | 3 | 1 / 1 | 6 / 3 | 6 / 4 / 5 |
| pe2 | 15 | 2 / 1 | 1 | 0 / 0 | 2 / 1 | 2 / 9 / 4 |

Gains and F1 changes above are paired against default. No matching
count can decrease when adding queries. The median library gained
one 90% match from nt and zero from either gate. Low 90 never changed.
Against nt, each gate raised F1 in seven libraries and lowered it in
eight. Both pe2 gains came from plants, one each in SRR15294172
and SRR5262995. The latter alone supplied nine of 16 pe2 records.
In SRR27930027, nt gained three matches at both cutoffs. The sole
retained record had three distinct fragments and a spanning hit,
but neither gate gained a match.

### How much evidence survived?

Of 76 pairs passing all placement checks, 75 had distinct coordinates
within their join. One repeated coordinate in SRR5285482 was collapsed.
Of 590 proposals, 544 had zero, 30 had one and 16 had at least two
distinct fragments. Eleven libraries had any pe1 records and six
had any pe2. The four libraries without even one passing pair were
ERR16803549, ERR16804251, SRR4733601 and SRR12141748.

| Mode | Added | Overlap differences 0 / 1–2 / ≥3 | Query 90 | Span 90 | Conflict | Mutual 90 | Only old targets |
|---|---:|---:|---:|---:|---:|---:|---:|
| nt | 590 | 441 / 78 / 71 | 425 | 423 | 16 | 46 | 18 |
| pe1 | 46 | 42 / 3 / 1 | 40 | 40 | 1 | 8 | 0 |
| pe2 | 16 | 15 / 1 / 0 | 16 | 16 | 0 | 2 | 0 |

The spanning fraction rose from 71.7% to 87.0% to 100%, while pe1
discarded 383 spanning records and pe2 discarded 407. One conflict
warning persisted in SRR11214545 at pe1. A single pair can accompany
a suspect join. A spanning hit can also be a partial match to a
longer transcript. Neither warning counts nor absence of warnings
measure fusion rates. Exact deduplication still permits redundancy.

These subsets reuse the reads that generated the assemblies.
Distinct coordinates are a proxy for different fragments, without
molecular barcodes. A pair can bridge an unsequenced gap. Uniqueness
is relative to the assembled records, and absent paralogs or isoforms
can confound placement. Repeated sequence, short inserts, shallow
sampling, sequencing errors, trim positions and variants can all
remove genuine support. The fixed span cap is a heuristic across
libraries. No truth set distinguishes these effects from erroneous
joins. The choice of reference, secondary-hit cap and TPM estimates
also affect recovery. Results apply to this bounded pass and panel.

## Extra cost

These are medians across 15 library medians. The support process
reads base and nt FASTAs, builds the index, decompresses and validates
both FASTQs, places pairs and writes **both** subsets and counters.
The identical resource columns for pe1 and pe2 describe this one
shared process. Count it once in addition to nt.

| Process | Wall s | CPU s | Peak RSS MiB |
|---|---:|---:|---:|
| Four-thread assembler, historical branch measurements | 4.687 | 11.420 | 582.6 |
| Serial nt proposal | 0.288 | 0.268 | 65.1 |
| Serial support | 1.414 | 1.407 | 131.2 |
| Sum of nt and support times within each library | 1.697 | 1.683 | — |

Support cost more wall and CPU time than nt in all 15 libraries.
Median within-library ratios of support to nt were 5.53× wall,
5.53× CPU and 2.14× peak RSS. Wall ratios ranged from 2.37× to
22.23×. Even SRR12141748 with only six proposed joins required a
full pass over 951,813 pairs. Separate process peaks do not add.
Historical assembly figures give scale only.

| Library | Process | Wall s | CPU s | Peak RSS MiB |
|---|---|---:|---:|---:|
| SRR22878494 | nt | 0.399 (0.393–0.404) | 0.391 (0.388–0.392) | 96.9 (96.7–97.4) |
| SRR22878494 | support | 0.947 (0.892–0.958) | 0.896 (0.882–0.918) | 98.6 (97.8–99.4) |
| SRR27930027 | nt | 0.425 (0.417–0.429) | 0.399 (0.394–0.400) | 115.9 (114.7–117.2) |
| SRR27930027 | support | 1.888 (1.810–1.954) | 1.766 (1.750–1.823) | 162.9 (162.6–163.1) |

Cells show medians and ranges over four measured rounds. The other
13 libraries had one measured round. On one machine each library
received one full warm-up of nt then support. Run nt first for even
sums of zero-based panel and round indices, support first otherwise,
using the previous identical nt bytes. The TSV keeps individual
measurements in round order. Time from launch to `wait4`, with child
user + system CPU and Darwin peak RSS in bytes divided by 2²⁰. Exclude
compilation, assembly, hashing, mapping and scoring. Run serially
without waiting for idle load, suppressing background work or removing
outliers. Support wall ranges spanned 6.9% and 7.6% of their medians.
Cache state, other activity and single measurements limit precision.
These results do not predict an exact end-to-end slowdown.

## Fixed comparison

Use the 11 *Arabidopsis thaliana* and four *Drosophila melanogaster*
paired subsets from the [ORF comparison](v3_orf_default_comparison.md).
The supplied outer-link candidate predates adoption. Its explicit
`--orf-branches` with no extension produces the [verified default
FASTA](v3_orf_branch_default.md) for these libraries. The baseline is
the historical **branch** row.

1. Preserve all base records. Run the [frozen terminal join
   pass](../bench/protein_syncmer_pilot.rs) in `nt` mode. Its nucleotide
   syncmers propose oriented ends with a 90–180 nt overlap and ≥45 nt
   on each side. It checks nucleotide agreement, excludes competing
   ends and deduplicates sequences. The left parent supplies the shared
   interval. There is no translated seeding or further ORF call.
2. Fix the support rule before scoring. For each proposed sequence
   index inward-facing 31-mers wholly outside that interval, close
   enough to span it in ≤600 nt. Require ≥3 occurrences apiece of
   ≥3 different bases in each word. Count the word on both strands at
   **all positions**. Require exactly one occurrence in the complete
   base and exactly one in the complete unfiltered extra set, even
   when the other copies would be outside the span window. A compact
   lookup filter skips absent keys. Membership uses exact packed DNA.
3. Stream both actual FASTQs in lockstep. Require one mate's first
   31 bases on the left flank in forward orientation and the other's
   on the right flank in reverse orientation of the **same join**.
   Either mate can be left. Both complete reads must match the
   proposal exactly, without clipping, gaps or Ns. The inferred outer
   span must cover each read and be ≤600 nt. The two anchors imply
   a minimum span of overlap + 62 nt. Reads may overlap each other.
4. Collapse all observations of the same left start and exclusive
   right end per join, including swapped mates and different read
   lengths. Retain a proposal with ≥1 such coordinate pair for
   `pe1`, ≥2 for `pe2`. Emit both ordered subsets in one pass.
   Neither selection nor proposal uses an alignment to a reference,
   Salmon, mapping quality or a threshold learned from panel results.

The standalone filter reads four-line ACGTN FASTQ, plain or gzip.
It checks nonempty inputs, equal record counts, nonempty unique
spot IDs, sequence and quality lengths, printable qualities, separator
and optional repeated header, and read errors. The first header field
must agree after removing mate suffixes. It checks /1 and /2, instrument
name suffixes and Illumina mate markers when present. IDs are retained
in memory to reject reuse. Read quality values do not weight evidence.

## Scoring and verification

The [runner](../bench/paired_end_rescue.py) uses only the 15 explicit
input triples in `bench/orf_default_comparison.py`. It checks the
compressed R1 + compressed R2 + quantification digest, binary, minimap2,
reference, frozen nucleotide source and stage-one TSV hashes. For each
base it checks depth, settings, record count, unique IDs, appended paths,
zero extensions and full FASTA SHA-256 before and after the two passes.
It independently reconstructs every proposal from its parents, checks
the synchronized pair count and verifies both emitted subsets byte for
byte against per-join support. Warm-up and timed runs must reproduce
the same output and counter digests.

Index each species once with minimap2 2.30-r1287. Map the base and
actual nonempty extras separately. Their query IDs are disjoint.
For each mode append its hits to the base hits and recompute maximum
one-to-one query–target matching. Cross-check with integer thresholds
on the corresponding subset of the unfiltered hit graph. Include
secondary hits and both strands. Require ≥100 alignment columns,
≥95% identity and a single alignment covering ≥90% of both sequences
(≥95% for `match95`). Use existing Salmon TPM ≥1 as the eligible set.
Rematch independently at 90% for 1 ≤ TPM < 5 (`low90`). Check the
three base scores and expression group sizes against the frozen rows.

The [TSV](evidence/v3_paired_end_rescue.tsv) gives counts for base plus
each set of extras. `base90`, `base95` and `base_low90` give the baseline.
For M matches at 90%, O total outputs and E eligible references, precision
is M/O, recall M/E and F1 2M/(O+E). The TSV gives fractions. Pool counts
across libraries before computing panel percentages. `added_sha256`
covers only the emitted extra FASTA bytes with headers and newlines.
`anchors` counts unique eligible prefix words over all proposals.
`raw_pairs` and `fragments` sum accepted pairs before and after coordinate
collapse over **retained** joins. `mm0`, `mm1_2` and `mm3plus` partition
those joins by parent overlap differences.

The [previous audit](v3_protein_syncmer_pilot.md) also counts extras
with ≥90% query coverage anywhere in the catalogue (`extra_q90`) under
the same identity and block filters. `span90` requires such an alignment
to reach ≥30 nt beyond **both** ends of the overlap. `conflict` flags
unspanned joins whose two parents each have query-90 hits but to
disjoint transcript sets. `extra_bi90` counts extras with any mutual
eligible 90% edge before matching. `old_only90` counts those whose
edges all lead to targets already covered by base edges. Such records
can still resolve competition in the matching.

## Checks and reproduction

All 15 branch hashes, counts and scores agreed. All 30 warm-ups
and 42 timed processes reproduced their respective output and
counter hashes. The SRR22878494 single-sample CLI also reproduced
all three rows on every non-resource field, including with `--check`.
Five Rust and 36 Python tests passed, including seven new Python
tests. They cover both mate orders, reverse parents, span boundaries,
same-flank, ambiguous, repeated, unrelated and wrong-orientation
reads, coordinate duplicates, malformed or unmatched records,
truncated gzip, output order, thresholds and evidence accounting.
Rust formatting passed.

Temporary storage held at most two indexes and one library at a
time. The largest logged estimate was 363.2 MiB, summing files and
reported fragment spill. On SRR12141748 the assembler reported
insufficient disk space for fragment scratch and kept fragments in
memory. This occurred outside the timing window. Its 3,785 records
matched the frozen SHA-256 and scores. Temporary data were removed.
Product defaults and all stage 1–3 files are unchanged.

Run from the checkout root with the supplied work tree on arm64 macOS
27.0.1, rustc 1.94.0, Python 3.14.7 and system zlib. No Cargo or package
installation is needed. The runner builds both programs with rustc in
temporary storage. Progress goes to stderr. Omit `--check` for a fresh
measurement. With it, every column except timing, RSS and their run
lists must agree with the saved rows.

```sh
set -eu
export PATH="$HOME/miniforge3/envs/biased-coin-rust-arm64/bin:$PATH"
py="$HOME/miniforge3-arm64/bin/python3"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
rustfmt --edition 2021 --check bench/paired_end_rescue.rs
rustc --edition=2021 -O --test bench/paired_end_rescue.rs -o "$tmp/test"
"$tmp/test"
"$py" -BS -m unittest bench.test_paired_end_rescue bench.test_protein_syncmer_pilot \
  bench.test_orf_default_comparison bench.test_low_expression_paths bench.test_one_to_one_recovery
"$py" -BS bench/paired_end_rescue.py --sample SRR22878494
"$py" -BS bench/paired_end_rescue.py --check docs/evidence/v3_paired_end_rescue.tsv > "$tmp/panel.tsv"
```

Equivalent component commands for one library use R1, R2 and its species'
REF from the frozen path table, with fresh output paths. The support
binary refuses to overwrite files. Its stdout reports input pairs and
anchor count, then each proposal ID, accepted pairs and distinct spans
by outer coordinates. The last loop shows the mapping step.

```sh
rustc --edition=2021 -O bench/protein_syncmer_pilot.rs -o "$tmp/nt"
rustc --edition=2021 -O bench/paired_end_rescue.rs -o "$tmp/support"
work/outer-20261223/candidate assemble -1 "$R1" -2 "$R2" -t 4 --orf-branches \
  -o "$tmp/base.fa" --report "$tmp/report" --scratch-dir "$tmp"
"$tmp/nt" nt "$tmp/base.fa" "$tmp/nt.fa"
"$tmp/support" "$tmp/base.fa" "$tmp/nt.fa" "$R1" "$R2" "$tmp/pe1.fa" "$tmp/pe2.fa"
mm=work/v2-fuzzy-gap-ab/tools/minimap2-2.30/minimap2
"$mm" -t 4 -x asm5 -d "$tmp/ref.mmi" "$REF"
for mode in base nt pe1 pe2
do
  if test -s "$tmp/$mode.fa"
  then
    "$mm" -t 4 -x asm5 -c --secondary=yes -N 20 "$tmp/ref.mmi" "$tmp/$mode.fa" > "$tmp/$mode.paf"
  fi
done
```

## Changed paths

- `bench/paired_end_rescue.rs`
- `bench/paired_end_rescue.py`
- `bench/test_paired_end_rescue.py`
- `docs/v3_paired_end_rescue.md`
- `docs/evidence/v3_paired_end_rescue.tsv`
