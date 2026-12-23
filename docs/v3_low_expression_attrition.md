# Where low-expression sequence disappears in the current MinTx v3 default

**The exact screen suggests a pruning exception.** See the
[coverage audit](v3_low_expression_coverage.md) for the broader test and
updated priority. Among 62,218 low-expression targets with no qualifying alignment,
27 had every k-mer observed in the raw reads across a continuous interval
covering at least 90% of the reference. For nine of the 27, the graph could
spell a 90% interval but no candidate path did. This was the largest group.
Only three of the nine had a catalog-unique k-mer in the raw interval.
Among the 17 targets with such evidence, **simplification accounts for the
most losses, six**, all at the same pruning pass. Only
one of the six had multiple raw pairs crossing every transition lost at
that pass. The assembler and its defaults are unchanged.

| Library group | Low | Matched | Competition | Below screen | Construction | Simplification | Path | Output | Unresolved |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Arabidopsis, 11 | 52,392 | 103 | 1 | 52,270 | 4 | 2 | 7 | 5 | 0 |
| Drosophila, 4 | 10,062 | 130 | 2 | 9,921 | 1 | 4 | 2 | 2 | 0 |
| All 15 | 62,454 | 233 | 3 | 62,191 | 5 | 6 | 9 | 7 | 0 |

[Per-library results](evidence/v3_low_expression_attrition.tsv) and
[all 27 targets](evidence/v3_low_expression_supported.tsv) give the denominators,
IDs, spans and evidence. Across those 27, the constructed graph retained 22
exact walks. **16** remained after low-fraction pruning, 16 after the other
simplification passes, 16 after compaction and 16 with bridges. Seven reached
a qualifying spelled proposal and all seven also reached emission. None
passed the final alignment rule. The largest single library contributions
were six each in SRR11214545 and SRR4733601. All four targets with at least
one unique k-mer seen in two or more pairs came from SRR4733601.

## Evidence behind the decision

**Construction.** All five had gaps between consecutive syncmers within
the raw interval. Of six absent transitions, five had no raw read spanning
both syncmers, one in each target. The exception, the second of two consecutive missing steps in
DRR016127 `AT1G72930.2`, had one raw pair. Preprocessing could have affected that step. In SRR15294172 `AT3G04240.2`, five existing
fragment links join the translated flanks and the step between the two segments
is used. With bridges the exact span rises from 1,299 to 2,506 bases, still
13 bases short of the required 2,519. This case illustrates how an initial
graph break can overstate the lasting deficit.

**Simplification.** [The first pass](../crates/mintx-v3/src/simplify.rs)
unlinks a transition with count ≤15 and ≤1/20 of the maximum at either
oriented fork. The table reports counts before unlinking. Flank votes are
measured *after* all simplification via the original translation and
`Support::get` between the nearest retained edges around each gap.

| Sample and target | Exact bases before → after first pass | Graph count / local maximum | Raw pairs spanning step | Flank votes |
|---|---:|---:|---:|---:|
| SRR11214545 `AT2G20570.3` | 1,481 → 911 | 1/44 | 1 | same segment |
| SRR11214545 `AT2G30950.4` | 2,169 → 2,091 | 1/70 | 1 | 1 |
| SRR27930027 `FBtr0308351` | 1,109 → 903 | 1/21 | 1 | 1 |
| SRR27930027 `FBtr0343496` | 840 → 777 | 1/60 | 1 | 1 |
| SRR4733601 `FBtr0310371` | 450 → 381 | 2/476, 8/506 | 2, 7 | 1, 7 |
| SRR4733601 `FBtr0340617` | 1,407 → 1,296 | 1/124 | 1 | 2 |

For `FBtr0310371` both affected edges, at reference seed offsets 37 and 64,
had varied start signatures. Its 450-base raw interval contains 31 catalog-unique
positions, 28 supported by multiple pairs. For `FBtr0340617`, even 77
multiply supported unique positions elsewhere do not establish the missing
step. Fragment votes can come from a single read or from both mates and
can skip intervening segments. The assembler discounts dense repeats.
Link counts need not agree with edge counts or establish a full molecule.
Different pair ordinals may be PCR duplicates. Varied start signatures also
include mate and orientation flags.

**Path.** On one longest walk per target, six of nine traverse an unused
segment, two use only emitted segments but need an unused adjacency, and one
uses only emitted steps. Four revisit a segment. Six have a minimum adjacent
vote of one. Of the three with catalog-specific evidence, DRR016127
`AT5G04250.1` and SRR5285482 `AT5G62480.3` both require a step with just one
vote on these witnesses. SRR4733601 `FBtr0333076` has all 19 segments present,
minimum seven votes and one unused step, `u87497+` to `u87510+`. It has 12 votes,
a rival with 12 and 12 votes from the preceding `u87495+` to `u87510+`.
There are zero from `u87497+` to the next `u123556+`. The emitted `tx4980`
ends on the left and `tx1631` starts on the right. Other paths also end at
the left segment. The correct pairing remains ambiguous.

**Output.** All seven exact spans are embedded in longer emitted sequences.
Four have a ≥95% identity, ≥100-base alignment covering ≥90% of the target
but <90% of the query. For example SRR11214545 `AT1G64710.3` covers
1,218/1,279 target bases and only 1,218/1,638 of `tx2845`. For `AT2G39930.3`,
`FBtr0073337` and `AT1G15950.4` the PAF lacks even an identity/length-qualified
hit to the containing record. Flanking sequence and alignment reporting
could both contribute. None of the 1,600,853 audited rejections supplied a qualifying
edge to **any** of the 62,218 no-edge IDs. This check leaves candidates
rejected before spelling or outside the audit untested by realignment.

## Sensitivity and limits

Vary the raw and downstream exact thresholds together, keeping the ≥100-base
floor, the original alignment edges and the low set fixed. The last column
instead holds the post-bridge walk requirement at 90% while varying raw
support alone.

| Exact cutoff | No-edge passing raw | ≥1 unique | Construction | Simplification | Path | Output | Unresolved | Fixed 90% walk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 80% | 180 | 100 | 23 | 27 | 30 | 93 | 7 | 17 |
| 85% | 90 | 54 | 9 | 18 | 23 | 37 | 3 | 16 |
| 90% | 27 | 17 | 5 | 6 | 9 | 7 | 0 | 16 |
| 95% | 6 | 4 | 0 | 3 | 0 | 3 | 0 | 4 |

At lower thresholds a partially represented sequence can enter the output
bin while falling short of alignment coverage by definition. Seven of the
27 have a final 90% exact span, and relaxing the raw screen to 80% adds none
at that fixed final standard. Requiring two pairs per k-mer throughout a
90% run leaves just six, five output and one path. None of these six has a
multiply supported unique k-mer in the longest original interval.
The four with a multiply supported unique k-mer anywhere in that interval
split 1 construction, 2 simplification and 1 path. Among the 17 with any
unique k-mer the split is 5, 6, 3 and 3 respectively through output.
Individual k-mers do not establish splice combinations or specificity to
the sample genome. A run with no unique positions can reflect sharing or internal repeats.

**The exact screen misses many recovered IDs.** Only 36 of the 236 with
a qualifying alignment pass raw90. Of those, 30 pass construction, 24 the first pruning pass,
18 the post-bridge walk test and 16 final exact containment. Six lose
exact continuity at the ratio pass despite successful alignment. Consequently
the 62,191 below screen cannot be declared unassemblable, and the 27 give
neither a ceiling on recoverable targets nor population-wide causal shares.

## Proposed reference-free A/B

Test deferring ratio deletion for two nearby minority transitions on a
connected short walk when **both** have counts ≥2 and varied start signatures.
For a bounded trial, search up to 2k bases from each nominated transition,
stop at revisited vertices or degree >8, and cap work at 64 steps per start. Retain
both for normal subsequent simplification and inference. The pre-pruning
graph already has the required adjacency, gap, depth and start data.
Fragment votes become available after compaction and cannot drive that decision.
This rule can be implemented without references, quantification or sample IDs.
The distance and support cutoffs are exploratory, motivated by the two steps
27 bases apart at k=25 in `FBtr0310371`. At the exploratory 80% cutoff, two plant
simplification cases also show nearby varied-start losses in `crossings`,
SRR15294172 `AT1G70580.4` and SRR5262995 `AT4G04614.2`. These are leads
before degree and cycle checks. Subsequent pruning or path checks may
still prevent any gain.

Recheck the first affected gate and the independent low90 endpoint, and track
all-expressed one-to-one F1, output growth, losses of existing hits, split
alignments, runtime and peak memory. Recurrent errors can have several starts.
Keep SRR4733601 as discovery data and require independent validation before
adoption. No variant was implemented or scored here.

## Scope and denominator

The unit is a library–reference ID pair. These are the 11 *Arabidopsis thaliana* and four
*Drosophila melanogaster* ordinary paired mRNA-seq libraries in
[`libraries()`](../bench/orf_default_comparison.py), 15,761,789 pairs altogether.
I used the supplied mates in their original order and the corresponding Salmon
`quant.sf` with **1 ≤ TPM < 5**. These labels describe estimated abundance.
They provide neither ground truth for individual isoforms nor a sampling model
for comparing species.

The [adopted default](v3_orf_branch_default.md) runs the ORF branch and rephasing
pass with extension off. No ORF flags were passed. The comparison here is
with the 15 historical **`branch`** rows in the [frozen table](evidence/v3_orf_default_comparison.tsv).
The earlier [path experiment](v3_low_paths_2026-12-23.md) and
[depth series](v3_low_depth_series_2026-12-23.md) enabled both switches and used
different panels. Here every reference window slides by one base, and the graph
is observed on both sides of pruning. There is no depth intervention.

For each library I used the species-wide cDNA index, the existing minimap2
`-x asm5 -c --secondary=yes -N 20` PAF and the original scoring code. One alignment
must have at least 95% identity (matches/block), block length ≥100 and at least
90% coordinate coverage on **each** sequence. Secondary hits count. No interval
unions. `matched` is the maximum matching on the low-only graph, independently
of the all-expressed matching. `competition` is the number of distinct low targets
with an edge minus that maximum. Only targets without **any** such edge enter
the attrition analysis. Alignment reporting limits can hide edges.

The reproducible assignment leaves `AT1G44446.2` unmatched in DRR016127 and
`FBtr0310643` and `FBtr0330648` in SRR27930027. Alternative maxima can leave
`AT1G44446.3` or, in the fly library, `FBtr0310644` or `FBtr0330649` unmatched.
All six have an eligible alignment.

## Reading a stage

1. **Raw.** Use the observed k (23, 25 or 31) from the release report. Slide through each
   unprocessed mate separately in both orientations (canonical exact 2-bit
   keys, ambiguous bases break runs). For each reference take the longest
   consecutive run of observed windows, measuring bases, so m windows span
   m + k − 1 bases. The primary screen requires ≥100 bases and ≥90% of the
   reference, rounded up. A single occurrence suffices per window. Both mates
   and repeated words from the same pair contribute at most one vote per word.
   `insufficient` means only that this screen failed.
2. **Construction.** Immediately after input loading, before any simplification,
   find an exact oriented walk meeting the same length criterion. Failure here
   includes effects of preprocessing, mate merging, correction, sparse sampling
   and missing observed transitions. A central closed syncmer is compulsory
   because selection depends only on its own k bases. Extend from its oriented
   vertex in both directions through actual edges, spelling their recorded gaps.
   Allow partial terminal edges. Every qualifying interval includes this seed
   (checked even at 80%). No transition is inferred from two present vertices.
3. **Simplification.** Repeat immediately after `prune_low_fraction`, after the
   remaining simplification passes, after compaction with end completion, and
   after bridge selection and end clipping. Assign a new loss at any of those
   gates here. In the compact graph find all occurrences of the central 15-mer
   on both strands, including across short bridge overlaps. Extend each both
   ways via the actual adjacency and bridge overlaps. A segment is longer than
   15 bases. The search permits revisits at different reference offsets and
   starts and ends within segments. It does not impose the assembler's seed,
   cycle, fragment or coding rules.
4. **Path.** A walk still exists but no individual spelled proposal contains a
   qualifying interval on either strand. The temporary hooks observe ordinary,
   retry, phased and splice walks at `transcript` before length/depth checks,
   coding and rephase proposals just after spelling, and every audit rejection
   including singletons. Seed skips, traversal stops and checks before spelling
   belong to this broad gate. No exhaustive enumeration of alternative paths
   is assumed.
5. **Output.** A qualifying spell reached the checks but no qualifying alignment
   exists. Distinguish audited rejection, ORF selection and a surviving exact
   substring in a final record. The probe searches each final record and
   verifies reported spans against actual FASTA bytes after orientation. Also
   align all `--filtered` records separately with the same options.
6. **Unresolved.** Keep a failed exact gate followed by a pass, or a qualifying
   filtered alignment without corresponding exact filtered support, out of the
   first-loss bins. A measurable loss still gets its gate when the biological
   source is ambiguous. Specificity and repeat flags are separate from this
   partition.

Each gate asks whether **any** qualifying interval survives. The witness can
shift and the same molecule need not support distant choices. The exact test
is stricter on substitutions and indels than the alignment metric and more
permissive about query ends. A failing gate localizes a sequence property,
without proving why the alignment failed or predicting rescue. Assemblies can
be valid despite reference differences. A shared exon, repeated sequence or
a union of incompatible fragments can satisfy the raw test. Conversely one
mismatch can break it.

## Reproduction

From the copy's root on arm64 macOS, with Rust 1.94.0 and Python 3.14.7,
using the supplied minimap2 2.30-r1287, gzip and patch, run the following.
The runner builds release and instrumented binaries in separate temporary
Cargo targets with `--release --locked --offline -j4 --bin mintx`. Only the
temporary source copy is patched. The unmodified release receives reads only.
Diagnostic references are confined to offline scans and read-only hooks in
the disposable binary. Libraries run serially with four threads and per-library
scratch. The driver removes its intermediates on exit.

```sh
export PATH="$HOME/miniforge3/envs/biased-coin-rust-arm64/bin:$PATH"
py="$HOME/miniforge3-arm64/bin/python3"
out=$(mktemp -d)
"$py" -BS bench/low_expression_attrition.py --supported "$out/support.tsv" \
    --targets "$out/all.tsv" > "$out/stages.tsv"
cmp docs/evidence/v3_low_expression_attrition.tsv "$out/stages.tsv"
cmp docs/evidence/v3_low_expression_supported.tsv "$out/support.tsv"
"$py" -BS -m unittest bench.test_low_expression_attrition bench.test_low_expression_paths \
    bench.test_one_to_one_recovery bench.test_orf_default_comparison
rustfmt --edition 2021 --check bench/low_expression_attrition.rs bench/low_expression_stages.rs
```

For a focused rerun add `--sample SRR4733601`. Both detail files are optional.
The full listing is intended for temporary storage. The underlying baseline is
`mintx assemble -1 R1 -2 R2 -t 4 -o base.fa --report base.report --scratch-dir TMP`.
The probe additionally writes `--filtered`. The runner verifies SHA-256 for the
frozen TSV, aligner and both compressed references, and per library for the
concatenation of compressed R1, compressed R2 and quantification bytes in that
order. It checks release and probe FASTA hashes, counts, reported settings,
input depth, ORF counters, direct byte equality and the baseline match90,
match95 and independent low90 scores. This is a deterministic accuracy audit.
No throughput or memory improvement was measured.

## Verification

A second full run reproduced both evidence TSVs byte for byte and all
shared fields across 62,454 target rows. I checked the per-ID assignments
added for the replay against each sample's two matching counts. The four
focused modules passed 34 tests, one running two Rust graph fixtures.
The Rust sources passed rustfmt.

All 15 release and probe FASTAs agreed with the historical branch rows
(233,492 records including 153 appended). The panel SHA-256 using the
[adoption recipe](v3_orf_branch_default.md) was
`9faa184e0ec57bb6aa271449a5c9072b4444d4087c5566a044293ac6af4b860e`.
For an independent topology check, I repeated the release run on SRR4733601
with `--gfa graph.gfa` and checked the same FASTA digest. Passing the six
supported targets' sequences to [`graph_matches`](../bench/exact_graph_paths.py)
with k=25 reproduced all three graph positives and three negatives.
`classify_absent` on the two path cases confirmed the unused step for
`FBtr0333076` and an unused segment for `FBtr0073851`. The two transcript
ends quoted above come from the GFA P records. This independent check
uses exact k-base links only.

## Files and column guide

Coordinates are zero-based and half-open.
A dot denotes missing or inapplicable information.

- [`docs/v3_low_expression_attrition.md`](v3_low_expression_attrition.md).
- [Sample table](evidence/v3_low_expression_attrition.tsv). Only `matched`,
  `competition`, `insufficient` and the five gates through `unresolved` sum
  to `low`. SHA-256 covers the entire uncompressed FASTA including headers.
  `raw80` through `raw95` count no-edge targets passing each screen. The
  stage columns ending in 90 are separate snapshot positives among `raw90`.
  `edge_raw90` counts raw-positive controls among all edge-bearing IDs and
  `edge_final90` counts those also passing the final exact test.
  `filtered_rescue` counts all low no-edge IDs with a qualifying rejected
  record, regardless of raw support. It is a direct-hit count.
- [Primary supported no-edge IDs](evidence/v3_low_expression_supported.tsv).
  `start` and `raw` give the first longest run's offset and length.
  `twice` is the longest run requiring two different pair ordinals per word.
  `min_pairs` is the minimum over the original run. `unique` counts positions
  there whose canonical k-mer occurs exactly once in the entire species
  catalog, including unexpressed references and repeats within the same ID.
  `unique2` further requires ≥2 pairs. `specific` and `specific2` count targets
  with at least one such position. `twice90` applies 90% to the second run.
  Sparse and compact lengths measure the longest extension through the
  specified central anchor. Only hits ≥80% and ≥100 bases are logged for
  proposals, filtered records and final sequences, so zero there is censored.
  `exact_tx` lists final records with exact 90% reference spans.
  `exact_paf` and `best_paf` show the best ≥95%-identity, ≥100-base alignment
  for those records and for any record respectively, ranked by lesser coverage
  then reference coverage, query coverage and identity. Values give ID,
  query span/length and reference span/length, separated by colons.
- [Driver](../bench/low_expression_attrition.py) and [joins and classification](../bench/low_expression_stages.py).
  `--targets` emits all low IDs. Edge-bearing rows have `stage=edge`.
  `assignment` drops IDs in lexical order only while retaining a maximum
  matching. `can_lose` marks every individually dispensable ID before any
  drop. The `stage80`, `stage85` and `stage95` columns vary all exact gates
  with the screen, leaving alignment edges fixed. Detailed graph data cover
  the raw80 screen including controls. `spans` lists length, source or ID,
  reference offset, oriented query offset, query length and reverse flag.
- [Raw scanner](../bench/low_expression_attrition.rs). `crossings` lists
  consecutive syncmer transitions within the raw run that were absent at
  construction or met the low-fraction rule. Each tuple gives left seed
  position, gap, graph count, highest local count on either side (zero for
  absent), varied-start flag and raw pairs with the full k + gap string
  in one mate. The second raw pass checks the actual sequence in either
  orientation. `*_missing` counts absent transitions and `*_gaps` groups runs
  by start and next present transition position, or end.
- [Temporary hooks](../bench/low_expression_probe.patch),
  [graph and spell probe](../bench/low_expression_stages.rs) and
  [coverage module](../bench/low_expression_coverage.rs).
  `gap_links` lists internal gaps after simplification with retained edges
  on both sides. Tuples give gap start, translated oriented left and right
  segments, fragment link votes, left and right fragment totals and whether
  the adjacency occurs in a final path. Same-segment pairs are uninformative.
  `witness` describes one longest post-bridge walk, retaining the first tie.
  Each tuple gives oriented 1-based segment, span, fragment count, votes from
  previous segment, maximum rival votes at either end of that adjacency,
  emitted adjacency flag, emitted segment flag, bridge flag and votes from
  two steps back. Leading zeros for unavailable adjacencies are padding.
  Reverse-equivalent steps count as used. `nodes`, `repeat`, `unused_nodes`,
  `unused_links` and `min_link` describe visits, any revisited segment, unused
  visits and steps, and minimum adjacent votes. These describe that witness
  only, including when its length falls short. Tuple fields use colons and
  lists use commas.
- [Tests](../bench/test_low_expression_attrition.py), including the temporary
  crate's two graph fixtures and checks of both evidence tables.
