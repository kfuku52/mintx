# Long RNA reads (experimental)

Use long cDNA or direct RNA reads from the same sample as a separate input.
The graph is built from short reads only. For a standalone assembly, see
[long reads alone](#long-reads-alone). Supply basecalled, adapter-trimmed
[FASTA/FASTQ, BAM, SRA or a public run ID](read_inputs.md), with one
record per insert. FASTA and FASTQ can be gzipped. Split
concatenated reads upstream. Do not combine the libraries into one FASTQ.

For local runs, [`mintx sample`](sample.md#long-inserts-and-matched-hybrid-libraries)
applies these engines to an ordered library with checkpoints. Long-only
samples use the consensus defaults below and choose representatives with
`long-quant`. Hybrid samples project long inserts onto the short graph,
keep graph representatives and report a separate long count table.
Both require prepared inserts and an explicit platform (including `auto`).
See [processing and costs](sample.md#long-read-processing-and-cost).
The command options and output prefixes below describe standalone runs.

Hybrid runs apply [`--trim auto`](v3.md#short-read-preprocessing) and
[short-read limits](read_inputs.md#short-read-limits) only to the short
library. Even `--trim on` accepts long FASTA inserts. Long-only assembly
and `long-quant` reject explicit short-read trimming and limit options.
Use a `.gz` suffix for gzip output on any FASTA, evidence,
report, membership or abundance file.

With `-o sample.fa`, both long-only and hybrid assembly write
`sample.long-evidence.tsv` and `sample.report.tsv`. Use `--long-evidence PATH`
or `--report PATH` to change one name, or `--no-long-evidence` and `--no-report`
to suppress them individually. Hybrid runs also produce the [short-read outputs](guide.md#outputs)
for the primary catalog. Long-only runs reject short-read output options,
including `--no-quant`, `--no-representatives` and `--no-component-confidence`.
In either mode, `--no-default-outputs` keeps only explicitly named files.

In the [initial two-cell-line comparison](long_reads_2026-12-23.md), the
[combined PacBio catalog](#optional-combined-catalog) recovered the most
reference transcripts among the Mintx modes tested. In [follow-up runs on
three human cell lines](long_extensions_2026-12-23.md), filtering that catalog
with `long-quant --retained` removed about 40% of partial sequences with a
loss below 1% in one-to-one recovery. `--coding-rescue` improved F1 at a
greater cost to recall. For noisy ONT data, start with `--long-map-only`
if short reads are available. For long reads alone, compare the
[variable-end options](#standalone-inserts-with-variable-ends) on controls.

The [standalone benchmark](long_polish_2026-12-23.md) compares
`--long-sort` on seven plant runs and `--long-polish` on direct RNA from
three human cell lines. It includes recovery, split alignments, runtime,
memory and plant BUSCO results. The [direct RNA follow-up](long_consensus_2026-12-23.md)
compares the current polishing algorithm with its predecessor, Racon and
RNA-Bloom2 on the same cell lines and four additional species.

```sh
mintx assemble -1 R1.fq.gz -2 R2.fq.gz --long inserts.fq.gz \
  --long-platform pacbio --long-evidence evidence.tsv \
  --report stats.tsv -o assembled.fa -t 8
```

The long-read pass indexes closed syncmers that occur once in the compacted
graph. Their order, orientation and distance anchor each read to segments.
The preset controls seed size and tolerance for changes in distance.
`pacbio` uses 21 bases, `ont-cdna` uses 17, and `ont-drna` uses 15. The
default `auto` uses a conservative 17-base preset for unknown technology.
It does not identify sequencing chemistry. Short-read k is independent.

Multiple consistent seeds must support an anchor. Between anchors, Mintx
accepts only a unique walk of compatible length within a bounded search.
It rejects ambiguous routes, cycles and strand reversals through a repeated
segment. An ordered walk receives at most one vote per read in either
orientation. The votes count records, without deduplication by molecule ID.
They are evidence for a graph path, not base-level alignments or proof
that both transcript ends were sequenced.

The report records long library size, indexed seeds, anchored reads and
reads spanning a graph path near both ends. Some supported walks may be
absent from the final assembly. The evidence TSV refers to output FASTA IDs.
Hybrid `--quant-out` and representative TPM still use the short library only.
The index uses additional memory and follows the process RSS budget.

## Recovering isoforms

Hybrid assembly appends supported paths after short-read assembly and
before representative selection. Existing transcript IDs are preserved.
Use `--long-map-only` to observe the evidence without changing the catalog.

- New walks must link an incoming alternative across a merge to a later
  fork. They must be acyclic, use observed graph edges, have no open graph
  ends or outstanding bridge extensions, meet `--min-len` and have mean
  short-read depth of at least 1.5.
- A new path requires at least two reads spanning the path near its ends,
  or three internal reads resolving its alternatives. Internal reads must
  cover at least half of the read between anchors. Only forced unbranched
  flanks totalling at most 400 graph bases can complete their paths.
  The two thresholds are applied separately.
- The evidence TSV lists `transcript`, `spanning_reads`, `internal_reads`
  and `added`. Counts refer to exact ordered walks after orientation
  normalization and any allowed flank completion. The `long_internal`
  report value also includes phasing reads with unresolved flanks.
- A missing segment in the short-read graph cannot be reconstructed by
  this pass. Reads crossing such gaps, or with long unanchored intervals,
  may be uninformative. A zero count is not evidence against an isoform.

## Long reads alone

```sh
mintx assemble --long inserts.fq.gz --long-platform pacbio \
  --long-evidence clusters.tsv --report stats.tsv -o consensus.fa \
  --max-memory 8G -t 4
```

Set `--long-platform` when you know the chemistry. These defaults apply
to long-only `assemble --long` and long-only `sample`. The `auto` platform does not infer
the chemistry. Hybrid assemblies, including `--long-combined`, and
`long-quant` keep their previous behavior.

| Platform | `--long-overlap` | `--long-trim-polya` | `--long-sort` | `--long-polish` |
| --- | --- | --- | --- | --- |
| `auto` (unspecified) | off | off | off | off |
| `pacbio` | on | on | on | off |
| `ont-cdna` | off | off | off | off |
| `ont-drna` | off | off | off | regular files only |

Each switch accepts `auto` (the table above), `on` or `off`. A switch
without a value means `on`. For more recovery from direct RNA, try
`--long-overlap` with the default polishing. This can substantially
increase runtime and partial output. To reproduce the previous standalone
defaults, disable all features enabled for the preset.

```sh
mintx assemble --long direct.fq.gz --long-platform ont-drna \
  --long-polish off -o direct-old.fa
mintx assemble --long inserts.fq.gz --long-platform pacbio \
  --long-overlap off --long-trim-polya off --long-sort off -o pacbio-old.fa
```

The [default comparison](long_defaults_2026-12-23.md) includes recovery,
partial output, split alignments and resource usage. Clipped votes can
increase the number of partial outputs. Sorting can increase peak RAM.
For a small memory budget, try `--long-sort off` on PacBio or
`--long-polish off` on direct RNA. Mintx does not silently change the
requested settings to fit `--max-memory`.

The default mode targets **multiple nearly full-length reads per
isoform**. It cannot extend one partial insert using overlapping pieces of
another. Provide oriented reads for `ont-drna`. Other presets accept either
strand. Input order matters because the first member sets the template for
each cluster. Keep input order fixed to compare different thread counts.

1. Select a strand-invariant subset of closed syncmers. Omit seeds repeated
   within a read or indexed in more than 24 clusters. Seed lengths for
   `pacbio`, `auto`, `ont-cdna` and `ont-drna` are 21, 17, 13 and 11.
2. Shortlist up to four templates using seed matches at compatible offsets.
   Try a full alignment with two nonoverlapping anchors first. With
   `--long-overlap`, allow a clipped alignment if that fails.
   Long unanchored regions, large gaps and
   divergent sequence are rejected. The maximum total edit fractions are
   3%, 12%, 18% and 22% respectively. These are algorithm parameters, not
   estimates of sequencer accuracy.
3. Use the closest accepted template or start a new cluster. Call changes
   against the template by strict majority of the first 31 members,
   including the template. Ties retain the template. Discard singletons
   and consensuses below `--min-len`.
4. Report `cluster_reads` and `consensus_reads` per FASTA record in
   `--long-evidence`. The first counts all cluster members and the second
   counts those used for initial base calls. Extra polishing reads do
   not affect these counts. Neither is a TPM or a UMI count.

The cluster index and templates reside in RAM. The same cooperative
`--max-memory` checks apply. Sketches are computed in parallel, assignment
is ordered. Short-read graph options, including `--scratch-dir`, `--gfa`,
`--representatives` and `--quant-out`, require `-1`. The separate
`mintx quant` command still requires short reads for quantification.

Closely related isoforms can collapse if their differences resemble
sequencing errors. Truncated copies can form separate clusters. High error
rates can split a cluster or leave no supported consensus. In particular,
test ONT recovery on controls from the same protocol before relying on this
mode. Singleton removal may bias the result toward highly expressed genes.

## Optional catalog with resolved alternatives

Add `--long-resolved resolved.fa` in hybrid mode for a second FASTA. The
main FASTA remains complete. This option cannot be combined with
`--long-map-only`. IDs are preserved, so the subset can be joined back to
the full quantification and evidence tables. Counts and TPM are not refit.

A path may recombine parts of other isoforms. Exclude it from this subset
only when it has no spanning or internal vote, there are at least two
alternatives with the same oriented terminal segments and at least three
spanning reads each, and those alternatives collectively cover every
adjacent segment pair on the path. Keep paths with repeated segments or
fragment bridges. The report gives `long_resolved_records`. This heuristic
can remove a real isoform absent from the long-read library. Use matching
samples, and retain the original catalog, especially at low depth.

## Optional combined catalog

For a short-read library with high-accuracy, full-length long reads, use
`--long-combined` to supplement the graph with independent consensus
sequences. This takes a second pass over the long reads and needs a
regular file. It is incompatible with `--long-map-only`.

```sh
mintx assemble -1 R1.fq.gz -2 R2.fq.gz --long inserts.fq.gz \
  --long-platform pacbio --long-combined combined.fa \
  --long-evidence evidence.tsv --report stats.tsv -o graph.fa

mintx quant --transcripts combined.fa -1 R1.fq.gz -2 R2.fq.gz -o combined.tsv
```

The combined FASTA starts with every record from `graph.fa` in the same
order. Added `lr` records carry `cluster_reads` in the FASTA description.
They come from the standalone consensus pass and can supply transcripts
missing from the short-read graph. Compare each consensus against graph
transcripts and previously accepted consensuses, processing larger clusters
first. Skip exact copies on either strand and near matches found by the
21-base seed and 3% global edit checks, including for ONT inputs. The
shortlist and gap limits can leave redundancies or merge closely related
isoforms. Check both the number of extra records and the recovery gain.

The report lists `long_supplement_records` and `long_combined_records`.
The main FASTA, graph, evidence, confidence, representative and integrated
quantification outputs continue to refer to graph paths. `--long-resolved`
is independent of the combined catalog. Use the separate short-read
quantification pass above to estimate abundance for the combined catalog.

## Standalone inserts with variable ends

With `--long-sort`, the longest observed reads get first choice as cluster
templates. Each window closes at 131,072 records or 512 Mi bases, whichever
comes first. A final insert can exceed the base limit. Sorting is stable by
raw length before trimming, so equal lengths keep their input order. This
uses additional RAM and can favor a long artifact. It is enabled by
default for standalone PacBio and recorded as `long_sort` in the report.
Keep the input order fixed even when sorting across multiple windows.

`--long-overlap` allows partial matches when the full insert alignment
fails. It is enabled by default for standalone PacBio.
It allows up to one quarter of each insert to be clipped and requires at
least three shared seeds for the fallback. Anchors locate a common interval
for alignment under the usual platform-specific error and gap limits.
Only the aligned portion contributes votes. The template sets the extent
of the transcript, so this cannot join fragments through an intermediate
read or reconstruct unobserved ends. The report field `long_partial_voters`
counts votes covering only a portion of a retained template.

`--long-trim-polya` is enabled by default for standalone PacBio.
It independently removes a terminal A-rich suffix and a
T-rich prefix before standalone clustering. It requires at least 12 bases
and 90% agreement. The report includes `long_trimmed_bases`. This heuristic
may trim real terminal sequence. Remove kit-specific primers separately.

When all three options are enabled, longer templates can contain an
extra insert beyond the supported region. Clip a flank only if at least
100 bases lack any other consensus voter and an internal run of 12 or
more consecutive A or T bases is present. The scan skips the outermost
50 bases and extends 100 bases into the supported region. A full-length
voter prevents this clipping. The report counts removed bases across
clusters in `long_clipped_overhang_bases` before the minimum length check.
This heuristic can miss unmarked joins or shorten a real rare extension.
It does not split reads or emit an additional transcript.

```sh
mintx assemble --long inserts.fq.gz --long-platform ont-cdna \
  --long-trim-polya --long-overlap --report stats.tsv -o consensus.fa
```

## Local correction of standalone ONT direct RNA

```sh
mintx assemble --long direct.fq.gz --long-platform ont-drna \
  -t 4 --max-memory 4G --long-evidence clusters.tsv --report stats.tsv -o polished.fa
```

`--long-polish` rereads the same regular file up to twice. It is enabled
by default for standalone `--long-platform ont-drna` with a regular file,
including a cached accession. For stdin or a pipe, `auto` skips polishing
with a diagnostic. Explicit `on` requires both a regular file and this
platform. Use a file for a polished result. Each round
indexes the current drafts and starts new vote counts. It stops early
if no draft changes. Keep the input file unchanged throughout the run.

- A forward read can inform up to four drafts, even if its ends did not
  qualify it for clustering. A block must span at least 90 draft bases,
  include three nonoverlapping exact anchors and have at most 25% edits.
  A rejected gap breaks the block. Only bases inside blocks cast column votes.
- First count at most 31 observations per position in input order.
  A column substitution, deletion or exact inserted string requires coverage
  of at least three and a strict majority.
- Next, resolve nearby errors that split column votes. For each draft, retain
  one window per recruited read, from its first to last accepted block plus
  up to 90 bases on each side. Keep at most 128 windows and a total of at
  most 48 times the draft length in bases. This step requires three windows.
  Each forward 10-mer counts once per read, including across multiple blocks.
- A replacement must connect two unique, nonoverlapping 10-mers in the
  draft. Each step needs at least two supporting reads, twice the runner-up
  count to leave the draft and a unique winner thereafter. Ties and cycles
  stop the walk. Allow at most 48 steps including the returning 10-mer,
  six edits and a length change of up to four bases per replacement.
  Neither end is extended. If the result falls below `--min-len`, keep the
  draft from the start of the round.
- The original cluster sizes, IDs and record count stay fixed. The evidence
  file describes initial cluster membership. Local votes can be shared
  between drafts and must not be interpreted as expression counts.
  `long_polished_records` counts final sequences differing from their drafts.

This option increases runtime and memory use. Different reads can support
successive steps, so a replacement need not occur in full on any single
read. Use caution with closely related isoforms and rare variants. Local
correction can suppress minor alleles and cannot restore missing ends.

## Long-read counts and partial transcripts

```sh
mintx long-quant --transcripts combined.fa --long inserts.fq.gz \
  --long-platform pacbio -o long.tsv --supported supported.fa \
  --retained retained.fa --coding-rescue coding.fa -t 4 --max-memory 8G
```

The input catalog may be any nonempty transcript FASTA with unique IDs.
Use one long library per run. Both orientations are searched because a
catalog can have mixed orientations. The preset controls anchor length and
edit tolerance. The estimator considers up to 24 candidates and ignores
seeds indexed in more than 24 targets. Ties at the shortlist boundary are
skipped. Each hit requires at least two nonoverlapping exact anchors plus
a gapped alignment after clipping at most 10% of each sequence. The best
score minimizes edits plus clipped bases. Shared exons and partial reads
alone usually do not count. Read assignment is approximate and can miss
rare or repetitive isoforms.

The TSV gives `Name`, `Length`, `CPM`, `NumReads`, `UniqueReads`,
`AmbiguousReads` and `OverhangReads`. Each assigned read contributes one
count split equally among tied best targets. The ambiguous column counts
participation in ties, before splitting. CPM scales the resulting counts
to one million assigned reads and is zero when none were assigned. There
is no effective-length adjustment, UMI correction or mixing with short-read
TPM. Truncation, protocol and the discovery of transcripts using the same
reads can bias counts. Use independent reads to evaluate expression.

- `--supported` keeps only best matches, including ties. This can lose
  many real transcripts at low coverage.
- `--retained` keeps unsupported transcripts unless at least two reads
  each at least 25% longer align across at least 90% of the transcript.
  Such overhangs provide evidence for a possible fragment. A shorter real
  isoform without its own spanning read can also be affected.
- `--coding-rescue` starts from `--supported` and adds members of
  `--retained` with a complete ORF of at least 100 amino acids on either
  strand. `--genetic-code` and `--orf-starts` control the ORF test.
  This favors protein-coding genes. It can discard real noncoding RNAs
  and retain coding fragments with an incidental complete ORF.
- All three FASTAs preserve input order and IDs. These options leave the
  full quantification unchanged. The overhang column is diagnostic
  and is excluded from abundance.

To apply a record or base limit, pass `long.tsv` to `mintx select` with
the same full transcript FASTA. It ranks by fractional `NumReads`.
`--require-fragment-support` accepts unique and tied long-read assignments
and ignores the overhang column.

### Representatives selected by long-read abundance

```sh
mintx long-quant --transcripts combined.fa --long inserts.fq.gz \
  --long-platform pacbio -o long.tsv --representatives reps.fa \
  --representative-map groups.tsv --representative-quant group-counts.tsv
```

Representatives are selected on the **full** input, independently of the
three optional filters. Higher assigned counts take priority. Ties prefer
a longer complete ORF of at least 100 amino acids, then a longer sequence,
then input order. The usual `--genetic-code` and `--orf-starts` options
control the ORF tie breaker. Unexpressed groups remain in the output.

The grouping sketch uses 17-base closed syncmers. An input can join only
an already selected representative sharing at least four seeds in one
relative orientation, at least half the smaller sketch and a quarter of
the larger one. The most shared seeds win, then earlier catalog order.
Partial matches cannot join two groups transitively. Similar paralogs can
still be grouped together and noisy isoforms may separate. These are
sequence groups and may differ from short-read graph groups or gene loci.

The membership table covers every input ID and works with `mintx quant`
on the same FASTA. The separate group-counts table sums fractional
allocations and CPM over members. The denominator and total assigned read
count stay fixed. Re-quantifying only the representative FASTA can give
different results.
