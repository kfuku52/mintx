# Long RNA reads (experimental)

Use long cDNA or direct RNA reads from the same sample as a separate input.
The graph is built from short reads only. For a standalone assembly, see
[long reads alone](#long-reads-alone). Supply basecalled, adapter-trimmed
FASTA or FASTQ, optionally gzipped, with one record per insert. Split
concatenated reads upstream. Do not combine the libraries into one FASTQ.

In [tests on two human cell lines](long_reads_2026-12-23.md),
the [combined catalog](#optional-combined-catalog) with PacBio recovered
the most reference transcripts among the Mintx modes tested. The standalone
PacBio catalog gave a higher F1 with fewer records. Recovery from the supplied
ONT reads alone was weak. For those libraries start with `--long-map-only`
and inspect the support counts.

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

This experimental mode targets **multiple nearly full-length reads per
isoform**. It cannot extend one partial insert using overlapping pieces of
another. Provide oriented reads for `ont-drna`. Other presets accept either
strand. Input order matters because the first member sets the template for
each cluster. Keep input order fixed to compare different thread counts.

1. Select a strand-invariant subset of closed syncmers. Omit seeds repeated
   within a read or indexed in more than 24 clusters. Seed lengths for
   `pacbio`, `auto`, `ont-cdna` and `ont-drna` are 21, 17, 13 and 11.
2. Shortlist up to four templates using seed matches at compatible offsets.
   Require two nonoverlapping anchors and globally align intervals between
   them, including both ends. Long unanchored regions, large gaps and
   divergent sequence are rejected. The maximum total edit fractions are
   3%, 12%, 18% and 22% respectively. These are algorithm parameters, not
   estimates of sequencer accuracy.
3. Use the closest accepted template or start a new cluster. Call changes
   against the template by strict majority of the first 31 members,
   including the template. Ties retain the template. Discard singletons
   and consensuses below `--min-len`.
4. Report `cluster_reads` and `consensus_reads` per FASTA record in
   `--long-evidence`. The first counts all cluster members and the second
   counts those used for base calls. Neither is a TPM or a UMI count.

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
