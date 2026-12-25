# Read inputs

Use `-i` (also `--input` or `-1`) for one short-read library in `assemble`
or `quant`. Use `--long` for one library of long inserts in `assemble` or
`long-quant`. A hybrid assembly takes both. The transcript catalog for
quantification remains FASTA.

| Library | Example | Additional runtime requirements |
|---|---|---|
| Single-end FASTA or FASTQ | `-i reads.fq.gz` | None |
| Inward-facing pairs | `-1 R1.fq.gz -2 R2.fq.gz` | None |
| Interleaved pairs | `-i pairs.fq.gz --interleaved` | None |
| Uncompressed FASTA or FASTQ on stdin | `-i -` or `--long -` | None |
| BAM with adjacent mates, or long-read BAM | `-i reads.bam` or `--long inserts.bam` | None |
| Coordinate-sorted short-read BAM | `-i aligned.bam` | `samtools` with `collate -T` |
| Local SRA or SRA Lite | `-i run.sra` or `-i run.sralite` | `libncbi-vdb` |
| Public run accession | `-i DRR028433` or `--long SRR18961263` | `libncbi-vdb` and, for downloads, `curl` |

MinTx identifies local archives by suffix. BAM and SRA already describe
the library layout. Omit `-2` and `--interleaved` for these inputs.
For FASTA/FASTQ, MinTx checks matching mate IDs, ignoring a trailing
`/1` or `/2`. Interleaved files must contain consecutive R1 then R2
records with no missing mates.

```bash
mintx assemble -i DRR028433 -o catalog.fa --quant-out counts.tsv --report run.tsv
mintx quant -i DRR028433 --transcripts catalog.fa -o replay.tsv
mintx assemble -i DRR028433 --sra-lite -o lite.fa
mintx assemble -i short.bam --long inserts.bam --long-platform pacbio -o hybrid.fa
mintx long-quant --long SRR18961263 --long-platform pacbio --transcripts long.fa -o long.tsv
gzip -dc pairs.fq.gz | mintx assemble -i - --interleaved -o paired.fa
```

Only one read stream can use stdin. For integrated short-read quantification,
MinTx reopens regular files and cached accessions. If a FASTA/FASTQ input is
stdin or a pipe, MinTx records the assembly prefix in private, uncompressed
scratch files, including both mates for separate inputs. Quantification
replays those bytes and continues on the original stream if it needs more.
Allow space for the assembly prefix in `--scratch-dir` or the system temporary
directory. BAM and SRA require regular files for a second pass. Long-read
`--long-combined` and `--long-polish` also require a regular file.

## Short-read limits

`assemble` and `quant` take a prefix in input order. Omit the limit to use
the entire library, or choose one of these options with a positive 64-bit
unsigned integer.

| Option | Singleton cost | Pair cost |
|---|---|---|
| `--max-reads N` | One read | Two reads |
| `--max-bases N` | Original length in bp | Sum of both original lengths in bp |

MinTx counts biological reads before sampling, barcode removal, trimming,
merging, correction or filtering. Overlapping mates each contribute their
full length. Reads too short to use still count. Technical and empty SRA
segments cost nothing.

MinTx accepts an exact fit and stops without requesting another fragment.
If a fragment exceeds the remaining budget, the pass ends there. MinTx never
splits a pair, trims a read to fit or skips ahead to a shorter fragment.
For example, mates of 151 and 100 bp need 251 bp even if they overlap.
A limit of 101 reads admits 50 pairs from a paired-only file. If the first
fragment cannot fit, the pass reports the usual no-reads error.

```bash
mintx assemble -i local.sralite --max-reads 500000 -o subset.fa.gz --report run.tsv.gz
gzip -dc pairs.fq.gz | mintx assemble -i - --interleaved --max-bases 15000000000 \
  --quant-max-reads unlimited -o catalog.fa.gz --quant-out counts.tsv.gz
```

Each pass starts at the beginning. On `assemble`, both inherit the common
limit. An override replaces that limit for one pass, even across units.
Use at most one option per row. Each override accepts a positive integer
or `unlimited` to remove the limit.

| Pass | Reads | Bases |
|---|---|---|
| Assembly | `--assembly-max-reads` | `--assembly-max-bases` |
| Integrated quantification | `--quant-max-reads` | `--quant-max-bases` |

Quantification overrides require `--quant-out` or `--representative-quant`.
Hybrid runs limit only the short-read library. Long-only commands reject
these flags. The separate `select --max-bases` option limits transcript output.

A prefix can reflect run order. It is unsuitable for random sampling or
checking the integrity of the full file. Determining the next fragment's
size can require reading it, including both mates. FASTX replay retains
that candidate in scratch so a larger second pass can still use it.
BAM pairing can require lookahead and collation can reorder records.
Public accessions still require a complete verified download.

## SRA setup

Install the [NCBI VDB](https://github.com/ncbi/ncbi-vdb) shared library
for the same CPU architecture as MinTx. For example, use the `ncbi-vdb`
package from Bioconda. MinTx loads VDB only for SRA inputs and checks
that it can load the library before downloading a run. It looks in
`$CONDA_PREFIX/lib` and then uses the system loader. To override discovery,
set `MINTX_VDB_LIBRARY` to the full path of the library file.

```bash
# Linux
export MINTX_VDB_LIBRARY="$CONDA_PREFIX/lib/libncbi-vdb.so"
# On macOS use libncbi-vdb.dylib instead.
```

Local archives and cached runs use the same reader. It reads each spot
directly from a standalone table or a database's `SEQUENCE` table. No
`fasterq-dump` executable or intermediate FASTQ is needed. Avoid `%` in
archive and cache paths.

To reduce peak memory when opening an archive, MinTx first tries VDB's
streaming schema parser when the library exposes the configuration API
and uses parser 2 by default. It restores the in-memory setting before
reading any spots. If setup fails, MinTx retries with the original parser.
An explicit `VDB_SCHEMA` setting takes precedence. For example, use
`VDB_SCHEMA=2 mintx assemble -i run.sra -o catalog.fa` to select parser 2
for one command. MinTx does not save this setting to disk.

## Public runs and interrupted transfers

A bare SRR, ERR or DRR run ID followed by digits requests a public run.
An existing file of that name takes precedence. Without `--sra-cache`,
a matching local `RUN/RUN.sra` directory from `prefetch` also works.
Use an explicit file path to select a particular local copy. For controlled
data or archives needing other credentials or dependencies, prepare the
files with the SRA Toolkit first.

MinTx queries NCBI for the requested archive's size, MD5 and public HTTPS
locations. By default it requests full qualities. `--sra-lite` selects
Lite for all run IDs in the command. The two formats have separate cache
entries. If the requested format is unavailable the command fails.

- Select persistent storage with `--sra-cache DIR`. The default is
  `$XDG_CACHE_HOME/mintx/sra` or `~/.cache/mintx/sra`. MinTx creates a
  private subdirectory per run and takes an exclusive lock during verification
  and transfer. A concurrent request for that lock fails with a diagnostic.
- **After an interruption, rerun the same command with the same cache.**
  MinTx keeps a hidden partial file keyed by format, expected size and MD5.
  It makes up to four transfer attempts with backoff, rotating through
  available public mirrors. A server refusing byte ranges or an incorrect
  final checksum triggers a fresh transfer.
- Only a complete file matching the published size and MD5 is renamed to
  `DIR/RUN/RUN.sra` or `DIR/RUN/RUN.sralite`. On reuse, MinTx checks both
  against the saved verification record before skipping network lookup.
  Keep these files together. To free space, remove the run's cache
  subdirectory when no process is using it. Assembly restarts from the
  beginning after an interruption.

### Nuclear genetic code for public runs

When downloading a public run, MinTx also asks the European Nucleotide
Archive (ENA) for its nuclear translation table. The
[ENA file report](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=DRR186133&result=read_run&fields=run_accession,tax_id&format=json)
must return exactly one row matching the run accession. MinTx looks up its
`tax_id` in [ENA Taxonomy](https://www.ebi.ac.uk/ena/taxonomy/rest/tax-id/3702),
checks the returned `taxId` and accepts only a supported NCBI table from
`geneticCode`. It ignores the mitochondrial and plastid tables. For example,
DRR186133 maps to taxon 3702 and code 1. Taxon 5911 uses code 6.

All commands that download runs can populate `DIR/RUN/ena-taxonomy.json`.
SRA and SRA Lite share this record. MinTx prints the accession, taxon and
nuclear code to stderr. A verified archive is always reused offline, even
if its metadata is missing or invalid. Failed lookups produce a warning
and leave the archive usable without caching a default. A later download
can supply missing metadata. Local paths, including archive filenames,
explicit paths into the cache and local `prefetch` directories, never
trigger inference.

For `assemble` and `long-quant`, **`--genetic-code ID` takes precedence**.
Otherwise MinTx uses the nuclear code from either library, falling back
to code 1. Conflicting public run codes require an explicit choice when
hybrid assembly uses ORFs, representatives or [marker completeness](completeness.md).
Choose the table explicitly for organellar data or mixed samples.

Assembly applies that code to ORF branching, extension, representatives
and completeness, including long-only consensus scoring. For `long-quant`
it controls representative ORFs and `--coding-rescue`. ORF starts default
to `atg` for code 1 and `table` for other codes unless you set `--orf-starts`.
The v3 assembly report records both settings when scoring ORFs. The
completeness summary always records the translation table. For standalone
FASTA analysis or replay, pass the same `--genetic-code` if it differs from 1.

## SRA qualities and pairing

MinTx uses `READ_START`, `READ_LEN` and `READ_TYPE` to split each spot.
It reuses the current VDB block for each column as it moves through
consecutive spots. Short-read assembly and quantification use both
`READ` and `QUALITY`. Long-read passes use only the sequence and layout
columns, so they skip decoding and validating quality values.

MinTx skips technical and empty segments.
One biological read gives a singleton, two give a pair, and more than
two fail. Singletons are retained even in paired libraries. A VDB read
error fails the read pass, including when it follows valid records.

[NCBI SRA Lite](https://www.ncbi.nlm.nih.gov/sra/docs/sra-data-formats/)
assigns Q30 or Q3 across a whole read. MinTx keeps both classes.
`--trim-quality` requires per-base qualities and is rejected for Lite.
Even with trimming off, overlap consensus uses qualities to resolve
disagreements. The two formats can therefore produce different assemblies.

## BAM

MinTx reads stored sequences and qualities with the built-in Rust
`noodles` libraries. It retains unmapped reads, skips secondary and
supplementary alignments, and restores
the original orientation before processing mates. Missing qualities are
treated as unavailable. Soft-clipped bases are retained. Hard-clipped or
previously discarded data cannot be recovered. Reference coordinates and
splice alignments do not guide assembly.

MinTx runs `samtools collate` on short-read BAM declaring `SO:coordinate`.
For other short-read BAMs, keep primary mates adjacent with matching QNAME
and complementary READ1/READ2 flags. A name-grouped header (`SO:queryname`
or `GO:query`) permits missing mates, which are kept as singletons.
If records are scattered and the header lacks sort information, group them
with `samtools collate -o grouped.bam input.bam` first. Collation may change
read order. For a comparison against FASTQ, preserve that same order.

Short-read archive reports include `input_pairs`, `input_singletons` and
`excluded_alignments`. Long-read reports include `long_excluded_alignments`
when alignments were skipped. Supply [one trimmed insert per long read](long_reads.md).

`samtools collate` can require substantial scratch space. Short-read
assembly and its quantification pass use `--scratch-dir` when provided.
Standalone quantification also accepts `--scratch-dir`. The MinTx
process memory and thread budgets exclude external tools.
