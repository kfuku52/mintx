# Read inputs

Use `-i` (also `--input` or `-1`) for one short-read library in `assemble`
or `quant`. Use `--long` for one library of long inserts in `assemble` or
`long-quant`. A hybrid assembly takes both. The transcript catalogue for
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
| Public short-read run | `-i DRR028433` | None for ENA FASTQ, `libncbi-vdb` for SRA |
| Public long-read run | `--long SRR18961263` | `libncbi-vdb` |

MinTx identifies local archives by suffix. BAM, SRA and public runs already
describe the library layout. Omit `-2` and `--interleaved` for these inputs.
For separate or interleaved FASTA/FASTQ pairs, MinTx uses the first token
of each header as the mate ID. After removing a trailing `/1` or `/2`,
both IDs must be nonempty and match. Interleaved files must contain
consecutive R1 then R2 records with no missing mates.

If FASTA/FASTQ parsing or decompression fails, MinTx reports the read
number for single-end and long reads, or the pair number and failing mate
for separate and interleaved pairs. Numbering starts at 1 in input order.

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
For public runs, MinTx downloads and verifies the entire SRA archive or
all ENA FASTQ files before applying `--max-reads` or `--max-bases`.
These limits do not reduce the download size.

## SRA setup

Install the [NCBI VDB](https://github.com/ncbi/ncbi-vdb) shared library
for the same CPU architecture as MinTx. For example, use the `ncbi-vdb`
package from Bioconda. MinTx checks that it can load the library before
downloading an SRA archive. It looks in `$CONDA_PREFIX/lib` and then uses
the system loader. To override discovery, set `MINTX_VDB_LIBRARY` to the
full path of the library file.

```bash
# Linux
export MINTX_VDB_LIBRARY="$CONDA_PREFIX/lib/libncbi-vdb.so"
# On macOS use libncbi-vdb.dylib instead.
```

Local and cached SRA archives use the same reader. It reads each spot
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

Use a bare run accession (`SRR`, `ERR` or `DRR` followed by digits).
For both `-i` and `--long`, MinTx checks the current directory first and
follows symlinks. A local file, named pipe or other non-directory input
takes precedence, even with `--sra-cache`. If MinTx cannot inspect the
entry or resolve a symlink (for example, a dangling link or a loop),
it reports a local error without attempting a public lookup.

If the name resolves to a directory, MinTx expects the `prefetch` layout
of `RUN/RUN.sra` or, with `--sra-lite`, `RUN/RUN.sralite`. A missing
archive is an error. Specifying `--sra-cache DIR` bypasses this directory
check and treats the name as a public run, just as when no local entry
exists. Use an explicit path such as `./ERR42` to require a local input.
For controlled data or archives needing other credentials or dependencies,
prepare the files with the SRA Toolkit first.

When a hybrid assembly pairs a public run with a local library, MinTx
checks the local paths, including any `-2` mate, before looking up the run
or creating its cache.
A missing path, dangling symlink, unexpected directory or missing `prefetch`
archive stops the command and leaves existing outputs untouched. This check
uses filesystem metadata only. It leaves stdin (`-`) and pipes unread.

MinTx uses its built-in HTTPS client for lookups and downloads. `curl`
is optional. To use it, set `MINTX_CURL` to the absolute path of the
`curl` executable.

### Choosing a source

`--read-source` selects the source for a public short-read run supplied
with `-i` to `assemble` or `quant`. It has no effect on local files.

| Option | Source |
|---|---|
| `--read-source auto` (default) | SRA if MinTx can load `libncbi-vdb`, otherwise ENA FASTQ |
| `--read-source ena` | Gzipped FASTQ from the European Nucleotide Archive (ENA), without VDB |
| `--read-source sra` | An NCBI SRA archive, which requires `libncbi-vdb` |

MinTx chooses the source before checking the cache. It does not switch
sources if a lookup or download fails. To reuse cached ENA files after
installing VDB, specify `--read-source ena`.

Public `--long` accessions always use SRA and require VDB, even in a
hybrid assembly with `--read-source ena`.

SRA downloads include full qualities by default. `--sra-lite` selects
SRA Lite for all run accessions in the command. It overrides `auto`,
requires VDB and cannot be combined with `--read-source ena` for a public
short-read run. If the requested SRA format is unavailable, the command fails.

### ENA FASTQ availability

ENA does not provide FASTQ files for every public run. MinTx requires an
[ENA file report](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/file-reports.html)
of at most 64 KiB with exactly one row for the requested run. Each file
needs a path (`fastq_ftp`), byte count (`fastq_bytes`) and MD5 checksum
(`fastq_md5`). MinTx downloads the files over HTTPS from
`ftp.sra.ebi.ac.uk/vol1/fastq/`. It accepts two layouts.

- `SINGLE` requires one file, `RUN.fastq.gz`.
- `PAIRED` requires exactly `RUN_1.fastq.gz` and `RUN_2.fastq.gz`.
  MinTx reads them in mate order even if the report lists them in reverse.

MinTx rejects missing or duplicate mates, split files, paired runs in a
single interleaved file and extra files containing orphan reads. If the
files are unavailable or the layout is unsupported, try `--read-source sra`
with VDB or supply local reads.

### Cache and resume

Use `--sra-cache DIR` for either source. The default is
`$XDG_CACHE_HOME/mintx/sra` or `~/.cache/mintx/sra`. MinTx creates a
private subdirectory per run and takes an exclusive lock during verification
and transfer. A concurrent request for that lock fails with a diagnostic.

- For **ENA FASTQ**, MinTx stores single-end reads in `DIR/ena/RUN/RUN.fastq.gz`
  and pairs in `DIR/ena/RUN/RUN_1.fastq.gz` and `DIR/ena/RUN/RUN_2.fastq.gz`.
  It saves `DIR/ena/RUN/filereport.json` only after every file matches
  the reported size and MD5.
- For **SRA**, MinTx queries NCBI for the archive's size, MD5 and public
  HTTPS locations. It stores the verified archive as `DIR/RUN/RUN.sra` or
  `DIR/RUN/RUN.sralite`. A matching `.verified` file holds the size and MD5.

Leave `.lock` and the run files in place while MinTx is running. At the
start of installation, MinTx records the presence and metadata of each
destination, including the verification record. It rechecks the lock and
all these paths before installing each file and before saving the record.
If a file appears, disappears or changes unexpectedly, MinTx stops, even
if it has yet to download that file. It can still replace unchanged stale files.
MinTx rejects symlinks and special files. On Unix it also rejects hard
links and a replaced lock.

MinTx compares size and, where available, modification time. On Unix it
also compares device, inode and status change time. This catches common
same-size edits and replacements without hashing files again. MinTx ignores
access time, so reading a file is safe. Changes that preserve the checked
metadata or occur after the last check, including just before a rename,
can go undetected.

If a check fails, wait for all users of the cache to finish, inspect the
reported path and correct it before retrying.

For `assemble`, `quant` and `long-quant`, result paths (including optional
outputs) cannot be inside a selected run directory or name that directory
or any of its parents. MinTx checks all selected runs, including both hybrid
libraries, before creating cache directories, taking locks or downloading.

Before looking up a public run, `assemble` also checks every result path
against local reads (including both mates), the local lineage, Swiss-Prot
inputs and reserved database paths. This catches hard links to input files
and results inside lineage, index or lock directories. MinTx checks again
with the resolved read files.

Keep the files and verification records together. For offline reuse, MinTx
rechecks each file's size and MD5 against `filereport.json` or the
`.verified` file. If the record is missing or invalid, or a file fails
either check, MinTx requests fresh metadata. To free space, remove the
run's cache subdirectory when no process is using it.

**After an interruption, rerun the same command with the same cache.**
MinTx keeps a hidden `.part` file keyed by name, size and MD5. Leave the
adjacent `.part.resume` checkpoint in place. MinTx rechecks the saved prefix
on reopening and discards bytes beyond the checkpoint. It can also finish
older read partials using the reported size and MD5.

MinTx rotates through available mirrors. It requests up to 16 MiB at a time
when resuming, reducing the range to as little as 1 MiB after failures.
The built-in client checks the returned byte range, total size and encoding
before appending. It sends a strong ETag back to the same URL with
`If-Range` when available. A disconnect can leave a longer usable prefix.
If the server ignores the range, the validator changes or the MD5 fails,
MinTx can restart from zero once.

Successful ranges need no retry delay. A failed request counts as a stall
if it adds less than 1 MiB beyond the furthest saved offset. MinTx normally
stops after four consecutive stalls. If every stall is a connection failure
such as a timeout, refusal or disconnect before the first body byte, MinTx
allows eight stalls. A short body or invalid range keeps the four-stall
limit. Retry delays start at one second and double up to 30 seconds. A
permanent error skips the delay and MinTx tries another mirror if available.

Each file still has a limit of 32 failed requests and a 24-hour transfer
deadline. Only files that match both size and MD5 receive their final names.
Assembly restarts from the beginning.

### Nuclear genetic code for public runs

For ENA FASTQ, MinTx uses `tax_id` from the same file report. A missing
or invalid `tax_id` leaves the reads usable without an inferred code.
When downloading SRA without cached taxonomy, MinTx requests a separate
[ENA file report](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=DRR186133&result=read_run&fields=run_accession,tax_id&format=json)
with exactly one row matching the run accession. MinTx looks up the
`tax_id` in [ENA Taxonomy](https://www.ebi.ac.uk/ena/taxonomy/rest/tax-id/3702),
checks the returned `taxId` and accepts only a supported NCBI table from
`geneticCode`. It ignores the mitochondrial and plastid tables. For example,
DRR186133 maps to taxon 3702 and code 1. Taxon 5911 uses code 6.

All commands that download runs can cache the result. SRA and SRA Lite
share `DIR/RUN/ena-taxonomy.json`. For ENA FASTQ, the taxon in
`DIR/ena/RUN/ena-taxonomy.json` must match the one in `filereport.json`.
MinTx prints the accession, taxon and nuclear code to stderr.

MinTx reuses verified reads offline even if the taxonomy record is missing
or invalid. Failed lookups produce a warning and leave the reads usable
without caching a default. A later download can supply missing metadata.
Local paths, including archive filenames, explicit paths into the cache
and local `prefetch` directories, never trigger inference.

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
