# Read inputs

Use `-i` (also `--input` or `-1`) for one short-read library in `assemble`
or `quant`. Use `--long` for one library of long inserts in `assemble` or
`long-quant`. A hybrid assembly takes both. The transcript catalogue for
quantification remains FASTA.

For [offline samples](sample.md#long-inserts-and-matched-hybrid-libraries)
use manifest paths to regular files. Short libraries accept FASTQ and
local SRA Full/Lite. Long libraries also accept FASTA and single-insert
BAM. Long and hybrid samples require basecalled, split, adapter-trimmed
inserts. The manifest declares the library type and platform. All SRA
passes use offline VDB. The stdin and public run options below apply to
standalone commands.

| Library | Example | Additional runtime requirements |
|---|---|---|
| Single-end FASTA or FASTQ | `-i reads.fq.gz` | None |
| Inward-facing pairs | `-1 R1.fq.gz -2 R2.fq.gz` | None |
| Interleaved pairs | `-i pairs.fq.gz --interleaved` | None |
| Uncompressed FASTA or FASTQ on stdin | `-i -` or `--long -` | None |
| BAM with adjacent mates, or long-read BAM | `-i reads.bam` or `--long inserts.bam` | None |
| Coordinate-sorted short-read BAM | `-i aligned.bam` | `samtools` with `collate -T` |
| Local SRA or SRA Lite | `-i run.sra` or `-i run.sralite` | `libncbi-vdb` |
| Public short-read run | `-i DRR028433` | None for ENA or DDBJ FASTQ, `libncbi-vdb` for SRA |
| Public long-read run | `--long SRR18961263` | `libncbi-vdb` |

Local FASTA and FASTQ reads can be plain, gzip (`.gz`) or bzip2 (`.bz2`).
MinTx streams compressed files, including concatenated members.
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

Only one read stream can use stdin. Short and hybrid assemblies quantify by
default. Use `--no-quant` to skip the second pass and its replay storage.
For integrated short-read quantification, MinTx reopens regular files and
cached accessions. With gzip FASTX and matching limits, it can reuse merged
fragments saved before substitution correction after checking the compressed
input bytes again. See [when fragments can be reused](quantification.md#reusing-reads).
If a FASTA/FASTQ input is stdin or a pipe, MinTx records the assembly prefix
in private, uncompressed scratch files, including both mates for separate
inputs. Quantification replays those bytes and continues on the original
stream if it needs more.
Allow space for the assembly prefix in `--scratch-dir` or the system temporary
directory. BAM and SRA require regular files for a second pass. Long-read
`--long-combined` and `--long-polish` also require a regular file.

## Short-read preprocessing

Standalone `assemble` and `quant` default to [`--trim auto`](v3.md#short-read-preprocessing).
They clip adapter matches and terminal polyG even on FASTA, SRA Lite and
BAM reads without scores. MinTx trims Q20 tails when it has usable
Phred+33 scores. It drops the whole fragment if any read ends up shorter
than 15 bases.
`--trim on` requires usable scores for every read, including both mates.
`--trim off` restores the earlier standalone read handling. The legacy
`--trim-quality` flag selects only Q20 tail clipping and conflicts with
every explicit `--trim` setting. Long inserts are unaffected.

MinTx checks mate IDs and applies the raw limit before preprocessing.
Each pass makes its own quality decision on that prefix. A larger second
pass can therefore change the decision as well as the number of fragments.
For stdin and pipes, MinTx replays raw FASTX and clips each copy once.
When it reuses verified gzip fragments, it keeps the assembly pass's
clipping and quality decisions.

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

Quantification overrides apply to both default abundance tables. They require
an enabled estimate, so with `--no-default-outputs` specify `--quant-out` or
`--representative-quant`.
Hybrid runs limit only the short-read library. Long-only commands reject
these flags. The separate `select --max-bases` option limits transcript output.

A prefix can reflect run order. It is unsuitable for random sampling or
checking the integrity of the full file. Determining the next fragment's
size can require reading it, including both mates. FASTX replay retains
that candidate in scratch so a larger second pass can still use it.
BAM pairing can require lookahead and collation can reorder records.
For public runs, MinTx downloads and verifies the entire SRA archive or
all ENA or DDBJ FASTQ files before applying `--max-reads` or `--max-bases`.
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
| `--read-source auto` (default) | Verified cache first, then available sources ranked by estimated transfer time |
| `--read-source ena` | Gzipped FASTQ from the European Nucleotide Archive (ENA), without VDB |
| `--read-source ddbj` | Bzip2 FASTQ from the DDBJ Sequence Read Archive (DRA), without VDB |
| `--read-source sra` | An NCBI SRA archive, which requires `libncbi-vdb` |

With `auto`, MinTx checks ENA, DDBJ and, when it can load VDB, full SRA
in that order. The first verified cache hit stays offline, even if
taxonomy is missing. On a miss, MinTx looks up eligible providers in
parallel with a five-second budget per provider. If the current ENA or
NCBI metadata verifies every file in place, MinTx repairs the missing or
invalid verification record without probing or downloading reads.
Otherwise, if several providers have data,
it requests up to 64 KiB from the first file of each by HTTPS Range GET
with a three-second timeout. The samples are discarded.

MinTx estimates time from the delay to the first byte, the rate for the
rest of the sample and the estimated bytes left to download. It credits
partial transfers and omits completed files that it can reuse. For example,
after an interruption on ENA mate 2, MinTx checks mate 1 against the current
report's size and MD5 before ranking sources. For incomplete ENA and SRA
files with checkpoints, it counts only the recorded prefix. A malformed
checkpoint gets no credit. MinTx checks the prefix hash when resuming,
so a damaged prefix can still make the estimate too optimistic.
For a sampled DDBJ file,
MinTx counts the checkpointed bytes only if the sample confirms the
strong ETag and total size. Each mate has its own checkpoint and validator.
MinTx assumes similar mate sizes when only one is known.
Small samples, buffering and changing server load can skew the ranking.
It excludes verification, decompression and analysis time. A source that
rejects ranges can still serve a full file if the preferred source fails.

MinTx logs choices and failures to stderr. Missing data, unsupported layouts,
lookup errors, failed integrity checks or repeated transfer failures can
lead to another source in the same invocation. Each attempt uses one
provider for the whole run. Unsafe cache paths, lock conflicts, unexpected
file changes and local I/O errors stop the transfer. This includes
`MINTX_CURL` failures to start, initialize or read its CA certificate file,
as well as local errors reading the helper's output pipe or checking its
exit status.
MinTx also stops if a signal terminates the helper or its wrapper cannot
execute curl (exit 126 or 127). If MinTx rejects a response before reaching
the end of the body, it waits up to 100 ms within the request deadline for
the helper's exit status. If a read times out, MinTx checks whether the
wrapper has exited even if another process still holds its output pipe
open. It cancels any still-running helper without draining the body.
Wrappers should write diagnostics to stderr and exit promptly. A later
error while reading or processing a verified library also stops the command.

Pin `ena`, `ddbj` or `sra` to use only that read source, without timing
probes or switching. This can matter for reproducibility. File formats, filtering,
read order and thus prefixes selected by read limits can differ. Keep
verified files to repeat an analysis on the same bytes. Pinning a source
still permits the optional [taxonomy lookup](#nuclear-genetic-code-for-public-runs).

Public `--long` accessions always use SRA and require VDB, including in
hybrids with short FASTQ reads. SRA defaults to full qualities.
`--sra-lite` forces SRA Lite for all public runs, requires VDB and conflicts
with `ena` and `ddbj` for public short reads. If the requested SRA format
is unavailable, the command fails.

### DDBJ FASTQ availability

For example, use `mintx assemble -i DRR016127 --read-source ddbj -o tx.fa`.
MinTx checks the matching public run entry at
`https://ddbj.nig.ac.jp/search/api/entries/sra-run/RUN` (up to 1 MiB).
It rejects duplicate run identity, access or distribution fields.
It accepts a single FASTQ distribution under the public DRA FASTQ tree on
that HTTPS host and checks its submission and experiment directory names.
The directory listing (up to 2 MiB) must link to exactly `RUN.fastq.bz2`
or both `RUN_1.fastq.bz2` and `RUN_2.fastq.bz2` for this run. MinTx ignores
commented-out links and rejects malformed link attributes, escaped filenames,
lone numbered mates, duplicates and orphan files. It constructs the file
URLs from the validated directory and exact names. It rejects redirects
and limits each compressed file to 1 TiB. DDBJ read retrieval needs no ENA
report.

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

Use `--sra-cache DIR` for all sources. The default is
`$XDG_CACHE_HOME/mintx/sra` or `~/.cache/mintx/sra`. MinTx creates a
private subdirectory per run and takes an exclusive lock during verification
and transfer. A concurrent request for that lock fails with a diagnostic.

- For **ENA FASTQ**, MinTx stores single-end reads in `DIR/ena/RUN/RUN.fastq.gz`
  and pairs in `DIR/ena/RUN/RUN_1.fastq.gz` and `DIR/ena/RUN/RUN_2.fastq.gz`.
  It saves `DIR/ena/RUN/filereport.json` only after every file matches
  the reported size and MD5.
- For **DDBJ**, the `.fastq.bz2` files stay compressed in `DIR/ddbj/RUN/`.
  MinTx decodes every bzip2 member through its final CRC before installing
  each file. It writes sizes and SHA-256 digests to `fastq.verified.json`
  after all files pass. These files lack an upstream MD5. The checks detect
  damaged streams and later local changes. They cannot verify the original
  contents against an independent reference or detect every server-side
  omission. Verification also takes time before the first reads are used.
- For **SRA**, MinTx queries NCBI for the archive's size, MD5 and public
  HTTPS locations. It stores the verified archive as `DIR/RUN/RUN.sra` or
  `DIR/RUN/RUN.sralite`. A matching `.verified` file holds the size and MD5.

Leave `.lock` and the run files in place while MinTx is running. Before
lookup, MinTx records the presence and metadata of each destination,
including verification records and, on a cache miss, `ena-taxonomy.json`.
It rechecks the private cache directories, lock and destinations before
installing each file, updating checkpoints, saving verification or taxonomy
records, or switching sources. Before switching or returning a library,
MinTx also rechecks the other caches it still holds locked.
MinTx starts watching partial files and
checkpoints as soon as their names are known, before any range probes.
Before saving a checkpoint, MinTx rechecks the active partial's identity
and length and checks the checkpoint against its own last update. On Unix,
the permissions and ownership of the partial and lock must stay unchanged
throughout the transfer. MinTx tracks file metadata from the start of MD5
verification through installation.
Before rolling back a failed response or
switching providers, MinTx rereads the partial and verifies its SHA-256 digest.
This extra disk read can take time for a large partial file.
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

For `assemble`, `quant` and `long-quant`, result paths (including [inferred sidecars](guide.md#outputs) and optional
outputs) cannot be inside any eligible run directory or name that directory
or any of its parents. A result file cannot be a hard link to an entry
in an eligible run cache, even when another cache supplies the reads.
Output directories must also stay outside run caches. In `auto` mode, if
an output such as `DIR/ddbj/counts.tsv` needs a missing provider directory,
MinTx creates that directory with private permissions even on an offline
ENA hit. A directory required by `--sra-cache work/../cache` such as
`work` cannot be a result file, even though `..` removes it from the final path.
MinTx checks every eligible cache, including both hybrid libraries,
before creating cache directories, taking locks or downloading.
MinTx rechecks output aliases after lookups and probes, before switching
providers and after each public run resolves. These checks cover all
eligible run directories, including the other hybrid library and unused
providers.

Before looking up a public run, `assemble` also checks every result path
against local reads (including both mates), the local lineage, Swiss-Prot
inputs and reserved database paths. This catches hard links to input files
and results inside lineage, index or lock directories. MinTx checks again
with the resolved read files.

Keep the files and verification records together. For offline reuse, MinTx
rechecks each file's size and digest against the saved record. A missing
or invalid record or a mismatch rules out that cache hit. If no verified
cache remains, MinTx requests fresh metadata. To free space, remove the
run's cache subdirectory when no process is using it.

**After an interruption, rerun the same command with the same cache.**
Partial downloads stay in separate provider directories. Leave the hidden
`.part` file and adjacent `.part.resume` checkpoint together. MinTx rechecks
the saved prefix on reopening. Before discarding an uncommitted tail or
resetting an invalid checkpoint, it checks that the file and checkpoint
stayed unchanged during verification.
ENA and SRA partials use the name, size and MD5 and can also resume older
downloads without checkpoints. DDBJ requires a valid checkpoint bound to
the same URL, total length, prefix hash and strong ETag. Without these,
an interrupted DDBJ download restarts from zero. A resumed response must
confirm the ETag and exact byte range. If a `MINTX_CURL` helper returns
only the body, MinTx discards that suffix and requests the whole DDBJ file.
Pin the provider to retry its partial even if another provider now has
a verified cache.

If the first DDBJ mate passed CRC validation before the second was
interrupted, MinTx can save its URL, strong ETag, length and SHA-256 in
`.mate1.verified.json`. For a complete response without `Content-Length`,
MinTx uses the verified file's length. On retry, MinTx checks the local bytes
and the current DDBJ listing. It confirms the length and ETag with the range
sample or a one-byte range request when there is no source comparison.
Only a match counts toward saved progress. Otherwise MinTx downloads
the first mate again. This temporary record cannot supply reads offline.
MinTx removes it after publishing the verified pair.

When resuming, MinTx requests up to 16 MiB at a time, reducing the range
to as little as 1 MiB after failures. In `auto`, MinTx keeps using an SRA
mirror that serves successful ranges and tries another on failure. Pinned
SRA, SRA Lite and public long reads rotate through available mirrors.
The built-in client checks the returned byte range, total size and encoding
before appending. It sends a strong ETag back to the same URL with
`If-Range` when available. A disconnect can leave a longer usable prefix.
If the server ignores the range, the validator changes or the MD5 fails,
MinTx can restart from zero once. In `auto` mode, MinTx also allows this
restart when a server rejects a resume request with HTTP 400 or 501
but may accept a full download.

Successful ranges need no retry delay. For automatic short-read selection,
MinTx allows up to three failed requests per file with short retry delays
and an eight-second connection or read timeout. It also checks progress
over intervals of at least eight seconds. A transfer below 1 KiB/s counts
as a failed request even if individual reads keep arriving. On a slow
connection, pin a provider to use the longer retry policy below without
this rate threshold. That policy also applies to SRA Lite and public long
reads.

A failed request counts as a stall
if it adds less than 1 MiB beyond the furthest saved offset. MinTx normally
stops after four consecutive stalls. If every stall is a connection failure
such as a timeout, refusal or disconnect before the first body byte, MinTx
allows eight stalls. A short body or invalid range keeps the four-stall
limit. Retry delays start at one second and double up to 30 seconds. A
permanent error skips the delay and MinTx tries another mirror if available.

This policy caps failed requests at 32 per file. All transfers have a
24-hour deadline per file.
Assembly restarts from the beginning.

### Nuclear genetic code for public runs

For ENA FASTQ, MinTx uses `tax_id` from the same file report. A missing
or invalid `tax_id` leaves the reads usable without an inferred code.
When downloading SRA or DDBJ FASTQ without cached taxonomy, MinTx requests a separate
[ENA file report](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=DRR186133&result=read_run&fields=run_accession,tax_id&format=json)
with exactly one row matching the run accession. MinTx looks up the
`tax_id` in [ENA Taxonomy](https://www.ebi.ac.uk/ena/taxonomy/rest/tax-id/3702),
checks the returned `taxId` and accepts only a supported NCBI table from
`geneticCode`. It ignores the mitochondrial and plastid tables. For example,
DRR186133 maps to taxon 3702 and code 1. Taxon 5911 uses code 6.

All commands that download runs can cache the result. SRA and SRA Lite
share `DIR/RUN/ena-taxonomy.json`. DDBJ uses `DIR/ddbj/RUN/ena-taxonomy.json`.
For ENA FASTQ, the taxon in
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
consecutive spots. Short-read assembly and quantification normally use
both `READ` and `QUALITY`. Long-read passes and automatic preprocessing
of declared SRA Lite skip decoding quality cells.

MinTx skips technical and empty segments.
One biological read gives a singleton, two give a pair, and more than
two fail. Singletons in paired libraries pass through the same short-read
filters as other singletons. A VDB read
error fails the read pass, including when it follows valid records.

[NCBI SRA Lite](https://www.ncbi.nlm.nih.gov/sra/docs/sra-data-formats/)
assigns Q30 or Q3 across a whole read. MinTx accepts both classes.
Auto ignores these scores for clipping, overlap consensus and placement.
It also checks for [Lite-like exports](v3.md#short-read-preprocessing).
Use the correct suffix. Both `--trim on` and `--trim-quality` reject
`.sralite` and public short runs requested with `--sra-lite`.
With `--trim off`, standalone overlap consensus retains its earlier use
of the supplied scores. Full and Lite can produce different assemblies.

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
