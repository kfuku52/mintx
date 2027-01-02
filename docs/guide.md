# MinTx guide

Start with the [paired FASTQ example](../README.md#quick-start-with-paired-fastq) to produce the full assembly, representatives, abundance estimates, confidence table and run report. To try MinTx without your own reads, use the [synthetic smoke test](#synthetic-smoke-test).

[Assembly](#assemble-short-reads) · [Outputs](#outputs) · [Quantification](#quantification) · [Marker completeness](completeness.md) · [Annotation](#optional-swiss-prot-annotation) · [Benchmarks](#benchmarks)

## Installation and requirements

Use a current stable Rust toolchain. Run the examples from the root of an authorized checkout.

```bash
cargo install --locked --path .
mintx --help
```

To build a local binary without installing it, use Cargo's release profile.

```bash
cargo build --locked --release
target/release/mintx --help
```

MinTx needs no external programs to assemble FASTA or FASTQ reads. It reads BAM directly, though coordinate-sorted short-read BAM requires `samtools collate`. Only SRA and SRA Lite need the `libncbi-vdb` shared library.

MinTx uses built-in HTTPS for public reads, BUSCO lineages and Swiss-Prot. Neither `curl` nor `wget` is required. To use `curl` explicitly, set `MINTX_CURL` to its absolute path. The [accession example](../README.md#sra-accession-workflow) can use ENA or DDBJ FASTQ and native annotation, so MinTx alone suffices.

Benchmark scripts require Python 3.10 or newer. CI tests them with Python 3.11. Depending on the workflow, benchmarking and annotation may also use Bowtie2, minimap2, Salmon, DIAMOND, rnaSPAdes, RNA-Bloom, Trinity or TransLiG.

## Resumable offline samples

See [Bulk RNA workflows](workflow.md) for run discovery, batch execution,
offline replay, common-catalog matrices, coding products, quality checks,
saturation and independent annotation.

Use [`mintx sample`](sample.md) for a local bulk RNA library or matched
short and long libraries. Keep the original flat short manifest or use
[long and hybrid JSON](sample.md#long-inserts-and-matched-hybrid-libraries).
Long support is experimental. Supply basecalled, split, adapter-trimmed
inserts and declare the platform. For example, with the hybrid manifest
from that guide and a local taxdump, run

```bash
mintx sample --manifest leaf-hybrid.json --taxdump taxdump-2026-12 -o leaf
```

Repeat with `--resume` to verify completed stages and continue. The
sample workflow selects the nuclear code from taxonomy, exports coding
products and can assess both catalogs from a local marker database.
Hybrid results keep short fragment TPM and long insert CPM separate.
The file prefixes and download options below apply to standalone commands.

## Assemble short reads

For paired FASTA or FASTQ, supply inward-facing mates in the same order. Mate IDs (the first token of each header) must match and remain nonempty after removing a trailing `/1` or `/2`. Omit `-2` for single-end reads.

```bash
mkdir -p work/mintx-v3
mintx assemble -t 4 \
  -1 reads_1.fastq.gz -2 reads_2.fastq.gz \
  -o work/mintx-v3/transcripts.fa \
  --report work/mintx-v3/report.tsv \
  --gfa work/mintx-v3/graph.gfa
```

Use `-i reads.bam` or `-i reads.sralite` for a library that records its own pairing. For a [public run](read_inputs.md#public-runs-and-interrupted-transfers), use `mintx assemble -i DRR028433 -o transcripts.fa`. Rerun the command to resume an interrupted download. See [read inputs](read_inputs.md) for gzip, bzip2, stdin, interleaved pairs and archive setup.

For short reads, `assemble` and `quant` default to `--read-source auto`. MinTx checks verified caches offline, then compares available ENA FASTQ.gz, DDBJ DRA FASTQ.bz2 and NCBI SRA (with VDB). Small HTTPS probes estimate transfer time. Rates can change, and the estimate excludes decompression. If a provider fails, MinTx can try another in the same command. Separate caches keep partial transfers for later runs. A lock conflict or unsafe path stops the command.

Use `--read-source ddbj` to fetch DRR016127 from DDBJ without VDB. You can also pin `ena` or `sra`. Pinning disables timing probes and switching, which helps when comparing read subsets across runs. Providers may differ in read order or filtering. DDBJ provides no upstream MD5 for these files. MinTx checks the complete bzip2 streams and records local digests for reuse. After an interruption, it can reuse a completed first mate once it reconfirms the file's identity with DDBJ. Only a verified library works offline. `--sra-lite` forces SRA Lite and conflicts with both FASTQ choices. Public `--long` accessions always require VDB. See [source selection](read_inputs.md#choosing-a-source) for checks and limits.

MinTx builds a sparse graph and uses fragments that span alternative paths to reconstruct transcripts. By default it uses up to four threads, chooses the k-mer length, detects paired overlaps and estimates whether to correct substitutions. The minimum output length is 150 bases. The default `--high-depth auto` checks local fragment support for short, incomplete paths.

For paired short reads alone, MinTx also checks for [redundant walks](v3_redundancy.md) before ORF selection. Check `--filtered removed.fa` and the report for exact containment, weak variants and incomplete walks. To retain more fragments or explore rare variants, compare a separate assembly with `--keep-short-fragments`. This also disables earlier paired fragment filters and branch retries.

By default, [`--trim auto`](v3.md#short-read-preprocessing) clips adapter sequence and terminal polyG, then trims low-quality tails when per-base scores are usable. MinTx drops a whole fragment if either read ends up shorter than 15 bases. The same setting applies to the short reads in hybrid assembly and to both abundance tables.

Use `--trim on` to require usable qualities throughout the short library, or `--trim-quality` alone for the legacy Q20-only filter. Repeat the same choice on standalone `quant`. To reproduce the previous standalone default, use `--trim off` on both commands.

```bash
mintx assemble -i reads.fq.gz --trim off -o control.fa
mintx quant -i reads.fq.gz --trim off --transcripts control.fa -o replay.tsv
```

See [assembly options and limits](v3.md) and the [migration notes](v3.md#migrating-development-commands).

### Optional short-read profile and phased FASTA

To choose representatives using existing short-read links, use
[`--representative-selection phase`](diversity_representatives.md#native-phase-selection).
It needs neither of the optional files below.

Use either option or both with regular, re-readable short-read files. This
paired example requests each output explicitly.

```bash
mintx assemble -1 R1.fq.gz -2 R2.fq.gz -t 4 --no-default-outputs \
  --representatives rep.fa --report report.tsv -o full.fa \
  --profile-out profile.json --phased-out alt.fa
```

[`--profile-out`](profile.md) describes variation in expressed RNA. With a
profile you may supply `--profile-individuals`, `--profile-ploidy` or
`--profile-strand`. Omit unknown metadata. The individual
heterozygosity (H) proxy requires `--profile-individuals 1` without declared
haploidy. RNA measurements cannot establish genomic H or DNA genotypes.

For short-only assemblies, [`--phased-out`](phasing.md) writes a separate
full FASTA that can differ at local SNPs. The primary catalog, representatives,
quantification and GFA stay unchanged. For
[offline samples](sample.md#optional-short-read-profile-and-phased-fasta),
keep both files outside the sample directory. See the
[validation results and costs](diversity_validation.md).

### Memory and temporary files

Without a memory budget, the graph stays in RAM. The default `--fragment-storage auto` moves large fragment buffers to temporary files. To reproduce the earlier storage and depth settings, use `--fragment-storage memory --high-depth off`.

On Linux and macOS, `--max-memory 8G` sets a [process memory budget](v3.md#run) for `assemble`, `quant`, `long-quant` or `completeness`. Short-read assembly and quantification can move large tables to disk. Use `--scratch-dir DIR` to choose an existing directory on a local SSD for short reads.

MinTx checks the resident set size (RSS) periodically and can temporarily exceed the budget. The remaining data, including long-read indexes, must fit in RAM. Use a scheduler or operating system limit if you need a hard cap.

### Alternative transcripts and genetic codes

For eukaryotic short reads without `--long`, [ORF branch selection](v3.md#orf-branch-selection) keeps the original FASTA records and can append candidate isoforms supported by fragments and an open reading frame (ORF). Use `--no-orf-branches` to disable it. Eukaryotic hybrid runs require `--orf-branches` to enable it. Prokaryotic and long-only runs skip it.

Before branch selection, [`--extend-orfs`](v3.md#experimental-orf-extension) can lengthen an existing eukaryotic transcript where fragments support a merge. For extension alone, use `--extend-orfs --no-orf-branches`.

Branch selection, extension and both forms of representative selection accept [all 27 NCBI genetic codes](v3.md#genetic-codes). Set `--genetic-code ID` for the whole input. Assembly and long-read quantification use the [public run’s nuclear code](read_inputs.md#nuclear-genetic-code-for-public-runs) when available. Local inputs default to 1.

### Experimental long reads

For a hybrid assembly, add `--long inserts.fq.gz --long-platform pacbio` to the paired example. Use inserts from the same sample. They can resolve alternative paths in the short-read graph. Add `--long-combined combined.fa` for a second FASTA that includes full-length consensus sequences missing from the graph.

For [long reads alone](long_reads.md#long-reads-alone), keep `--long` and omit both short-read files and `--gfa`. This mode discards singletons and can miss transcripts when reads are noisy or incomplete.

Use [`mintx long-quant`](long_reads.md#long-read-counts-and-partial-transcripts) to count long inserts against a fixed catalog, write a separate FASTA with fewer partial transcripts or choose representatives by long-read abundance. See [long-read settings](long_reads.md), the [PacBio and ONT comparison](long_reads_2026-12-23.md) and [filtering, representative selection and plant BUSCO results](long_extensions_2026-12-23.md).

## Outputs

With `-o sample.fa`, MinTx keeps the full transcript catalog in `sample.fa`. It puts these files beside it unless you override or disable them.

| Default file | Assembly mode | Override path | Disable |
|---|---|---|---|
| `sample.representatives.fa` | Short or hybrid | `--representatives` | `--no-representatives` |
| `sample.representative-map.tsv` | Short or hybrid | `--representative-map` | `--no-representatives` |
| `sample.quant.tsv` | Short or hybrid | `--quant-out` | `--no-quant` |
| `sample.representative-quant.tsv` | Short or hybrid | `--representative-quant` | `--no-quant` or `--no-representatives` |
| `sample.component-confidence.tsv` | Short or hybrid | `--component-confidence` | `--no-component-confidence` |
| `sample.report.tsv` | All | `--report` | `--no-report` |
| `sample.long-evidence.tsv` | Hybrid or long only | `--long-evidence` | `--no-long-evidence` |

MinTx removes a final `.gz` and one FASTA suffix (`.fa`, `.fasta`, `.fas` or `.fna`, case insensitive) to derive the prefix. It keeps other suffixes. With `-o sample.fa.gz`, every inferred name above ends in an additional `.gz`. Each explicit path sets its own location and compression. Even a custom representative FASTA leaves the map and group counts under the original prefix.

Use a fresh prefix. If any inferred path already exists, including a dangling symlink, MinTx stops before reading the library or fetching a run. To replace a file, give its path explicitly. A disabling flag conflicts with explicit requests for the disabled output. Use `--no-default-outputs` for the previous explicit-only behavior, including a FASTA-only run or a custom subset of files. For example, `mintx assemble -i reads.fq -o sample.fa --no-default-outputs --report stats.tsv` writes just the FASTA and report.

Graph export, rejected sequences, the supported catalog, extra hybrid FASTAs, marker assessment, annotation, Phred weighting and bootstraps remain opt-in. If no transcript passes the filters, the default FASTAs are empty, the data tables contain headers and the report records zero transcripts.

Run `mintx assemble --help` for the full option list. A `.gz` suffix selects gzip output for `assemble`, `completeness`, `quant`, `long-quant`, `select` and `representatives`. Other paths stay plain. MinTx finishes each file before replacing its destination.

For each explicitly named output, choose a new path or an existing regular file. Before writing results, MinTx checks the resolved paths and rejects directories, named pipes (FIFOs), sockets and device files. If the destination is a symbolic link to a regular file, MinTx replaces the link and leaves its target unchanged. You can still use pipes and standard input (`-`) for commands that support streamed reads.

MinTx records the destination entry’s metadata when it starts staging a file and checks again just before replacement. For a symbolic link, it compares the link itself. If MinTx detects a creation, deletion, replacement or edit, it reports the path and discards its staged file. This best-effort check takes no lock and can miss changes that leave the metadata unchanged or occur after the final check.

MinTx creates missing parent directories. Even in `part/../result`, `part` must be usable as a directory. It cannot be a file, a dangling symbolic link or another file output.

Give each output a distinct path. MinTx checks for aliases of inputs and other outputs, including hard links and symbolic links. When you supply a run accession to `assemble`, `quant` or `long-quant`, keep results outside all eligible run caches or the local prefetch directory to protect the reads and their metadata. If the output is a symbolic link, both the link itself and its target must be outside that directory. For local read files, you can save results alongside the reads.

| Assembly option | Output |
|---|---|
| `-o`, `--output` | Primary transcript FASTA. |
| `--report` | Run settings, stage counts and timings. |
| `--component-confidence` | Transcript length, segments, fragment bridges and mean depth in a TSV. |
| `--gfa` | Compacted graph and transcript paths in GFA1 format. |
| `--filtered` | Rejected candidates and reasons for rejection. |
| `--representatives` | One full transcript per inferred group. |
| `--representative-map` | Group membership and ORF lengths. Requires enabled representatives. |
| `--completeness-out` | Native marker summary for the primary catalog. Explicit `--representatives` or marker-aware selection adds the subset. Requires `--lineage`. |
| `--marker-out` | Per-marker calls and hits. Requires `--completeness-out`. |
| `--quant-out` | Fragment counts and transcripts per million (TPM) for the final assembly. |
| `--representative-quant` | Group totals and the representative's share of TPM. Requires enabled representatives. |
| `--annotation-out` | [Swiss-Prot matches](#optional-swiss-prot-annotation) in plain or gzip-compressed TSV for the primary FASTA, or for the final subset if you specify `--representatives`. |

To rename the per-transcript diagnostics, add `--component-confidence work/mintx-v3/confidence.tsv` to the assembly example. Transcripts can share graph segments, so mean depth alone is unreliable as an expression estimate.

### Representatives and smaller catalogs

Use `--representatives reps.fa --representative-map groups.tsv` to name the subset and map explicitly. MinTx keeps the full assembly and writes one [representative transcript](v3.md#representative-transcripts) per inferred isoform group. Shared sequence can group similar genes together. If you have gene IDs, use [`mintx representatives`](v3.md#with-gene-assignments) on an existing FASTA to select one transcript per assigned gene.

With paired short reads alone, `--organism prokaryote` favors longer transcripts when choosing representatives because several coding regions can share one transcript. `--keep-short-fragments` retains the previous ORF-first ranking. Use the full catalog when missing a coding region would be costly.

For a base or record limit, [`mintx select`](v3.md#ranking-a-catalog) ranks transcripts using a MinTx abundance or confidence table. It preserves the IDs and the full catalog. With an abundance table, add `--require-fragment-support` to keep only transcripts with at least one unique or ambiguous fragment.

Use [`--representative-grouping distinct`](v3.md#distinct-grouping) during assembly to keep some coding paths separate. For a smaller catalog that can retain several members per group, pass the assembly's map to [`mintx select --coding-map`](v3.md#coding-enriched-catalogs). Use the same full FASTA and pass its `--component-confidence` table as `--support`.

[`--coding-map` filters redundant proteins by default](v3.md#protein-filtering). Explicit `--protein-filter` gives the same result. Pass `--assembly-report report.tsv` to inherit the genetic code and ORF starts from the matching v3 `assemble --report` file. MinTx needs the explicit path. Without it, match both settings with `--genetic-code` and `--orf-starts`. The report conflicts with either flag.

For `select`, using fragment counts and enabling [recovery](v3.md#optional-recovery) are both opt-in. This example uses both on the same full assembly.

```bash
mintx assemble -1 R1.fq.gz -2 R2.fq.gz -o full.fa \
  --representatives reps.fa --representative-map groups.tsv \
  --component-confidence confidence.tsv --report report.tsv --quant-out counts.tsv
mintx select --transcripts full.fa --support confidence.tsv \
  --coding-map groups.tsv --assembly-report report.tsv \
  --fragment-counts counts.tsv --recovery balanced --ranking ranks.tsv -o balanced.fa
```

- `--fragment-counts` takes a full MinTx short-read fit. Selection never searches for counts or reruns quantification. Graph depth still determines rank.
- `--recovery balanced` can remove weak partial transcripts as well as recover candidates. `--recovery sensitive` keeps the original survivors and can increase duplication. See the [recovery results](selection_recovery.md) and [six-species protein comparison](protein_selection.md). Keep the full FASTA for short transcripts and alternative isoforms.
- Protein filtering appends `protein_witness` to the ranking. To reproduce the [earlier coding results](representative_selection.md) and seven-column ranking, use `--coding-map groups.tsv --no-protein-filter` and omit the report, translation, count and recovery options.

## Quantification

Use the same full catalog across samples. By default, `assemble` rereads the short library after writing the FASTA. Use `--no-quant` to skip that pass. The assembly remains available if quantification fails. Use `mintx quant` for each additional sample.

```bash
mintx assemble -1 R1.fq.gz -2 R2.fq.gz -o transcripts.fa --quant-out counts.tsv
mintx quant --transcripts transcripts.fa -1 other_1.fq.gz -2 other_2.fq.gz -o other.tsv
```

To rename the representative files and group totals, add `--representatives reps.fa --representative-map groups.tsv --representative-quant totals.tsv` to the assembly command. For the second sample, keep the full `transcripts.fa` and add `--representative-map groups.tsv --representative-quant other-totals.tsv` to `mintx quant`. The [quantification guide](quantification.md) covers input replay, group totals and method limitations.

Both commands automatically test for [fragment-end sequence and GC bias](quantification.md#short-read-bias-correction-quality-scores-and-bootstraps) and apply only supported corrections. Use `--no-bias` to disable both. Phred weighting and bootstraps are optional.

### Limit the reads in each pass

Use either `--max-reads N` or `--max-bases N` to process a [prefix of the short reads](read_inputs.md#short-read-limits). Omit both for the whole library.

- A pair counts as two reads or the sum of both original lengths. A singleton counts as one read or its original length.
- MinTx skips technical segments and counts before trimming or filtering.
- MinTx includes an exact fit and stops before the first fragment that would exceed the limit. An odd read limit rounds down for paired data.

Assembly and integrated quantification inherit the common limit. Override it with `--assembly-max-reads` or `--assembly-max-bases` for assembly and `--quant-max-reads` or `--quant-max-bases` for quantification. Use one unit per pass and give a positive integer or `unlimited`.

The first command builds a catalog from the first 500,000 pairs and estimates abundance from all pairs. The second selects up to 100 transcripts. The third quantifies the full catalog using up to 15 billion input bases.

```bash
mintx assemble -1 R1.fq.gz -2 R2.fq.gz --max-reads 1000000 \
  --quant-max-reads unlimited -o catalog.fa.gz --quant-out counts.tsv.gz
mintx select --transcripts catalog.fa.gz --support counts.tsv.gz --max-records 100 -o top.fa.gz
mintx quant --transcripts catalog.fa.gz -1 R1.fq.gz -2 R2.fq.gz \
  --max-bases 15000000000 -o first-15Gb.tsv.gz
```

## Estimate transcriptome completeness

For [native estimates](completeness.md), add `--lineage NAME_OR_PATH --completeness-out summary.tsv.gz` to assembly or run `mintx completeness` on an existing FASTA. The default assessment covers only the full catalog, even when assembly writes representatives automatically. Add `--representatives reps.fa` to compare both sets. This path is an output for assembly and an input for standalone evaluation. Choosing `--representative-selection marker-aware` during assembly also reports both sets.

```bash
mintx assemble -1 R1.fq.gz -2 R2.fq.gz -o full.fa.gz \
  --representatives reps.fa.gz --representative-map groups.tsv.gz \
  --lineage ./embryophyta.tar.gz --completeness-out summary.tsv.gz \
  --representative-selection marker-aware
```

Omit the last option for standard selection. [Marker-aware selection and replay](completeness.md#marker-aware-selection-and-replay) can recover complete markers within existing groups. The same markers influence selection and scoring, so use independent evidence to judge accuracy.

## Optional Swiss-Prot annotation

Add `--annotation-out swissprot.tsv` to `mintx assemble` to search the full `-o` FASTA. To search only the final representatives, explicitly supply `--representatives reps.fa`. Automatic representative files and marker-aware selection alone leave the search on the full catalog. Annotation runs after assembly and quantification and leaves transcript selection unchanged.

Use `--annotation-out swissprot.tsv.gz` with either search method to gzip the same headerless TSV. The suffix on the annotation path controls compression independently of `-o`.

| Search | During assembly | On an existing FASTA |
|---|---|---|
| DIAMOND blastx (default) | `--annotation-mode diamond` | `--mode annotate` |
| Built-in alignment | `--annotation-mode native` | `--mode native` |

DIAMOND requires `diamond` on `PATH` or `--diamond-bin PATH` and reuses a disk index. Native search needs only MinTx and the protein FASTA. It builds an index in RAM on each invocation, outside the assembly `--max-memory` budget. Native search took longer in the [fly benchmark](protein_search.md#paired-timing). When both searches excluded the fly species from Swiss-Prot, the [top accessions agreed](protein_search.md#agreement-on-assembled-transcripts) for 961 of 1,171 clear DIAMOND hits.

Assembly passes its `-t` budget and [genetic code](#alternative-transcripts-and-genetic-codes) to the search. To repeat annotation without reassembling, use the same query FASTA, Swiss-Prot release and translation table. These commands search the representatives from the [accession example](../README.md#sra-accession-workflow). Substitute `transcripts.fa` to search the full assembly.

```bash
mintx swissprot annotate --query reps.fa --mode native \
  --threads 4 --genetic-code 1 --evidence-out native.tsv.gz
mintx swissprot annotate --query reps.fa --mode annotate \
  --diamond-threads 4 --genetic-code 1 --evidence-out diamond.tsv
```

For `swissprot annotate`, `--threads` is an alias for `--diamond-threads` in both searches. The default is one thread and `0` selects available parallelism. `--genetic-code ID` defaults to 1 and applies to the query and all additional `--candidate-fasta LABEL=PATH` inputs.

Repeat `--candidate-fasta LABEL=PATH` to annotate optional FASTAs. If a candidate is missing, zero bytes long or not a regular file, MinTx reports its label, path and reason on standard error and continues with the query and remaining candidates. Skipped candidates produce no evidence files or summary rows.

By default, MinTx appends `.swissprot.tsv` to each annotated FASTA path and writes `QUERY.swissprot.candidates.tsv` beside the query when at least one candidate is annotated. Use `--evidence-out PATH` for the query evidence and `--candidate-summary PATH` for the summary. End either path in `.gz` to gzip that table independently. Candidate evidence sidecars remain plain TSV.

Before downloading the database or writing results, MinTx rejects any output path, including a default sidecar, that aliases or overlaps a requested candidate path, even one it skips.

MinTx passes nonstandard tables to [DIAMOND blastx](https://github.com/bbuchfink/diamond/wiki/3.-Command-line-options) with `--query-gencode`. If DIAMOND reports an invalid code (observed for 15 and 27–33 with DIAMOND 2.2.8), MinTx issues a warning, translates all six frames into a temporary protein FASTA and runs DIAMOND blastp. Other DIAMOND errors stop the run.

After blastp, MinTx restores nucleotide query coordinates and signed frames and keeps the best hit per subject for up to five subjects per transcript. Filtering and E-values apply to each protein frame and can differ from blastx.

Standalone `--mode sketch` is a legacy approximation based on shared peptide 5-mers across six frames. Definite stops and ambiguous codons break the words. `--sketch-max-query-fanout` skips words shared by more than the specified number of queries (0 disables the limit). The sketch's synthetic coordinates, identity, scores and E-values are unsuitable for alignment statistics. `--mode off` skips annotation.

See the [14 evidence fields](protein_search.md#evidence-fields) for column order and coordinate units.

### Shared database cache

Use `--db-dir DIR` or set `MINTX_DB_DIR` for the shared [lineage](completeness.md#lineages-and-cache) and Swiss-Prot cache. `--no-auto-download-db` prevents downloads of either database. Public read downloads use a [separate cache](read_inputs.md#cache-and-resume).

Run `mintx db ensure swissprot` to cache the FASTA in advance, or `mintx db ensure swissprot --diamond-db` to prepare the DIAMOND index too. Both annotation commands accept `--swissprot-fasta PATH` for a local plain or gzipped FASTA. Keep each version in a separate directory because MinTx reuses an existing `uniprot_sprot.dmnd` beside the FASTA.

Cache writers take an operating system file lock. Finish older MinTx writers before upgrading a shared cache and leave the persistent `.flock` file in place.

After an interrupted Swiss-Prot HTTPS download, rerun the command with the same cache, release label and URL. Keep the hidden `.part` file and its `.part.resume` checkpoint together. Resuming requires a known size and a strong ETag. MinTx checks the saved prefix and requests the next byte range with `If-Range`. Without a usable validator, it starts from the beginning. A local mirror is copied in full.

MinTx checks the FASTA header and reads through the gzip trailers before installing the archive. It records the file identity for reuse. A damaged archive cannot be used offline.

If `uniprot_sprot.fasta.gz` is missing from the managed cache, MinTx checks `uniprot_sprot.dmnd` before copying or downloading a new FASTA. A reusable index or an invalid entry such as a broken link stops installation, even without `--diamond-db`, because a later search could reuse the wrong index. A plain empty index file is safe to rebuild.

If an index prevents recovery of a missing or damaged FASTA, leave the old cache intact and use a new directory. For example, run `mintx db ensure swissprot --db-dir fresh-db --diamond-db` and use `--db-dir fresh-db` for subsequent searches.

## Benchmarks

Development prioritizes biological RNA-seq. The evaluation covers recovery of expressed transcripts, splice-junction precision and recall, how well paired reads map back to the assembly, redundancy, chimeras, elapsed time and peak memory. SIRV/ERCC spike-ins check structure and abundance. Simulations isolate error correction, isoforms, repeats, strand handling and known path failures. A missing required metric blocks adoption of a change.

```bash
# Build the benchmarked binary.
cargo build --locked --release

# Inspect the real-RNA-seq assembler runner and evaluator.
python3 bench/run_real_rnaseq_assemblers.py --help
python3 bench/evaluate_real_rnaseq_assemblies.py --help

# Prepare and evaluate the public SIRV/ERCC biological run.
python3 bench/prepare_public_spike_in.py --help
python3 bench/run_spike_in_benchmark.py --help
```

For a fair assembly-only comparison, use the minimal conditions in [`bench/assemble_defaults.py`](assemble_defaults.md). The full conditions include the extra files and second read pass.

Historical studies pin `bench/run_real_rnaseq_assemblers.py`. It times the CLI defaults, including quantification and sidecars on newer binaries. It removes large intermediate files after successful runs by default and records wall time, peak RSS, retained output size and input hashes. See [how to compare assemblies](v3.md#compare-assemblies) for tool paths and workflow examples.

### Scoring and limitations

The [README comparison](../README.md#comparison-on-real-rna-seq-data) uses the eight eukaryotic samples in the [low-depth study](v3_low_depth_2026-12-22.md). In the [raw TSV](evidence/v3_low_depth_2026-12-22.tsv), these rows have `group` set to `真核`. The MinTx row uses `Mintx 既定` from commit `b70f6c99`. The separate `Mintx 追加除外` runs applied an extra filter. The study informed the choice of default filter.

Each assembler received the same 1 million read pairs per sample. References were used only for scoring.

- **Recovery.** Eligible references were nuclear transcripts with Salmon TPM of at least 1. A match required at least 95% identity over at least 100 bases and at least 90% coverage of both sequences. Each reference and each output could count once. The table sums `recovered` and all output FASTA `records` across samples.
- **F1.** For each sample, F1 (%) equals `200 × recovered / (eligible + records)`. The table reports the unweighted mean of the eight scores. All outputs enter the denominator. Unmatched records can include real transcripts missing from the annotation.
- **Time and memory.** Assembly wall time (`elapsed_s`) excludes input decompression, queue time and scoring. Job peak resident memory (`job_maxrss_mib`) comes from SHIROKANE job accounting. Both columns report medians across samples.

Each condition ran once with four slots on SHIROKANE. Jobs ran on different nodes, which may explain small timing differences. There was one sample per species, and three samples had uncertain strain matches. Results can vary with the sample and reference annotation. These runs do not establish how the current build performs or how the assemblers rank at higher read depths.

### Other comparisons

The [assembler comparison](assembler_comparison.md) explains how MinTx, four other assemblers and the retired v2 engine build graphs and select paths. It covers closed syncmers and is in Japanese.

In the [December comparison](v3_transfer_2026-12-20.md), v3 recovered more expressed reference transcripts than v2 balanced and rnaSPAdes in all seven real-data conditions. Its splice-junction precision was lower than that of rnaSPAdes in six. The [simulations](v3_simulations_2026-12-20.md) also showed losses against v2 when each reference required a distinct output.

- [Assembly algorithms and Rust API](v3.md)
- [Local runtime, memory use and output checks](v3_efficiency_2026-12-21.md)
- [SHIROKANE pilot results](v3_default_pilot_2026-12-21.md)
- [Multispecies benchmark plan](v3_multispecies_plan.md)
- [Historical benchmark records](https://github.com/kfuku52/mintx/blob/ecc4232ed84b7114eeeb492aab9426f96594162f/docs/benchmarking.md)

## Synthetic smoke test

Generate paired reads, assemble them and compare the assembly with the known transcripts.

```bash
mkdir -p work
mintx simulate \
  -o work/sim \
  --transcripts 32 \
  --fragments 10000 \
  --read-len 100

mintx assemble \
  -1 work/sim_1.fq \
  -2 work/sim_2.fq \
  -o work/sim.mintx.fa

python3 bench/evaluate_sim.py \
  --truth work/sim.transcripts.fa \
  --assembly work/sim.mintx.fa \
  --out work/sim.eval.tsv \
  --per-transcript-out work/sim.per-transcript.tsv \
  --per-record-out work/sim.per-record.tsv \
  -k 27
```

For a consistent set across retries or process termination, use `mintx simulate -o work/sim --atomic-generation`. Read `work/sim.current` once and open all three files under the directory it names. The public-read preparer offers the same option with a pointer named `CURRENT` inside its output directory. Previous generations stay readable until you remove them. The default flat layout stages the complete set before replacing files individually.
