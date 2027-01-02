<p align="center">
  <img src="docs/assets/readme-header.png" alt="MinTx de novo transcriptome assembly" width="100%">
</p>

# MinTx

[![CI](https://github.com/kfuku52/mintx/actions/workflows/ci.yml/badge.svg?branch=main&event=push)](https://github.com/kfuku52/mintx/actions/workflows/ci.yml)
[![Rust stable](https://img.shields.io/badge/Rust-stable-blue.svg)](Cargo.toml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

**MinTx** (pronounced **min-tex**) assembles short RNA-seq reads into transcripts *de novo*, without a reference genome. Start with [paired FASTQ files](#quick-start-with-paired-fastq) or a [public run accession](#sra-accession-workflow).

Follow the top row from raw reads to transcript FASTA. Solid arrows lead to the default analyses. Dashed arrows show optional analyses and on-demand downloads of reference databases.

<p align="center">
  <img src="docs/assets/workflow.svg" alt="MinTx workflow from RNA-seq reads to transcripts, abundance estimates and optional analyses" width="100%">
</p>

- Clipping the **gold tail** and [correcting substitutions](docs/v3.md#read-correction) are separate steps. The figure groups three read contexts for illustration. MinTx uses 19-mer counts without aligning the reads or taking a majority vote. In this example, only A restores overlapping 19-mers seen at least twice. With correction enabled, assembly can therefore change the middle T to A.
- **White dots** on the read pair above the sparse graph mark [closed syncmers](docs/v3.md#how-paths-are-selected), a strand-invariant subset of k-mers. MinTx links consecutive syncmers in each read. The pair supports the blue path at the fork.
- The **BUSCO-like score** gives the percentage of lineage markers with a complete hit. Single-copy and duplicated markers each count once. In the six-frame search, the gold segments show a local match between a reverse-strand translation of `tx1` and a Swiss-Prot protein.

## Key features

- **[Input formats](docs/read_inputs.md).** Read single-end, paired-end or interleaved FASTA and FASTQ, including gzip and bzip2 files. MinTx also accepts BAM, SRA and SRA Lite. For public short-read accessions, it can fetch ENA or DDBJ FASTQ without VDB.
- **Automatic settings.** MinTx chooses the k-mer length, detects overlaps between mates and decides when to correct substitution errors.
- **[Optional memory budget](docs/guide.md#memory-and-temporary-files).** Set `--max-memory` on Linux or macOS to let short-read assembly and quantification spill large tables to disk.
- **[Assembly outputs](docs/guide.md#outputs).** Keep the full assembly and one representative transcript per inferred isoform group. Optionally export the graph and transcript paths in GFA format.
- **[Experimental long reads](docs/long_reads.md).** Use long reads to resolve branches in a hybrid assembly or assemble long reads on their own.
- **[Short-read quantification](docs/quantification.md).** Estimate fragment counts and TPM. MinTx automatically tests for end-sequence and GC bias and applies supported corrections. Phred weighting and bootstraps are optional.
- **[Optional Swiss-Prot annotation](docs/guide.md#optional-swiss-prot-annotation).** Search representatives or the full assembly with DIAMOND (default) or MinTx's native search. MinTx writes protein matches to a separate table.

## Install

Install MinTx with stable Rust from the root of an authorized checkout.

```bash
cargo install --locked --path .
mintx --help
```

## Quick start with paired FASTQ

Supply inward-facing pairs in matching order. MinTx checks mate IDs, ignoring a trailing `/1` or `/2`. Use a fresh output prefix.

```bash
mintx assemble -t 4 \
  -1 reads_1.fastq.gz -2 reads_2.fastq.gz \
  -o transcripts.fa
```

**Both `mintx assemble` and `mintx quant` default to [`--trim auto`](docs/v3.md#short-read-preprocessing).** MinTx clips adapters and terminal polyG from short reads, then trims low-quality tails when usable scores are available. It drops the whole fragment if any read ends up shorter than 15 bases. Use `--trim off` on either command for the previous read handling.

MinTx writes transcripts of at least 150 bases to `transcripts.fa` (FASTA) and saves settings, counts and timings in `transcripts.report.tsv`. Short and hybrid runs also write `transcripts.representatives.fa`, `transcripts.representative-map.tsv`, `transcripts.component-confidence.tsv`, `transcripts.quant.tsv` and `transcripts.representative-quant.tsv`.

The two abundance tables share a second pass over the short reads. Use `--no-quant` to skip it or `--no-default-outputs` for the previous behavior of writing only explicitly named files. See [output names and controls](docs/guide.md#outputs) and [measured costs](docs/assemble_defaults.md).

To quantify another library against the same catalog, run

```bash
mintx quant --transcripts transcripts.fa -1 other_1.fastq.gz -2 other_2.fastq.gz -o other.tsv
```

## SRA accession workflow

Only MinTx is needed. Start in an empty directory. This trial uses the first million paired fragments from *Arabidopsis thaliana* RNA-seq run [DRR016127](https://www.ebi.ac.uk/ena/browser/view/DRR016127). MinTx caches the complete run even with a read limit. Allow space for the reads, BUSCO lineage data and Swiss-Prot.

```bash
mintx assemble -i DRR016127 -t 4 --max-reads 2000000 \
  -o transcripts.fa --representatives reps.fa --representative-map groups.tsv \
  --lineage embryophyta_odb12.2 --completeness-out completeness.tsv \
  --quant-out counts.tsv --representative-quant group-counts.tsv \
  --annotation-out swissprot.tsv --annotation-mode native
```

Remove `--max-reads 2000000` to use all reads.

Omitting `--read-source` is equivalent to `--read-source auto`. MinTx reuses a verified cache offline. Otherwise it estimates download time from small HTTPS samples of available ENA FASTQ.gz, DDBJ FASTQ.bz2 and SRA (with VDB) and can switch sources after failures. For a repeatable source choice, [pin the provider](docs/read_inputs.md#choosing-a-source) with `--read-source ena`, `ddbj` or `sra`.

`groups.tsv` maps each transcript in `transcripts.fa` to its group representative in `reps.fa`. `completeness.tsv` reports [marker completeness](docs/completeness.md) for both sets. `counts.tsv` gives fragment counts and TPM per transcript. `group-counts.tsv` sums both by group. `swissprot.tsv` lists [Swiss-Prot hits](docs/protein_search.md) for representatives only. Use `--annotation-out swissprot.tsv.gz` to compress this table with gzip.

The historical example used `--read-source ena` and predates automatic trimming. With warm caches, it took 2 min 45 s in one run on an M2 Max with other jobs running (MinTx `40d6c50e`). It assembled 15,253 transcripts. Of the 13,264 representatives, 10,437 had Swiss-Prot hits.

## Comparison on real RNA-seq data

Each assembler received the same 1 million read pairs per sample, with one sample from each of eight eukaryotic species. Each condition ran once on SHIROKANE with four slots. The historical MinTx results are for commit `b70f6c99`. The current build was not measured.

Recovery counts one-to-one matches to expressed reference transcripts. Each sample contributes equally to mean F1.

| Assembler | Total recovered transcripts | Total output records | Mean per-sample F1 (%) | Median assembly wall time (s) | Median job peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|
| MinTx | 12,127 | 145,529 | 9.00 | 6.64 | 322 |
| TransLiG | 9,365 | 76,339 | 9.53 | 744.48 | 3,189 |
| rnaSPAdes | 10,138 | 191,527 | 6.67 | 170.89 | 2,325 |
| RNA-Bloom | 8,825 | 139,096 | 7.01 | 102.42 | 2,269 |

MinTx had the shortest median assembly time and the lowest median peak memory use. It recovered 2,762 more transcripts than TransLiG but produced nearly twice as many records and had a lower mean F1.

[Scoring and limitations](docs/guide.md#scoring-and-limitations) · [Benchmark report](docs/v3_low_depth_2026-12-22.md) · [Raw TSV](docs/evidence/v3_low_depth_2026-12-22.tsv)

## Documentation

[Build a joint plant catalog](docs/coassemble.md) from a frozen set of short-read
libraries, quantify each library and export matching cDNA, CDS and proteins.

The [MinTx guide](docs/guide.md) covers outputs, memory limits, annotation, benchmarks and a [synthetic smoke test](docs/guide.md#synthetic-smoke-test).

[Read inputs](docs/read_inputs.md) · [Assembly options](docs/v3.md) · [Quantification](docs/quantification.md) · [Experimental long reads](docs/long_reads.md)

## License

MinTx is released under the [MIT License](LICENSE).
