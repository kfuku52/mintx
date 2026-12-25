<p align="center">
  <img src="docs/assets/readme-header.png" alt="MinTx — de novo transcriptome assembly" width="100%">
</p>

# MinTx

[![CI](https://github.com/kfuku52/mintx/actions/workflows/ci.yml/badge.svg)](https://github.com/kfuku52/mintx/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

**MinTx** (pronounced **min-tex**) assembles short RNA-seq reads into transcripts *de novo*, without a reference genome.

<p align="center">
  <img src="docs/assets/workflow.svg" alt="MinTx assembles SRA or local reads into transcripts. Optional analyses select representatives, assess marker completeness in both sets, quantify all transcripts and annotate representatives with Swiss-Prot matches." width="100%">
</p>

MinTx uses [closed syncmers](docs/v3.md#how-paths-are-selected), a strand-invariant subset of k-mers, as vertices of a sparse assembly graph. It links consecutive syncmers observed in each read. At branches, MinTx uses fragment support to choose among alternative transcript paths.

## Key features

- **[Input formats](docs/read_inputs.md).** Read single-end, paired-end or interleaved FASTA and FASTQ, including gzip-compressed files. MinTx also accepts BAM, SRA, SRA Lite and public run accessions.
- **Automatic settings.** MinTx chooses the k-mer length, detects overlaps between mates and decides when to correct substitution errors.
- **[Optional memory budget](docs/guide.md#memory-and-temporary-files).** Set `--max-memory` on Linux or macOS to let short-read assembly and quantification spill large tables to disk.
- **[Assembly outputs](docs/guide.md#outputs).** Export the graph and transcript paths in GFA format and save one representative transcript per inferred isoform group.
- **[Experimental long reads](docs/long_reads.md).** Use long reads to resolve branches in a hybrid assembly or assemble long reads on their own.
- **[Short-read quantification](docs/quantification.md).** Estimate fragment counts and TPM. MinTx automatically tests for end-sequence and GC bias and applies supported corrections. Phred weighting and bootstraps are optional.
- **[Optional Swiss-Prot annotation](docs/guide.md#optional-swiss-prot-annotation).** Use DIAMOND to report protein matches in a separate table.

## Install

Install MinTx with stable Rust from the root of an authorized checkout.

```bash
cargo install --locked --path .
mintx --help
```

## Quick start with paired FASTQ

Supply inward-facing pairs in matching order. MinTx checks mate IDs, ignoring a trailing `/1` or `/2`.

```bash
mintx assemble -t 4 \
  -1 reads_1.fastq.gz -2 reads_2.fastq.gz \
  -o transcripts.fa --report report.tsv
```

MinTx writes transcripts of at least 150 bases to `transcripts.fa` (FASTA) and saves settings, counts and timings in `report.tsv`.

## SRA accession workflow

[DRR016127](https://www.ebi.ac.uk/ena/browser/view/DRR016127) is a paired-end *Arabidopsis thaliana* RNA-seq run. Start in an empty directory with [libncbi-vdb](docs/read_inputs.md#sra-setup) installed and `curl` and DIAMOND on `PATH`.

MinTx fetches the full SRA Lite archive (~662 MB, simplified quality scores), BUSCO lineage and Swiss-Prot on demand.

```bash
mintx assemble -i DRR016127 --sra-lite -t 4 \
  -o transcripts.fa --representatives reps.fa --representative-map groups.tsv \
  --lineage embryophyta_odb12.2 --completeness-out completeness.tsv \
  --quant-out counts.tsv --representative-quant group-counts.tsv &&
mintx swissprot annotate --query reps.fa --evidence-out swissprot.tsv \
  --diamond-threads 4
```

`assemble` selects one representative per group, estimates marker completeness for both sets, quantifies the full catalogue and sums counts and TPM by group. `swissprot annotate` reports Swiss-Prot matches for representatives.

With downloads excluded, the two commands took 92 s including index construction (MinTx 0.5.0, DIAMOND 2.2.6, four threads on an Apple M2 Max). This run used a local BUSCO lineage archive.

If the first lineage download times out, replace `embryophyta_odb12.2` with the [path to the downloaded `.tar.gz` file](docs/completeness.md).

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

The [MinTx guide](docs/guide.md) covers outputs, memory limits, annotation, benchmarks and a [synthetic smoke test](docs/guide.md#synthetic-smoke-test).

[Read inputs](docs/read_inputs.md) · [Assembly options](docs/v3.md) · [Quantification](docs/quantification.md) · [Experimental long reads](docs/long_reads.md)

## License

MinTx is released under the [MIT License](LICENSE).
