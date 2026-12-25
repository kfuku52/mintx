<p align="center">
  <img src="docs/assets/readme-header.png" alt="MinTx de novo transcriptome assembly" width="100%">
</p>

# MinTx

[![CI](https://github.com/kfuku52/mintx/actions/workflows/ci.yml/badge.svg)](https://github.com/kfuku52/mintx/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

**MinTx** (pronounced **min-tex**) assembles short RNA-seq reads into transcripts *de novo*, without a reference genome.

<p align="center">
  <img src="docs/assets/workflow.svg" alt="MinTx assembles ENA FASTQ, SRA or local reads into transcripts. Optional steps select representatives, assess marker completeness in both sets, quantify transcripts and groups, and annotate representatives with DIAMOND or native Swiss-Prot search." width="100%">
</p>

MinTx uses [closed syncmers](docs/v3.md#how-paths-are-selected), a strand-invariant subset of k-mers, as vertices of a sparse assembly graph. It links consecutive syncmers observed in each read. At branches, MinTx uses fragment support to choose among alternative transcript paths.

## Key features

- **[Input formats](docs/read_inputs.md).** Read single-end, paired-end or interleaved FASTA and FASTQ, including gzip-compressed files. MinTx also accepts BAM, SRA and SRA Lite. For public short-read accessions, it can fetch ENA FASTQ without VDB.
- **Automatic settings.** MinTx chooses the k-mer length, detects overlaps between mates and decides when to correct substitution errors.
- **[Optional memory budget](docs/guide.md#memory-and-temporary-files).** Set `--max-memory` on Linux or macOS to let short-read assembly and quantification spill large tables to disk.
- **[Assembly outputs](docs/guide.md#outputs).** Export the graph and transcript paths in GFA format and save one representative transcript per inferred isoform group.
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

Supply inward-facing pairs in matching order. MinTx checks mate IDs, ignoring a trailing `/1` or `/2`.

```bash
mintx assemble -t 4 \
  -1 reads_1.fastq.gz -2 reads_2.fastq.gz \
  -o transcripts.fa --report report.tsv
```

MinTx writes transcripts of at least 150 bases to `transcripts.fa` (FASTA) and saves settings, counts and timings in `report.tsv`.

## SRA accession workflow

Only MinTx is needed for the full paired-end *Arabidopsis thaliana* RNA-seq run [DRR016127](https://www.ebi.ac.uk/ena/browser/view/DRR016127). Start in an empty directory. On first use, MinTx needs internet access to cache both ENA FASTQ files (about 2.0 GB compressed), the BUSCO lineage and Swiss-Prot.

```bash
mintx assemble -i DRR016127 --read-source ena -t 4 \
  -o transcripts.fa --representatives reps.fa --representative-map groups.tsv \
  --lineage embryophyta_odb12.2 --completeness-out completeness.tsv \
  --quant-out counts.tsv --representative-quant group-counts.tsv \
  --annotation-out swissprot.tsv --annotation-mode native
```

`groups.tsv` maps each transcript in `transcripts.fa` to its group representative in `reps.fa`. `completeness.tsv` reports marker completeness for both sets. `counts.tsv` gives fragment counts and TPM per transcript and `group-counts.tsv` sums them by group. `swissprot.tsv` lists matches for representatives only. See [native search and the DIAMOND default](docs/protein_search.md).

With cached FASTQs and Swiss-Prot, one run took 195.75 s (about 3 min 16 s) including fresh index builds (MinTx `a2cc1e75`, Apple M2 Max, four threads). After a BUSCO download timeout, the run used the [path to a verified local `.tar.gz` archive](docs/completeness.md#run-an-estimate) dated 2026-05-13 in place of `embryophyta_odb12.2`. Of 47,743 transcripts, 29,511 were representatives and 22,368 of those had Swiss-Prot matches.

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
