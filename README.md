<p align="center">
  <img src="docs/assets/readme-header.png" alt="MinTx — Fast, low-memory transcriptome assembly" width="100%">
</p>

# MinTx

[![CI](https://github.com/kfuku52/mintx/actions/workflows/ci.yml/badge.svg)](https://github.com/kfuku52/mintx/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

**MinTx** (pronounced **min-tex**) is a de novo short-read transcriptome assembler for RNA-seq data. It is designed for low memory use, fast assembly runs, and auditable sparse transcript reconstruction from compact graph and read-support evidence.

MinTx counts solid k-mers from FASTA/FASTQ input, builds directed de Bruijn unitigs, streams reads and read pairs back over the graph, and can emit transcript-level component paths together with reports that make assembly decisions inspectable.

## Highlights

- FASTA/FASTQ input, including gzip-compressed reads.
- In-memory and minimizer-bucketed external k-mer counting.
- Unitig, component-path, GFA, bridge-support, pair-link, component, and confidence outputs.
- Optional Swiss-Prot/DIAMOND annotation sidecars that do not change de novo assembly selection.
- Reproducible simulation, evaluation, and comparison tooling for Trinity, rnaSPAdes, RNA-Bloom, TransLiG, and MinTx.

## Requirements

- Rust toolchain for installing or building `mintx`.
- Python 3 for the benchmark and evaluation scripts in `bench/`.
- Optional: DIAMOND for Swiss-Prot evidence, Bowtie2 for read-remap metrics, and external assemblers when using the comparison harness.

## Install

Install the latest GitHub version with Cargo:

```bash
cargo install --locked --git https://github.com/kfuku52/mintx.git
mintx --help
```

To build from a local checkout instead:

```bash
cargo build --release
target/release/mintx --help
```

## Quick Start

Create a small paired-end simulation and assemble it:

```bash
mintx simulate \
  -o work/sim \
  --transcripts 32 \
  --fragments 10000 \
  --read-len 100

mintx assemble \
  -1 work/sim_1.fq \
  -2 work/sim_2.fq \
  --revcomp-right \
  -k 25 \
  -m 4 \
  -l 150 \
  --primary-output-mode component-paths \
  -o work/mintx.transcripts.fa \
  --report work/mintx.report.tsv \
  --gfa work/mintx.graph.gfa \
  --bridges work/mintx.bridges.tsv \
  --pair-links work/mintx.pair_links.tsv \
  --components work/mintx.components.tsv \
  --component-paths work/mintx.component_paths.fa \
  --component-confidence work/mintx.component_confidence.tsv
```

Evaluate the assembly against simulated truth:

```bash
python3 bench/evaluate_sim.py \
  --truth work/sim.transcripts.fa \
  --assembly work/mintx.transcripts.fa \
  --out work/mintx.eval.tsv \
  --per-transcript-out work/mintx.per_transcript.tsv \
  --per-record-out work/mintx.per_record.tsv \
  -k 25
```

## Output Modes

By default, `mintx assemble -o/--output` writes compact unitigs. For transcript-level FASTA output, use `--primary-output-mode component-paths`; `--component-paths` can also write the same component-path FASTA as a sidecar for existing evaluation workflows.

Common sidecars:

- `--report`: key/value run metrics and selected preset values.
- `--gfa`: emitted unitig graph in GFA1.
- `--bridges`: read-threaded unitig-to-unitig support.
- `--pair-links`: paired-end fragment support between unitigs.
- `--components`: weak component and graph-structure summary.
- `--component-confidence`: per-record confidence, abundance-fit, bridge-density, and patch-class fields.

For larger inputs, switch from the default in-memory counter to the bucketed counter:

```bash
mintx assemble \
  -1 reads_1.fq.gz \
  -2 reads_2.fq.gz \
  --revcomp-right \
  --counter bucket \
  --buckets 256 \
  --minimizer-len 12 \
  --primary-output-mode component-paths \
  -o mintx.transcripts.fa \
  --report mintx.report.tsv
```

Run `mintx assemble --help` for the full option reference.

## Swiss-Prot Evidence

Swiss-Prot support is opt-in. It prepares a cached Swiss-Prot FASTA and DIAMOND database, then writes BLASTX outfmt6 evidence for the assembly or candidate FASTAs without changing the de novo output.

```bash
mintx db ensure swissprot --diamond-db

mintx assemble \
  -1 reads_1.fq.gz \
  -2 reads_2.fq.gz \
  --revcomp-right \
  --primary-output-mode component-paths \
  -o mintx.transcripts.fa \
  --report mintx.report.tsv \
  --swissprot-guide annotate \
  --swissprot-evidence-out mintx.swissprot.tsv
```

Use `MINTX_DB_DIR` or `--db-dir` to choose the shared database cache. Use `--no-auto-download-db` for offline runs, or `--swissprot-fasta` to point at an existing FASTA.

## Benchmarking

The comparison harness can run MinTx and any installed external assemblers on the same reads and truth set:

```bash
python3 bench/compare.py \
  --left work/sim_1.fq \
  --right work/sim_2.fq \
  --truth work/sim.transcripts.fa \
  --outdir work/compare \
  --tools mintx \
  --mintx-bin mintx \
  --mintx-revcomp-right \
  --per-record-details
```

Benchmark summaries track runtime, peak RSS, output footprint, truth recovery, transcript k-mer recovery, precision, chimeric rate, and optional read-remapping metrics.

## Documentation

- [Design notes](docs/design.md)
- [Benchmarking plan](docs/benchmarking.md)
- [Development notes moved from the README](docs/development-notes.md)
- [Next performance cycle notes](docs/next_performance_cycle.md)

## License

MinTx is released under the [MIT License](LICENSE).
