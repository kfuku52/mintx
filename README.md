<p align="center">
  <img src="docs/assets/readme-header.png" alt="MinTx — de novo transcriptome assembly" width="100%">
</p>

# MinTx

[![CI](https://github.com/kfuku52/mintx/actions/workflows/ci.yml/badge.svg)](https://github.com/kfuku52/mintx/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

**MinTx** (pronounced **min-tex**) is a de novo transcriptome assembler for short-read RNA-seq. The [assembler](docs/v3.md) builds a sparse graph in memory and uses fragments spanning alternative paths to reconstruct transcripts.

Run `mintx assemble` directly. [Experimental long RNA reads](docs/long_reads.md) can resolve paths in a short-read assembly or form standalone consensus sequences from nearly full-length inserts. See the [migration notes](docs/v3.md#migrating-development-commands) for changes to earlier commands.

## Highlights

- [Read inputs](docs/read_inputs.md) include FASTA/FASTQ, gzip, stdin, interleaved pairs, BAM, SRA, SRA Lite and public run IDs.
- Automatic k selection, paired overlap detection and substitution correction.
- Optional representative transcripts and a map of inferred isoform groups.
- Per-transcript confidence, graph, filtered FASTA and run-report outputs.
- Reproducible synthetic, spike-in, and biological RNA-seq evaluation tooling.

## Requirements

Building MinTx requires a current stable Rust toolchain. The benchmark scripts use Python 3.10 or newer. CI tests them with Python 3.11.

MinTx reads SRA and SRA Lite directly through the `libncbi-vdb` shared library. Only SRA inputs need this library. Public run downloads also use `curl`. BAM decoding is built in. Coordinate-sorted short-read BAM needs `samtools collate`. See [read formats and download recovery](docs/read_inputs.md).

Optional benchmark and annotation workflows use tools such as Bowtie2, minimap2, Salmon, DIAMOND, rnaSPAdes, RNA-Bloom, Trinity, and TransLiG. They are not required for assembly itself.

## Installation

Install the current GitHub version with Cargo:

```bash
cargo install --locked --git https://github.com/kfuku52/mintx.git
mintx --help
```

To build a local checkout:

```bash
git clone https://github.com/kfuku52/mintx.git
cd mintx
cargo build --locked --release
target/release/mintx --help
```

## Quick start

```bash
mkdir -p work/mintx-v3
mintx assemble -t 4 \
  -1 reads_1.fastq.gz -2 reads_2.fastq.gz \
  -o work/mintx-v3/transcripts.fa \
  --report work/mintx-v3/report.tsv \
  --gfa work/mintx-v3/graph.gfa
```

For a [public run](docs/read_inputs.md#public-runs-and-interrupted-transfers), use `mintx assemble -i DRR028433 -o transcripts.fa`. Rerun the command to resume an interrupted download. Local libraries such as `-i reads.bam` or `-i reads.sralite` also carry their own pairing information.

For FASTA or FASTQ, use synchronized inward-facing pairs or omit `-2` for single-end reads. Mate IDs are always checked, ignoring a trailing `/1` or `/2`. MinTx uses up to four threads by default and emits sequences of at least 150 bases. The graph stays in RAM. By default `--fragment-storage auto` moves large fragment buffers to temporary storage and `--high-depth auto` checks strong local evidence for short incomplete paths. For the earlier storage and depth settings use `--fragment-storage memory --high-depth off`. See [v3 options, limitations and evaluation](docs/v3.md).

For eukaryotic short reads without `--long`, [ORF branching](docs/v3.md#orf-branch-selection) is on by default. MinTx preserves the original FASTA records and can append candidate isoforms supported by fragments and an open reading frame. Use `--no-orf-branches` for the previous behavior. Eukaryotic hybrid runs still require `--orf-branches` to opt in. Prokaryotic and long-only runs skip branching.

For a hybrid assembly, add `--long inserts.fq.gz --long-platform pacbio` to the command above. For a second FASTA that includes full-length consensus sequences missing from the graph, add `--long-combined combined.fa`. For [long reads alone](docs/long_reads.md#long-reads-alone), keep `--long` and omit both short-read files and `--gfa`. This experimental mode omits singletons and has limited recovery on noisy or incomplete reads. See the [PacBio and ONT comparison](docs/long_reads_2026-12-23.md) and [filtering, representative selection and plant BUSCO results](docs/long_extensions_2026-12-23.md).

Use [`mintx long-quant`](docs/long_reads.md#long-read-counts-and-partial-transcripts) to count long inserts on a fixed catalog, select a separate FASTA with fewer partial transcripts, or choose representatives by long-read abundance.

On Linux or macOS, `--max-memory 8G` sets a [process RSS budget](docs/v3.md) for `assemble`, `quant` or `long-quant`. Short-read assembly and quantification can spill large tables to disk as memory runs low. Use `--scratch-dir DIR` to select an existing directory on a local SSD. The budget is cooperative. Temporary overshoot is possible and the remaining working set must fit in RAM.

For FASTQ with low-quality 3′ ends, [`--trim-quality`](docs/v3.md#optional-quality-trimming) enables experimental Q20 tail trimming in assembly and quantification. It is off by default.

[`--extend-orfs`](docs/v3.md#experimental-orf-extension) remains opt-in. It can lengthen an existing eukaryotic transcript across a fragment-supported merge before branch selection. For extension alone use `--extend-orfs --no-orf-branches`.

Add `--representatives reps.fa --representative-map groups.tsv` to keep the full assembly and also write one transcript per inferred isoform group. With known gene IDs, use [`mintx representatives`](docs/v3.md#representative-transcripts) on an existing FASTA to select one transcript per assigned gene. Both modes accept [all 27 NCBI genetic codes](docs/v3.md#genetic-codes) with `--genetic-code ID` (default 1).

For a smaller FASTA under a base or record limit, [`mintx select`](docs/v3.md#ranking-a-catalog) ranks existing transcripts using a Mintx abundance or confidence table. It keeps the original IDs and leaves the full catalog intact. With a quantification table, add `--require-fragment-support` to keep only transcripts with at least one unique or ambiguous fragment.

See [how Mintx compares with four RNA-seq assemblers and the retired v2 engine](docs/assembler_comparison.md) for a short guide in Japanese to graph construction, path selection and closed syncmers. In the [December comparison](docs/v3_transfer_2026-12-20.md), v3 recovered more expressed reference transcripts than v2 balanced and rnaSPAdes in all seven real-data conditions. Splice-junction precision was lower than rnaSPAdes in six. The [simulations](docs/v3_simulations_2026-12-20.md) also show losses against v2 when each reference must match a distinct output.

## Outputs

Use a `.gz` suffix on any `assemble`, `quant`, `long-quant`, `select` or `representatives` result to stream gzip output. Other result paths stay plain. Each file is finalized before it replaces its destination. Run `mintx assemble --help` for the complete option list.

| Option | Output |
|---|---|
| `-o`, `--output` | Primary transcript FASTA. |
| `--report` | Run configuration, stage counts and timings. |
| `--component-confidence` | Transcript length, segments, fragment bridges and mean depth in TSV format. |
| `--gfa` | Compacted graph and transcript paths in GFA1 format. |
| `--filtered` | Rejected candidate sequences with filter reasons. |
| `--representatives` | One full transcript per inferred group. |
| `--representative-map` | Group membership and ORF lengths. Requires `--representatives`. |
| `--representative-quant` | Group totals and the representative's share of TPM. Requires `--representatives`. |
| `--quant-out` | Experimental fragment counts and TPM against the final assembly. |

## Experimental quantification

```bash
mintx assemble -1 R1.fq.gz -2 R2.fq.gz -o transcripts.fa --quant-out counts.tsv
mintx quant --transcripts transcripts.fa -1 other_1.fq.gz -2 other_2.fq.gz -o other.tsv
```

For a [short-read prefix](docs/read_inputs.md#short-read-limits), give either command
`--max-reads N` or `--max-bases N`. A pair costs two reads or the sum of both
original lengths. A singleton costs one read or its original length. MinTx
skips technical segments and counts before trimming or filtering. It includes
an exact fit and stops at the first fragment that would exceed the limit.
An odd read count on paired data rounds down. Omit both options for all reads.

For example, build from the first 500,000 pairs and estimate abundance from all pairs.

```bash
mintx assemble -1 R1.fq.gz -2 R2.fq.gz --max-reads 1000000 \
  --quant-max-reads unlimited -o catalog.fa.gz --quant-out counts.tsv.gz
mintx select --transcripts catalog.fa.gz --support counts.tsv.gz --max-records 100 -o top.fa.gz
mintx quant --transcripts catalog.fa.gz -1 R1.fq.gz -2 R2.fq.gz \
  --max-bases 15000000000 -o first-15Gb.tsv.gz
```

Both assembly and integrated quantification inherit the common limit. To
replace it for one pass, use `--assembly-max-reads` or `--assembly-max-bases`,
or the corresponding `--quant-max-reads` or `--quant-max-bases`. Choose one
unit per pass and supply a positive integer or `unlimited`. The
[quantification guide](docs/quantification.md) covers replay and group totals.

To get one abundance row per representative, add
`--representatives reps.fa --representative-map groups.tsv --representative-quant totals.tsv`
to `assemble`. Use the full `transcripts.fa` and the same `groups.tsv` to quantify
another sample with `mintx quant --representative-map groups.tsv --representative-quant other-totals.tsv`
in addition to the arguments above.

Omit `-2` for single-end data. Use one fixed catalog across samples. The optional
second pass reads the original library again after publishing the FASTA.
See [method and limitations](docs/quantification.md).

## Benchmark policy and entry points

Development focuses on biological RNA-seq.

- Biological panels measure expressed reciprocal transcript recovery, splice-junction precision and recall, paired-read explanation, redundancy, chimeras, wall time, and peak RAM.
- SIRV/ERCC data provide structural and abundance regression checks.
- Synthetic datasets isolate error correction, isoforms, repeats, strand handling, and known path failures.
- A change is not promoted when a required metric is missing.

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

The real-RNA runner removes bulky successful intermediates by default and records wall time, peak RSS, retained output size, and input hashes. See [running a comparison](docs/v3.md#compare-assemblies) for tool paths and workflow examples.

## Synthetic smoke test

Generate a small paired-end dataset, assemble it, and compare it with its known transcript set:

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

For a consistent set across retries or process termination, use `mintx simulate -o work/sim --atomic-generation`. Read `work/sim.current` once and open all three files under the directory it names. The public-read preparer offers the same option with a pointer named `CURRENT` inside its output directory. Previous generations stay readable until removed by the caller. The standard flat layout stages the complete set before replacing the files individually.

## Optional Swiss-Prot annotation

Swiss-Prot evidence is a sidecar annotation and never changes de novo transcript selection. Install DIAMOND, prepare the shared database, and annotate any assembly FASTA:

```bash
mintx db ensure swissprot --diamond-db

mintx swissprot annotate \
  --query work/mintx-v3/transcripts.fa \
  --evidence-out work/mintx-v3/swissprot.tsv \
  --diamond-threads 8
```

Use `--genetic-code ID` for all query and candidate FASTAs in one invocation.
The internal sketch translates all six frames using the selected table's
amino acids. Definite stops and ambiguous codons now break peptide k-mers,
which can change sketch hits even with code 1.

MinTx passes nonstandard tables to [DIAMOND blastx](https://github.com/bbuchfink/diamond/wiki/3.-Command-line-options)
with `--query-gencode`. When DIAMOND reports an invalid genetic code
(observed for 15 and 27–33 with DIAMOND 2.2.8), MinTx emits a warning,
translates six frames into a temporary protein FASTA and runs DIAMOND blastp.
It restores nucleotide query coordinates and signed frames and keeps the
best hit per subject for up to five subjects per transcript. E-values
and filtering are per protein frame and can differ from a native blastx
search. Other DIAMOND errors are propagated.

Cache writers use an OS file lock. Finish older MinTx writers before upgrading a shared cache. Leave the persistent `.flock` file in place. MinTx verifies existing cached FASTA archives through the gzip trailer on first reuse and records their file identity. Set `MINTX_DB_DIR` or use `--db-dir` to choose the cache location. Use `--no-auto-download-db` for offline runs or `--swissprot-fasta` for an existing Swiss-Prot FASTA.

## Documentation

- [Assembly options, algorithms and Rust API](docs/v3.md)
- [Local runtime, memory use and output checks](docs/v3_efficiency_2026-12-21.md)
- [SHIROKANE pilot results](docs/v3_default_pilot_2026-12-21.md)
- [Multispecies benchmark plan](docs/v3_multispecies_plan.md)
- [Historical benchmark records](docs/benchmarking.md)

## License

MinTx is released under the [MIT License](LICENSE).
