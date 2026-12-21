<p align="center">
  <img src="docs/assets/readme-header.png" alt="MinTx — de novo transcriptome assembly" width="100%">
</p>

# MinTx

[![CI](https://github.com/kfuku52/mintx/actions/workflows/ci.yml/badge.svg)](https://github.com/kfuku52/mintx/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

**MinTx** (pronounced **min-tex**) is a de novo transcriptome assembler for short-read RNA-seq. The default [v3 engine](docs/v3.md) builds a sparse graph in memory and uses fragments spanning alternative paths to reconstruct transcripts. The v2 engine uses external k-mer counting, a quality-aware compacted de Bruijn graph and multi-k rescue.

> **Development build** — `mintx assemble` now uses v3 by default. For earlier workflows select `--engine legacy` or `--engine v2 --v2-balanced` explicitly.

See [how Mintx v3 compares with v2 and four RNA-seq assemblers](docs/assembler_comparison.md) for a short guide in Japanese to graph construction, path selection and closed syncmers.

## Highlights

- Paired-end or single-end FASTA/FASTQ input, including `.gz` files.
- Automatic k selection, paired overlap detection and substitution correction in v3.
- Exact external k-mer counting, low-count rescue and optional long-read evidence in v2.
- Confidence, graph, tier, and run-report outputs for inspecting assembly decisions.
- Reproducible synthetic, spike-in, and biological RNA-seq evaluation tooling.

## Requirements

Building MinTx requires a current stable Rust toolchain. The benchmark scripts use Python 3.10 or newer. CI tests them with Python 3.11.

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

Use synchronized inward-facing pairs or omit `-2` for single-end reads. V3 uses up to four threads by default and emits sequences of at least 150 bases. The graph stays in RAM. By default `--fragment-storage auto` moves large fragment buffers to temporary storage and `--high-depth auto` checks strong local evidence for short incomplete paths. For the earlier defaults use `--fragment-storage memory --high-depth off`. See [v3 options, limitations and evaluation](docs/v3.md).

Add `--representatives reps.fa --representative-map groups.tsv` to keep the full assembly and also write one transcript per inferred isoform group. With known gene IDs, use [`mintx representatives`](docs/v3.md#representative-transcripts) on an existing FASTA to select one transcript per assigned gene. Both modes accept [all 27 NCBI genetic codes](docs/v3.md#genetic-codes) with `--genetic-code ID` (default 1).

In the [December comparison](docs/v3_transfer_2026-12-20.md), v3 recovered more expressed reference transcripts than v2 balanced and rnaSPAdes in all seven real-data conditions. Splice-junction precision was lower than rnaSPAdes in six. The [simulations](docs/v3_simulations_2026-12-20.md) also show losses against v2 when each reference must match a distinct output.

## Quick start: v2 balanced

For paired-end RNA-seq:

```bash
mkdir -p work/mintx-v2

mintx assemble \
  --engine v2 \
  --v2-balanced \
  --v2-threads 8 \
  -1 reads_1.fastq.gz \
  -2 reads_2.fastq.gz \
  -o work/mintx-v2/transcripts.fa \
  --report work/mintx-v2/report.tsv \
  --component-confidence work/mintx-v2/confidence.tsv \
  --v2-tier-prefix work/mintx-v2/tier \
  --work-dir work/mintx-v2/tmp
```

Use `--v2-threads 1` for the lowest-memory profile. Eight workers are used by the current performance benchmarks. Set `--v2-buckets` to override the automatic bucket count. Paired reads are normalized to fragment orientation internally; legacy `--revcomp-right` handling is not normally needed for v2.

Single-end input uses the same command without `-2`. Optional long-read evidence can be supplied by repeating `--long-read reads.fastq.gz`.

Run `mintx assemble --help` for the default engine. Use `mintx assemble --engine v2 --help` or `mintx assemble --engine legacy --help` for the other engines.

## Outputs

| Option | Output |
|---|---|
| `-o`, `--output` | Primary transcript FASTA. |
| `--report` | Run configuration, stage counts, timings, and selected preset values. |
| `--component-confidence` | V3 reports length, segments, fragment bridges and mean depth. V2 reports tier, confidence, abundance, support and path risk. |
| `--v2-tier-prefix PREFIX` | `PREFIX.all.fa`, confidence-tier FASTAs, and conservative `PREFIX.path-validated.fa`. |
| `--gfa` | Compacted graph in GFA1 format. |

Each v2 run uses its own temporary count directory under `--work-dir`. Use `--keep-temps` to retain it for inspection.

## How v2 works

The balanced pipeline is deliberately evidence-first:

1. Hash each complete canonical k-mer into a bucket and count occurrences exactly.
2. Correct isolated substitutions and adapt the solid threshold only for high-error inputs.
3. Build and compact a quality-aware bidirected de Bruijn graph.
4. Thread reads and read pairs back through the graph to constrain ambiguous paths.
5. Infer sparse component paths, add guarded low-k recovery, and remove paths with effectively zero competitive fragment responsibility.
6. Apply bounded read-consensus and mate-validated terminal completion, then join only reciprocal-unique exact overlaps.

The current balanced profile uses primary k=27, rescue k=23, minimum output length 100, and one paired boundary-completion round. Low-k rescue candidates require independent read or pair support; only candidates with pair support of at least 20 enter boundary completion. Extensions longer than 100 bases or 25% of the pre-extension record are reverted.

Detailed invariants, rejected experiments, and promotion requirements are documented in the [v2 architecture and completion contract](docs/v2-architecture.md).

## Experimental queryable local evidence

Paired v2 runs can optionally build a deterministic on-disk read store and
query it for exact terminal-continuation witnesses:

```bash
mintx assemble \
  --engine v2 \
  --v2-balanced \
  -1 reads_1.fastq.gz \
  -2 reads_2.fastq.gz \
  -o work/mintx-v2/transcripts.fa \
  --v2-read-store work/mintx-v2/read-store \
  --v2-active-regions work/mintx-v2/active-regions.tsv
```

Without the application flag, this path is observational and disabled by
default. It does not modify the graph or emitted transcripts; it supplies the
bounded, mate-closed raw evidence substrate for later local multi-k
refinement. The store destination must not already exist. See the
[queryable local-refinement design and measurements](docs/cycle1005_queryable_local_refinement.md).

For controlled experiments, add `--v2-apply-active-regions`. Only terminal
patches passing the exact sequence, proper-pair, independent-start,
competition, quality, complexity, and graph-novelty gates can modify primary
paths. The fixed 100k and 1M real-RNA panels currently produce no certified
patch, so this flag remains a benchmark/rejection instrument rather than a
recommended assembly option. See the
[benchmarkable terminal-refinement result](docs/cycle1006_benchmarkable_terminal_refinement.md).

## Historical v2 benchmark

The primary comparison uses 1,000,000 paired reads from Arabidopsis accession DRR016127. Every assembler was evaluated with the same read hashes, TAIR10 cDNA and genome, Ensembl Plants release 63 annotation, and a sample-specific Salmon TPM>=1 set containing 19,691 transcripts. Genome alignment was corrected on 2026-10-13 to consider both transcript orientations and use a matching splice index for the same five assembly FASTAs; transcript recovery, paired-read mapping, and the original resource measurements are unchanged. Legacy MinTx is intentionally excluded.

| Assembler | Records | Ref bi90 ↑ | Expr bi90 ↑ | Chimera count / rate ↓ | Splice precision ↑ | Expressed splice recall ↑ | Both mates ↑ | Proper pairs ↑ | Wall s ↓ | Peak RSS GB ↓ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **MinTx v2 balanced** | 66,674 | 582 | 462 | 68 / 0.001020 | 0.9757 | 0.3680 | 0.8801 | 0.8206 | 293.83 | 2.98 |
| RNA-Bloom 2.0.1 | 15,074 | 599 | 466 | **2 / 0.000133** | **0.9850** | 0.3036 | 0.8648 | 0.8411 | 88.05 | 4.71 |
| rnaSPAdes 4.3.0 | 26,679 | **776** | **610** | 4 / 0.000150 | 0.9837 | **0.4268** | **0.9146** | **0.8866** | **69.03** | 3.05 |
| TransLiG 1.3 | 8,479 | 595 | 464 | 50 / 0.005897 | 0.9847 | 0.2535 | 0.8284 | 0.8015 | 655.84 | 2.47 |
| Trinity 2.15.2 | 21,180 | 755 | 593 | 26 / 0.001228 | 0.9788 | 0.3880 | 0.9025 | 0.8732 | 14,997.84 | **1.92** |

`bi90` requires both the reference and the assembly record to cover at least 90% of one another, which penalizes partial and fused reconstructions. `Expr bi90` applies that test only to transcripts with TPM>=1. The chimera metric is a conservative multi-locus split-genome-alignment screen, not an absolute biological truth set. Wall time is end-to-end assembly time; peak RSS uses decimal GB.

In this October comparison, rnaSPAdes led reciprocal recovery, splice recall and paired mapping. RNA-Bloom had the highest splice precision and the fewest chimera candidates. Trinity used the least peak RAM. The v2 build trailed rnaSPAdes and Trinity on recovery and pair metrics. See the [cause investigation](docs/sota_root_cause_audit_2026-10-13.md), [validation record](docs/sota_recovery_fixes_2026-10-13.md), [schema-4 results and assembly hashes](docs/evidence/sota_recovery_fixes_2026-10-13.json) and [input-quality receipt](docs/evidence/historical-summaries/input-quality-audit.json).

Resource measurements are machine- and dataset-dependent. Trinity's wall time sums the original and checkpoint-resumed active run segments; its peak RSS is the maximum measured across preprocessing and resumed assembly. See [v2 architecture](docs/v2-architecture.md#current-measured-status-2026-07-27) for metric definitions, spike-in results, implementation deltas, and limitations. An [English 4:3 PowerPoint version of the comparison](mintx_latest_performance_comparison_2026-07-27_4x3_en_trinity_translig.pptx) is also available.

## Benchmark policy and entry points

Development is optimized for biological RNA-seq rather than spike-in recovery alone:

- Biological panels measure expressed reciprocal transcript recovery, splice-junction precision and recall, paired-read explanation, redundancy, chimeras, wall time, and peak RAM.
- SIRV/ERCC data provide structural and abundance regression checks.
- Synthetic datasets isolate error correction, isoforms, repeats, strand handling, and known path failures.
- A change is not promoted when a required metric is missing.

Useful entry points:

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

The real-RNA runner removes bulky successful intermediates by default and records wall time, peak RSS, retained output size, and input hashes. External assembler installation and complete evaluation examples are described in the [benchmarking documentation](docs/benchmarking.md).

## Synthetic smoke test

Generate a small paired-end dataset, assemble it with v2, and compare it with its known transcript set:

```bash
mkdir -p work
mintx simulate \
  -o work/sim \
  --transcripts 32 \
  --fragments 10000 \
  --read-len 100

mintx assemble \
  --engine v2 \
  --v2-balanced \
  -1 work/sim_1.fq \
  -2 work/sim_2.fq \
  -o work/sim.mintx-v2.fa

python3 bench/evaluate_sim.py \
  --truth work/sim.transcripts.fa \
  --assembly work/sim.mintx-v2.fa \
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
  --query work/mintx-v2/transcripts.fa \
  --evidence-out work/mintx-v2/swissprot.tsv \
  --diamond-threads 8
```

Use `--genetic-code ID` for all query and candidate FASTAs in one invocation.
The same setting applies to legacy assembly with `--swissprot-guide`.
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

## Legacy engine

Paired legacy benchmarks pass `--check-pair-ids`. The CLI accepts matching mate identifiers with optional `/1` and `/2` suffixes and reports the first mismatching record and both IDs before publishing assembly outputs. See the [0.3.8 performance measurements](docs/performance_2026-12-02.md) for the cost of strict counting.

The legacy engine provides additional historical unitig, bridge, pair-link, and component-path outputs. Select it explicitly with `--engine legacy`. It is not included in the current performance table and should not be interpreted as the v2 algorithm.

## Documentation

- [v2 architecture and completion contract](docs/v2-architecture.md)
- [Benchmarking and evaluation](docs/benchmarking.md)
- [Legacy design notes](docs/design.md)
- [Development notes](docs/development-notes.md)
- [Next performance cycle](docs/next_performance_cycle.md)

## License

MinTx is released under the [MIT License](LICENSE).
