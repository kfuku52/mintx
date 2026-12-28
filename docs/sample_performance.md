# Sample preprocessing benchmark

On this synthetic workload the optimized `mintx sample` took **29.2% less
wall time** at the median. Both variants implement the same 0.8.0 workflow.
Both use shared post-overlap clipping, compare writer and on-disk
digests and verify temporary JSON before publication. The change under
test affects adapter scanning and reuse of the first match.

## Workload and method

The generator in [bench_sample.py](../scripts/bench_sample.py) uses seed
8531, 50 synthetic 1,200-base sequences and two local single-end FASTQ
files of 30,000 reads each. Reads are 150 bases, with deterministic subsets
containing adapter sequence, polyG or low-quality tails. Both binaries use
one worker, default automatic trimming and bias fitting, explicit eukaryote
mode and code 1, plain outputs and the default unlimited budget.
This measures assembly, products, quantification, the
unavailable-marker path and validation. There is no marker database, taxdump
or external control panel in this timing comparison. Both fits chose neutral
bias factors in every run.

Each variant gets one warmup and seven timed runs. Order alternates within
pairs. Each invocation uses the same files and a new output directory.
Wall time includes launching the binary and writing results. The stage times
come from the integrated report. The environment was macOS 27.3.1 arm64,
rustc and Cargo 1.100.1, Python 3.14.7 and the workspace release profile
(thin LTO, one codegen unit). Runs used the local filesystem and warm caches.

The baseline scans each read before trimming, again to find the cut and
again after trimming on each pass. Six sweeps took 0.1895 s in isolation,
making adapter detection a substantial cost on this workload.
[bench_adapter.py](../scripts/bench_adapter.py) compiles the
actual pure scanner from each source with `rustc -O`, loads the same reads
in memory and measures six complete sweeps. The optimized scanner rejects
positions using an eight-byte comparison before checking the full overlap.
It reuses the pre-trim match for clipping, saving a scan.

| Median of seven runs | Baseline (s) | Candidate (s) | Time reduction |
|---|---:|---:|---:|
| Sample wall | 0.558090 | 0.394885 | 29.2% |
| Assembly | 0.258669 | 0.177686 | 31.3% |
| Quantification | 0.255311 | 0.172290 | 32.5% |
| Scanner alone, six sweeps each | 0.189511 | 0.035879 | 81.1% |
| Scanner repeat, six sweeps each | 0.189281 | 0.035958 | 81.0% |

[Individual measurements](evidence/sample_qc.tsv) include the sample run
and two separate scanner experiments. Scanner time is measured independently
of sample wall time. The end-to-end ranges were 0.554–0.563 s and
0.387–0.396 s. All seven sample pairs and all fourteen scanner pairs
favored the optimized scanner. These short runs do not predict
the effect on large graphs, real VDB data, marker scans, memory budgets, compressed files,
other architectures or concurrent workloads. No memory improvement is claimed.

All 32 scanner invocations matched exactly on every offset. All 16 sample
invocations matched the first result on SHA-256 of every biological output
and the non-timing rows of the assembly report. The comparison also checks
the parsed assembly, QC, provenance, product, marker, quantification and
validation summaries, including the per-run fragment digests. It excludes execution times, RSS,
stage seals and hashes derived from timing-bearing reports.

## Reproduce offline

Run at the repository root with cached dependencies. The patch recreates the
baseline in a private source copy. Keep the candidate source unchanged.

```bash
set -eu
work=$(mktemp -d)
export CARGO_TARGET_DIR="$work/target"
mkdir "$work/base"
cp -R Cargo.toml Cargo.lock crates src "$work/base/"
patch -F 0 -s -d "$work/base" -p0 < docs/evidence/sample_qc_baseline.patch
cargo build --offline --locked --release --manifest-path "$work/base/Cargo.toml" \
  --target-dir "$work/base-target"
cargo build --offline --locked --release
python3 -B scripts/bench_sample.py "$work/base-target/release/mintx" "$CARGO_TARGET_DIR/release/mintx"
for trial in 1 2; do
  python3 -B scripts/bench_adapter.py "$work/base/src/sample_reads.rs" src/sample_reads.rs
done
```

The [reverse patch](evidence/sample_qc_baseline.patch) restores the literal
prefix comparison and the separate adapter lookup during trimming. Both
scripts fail if results differ.
