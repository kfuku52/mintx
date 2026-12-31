# Coassembly preflight performance

MinTx checks full read streams and the fragments admitted by each run's
base budget. Preflight now copies the running SHA-256 state just before the
first exclusion. Later technical runs can still contribute to the admitted
stream. When all runs use the same evidence, the first run also seeds the
joined library digests. Every pass still reads to EOF.

FASTQ-only plans scan up to four libraries together, bounded by `-t` and
available parallelism. The calling thread scans one of them. Duplicate
checks and error reporting follow plan order. Plans with archives or
`--max-memory` retain serial scanning. Assembly and quantification are
unchanged.

## Reproduce offline

Use a prepared Rust environment and Python 3.9+ on Linux or macOS. Start
with unmodified 0.12.0 in a disposable working copy. Keep the same build
settings for both executables. Use a system temporary directory outside
the source tree.

```sh
set -eu
work=$(mktemp -d)
export TMPDIR="$(cd "$work" && pwd -P)"
export CARGO_TARGET_DIR="$TMPDIR/target"
cargo build --offline --locked --release
cp "$CARGO_TARGET_DIR/release/mintx" "$TMPDIR/baseline"
# Apply the preflight changes and add the benchmark in this copy.
cargo build --offline --locked --release
python3 bench/coassemble_performance.py --baseline "$TMPDIR/baseline" \
  --candidate "$CARGO_TARGET_DIR/release/mintx" --repeats 5 --threads 4
```

The script removes its own temporary workload. After testing, discard
the private build directory and saved binary.

## Measurements

On arm64 macOS 27.3.1 with Rust 1.100.1 and Python 3.14.7, the script
generated 144 random 1,200-base sequences and sampled fragments with
tissue-dependent frequencies (seed 3702). Each library had two gzip FASTQ
runs of 36,000 fragments. Leaf was single-end. Root and flower each used
one split and one interleaved paired-end run. Each read was 120 bases,
giving 360,000 reads and 43.2 million bases before trimming. The bounded
plan admitted one third of the fragments per run. Both plans used the
same files, with no memory limit or marker database.

The table shows baseline → candidate medians. Wall time covers the entire
CLI process. Peak RSS comes from each child's `wait4` result. Each case had
one warmup per binary and five measured pairs with alternating execution
order. Both resume commands verified the same completed baseline catalog.

| Input | Quant | Operation | Wall seconds | Change | Peak RSS MiB |
| --- | --- | --- | ---: | ---: | ---: |
| Full | Off | Fresh | 0.727 → 0.524 | −27.9% | 35.14 → 38.03 |
| Full | On | Fresh | 1.160 → 0.960 | −17.3% | 37.39 → 37.72 |
| Bounded | Off | Fresh | 0.708 → 0.450 | −36.5% | 27.48 → 26.89 |
| Bounded | On | Fresh | 1.003 → 0.741 | −26.1% | 29.11 → 28.38 |
| Full | Off | Resume | 0.393 → 0.182 | −53.7% | 5.97 → 6.86 |
| Full | On | Resume | 0.392 → 0.181 | −53.7% | 5.95 → 6.94 |
| Bounded | Off | Resume | 0.444 → 0.186 | −58.1% | 5.98 → 6.86 |
| Bounded | On | Resume | 0.447 → 0.186 | −58.4% | 6.36 → 6.95 |

The baseline spent 0.39–0.45 s even on completed resume, which repeats
input validation and verifies checkpoints. Fresh runs saved about as
much time as resumes. Median fresh CPU time fell by 0.03–0.08 s.
Concurrent decoders use extra buffers. Resume peaks rose by 0.6–1.0 MiB.
Fresh peaks varied during assembly. Eight more uncapped pairs without
quantification gave overlapping ranges of 33.2–38.1 and 34.3–37.4 MiB.

The comparison checks the file list, output manifests and actual result
bytes, including every transcript and group table. It compares the report
without five timing rows and JSON without resource measurements or hashes
and sizes derived from those measurements. Input digests, settings, library
order, QC and fit results must match. Resume must preserve every catalog
file byte for byte.

These are warm local synthetic runs. With one thread, 12,000 fragments per
run and three measured pairs, fresh wall reductions ranged from 1.8% to
8.0%. Small changes are noisy. Timings for the same binary differed by up
to 2.1% in a separate four-thread control. Large graphs, uneven library
sizes, slower storage, archives and constrained-memory workloads can have
different bottlenecks.
