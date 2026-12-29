# Offline sample throughput in MinTx 0.9.0

Median wall time fell **49% on single-end FASTQ** and **57% on paired
FASTQ** with automatic trimming. For repeated use of one synthetic
million-node snapshot, a separate one-time preparation step reduced
median startup from 364 ms to 7.7 ms on the optimized build.

## Read processing

Both builds run the entire sample workflow. The candidate computes base
counts in 16-byte blocks and checks necessary adapter positions in groups
of 16 starts before comparing the full 10–13 base overlap in order. It
keeps the original measurements for up to two reads until the fragment
decision. Both mates enter pre-trim QC even when one causes a drop.
Retained, shortened reads get fresh measurements, including any newly
exposed adapter or tail. Unchanged reads reuse their original observations.
Long-read QC shares the counter and still checks ambiguous calls against
the allowed alphabet.

The already locked ring library computes SHA-256 for short and long replay
and taxonomy rows. The original byte order, length framing, mate layout,
quality inclusion rules and raw snapshot bytes are unchanged. The two
passes still read and validate every run independently. Quantification uses
the full catalog. A trial tracking anchor occurrence counts separately
changed the median quant time from 199 to 197 ms on the single-end workload
after the first QC changes, within the variation across repeats. Anchor
selection and scoring remain unchanged.

### Paired measurements

Both binaries came from private copies of 0.9.0, before and after the
changes, built with the workspace release profile (thin LTO, one codegen
unit). The host ran macOS 27.3.1 arm64, rustc and Cargo 1.100.1, Python
3.14.7. Tests used local temporary storage, warm caches, default bias
fitting and the default unlimited memory budget. All 100 fresh sample runs
in the read and taxonomy comparisons reported insufficient evidence for
sequence and GC bias and used neutral weights. Each binary had one
warmup, followed by seven timed runs for SE and five for each other
workload. Order alternated within pairs, with identical input paths and
fresh sample outputs. Wall time includes process launch and all stages.

| Input and trim mode | Wall before → after (s) | Reduction | Assembly before → after (s) | Quant before → after (s) |
|---|---:|---:|---:|---:|
| SE auto | 1.019 → 0.516 | 49.3% | 0.528 → 0.280 | 0.436 → 0.188 |
| PE auto | 0.552 → 0.236 | 57.3% | 0.231 → 0.074 | 0.276 → 0.118 |
| PE on | 0.560 → 0.238 | 57.4% | 0.233 → 0.073 | 0.277 → 0.119 |
| PE off | 0.562 → 0.237 | 57.9% | 0.236 → 0.079 | 0.274 → 0.115 |
| PE + simulated SRA auto | 2.290 → 0.645 | 71.9% | 1.087 → 0.262 | 1.141 → 0.314 |
| PE + simulated Lite auto | 1.772 → 0.527 | 70.3% | 0.825 → 0.212 | 0.883 → 0.272 |

[Individual trials](evidence/sample_scaling.tsv) use seconds. Each column
has its own median. The candidate was faster in all 32 wall-time pairs.
The [scanner harness](../scripts/bench_adapter.py) separately timed six
sweeps of 60,000 reads per invocation. Median time across seven pairs fell
from 36.49 to 13.94 ms with identical offsets, including warmups.

* [The generator](../scripts/bench_sample.py) uses seed 8531 and 50 random
  1,200-base targets. SE uses two runs totaling 180,000 reads of 150 bases,
  one worker and plain outputs. Subsets carry adapter, polyG and Q0 tails.
* PE uses 60,000 interleaved inward-facing pairs from 350-base inserts,
  four workers and gzip outputs. Reads have 151 bases apart from short
  adapter-bearing R2s designed to trigger pair drops. R1 includes polyG
  and low-quality tails. Input FASTQ files are uncompressed.
* The VDB variants add a second run from the local
  [test fixture](../tests/fixtures/vdb.c) with 400,000 rows including
  pairs, singletons and technical spots. This exercises the archive reader
  and full or absent qualities. It repeats one sequence, has no actual
  archive decompression and strongly favors warm caches.
* All 76 sample invocations matched within their workload, including
  warmups. The harness compares SHA-256 of every biological output, the
  non-timing report rows, parsed QC and replay hashes, assembly, products,
  quantification, marker status, provenance and validation. It excludes
  timing, RSS, stage metadata and timing-dependent seals. For gzip outputs
  only the timing-bearing report is decoded before comparison.

These measurements include the unavailable-marker path. Separate CLI
tests exercise required offline markers. Real SRA throughput, marker-heavy
runs, large graphs, long-read throughput, spill behavior, peak memory and
other architectures need separate measurements. The simulated VDB speedups
should not be applied to real archives.

## Repeated taxonomy lookup

[The taxonomy benchmark](../scripts/bench_sample_taxdump.py) generates
1,000,000 nodes with scientific names and synonyms, a two-run 6,000-read
SE library and one merged input taxid inheriting code 1 through Eukaryota.
The full files totaled 177,444,493 bytes. One preparation took 2.027 s
and produced 400 bytes of dump files plus provenance. See the
[cohort workflow](sample.md#prepare-one-taxdump-for-a-cohort).

| Build and dump | Startup (s) | Fresh wall (s) | Completed resume wall (s) |
|---|---:|---:|---:|
| Initial full | 0.7653 | 0.8572 | 0.7815 |
| Initial compact | 0.0099 | 0.0990 | 0.0193 |
| Optimized full | 0.3643 | 0.4360 | 0.3763 |
| Optimized compact | 0.0077 | 0.0798 | 0.0189 |

Each variant had one warmup and five repeats in alternating forward and
reverse order. Startup comes from the fresh run's `assembly.startup_us`.
Completed resume is timed externally because the summary retains the
original measurements. All 48 invocations agreed on results. The harness
checks snapshot digests against preparation provenance before excluding
the differing paths, identities and dump hashes. Resumes also had to
preserve the summary bytes. At these medians roughly six starts or
resumes recover preparation time on the optimized build. Actual savings
depend on snapshot size, cohort diversity and storage. Preparation holds
the parent map and merged entries in memory outside the sample RSS budget.

## Reproduce offline

Use cached locked dependencies. From the candidate source root, set
`BASE` to a private, untouched copy of the pre-change 0.9.0 sources.
Both builds use fresh temporary targets. The VDB tests also need a local
C compiler. The two VDB commands use only the repository fixture.

```bash
set -eu
export CARGO_NET_OFFLINE=true
work=$(mktemp -d)
CARGO_TARGET_DIR="$work/base" cargo build --locked --release --manifest-path "$BASE/Cargo.toml"
CARGO_TARGET_DIR="$work/new" cargo build --locked --release
a="$work/base/release/mintx"
b="$work/new/release/mintx"
python3 -B scripts/bench_adapter.py "$BASE/src/sample_reads.rs" src/sample_reads.rs
python3 -B scripts/bench_sample.py "$a" "$b" --reads 180000 --repeats 7
for source in pe sra sralite; do
  python3 -B scripts/bench_sample.py "$a" "$b" --source "$source" \
    --reads 120000 --threads 4 --gzip --repeats 5
done
for trim in on off; do
  python3 -B scripts/bench_sample.py "$a" "$b" --source pe --trim "$trim" \
    --reads 120000 --threads 4 --gzip --repeats 5
done
python3 -B scripts/bench_sample_taxdump.py "$a" "$b"
```

### Historical 0.8.0 comparison

Start from a separate local copy of the **0.8.0 revision** containing
the [original study](sample_performance.md). Follow its “Reproduce
offline” section from that revision, using its own scripts, lockfile and
`docs/evidence/sample_qc_baseline.patch`. Apply the reverse patch only to
a temporary copy of that revision. It targets the old QC implementation
and cannot reconstruct either 0.9.0 build.
