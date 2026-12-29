# Shared FASTA and FASTQ parsing in MinTx 0.9.0

Median wall time fell **10.5% on 75-base FASTQ** and **10.0% on 250-base
FASTQ** in full offline `sample` runs. Standalone `assemble` on the same
250-base input took 9.8% less time. Tiny numeric IDs and the more diverse
FASTA assembly showed little change.

## Where time went

A release probe timed opening and draining 190,000 single-end records with
`Reads::short`, `check_mate_order` and `next_fragment_into` into one reused
fragment. With numeric IDs, 150 bases took 22.9 ms in the supplied build.
Changing just the headers to instrument IDs and CASAVA labels raised that
to 44.9 ms. With the longer headers and 250 bases it took 81.0 ms. The
candidate took 20.9, 27.7 and 34.1 ms respectively. These are medians of
six alternating pairs after a warmup, each measuring four passes and using
their median. This probe isolates parsing and excludes assembly.

The reader now checks a printable ASCII ID prefix in bulk, with the
original whitespace tokenizer for other headers. Mate validation reuses
the ID and inspects only the start of the next field. When the quality
line crosses the 512-byte prefix, the reader can validate it directly in
the input buffer, bounded by the sequence line length plus CRLF. This
avoids switching to four line reads and fresh record allocations for
common longer reads. It can recheck part of a quality line. Wrapped,
split or malformed records retain the general parser and its diagnostics.
Buffer sizes, normalization, replay bytes and ordering are unchanged.

## Full commands

Each binary had one warmup per case. Six measured pairs alternated
candidate-first and baseline-first with identical input paths and fresh
outputs. Times are independent medians in milliseconds, baseline → candidate.
Wall includes process launch through exit. CPU sums child user and system
time. [All measured pairs](evidence/sample_general_performance.tsv) use seconds.

| Case | Reads × bases | Threads | Wall ms | Saved | CPU ms | Saved |
|---|---:|---:|---:|---:|---:|---:|
| numeric · SE | 180k × 150 | 1 | 522.4 → 516.9 | 1.0% | 491.0 → 485.6 | 1.1% |
| short · SE | 300k × 75 | 4 | 342.9 → 307.1 | 10.5% | 587.9 → 551.3 | 6.2% |
| paired · PE | 200k × 151 | 4 | 350.8 → 337.4 | 3.8% | 715.7 → 690.8 | 3.5% |
| longer · SE | 120k × 250 | 1 | 646.2 → 581.9 | 10.0% | 611.3 → 551.5 | 9.8% |
| limited · same SE, 64 MiB | 120k × 250 | 1 | 601.5 → 561.7 | 6.6% | 562.2 → 530.2 | 5.7% |
| assemble · same SE | 120k × 250 | 4 | 198.9 → 179.4 | 9.8% | 467.1 → 424.4 | 9.1% |
| gzip · PE | 160k × 125 | 4 | 346.1 → 322.6 | 6.8% | 574.2 → 552.2 | 3.8% |
| fasta · assemble SE | 140k × 190 | 1 | 437.0 → 436.7 | 0.1% | 434.3 → 433.8 | 0.1% |

The [generator](../scripts/bench_sample_general.py) uses seed 8531. The
numeric control reuses the two-run sample fixture with adapter and quality
tails. Other cases sample 96–650 targets with skewed abundance, shared ends,
both strands and occasional substitutions or N calls. PE counts both mates
and varies insert lengths. Graphs held 13,039–207,982 nodes. The limited
case wrote 1,311,610 fragment scratch bytes. Other runs used default memory.
Both commands include quantification. Automatic bias fitting chose neutral
weights throughout.

All 112 runs including warmups matched within each case. The harness
compares SHA-256 of every biological output and reports without time and
RSS rows. It compares parsed sample summaries including QC, replay digests,
products, provenance and quantification, excluding timing, resources, stage
metadata and the checkpoint seal. Eight additional malformed-input cases
matched on exit status and diagnostics after normalizing temporary paths.

One standalone FASTQ candidate run took 228 ms. It remains in the table's
data. A separate six-pair repeat gave 188.7 → 172.2 ms with all six faster.
FASTA split the first six pairs evenly and repeated at 415.2 → 405.2 ms.
All 28 confirmation runs also matched. Treat small differences as noise.
These warm-cache synthetic results do not predict archive, real-library
or other hardware performance.

## Reproduce offline

The supplied source and candidate used macOS 27.3.1 arm64, Rust and Cargo
1.100.1, Python 3.14.7, local temporary storage and the locked workspace
release profile. Save the binary before editing, then rebuild after the
reader change. Use the candidate harness for both binaries.

```sh
set -eu
work=$(mktemp -d)
export CARGO_NET_OFFLINE=true CARGO_TARGET_DIR="$work/target" TMPDIR="$work"
cargo build --release --locked
cp "$CARGO_TARGET_DIR/release/mintx" "$work/base"
# After applying the change
cargo build --release --locked
python3 -B scripts/bench_sample_general.py "$work/base" \
  "$CARGO_TARGET_DIR/release/mintx" --repeats 6 > "$work/pairs.tsv"
```
