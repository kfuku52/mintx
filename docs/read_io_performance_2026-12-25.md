# Short-read I/O and quantification, 2026-12-25

## First optimization — FASTQ and shared batches

On 400,000 pairs of 100 bp reads, a single reader took 0.323 s to parse
and validate both gzip files. Draining the same decoded bytes took 0.176 s.
Four-thread quantification of just 350,000 pairs took 0.319 s. These initial
medians (one warmup, three runs) pointed to the serial reader. The probes
looped over `Reads::short` with `ReadLimit::Bases(80000000)` and
`next_fragment`, or `open_text` with `fill_buf` and `consume` to EOF.

- `crates/mintx-io/src/{lib,reads}.rs` refill FASTQ IDs, bases and qualities
  within a batch, normalizing bases during the copy. Plain text now uses the
  same 128 KiB read buffer as gzip. This reduced plain quantification time
  about 6% in a separate four-repeat comparison. Larger gzip buffers gave
  no consistent gain. The gzip codec and output settings are unchanged.
- `crates/mintx-v3/src/input.rs` extends packed batches to correction and
  placement, including archive reads. Mate validation, caps and trimming
  precede packing. Separate mates need no quality copy after trimming.
  Queues still hold one batch per channel. A fragment reaching the memory
  budget's batch base limit travels intact after the packed records.
- `tests/cli_reads.rs` and `tests/fixtures/vdb.c` exercise capped gzip and
  mixed spots beyond sampling. Unit tests cover buffer reuse, replay and
  oversized pairs.

### Comparison with 65e8d75b

The baseline was commit `65e8d75b`. The candidate included only the first
optimization, before SRA record reuse. Both binaries
used macOS 27.0.1 arm64, rustc and Cargo 1.94.0, the same lockfile and
release profile (thin LTO, one codegen unit). Files were local and warm.
Each row used one warmup per binary, then six runs each in alternating
AB, BA order. Medians below go from baseline to candidate.
Python 3.14.7 measured wall seconds from before `os.posix_spawn` through
`os.wait4` with `time.perf_counter`. CPU seconds are child user plus system
time. Peak RSS is Darwin `ru_maxrss` in bytes divided by 2²⁰. Generation,
builds and output comparisons are outside the timers.

| Workload | Wall s | Change | CPU s | Peak RSS MiB |
|---|---:|---:|---:|---:|
| Integrated, gzip | 0.867 → 0.801 | -7.6% | 2.149 → 2.096 | 78.5 → 79.1 |
| Integrated, plain | 0.672 → 0.607 | -9.6% | 1.927 → 1.797 | 89.8 → 80.3 |
| Integrated, gzip 2 × 150 | 1.100 → 0.992 | -9.8% | 3.112 → 2.948 | 100.8 → 99.3 |
| Assembly only, gzip | 0.521 → 0.504 | -3.2% | 1.434 → 1.426 | 77.5 → 77.3 |
| Assembly only, gzip, serial, correction off | 0.324 → 0.301 | -7.0% | 0.322 → 0.300 | 40.7 → 41.9 |
| Quant, gzip | 0.318 → 0.252 | -20.9% | 0.643 → 0.529 | 11.1 → 11.8 |
| Quant, plain | 0.197 → 0.120 | -38.9% | 0.524 → 0.410 | 25.5 → 12.4 |
| Quant, gzip, 512 MiB budget | 0.326 → 0.259 | -20.6% | 0.654 → 0.544 | 11.3 → 12.3 |
| Quant, gzip, serial | 0.614 → 0.547 | -10.9% | 0.612 → 0.546 | 10.4 → 10.9 |
| Quant, mock SRA | 0.082 → 0.073 | -11.3% | 0.274 → 0.241 | 20.3 → 12.8 |

Default here is four threads and 2 × 100 bp. The integrated command
assembles 250,000 whole pairs under an odd read limit and quantifies
all 400,000 (399,806 assigned). The 2 × 150 run uses all 250,000 pairs
and merges 59,003. Standalone FASTQ quantification stops at 350,000
pairs (349,963 assigned), with 33 bases to spare.

All 140 CLI runs including warmups matched their workload's first baseline
on stdout, stderr and decompressed FASTA, filtered FASTA and counts.
Reports matched after omitting exactly `build_ms`, `simplify_ms`,
`compact_ms`, `inference_ms` and `total_ms`. Extra 30,000-pair checks
matched across nine output paths with concatenated gzip, pass overrides,
stdin replay and a late mate mismatch. The 256 MiB check also compared
`assembly_peak_rss_bytes` against the budget separately.

The candidate was faster in all six repeats of each standalone quant row.
Integrated gzip took 0.854–0.895 s before and 0.788–0.865 s after.
Assembly-only ranges overlapped, so the small gain is less certain.
Gzip quantification used about 0.5–1 MiB more median RSS. Peak memory
varied, especially for plain input. The mock repeats one sequence across
300,000 mixed fragments and measures the shared path, excluding real VDB
decompression. These synthetic, warm-cache results do not predict cold
storage performance or high-entropy quality strings.

## Incremental comparison — SRA record reuse

The SRA reader in `crates/mintx-io/src/{reads,reads/sra}.rs` now fills the
supplied fragment, reusing sequence and quality buffers and sharing FASTQ
base normalization. A singleton drops the previous mate. In a separate
probe, Rust allocation calls fell from 1,080,004 to 120,004. A `GlobalAlloc`
wrapper around `System` counted `alloc` and `realloc` in the
`next_fragment_into` loop with one fragment, spot IDs omitted and the same
mock input and read cap.

Against a fresh build of the first optimization, the four-thread mock
SRA quant command below took **69.6 → 67.4 ms** median wall time (-3.2%),
**237.9 → 222.2 ms** CPU (-6.6%) and **12.68 → 12.30 MiB** peak RSS.
We used the same environment and timers as above, one warmup each and 12
alternating AB/BA rounds. Wall and CPU time fell in all 12 rounds. RSS
ranges overlapped. All 26 runs matched on stdout, stderr and decompressed
counts, with all 300,000 fragments assigned. Untimed checks also matched
the integrated outputs and stable report fields using the same mock library
and `-i local.sra` in place of the FASTQ pair, both at the default minimum
length and with `--min-len 100` (two transcripts). The mock omits real VDB
decompression.

## Reproduction

Start in the project root with Cargo on `PATH`, a C compiler, Python 3 and
gzip. Use the same toolchain, lockfile and updated test fixture for both
binaries. For the first comparison, build `base` at `65e8d75b` and `candidate`
with the FASTQ and shared batch changes. For the incremental comparison,
use that first optimization as `base` and add SRA record reuse for
`candidate`. Only the `reads` simulation and mock quant command are needed
for those timings.

```sh
D=$(mktemp -d)
export TMPDIR="$D" CARGO_TARGET_DIR="$D/target"
cargo build --release --locked && cp "$CARGO_TARGET_DIR/release/mintx" "$D/base"
# After the changes, in the same shell
cargo build --release --locked && cp "$CARGO_TARGET_DIR/release/mintx" "$D/candidate"
cc -shared -fPIC tests/fixtures/vdb.c -o "$D/test-vdb"
cd "$D"
./base simulate --seed 91225 --transcripts 256 --fragments 400000 --read-len 100 --frag-mean 260 -o reads
./base simulate --seed 91225 --transcripts 256 --fragments 250000 --read-len 150 --frag-mean 245 -o overlap
for f in reads_?.fq overlap_?.fq; do gzip -n -1 -c "$f" > "$f.gz"; done

# Set b to base or candidate, p to reads or overlap, and z to .gz or empty.
b=base p=reads z=.gz
./"$b" assemble -1 "${p}_1.fq$z" -2 "${p}_2.fq$z" -t 4 --max-reads 500001 \
  -o "$b.fa.gz" --report "$b.report.gz" --filtered "$b.filtered.gz" \
  --quant-max-bases unlimited --quant-out "$b.fit.gz"
./"$b" quant -1 "reads_1.fq$z" -2 "reads_2.fq$z" -t 4 \
  --transcripts reads.transcripts.fa --max-bases 70000033 -o "$b.quant.gz"
```

Assembly alone omits the last line of the assembly command. The serial
assembly variant also uses `-t 1 --max-bases 20000001 --correction off`
in place of `-t 4 --max-reads 500001`. Standalone quant variants change
`-t 4` to `-t 1` or add `--max-memory 512M`.

For the local mock, use the first simulated transcript's first 124 bases,
two technical bases and a reverse-complemented second read.

```sh
python3 - <<'PY'
from pathlib import Path
s = ''.join(Path('reads.transcripts.fa').read_text().split('>')[1].splitlines()[1:])
Path('bases').write_text(s[:124] + 'NN' + s[265:389].translate(str.maketrans('ACGT','TGCA'))[::-1])
Path('local.sra').write_text('many')
PY
MINTX_VDB_LIBRARY="$D/test-vdb" ./"$b" quant -t 4 -i local.sra \
  --transcripts reads.transcripts.fa --max-reads 540001 -o "$b.sra.gz"
```
