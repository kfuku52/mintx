# Native Swiss-Prot search on Arabidopsis DRR016127

On 27 December 2026, MinTx searched 29,644 *Arabidopsis thaliana* representative sequences against 576,073 Swiss-Prot proteins. With four threads, the optimized release reduced median wall time by **44.44% (1.80× speedup)** and CPU time by **34.83%**. Median peak RSS rose by **1.66 MiB (0.13%)**. All outputs matched byte for byte.

**B** is baseline `0870408bfcf75cf7461b8540e7b80ec72eeed384`. **O** is the final optimized version with separate index, ungapped search and alignment modules. The table shows B / O medians. Medians and changes exclude warmups and use unrounded measurements.

| Workload | Wall time (s) | CPU time (s) | Peak RSS (MiB) |
| --- | ---: | ---: | ---: |
| Full, six pairs | 561.17 / 311.78 (−44.44%) | 407.63 / 265.63 (−34.83%) | 1263.24 / 1264.91 (+1.66) |
| Subset, four pairs | 46.26 / 28.16 (−39.14%) | 26.00 / 18.77 (−27.82%) | 1165.86 / 1186.63 (+20.77) |

Both wall and CPU time fell in every timed pair. On the full input, wall time fell by 36.78–54.31% per pair and CPU time by 33.37–37.66%. The CPU savings corroborate the speedup. Wall time depends on contention and architecture, so these results apply only to this heavily loaded Mac.

## Workload and output equivalence

Both builds used `cargo build --locked --release` on the same Apple M2 Max (12 logical CPUs), macOS 27.3.1 arm64, rustc and Cargo 1.100.1, LLVM 23.1.5. Both workloads used the full database and genetic code 1. The subset kept records 1, 21, 41, … in input order (1,483 queries, 1,836,738 nt). Index construction accounts for a larger share of this shorter run.

All 14 full runs and 10 subset runs, including warmups, matched the respective baseline on evidence, summary, stdout and stderr. Full evidence preserved the order of 89,923 rows for 22,428 queries, including 4,101 adjacent equal-score pairs within queries. With only a primary FASTA, the summary contained just its header.

For genetic codes 1 and 6, swapping one and four threads between builds preserved both evidence files and a populated 480-row candidate summary. Stress tests covered 1,123 synthetic queries derived from *Arabidopsis* across codes 1, 2, 6, 11 and 33. All 40,200 comparisons of baseline and optimized alignments and 1,556,965 comparisons of direct, NEON and scalar rescue scores passed.

| File | SHA-256 |
| --- | --- |
| `reps.fa` (36,924,932 nt) | `ef49e576c98e3649974e7cb30d39db6a039aac9d95956c41227d031bf2317aa1` |
| `uniprot_sprot.fasta.gz` (209,202,719 residues) | `ee99d69f61547d4730fb5e3f71fa574447fbf51f7e841704a3b0f18b98321ac5` |
| Full evidence (18,020,643 bytes) | `60473728973804d92925defed5b2c980a6fe8aab9fd2894b63b81a98d2179295` |
| Subset evidence (4,609 rows) | `657240e99f31ca79513125348e236a96d2827313e662ffada5732a2fcc926ec6` |
| Summary (both workloads) | `16dca155a05c567b308d6ce5173d82339776ad2697a23eb52ee23e3bd7780270` |

## Where time went

In an instrumented baseline subset run, indexing took 14.43 s. After indexing, seed scanning accounted for 83.6% of summed search thread elapsed time and gapped alignment for 15.8%. These shares include scheduling delays. The scan visited 672,291,755 postings and triggered 42,050,579 ungapped extensions and 47,139 alignments.

- **Index construction** uses up to four chunks within the thread budget. Overlapping the slices by eight residues counts each word start once. Prefix counts reserve disjoint ranges in database order, retaining the first 1,024 positions per word. Parallel fill borrows the final positions vector (776.8 MiB here) as a slice of 32-bit atomics. A single chunk or a target without suitably aligned 32-bit atomics uses serial stores. Four count tables cost 18.4 MiB more than the baseline cursor table.
- **Seed scanning** batches rescue scores for up to 128 postings, using NEON on supported AArch64 targets and scalar lookups elsewhere. Diagonal votes and extensions still run in posting order. A separator costs a full X-drop, so extension stops at the same boundary.
- **Banded alignment** evaluates four columns together and uses prefix maxima for horizontal gaps. Traceback recovers ties from the scores, preferring a pair, then up, then left, with the nearest tied gap opening. At maximum band size, 32-bit scores take 3.03 MiB per search thread versus 0.76 MiB for direction bytes, excluding spare capacity.

## Observations

Each measurement lists B / O regardless of execution order. Wall time includes startup, decompression, indexing, search and output. CPU time sums user and system time. RSS is the per-process peak. Load is the one-minute system load average at launch. The final series ran without interruption.

| Input | Pair | Order | Wall (s) | CPU (s) | RSS (MiB) | Load |
| --- | ---: | :---: | ---: | ---: | ---: | ---: |
| Subset | warmup | B O | 57.73 / 31.98 | 26.41 / 18.93 | 1164.89 / 1186.97 | 108.22 / 124.42 |
| Subset | 1 | B O | 68.24 / 29.23 | 27.11 / 18.94 | 1165.11 / 1187.34 | 129.68 / 144.02 |
| Subset | 2 | O B | 49.25 / 29.58 | 26.51 / 18.60 | 1146.67 / 1187.89 | 126.68 / 142.43 |
| Subset | 3 | B O | 43.27 / 27.08 | 25.50 / 19.16 | 1166.61 / 1184.19 | 109.89 / 106.20 |
| Subset | 4 | O B | 40.49 / 21.30 | 25.16 / 18.44 | 1166.70 / 1185.92 | 83.57 / 94.96 |
| Full | warmup | B O | 447.19 / 349.32 | 396.61 / 262.68 | 1262.61 / 1290.14 | 80.77 / 65.48 |
| Full | 1 | B O | 607.02 / 277.36 | 397.51 / 247.82 | 1262.84 / 1267.31 | 83.57 / 118.02 |
| Full | 2 | O B | 532.67 / 334.57 | 405.10 / 267.92 | 1263.30 / 1264.84 | 200.89 / 105.17 |
| Full | 3 | B O | 539.35 / 275.63 | 408.95 / 262.51 | 1263.19 / 1265.86 | 170.94 / 121.19 |
| Full | 4 | O B | 551.47 / 288.99 | 406.31 / 263.35 | 1263.47 / 1264.97 | 159.51 / 93.84 |
| Full | 5 | B O | 613.84 / 351.61 | 412.23 / 274.67 | 1261.31 / 1263.03 | 202.30 / 202.85 |
| Full | 6 | O B | 570.88 / 360.93 | 420.86 / 274.19 | 1264.22 / 1262.19 | 154.92 / 138.98 |

An earlier, more heavily contended series before the module split showed 16.6% lower median wall time and 33.4% lower median CPU time on the full input, with one wall-time reversal.

## Reproduce

From the candidate repository root, set `INPUT_DIR` to the directory containing the two FASTA files above. The local Git history must contain the baseline commit. Use the same toolchain for both builds, with dependencies cached for offline Cargo, Python 3.9+ and `cmp` on macOS or Linux.

The script builds both revisions in a temporary directory. Pair zero warms each binary. Timed pairs alternate order. Each line reports workload, pair, binary (`base` for B or `candidate` for O), wall seconds, CPU seconds, peak MiB and load. Both binaries use the same paths. After timing, `cmp` checks all four files against the baseline warmup for that workload.

```sh
set -eu
input=$(cd "${INPUT_DIR:?Set INPUT_DIR to the directory containing both FASTA files}" && pwd)
run=$(mktemp -d)
echo "Results in $run"
export TMPDIR="$run" CARGO_NET_OFFLINE=true
mkdir "$run/baseline"
git archive --format=tar -o "$run/base.tar" 0870408bfcf75cf7461b8540e7b80ec72eeed384
tar -xf "$run/base.tar" -C "$run/baseline"

build_release() (
    cd "$1"
    export CARGO_TARGET_DIR="$run/target-$2"
    cargo build --locked --release
    cp "$CARGO_TARGET_DIR/release/mintx" "$run/$2"
)
build_release "$run/baseline" base
build_release "$PWD" candidate
awk '/^>/ { keep = (n++ % 20 == 0) } keep' "$input/reps.fa" > "$run/subset.fa"

python3 - "$input" "$run" <<'PY'
import os, subprocess, sys, time
from pathlib import Path

data, run = map(Path, sys.argv[1:])
rss_unit = 2**20 if sys.platform == "darwin" else 1024
for tag, query, pairs in [("subset", run / "subset.fa", 4), ("full", data / "reps.fa", 6)]:
    out = run / tag
    out.mkdir()
    files = [out / f for f in ("evidence.tsv", "summary.tsv", "stdout", "stderr")]
    for pair in range(pairs + 1):
        order = ["base", "candidate"]
        if pair and pair % 2 == 0:
            order.reverse()
        for name in order:
            cmd = [str(run / name), "swissprot", "annotate", "--mode", "native",
                   "--threads", "4", "--genetic-code", "1", "--no-auto-download-db",
                   "--swissprot-fasta", str(data / "uniprot_sprot.fasta.gz"),
                   "--query", str(query), "--evidence-out", str(files[0]),
                   "--candidate-summary", str(files[1])]
            load = os.getloadavg()[0]
            with files[2].open("wb") as stdout, files[3].open("wb") as stderr:
                actions = [(os.POSIX_SPAWN_DUP2, stdout.fileno(), 1),
                           (os.POSIX_SPAWN_DUP2, stderr.fileno(), 2)]
                start = time.monotonic()
                pid = os.posix_spawn(cmd[0], cmd, os.environ, file_actions=actions)
                _, status, usage = os.wait4(pid, 0)
                wall = time.monotonic() - start
            if status:
                raise SystemExit(f"{name} failed with status {status}, see {files[3]}")
            print(tag, pair, name, wall, usage.ru_utime + usage.ru_stime,
                  usage.ru_maxrss / rss_unit, load, flush=True)
            for f in files:
                saved = f.rename(out / f"{pair}-{name}.{f.name}")
                subprocess.run(["cmp", out / f"0-base.{f.name}", saved], check=True)
PY
```
