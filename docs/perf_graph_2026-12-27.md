# Short-read graph construction on Apple M2 Max, 2026-12-27

At four threads the median `build_ms` fell **32.6%**, from 20,313 to
13,692 ms, on one million read pairs from *Arabidopsis thaliana*
(DRR016127). The candidate finished graph construction faster in all
eight adjacent pairs. Whole-process CPU time fell 12.6%. The host was
heavily loaded, so the size of the elapsed-time gain on a dedicated host
or at NIG remains unknown.

## Change

The resident writer issues cache hints for dictionary slots and candidate
keys in groups of 64. With vertex IDs resolved, it prefetches vertices 64 seeds
ahead and follows current heads to prefetch links 32 seeds ahead.
Rehashing and final adjacency restoration also prefetch 32 entries
ahead. Hints use live, in-bounds elements. The writer still verifies full keys and current edges in order,
including after a resize or promotion. The implementation reuses the
existing stack buffer with 32-bit hints and adds no per-vertex storage.

The hints use AArch64 PRFM or x86-64 PREFETCHT0. Other targets skip the
hardware hints. A memory budget keeps the one-pass writer, its existing
RSS checks and its spill path. Only AArch64 macOS was measured.

## Matched release results

A is `0870408bfcf75cf7461b8540e7b80ec72eeed384` and B includes the changes
in `graph.rs` and `graph/index.rs`. Values are A → B medians. Build includes
input, automatic settings and graph construction. Wall and CPU include all
assembly stages and output. Peak RSS is the process high-water mark.

| Threads | Faster builds | Build ms | Change | Wall s | CPU s | Peak RSS MiB |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 8/8 | 20,313 → 13,692 | −32.6% | 27.081 → 20.003 | 5.659 → 4.947 | 265.3 → 263.8 |
| 8 | 4/4 | 13,534.5 → 11,839 | −12.5% | 23.110 → 20.125 | 5.718 → 5.067 | 274.7 → 273.4 |
| 1 | 7/8 | 36,261.5 → 27,040.5 | −25.4% | 44.551 → 36.847 | 5.300 → 4.567 | 292.0 → 319.1 |

Four-thread `build_ms` measurements in order within each release appear below.
The median change within pairs was −30.9%. Wall time fell in seven of
eight pairs and CPU time in all eight.

| Order | A | B |
|---|---|---|
| ABBABAAB | 15,273 · 22,171 · 24,504 · 16,614 | 12,959 · 14,080 · 15,467 · 15,255 |
| BAABABBA | 21,883 · 27,547 · 18,743 · 17,323 | 17,977 · 13,007 · 13,304 · 11,646 |

A control with the same baseline on both sides gave a 19.1%
difference in median build time and 2.4% in CPU time. The one-minute
load average was 224–295 at the four-thread comparison boundaries.
A separate `/usr/bin/time -l` check of the same assembly command
(one warmup per binary, then ABBABAAB) gave 5.725 → 5.020 CPU seconds
and 17.01 → 14.93 billion cycles despite 39.85 → 42.00 billion retired
instructions. These counters cover the full command.

Single-thread RSS varied by run. Its median rose from 290.1 to 319.3 MiB
in the first four pairs and fell from 322.5 to 311.2 MiB in the next four.
A separate four-pair diagnostic sampled the child with macOS
`proc_pid_rusage` every 10 ms, estimating stage boundaries from launch
and the report durations. Median sampled build RSS was 210.0 → 215.0 MiB.
The process peaked later, during inference or publication. Median peak
RSS was 305.5 → 301.5 MiB and median maximum physical footprint was
303.1 → 304.0 MiB in this diagnostic. The pooled one-thread RSS increase
above did not consistently recur.

## Equivalence and storage checks

All 40 measured runs and 10 warmups matched on transcript FASTA, graph
and paths in GFA, component confidence TSV and all 73 non-timing fields
within each thread count. Only the requested thread count differed
across thread settings. Automatic k was 25 and correction stayed off.
The graph had 4,881,691 vertices and 4,854,079 observed edges. The
assembly contained 15,917 transcripts and 12,043,643 bases.

| Output | SHA-256 |
|---|---|
| FASTA | `8b815380072bea71a5f8ff66761ce2b27f6d89643c864f2d02b0560d6053f79a` |
| GFA | `872a881a47041e1c1020c6dd574c08f7ded7dd6dcbbf9c12c5cd8195884dc95d` |
| Confidence | `f90f85ac7ed4c6cba3794d5b0074b9653b687443b488f4af3b27c6daa2c5b1db` |

For storage checks, decompress the first 100,000 four-line records from
each mate to plain FASTQ. Run the same assembly at four threads with
`--fragment-storage disk --scratch-dir DIR --max-memory 80MiB` and repeat
at 96 MiB, using an empty scratch directory per run. In each ten-run
comparison all three output hashes matched the uncapped subset and the
scratch directory was empty after exit.

- At 80 MiB all ten runs spilled the graph. The maximum observed RSS
  was 77.6 → 76.5 MiB. Besides measured RSS and timings, only
  `graph_scratch_bytes` varied (59,285,728–72,647,552 bytes). The
  baseline itself varied as the migration point depends on live RSS.
- At 96 MiB the repeat series matched on all 82 fields other than timing
  and measured RSS, with 72,647,552 bytes of graph scratch. In an earlier
  probe the baseline also completed once without needing graph or end
  spill at this threshold. Scratch volume depends on host conditions.
- Separate checks covered forced memory and disk, single-end input, quality
  trimming, k of 15 and 31, forced correction, a 1 GiB limit and a one-byte
  failure. The failure preserved all four pre-existing output files.

## Reproduction

Use macOS 27.3.1 arm64, Apple M2 Max (12 cores, 64 GiB), Rust and Cargo
1.100.1, Python 3.14.7 and local gzip files. Set `RUN` to the
absolute path of a fresh directory outside the checkout. For each revision, set
`CARGO_TARGET_DIR` to an external build directory, then run
`CARGO_BUILD_JOBS=4 cargo build --locked --release`. Copy
`$CARGO_TARGET_DIR/release/mintx` to `$RUN/A` or `$RUN/B` respectively.
The release profile uses thin LTO and one codegen unit. Set `R1` and
`R2` to the absolute paths of `DRR016127.seed20260720.n1m_{1,2}.fq.gz`.
The input has 2,000,000 reads and 202,000,000 bases.

| Mate | SHA-256 of gzip file |
|---|---|
| R1 | `a43a8a9048d8ba5f0ab1079545f2d09f036a5bea4572f3faba235a5307e1c4ea` |
| R2 | `08cb87bc108f0b4c38eaa7f35227c58a9ecc68282a2ddc8f8f5958e2f8813d4f` |

```sh
export TMPDIR="$RUN"
compare_graph_builds() {
    python3 -B bench/compare_mintx_stages.py \
        --baseline "$RUN/$1" --candidate "$RUN/$2" \
        -1 "$R1" -2 "$R2" -t "$3" --order ABBABAAB \
        > "$RUN/graph-$3-$1$2.json"
}
compare_graph_builds A B 4
compare_graph_builds B A 4
compare_graph_builds A B 8
compare_graph_builds B A 1
compare_graph_builds A B 1
```

Each invocation warms both binaries once and checks each result before
continuing. Omit the warmups from medians. Identify the binaries by their
hashes since the script labels its first argument A even on reverse runs.
Compute percentage changes as 100 × (median B / median A − 1). CPU time
is user plus system time from `wait4`. Divide `peak_kib` by 1,024 for MiB.
