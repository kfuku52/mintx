# Cost of the default assembly outputs

On two libraries of one million pairs each, the new CLI took **3.2% less time on plant**
and **4.9% less on fly** than requesting the same files explicitly from
the old build. Compared with the old FASTA-only command, the extra outputs
and short-read pass cost **1.65 s** and **2.14 s** respectively. Use
`--no-quant` to skip the second pass or `--no-default-outputs` for the
[old explicit-only behavior](guide.md#outputs).

These historical measurements predate automatic short-read preprocessing.
Use `--trim off` to match their input handling. `--no-default-outputs`
controls output selection independently.

## Release measurements

Medians of four measured runs per cell, following one excluded warmup per
cell. Each run used both complete local gzip mates, one million pairs and
`-t 4`. The four conditions rotated through all four positions within each
sample. No other benchmark or build ran alongside these measurements.

| Library | Condition | Wall (s) | CPU (s) | Peak RSS (MiB) | Output (MiB) |
|---|---|---:|---:|---:|---:|
| DRR016127, plant, R1=100 bp, R2=102 bp | Old FASTA only | 1.363 | 3.465 | 262.29 | 11.89 |
| | Old explicit | 3.117 | 6.976 | 263.85 | 24.00 |
| | New default | 3.017 | 6.963 | 263.20 | 24.00 |
| | New explicit-only, FASTA | 1.361 | 3.426 | 262.98 | 11.89 |
| SRR27930027, fly, 2 × 150 bp | Old FASTA only | 4.322 | 11.678 | 475.42 | 22.55 |
| | Old explicit | 6.789 | 17.064 | 476.05 | 38.50 |
| | New default | 6.459 | 16.817 | 474.78 | 38.50 |
| | New explicit-only, FASTA | 4.338 | 11.689 | 473.38 | 22.55 |

The default fit assigned 800,722 fragments on plant (15,917 transcripts,
13,958 representatives) and 858,124 on fly (16,204 transcripts, 12,017
representatives). Both builds took 806 and 11,990 EM iterations respectively.

**Equivalence.** All 40 runs, including warmups, matched the baseline FASTA
byte for byte within each sample. The two full conditions also matched for
the representative FASTA, membership, both abundance tables, confidence
and every report line in order except `build_ms`, `simplify_ms`, `compact_ms`,
`inference_ms` and `total_ms`. Diagnostics matched within each workload,
including bias strengths and the single full-catalog fit. The
[per-run evidence](evidence/assemble_defaults.json) records binary and input
SHA-256 hashes, execution order, resources, raw report hashes and each run's
manifest digest. Each manifest lists the individual file hashes, using
the stable report lines and a hash of stderr. Repeat zero is the warmup.

**Resource accounting.** Wall time includes startup, file publication and
the fit. CPU is user plus system time from `wait4`. RSS uses Darwin bytes.
Output size sums the final files. Each trial had a private scratch directory.
Visible scratch sampled every 10 ms peaked at zero bytes in every run and
no files remained. Both full conditions also reported zero fragment scratch
bytes. Sampling can miss anonymous or brief files and excludes staging beside
destinations. These results do not predict disk use for stdin or memory limits.

## Investigation

The initial baseline used the unchanged supplied sources identified as `1ae57ab9`.
The copy contained no Git history. The recorded SHA-256 of the baseline manifest
was `e2faba068b4a0fdb2186a01a56ea3c6e007b0f3283da945e86796aa626627bc3`.
To reproduce it, sort the 104 relative paths (`Cargo.toml`, `Cargo.lock` and all
files under `crates/` and `src/`) as Python `pathlib.Path` objects, component by
component. Hash the concatenated UTF-8 lines `f"{sha256_hex}  {path}\n"`.
`phase1_plan.source_hash` sorts path strings, which gives a different order.

In separate diagnostic builds, the quantification reader occupied about
0.70/0.75 s of placement on plant and 0.92/1.03 s on fly. Giving a placement
worker's slot to gzip decoding slowed the second pass, so that trial was
discarded. Building the exact seed index was another serial cost. Workers
now scan disjoint FASTA ranges in batches of at most 1 MiB of sequence and
populate independent hash buckets in original occurrence order. This keeps
the global occurrence cutoff and anchor ties. Runs with one thread or a memory budget
retain serial insertion. Oversized transcripts go directly
through that path. The parallel path trades temporary site lists for speed.

In single instrumented trials, index construction fell from 138 to 37 ms
on plant and from 304 to 82 ms on fly. The uninstrumented medians above
are the end-to-end comparison. Subtracting report `total_ms` from each wall
time gives a rough measure of publication plus quantification. Its median
fell from 1.697 to 1.601 s and from 2.303 to 2.103 s. The fly assembly timer
also varied by about 70 ms between full conditions. The 0.37% increase in
fly FASTA-only time lies within the overlapping run ranges (old 4.304–4.357 s,
new 4.228–4.411 s). That path never constructs a quantification index.
The small RSS differences and FASTA-only changes do not establish a gain
or a regression. Four repeats on one host give limited precision.

## Reproduce

Use `bench/assemble_defaults.py` for current comparisons. Compare `old_minimal`
with `new_minimal` for assembly alone and `old_explicit` with `new_default`
for identical output sets. The frozen `bench/run_real_rnaseq_assemblers.py`
times the CLI defaults, including quantification and sidecars on newer builds.

Darwin 27.3.0 arm64, Rust 1.100.1, Cargo 1.100.1, Python 3.14.7. Use the
same toolchain and the checked-in release profile for both builds. In the
unchanged baseline tree, then the candidate tree, run the following with
a different empty private target directory each time.

```sh
cargo build --locked --offline --release --target-dir "$TARGET"
```

From the candidate root, point `OLD` and `NEW` at the two target directories.
The script uses the supplied plant and fly paths under `work/` or a mirror
provided with `--work`. Choose an existing private directory for `TMP`.

```sh
python3 bench/assemble_defaults.py "$OLD/release/mintx" "$NEW/release/mintx" \
  "$TMP/measurements.json" --tmp "$TMP" --repeats 4
```

The common command is `mintx assemble -t 4 -1 R1 -2 R2 --scratch-dir DIR -o sample.fa`.
Old minimal and new default use it directly. New minimal adds
`--no-default-outputs`. Old explicit adds the following arguments.

```sh
--representatives sample.representatives.fa --representative-map sample.representative-map.tsv \
--quant-out sample.quant.tsv --representative-quant sample.representative-quant.tsv \
--component-confidence sample.component-confidence.tsv --report sample.report.tsv
```
