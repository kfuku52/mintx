# Native completeness on seven assemblies

Against the supplied v4 snapshot (`869758ee`), summed per-input medians
fell from **32.20 to 28.35 CPU seconds (12.0%)** and from 41.31 to
34.19 seconds elapsed (17.2%). Median peak RSS fell on every input,
with the largest dropping from 149.1 to 140.9 MiB. Both plant cases
exceeded the 15% CPU goal. The panel fell short in both measurement
blocks, saving 12.0% and 12.6% CPU respectively.

## Normal release, four threads

Both builds used Rust 1.100.1 on macOS arm64 and the same warm managed
v2 caches. FASTA hashes and cached source digests matched `cases.tsv`.
Run two blocks per input. Warm both binaries once per block, then run
four timed pairs in alternating order. Time v4 first in block one and
the revision first in block two. Use a fresh process, a monotonic clock
from launch through exit and `wait4` for user plus system CPU and peak
RSS (bytes on macOS). Arrows show v4 and revised medians over eight
runs. Paired CPU is the median of eight within-pair percentage changes.

| Sample | CPU (s) | Paired CPU | Wall (s) | Peak RSS (MiB) |
|---|---:|---:|---:|---:|
| SRR14352896 | 0.50 → 0.45 | −8.3% | 0.45 → 0.37 | 28.7 → 24.5 |
| DRR191208 | 2.86 → 2.51 | −11.0% | 3.63 → 2.94 | 33.5 → 28.5 |
| SRR24874357 | 4.42 → 4.28 | −3.8% | 5.98 → 5.04 | 35.4 → 30.9 |
| SRR32097004 | 2.15 → 2.10 | −0.7% | 2.31 → 2.30 | 38.1 → 36.4 |
| SRR26924267 | 2.00 → 1.92 | −3.3% | 2.02 → 1.96 | 39.5 → 37.9 |
| SRR11214545-mintx | 5.30 → 4.49 | −16.8% | 6.30 → 5.65 | 142.4 → 134.4 |
| DRR016127 | 14.97 → 12.59 | −16.5% | 20.62 → 15.93 | 149.1 → 140.9 |

One-minute load at launch ranged from 49 to 157 on 12 logical CPUs.
Unchanged DRR016127 took 15.2–39.8 seconds. Treat wall time and small
CPU changes with caution. SRR32097004 ranged from −6.7% to +3.4% CPU
and the two blocks disagreed on direction. Timings exclude cache builds.

For a startup check, repeat one block with only the first record from
SRR14352896, SRR32097004 and SRR11214545-mintx. Median peak RSS fell
from 18.06 to 13.95, 22.80 to 21.25 and 132.70 to 124.99 MiB respectively.
Plant startup including the short scan took 0.587 → 0.553 CPU seconds.

## Profile and trials

Temporary one-thread timers in v4 (incremental release without LTO)
gave approximate elapsed shares. Lookup and vote collection took 42–48%
on SRR14352896 and both eukaryote inputs. Setup took under 1% there and
4% on SRR11214545-mintx. Sorting votes and selecting candidates took 8%
on both plant inputs. Translation and other scan work took 3–11%.
Alignment took 62% on DRR016127 (2.40 billion peptide and 470 million
codon cells). Codon rescue alone took 41% on DRR191208.

- Fragment fallback repeated 92 million cells on SRR11214545-mintx
  (5.3%) and just three bands on SRR24874357. Reusing the rejected path
  keeps the independent flank checks. The first trial also subtracted
  the outgoing residue when rolling six-mers and prepared scores per row.
  In two release pairs it saved 11%, 4% and 8% CPU on SRR14352896,
  SRR32097004 and SRR11214545-mintx.
- DRR191208 initially cost 5% more. Rotating an array moved codon gap
  states through the stack per cell. A later trial with separate variables
  used 14% less CPU than v4. The final scan also groups sorted votes in
  one pass and reuses diagonal predecessors. Only residue pairs can raise
  the maximum because gaps lose points and ties keep the earlier path.
- Exact and alternative searches use separate prefix ranges. Both check
  full keys after consulting a shared 32-bit mask beside the exact offset.
  Against the separate mask layout, two release pairs per input saved
  2.8% CPU overall and 4.8% on DRR016127. DRR191208 and SRR32097004
  cost 3.9% and 1.1% more. Lookup storage fell by 4.53, 1.67 and
  7.39 MiB from v4 for bacteria, eukaryotes and plants.
- Two-pair screens without LTO ruled out a bitmap rank lookup (2–14%
  more CPU on three inputs) and one coarse directory (+3.5% on
  SRR32097004). Sharing codon encoding saved at most 1.1% on two inputs.
  A separate lookup test using fixed six-byte windows matched all
  143.5 million words on the eukaryote inputs without a consistent gain.

## Equivalence

- Both builds matched `safe` byte for byte at one and four threads,
  including all 3,914 marker rows with scores and hit IDs. All 280
  four-thread files including warmups matched.
- For `--representative-selection marker-aware`, the map used groups
  of eight in input order, first ID as anchor, actual lengths and
  `orf_aa` zero. At both thread counts all summaries, calls, maps and
  selected FASTAs matched v4, including 1,412 switches. Reusing the
  selected FASTAs with `--representatives` reproduced the reports.
- A sequential walk of both lists agreed on all 64 million keys per
  lineage. All 48,000 packed alignment results matched v4 across four
  band modes on 12,000 generated cases. All three v2 payloads round-tripped.
- Preflight covers both directories and retains the original allowance.
  Estimates matched v4 at 106,753 file sizes. Both builds rejected
  `--max-memory 150M` identically on SRR11214545-mintx without writing
  outputs and reproduced the references at `192M`.

## Reproduction

Formatting, all 675 workspace tests and the offline release build passed.
Use a private temporary `tmp`, a distinct `label` per build, and a fresh
`out` per invocation. Read `sample`, `lineage` and `code` from `cases.tsv`.

```sh
export CARGO_NET_OFFLINE=true CARGO_TARGET_DIR="$tmp/target"
cargo fmt --all -- --check
cargo test --locked --offline --workspace --all-targets
cargo build --locked --offline --release
cp "$CARGO_TARGET_DIR/release/mintx" "$tmp/$label"

speed=work/completeness-v4-3d632e72/speed
"$tmp/$label" completeness -i "$speed/$sample.fa" --lineage "$lineage" \
  --genetic-code "$code" --no-auto-download-db --db-dir "$speed/db" \
  -t 4 -o "$out.tsv" --marker-out "$out.markers"
cmp "$out.tsv" "$speed/safe/$sample.tsv"
cmp "$out.markers" "$speed/safe/$sample.markers"
```
