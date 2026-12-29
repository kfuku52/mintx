# Closed syncmer scan, 2026-12-29

Clean-read throughput increased **35–38%** for graph preparation (25/17 and
31/23) and **33%** for quantification (25/11), relative to `ab88a6f4`.
These numbers cover the scanner and digest callback only. They do not
predict CLI performance.

The scanner fills the first score block once per unambiguous run and masks
the forward key only on selection. Adding a width-14 specialization alongside
width 8 can increase code size. The two stack arrays total 128 bytes at
width 8 and 224 at width 14. Valid scans require no heap allocation.

## Measurement

Single thread, macOS 27.3.1, `aarch64-apple-darwin`, rustc and Cargo 1.100.1,
LLVM 23.1.5. Each batch scans 2,048 in-memory reads generated before timing.
`clean` uses the high two bits of an LCG seeded with 29. `restart` replaces
one base within eight bytes of the midpoint with N. `ties` cycles through
four homopolymers. `first` stops at the first hit on clean reads.

Each cell gives baseline/candidate **ns per read**, rounded. Each process
warms each case once and reports the median of 15 timed batches. Six pairs
alternate which version runs first. Gain is the median of the six unrounded
`100 × (baseline time / candidate time − 1)` values.

```text
k/s   len case       pair 1    pair 2    pair 3    pair 4    pair 5    pair 6    gain
25/17 100 clean     373/274   374/348   375/273   373/274   382/291   378/274   +36.1%
25/17 150 clean     595/413   590/497   592/437   594/440   591/437   593/439   +35.3%
25/17 100 restart   307/221   305/221   306/229   307/221   307/229   309/221   +38.6%
25/17 150 restart   526/386   524/387   524/384   525/387   523/385   523/384   +36.1%
25/17 100 ties      374/272   373/275   373/273   373/272   373/273   373/273   +36.7%
25/17 150 ties      592/413   590/437   595/437   597/413   597/408   596/439   +39.7%
25/17 100 first      62/60     62/60     62/60     62/60     62/59     63/60     +4.4%
25/17 150 first      62/59     62/58     62/59     62/59     62/58     62/59     +6.0%
31/23 100 clean     354/258   357/258   478/259   354/256   357/350   356/258   +38.1%
31/23 150 clean     569/400   569/421   573/400   570/426   569/422   569/425   +34.9%
31/23 100 restart   264/192   264/193   263/192   275/192   265/192   264/192   +37.8%
31/23 150 restart   484/356   483/357   482/355   486/357   483/356   483/356   +35.7%
31/23 100 ties      353/258   351/258   351/260   356/259   353/258   353/259   +36.5%
31/23 150 ties      569/400   571/423   571/400   573/400   574/430   569/424   +38.6%
31/23 100 first      67/65     67/64     67/65     67/64     67/65     68/65     +3.9%
31/23 150 first      67/64     67/64     68/64     67/64     67/64     67/64     +5.1%
25/11 100 clean     373/281   374/282   382/283   374/281   373/281   373/282   +32.7%
25/11 150 clean     579/443   575/447   576/425   578/425   576/446   716/451   +33.1%
25/11 100 restart   332/234   330/236   421/234   351/235   330/234   330/235   +41.2%
25/11 150 restart   529/399   525/401   526/399   526/401   532/399   527/400   +31.8%
25/11 100 ties      372/281   371/282   373/282   375/284   372/281   372/282   +32.0%
25/11 150 ties      575/449   575/447   577/449   580/452   582/445   576/449   +28.4%
25/11 100 first      92/74     91/74     92/74     92/74     92/80     92/74    +23.8%
25/11 150 first      92/74     92/73     91/73     91/73     92/73     91/73    +25.2%
```

All 144 comparisons matched on count and ordered 64-bit digest of exact key,
read and position, and strand. Each timed batch also matched its warmup.
One sweep of 24 cases emitted 1,631,651 seeds, including 12,288 first hits.
All 15 `mintx-kmer` tests passed, including differential checks of restarts
in partial blocks and early stops.

A pilot with one long batch per case showed large timing swings. Shorter
batches reduced the variation. All 144 pairs above favored the candidate.
Rerunning the commands below matched all digests and favored it in 143/144
pairs (clean median gains of 29–38%). The exception was 100-byte 25/11 ties
at 374/554 ns per read, versus 372–376/281–284 in the other five pairs
(median gain 32.1%). Buffers were cache-warm. Small graph first-hit gains
are less certain.

## Reproduce

Run in `sh` from the parent of fresh `base` (`ab88a6f4`) and `candidate`
checkouts with the same `bench/bench_closed_syncmers.rs` in both and locked
dependencies cached. The last command prints the pair number, case fields
and both median batch times in ns.

```sh
set -eu
export CARGO_NET_OFFLINE=true CARGO_BUILD_JOBS=2 CARGO_INCREMENTAL=0
export CARGO_PROFILE_RELEASE_DEBUG=0 CARGO_PROFILE_DEV_DEBUG=0
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for v in base candidate; do (
  cd "$v"
  export CARGO_TARGET_DIR="$tmp/$v"
  cargo build --locked --offline --release -p mintx-kmer
  r="$CARGO_TARGET_DIR/release"
  deps=$(dirname "$(find "$r" -name 'libanyhow-*.rlib')")
  rustc --edition=2021 -O -C lto=thin -C panic=abort -C codegen-units=1 \
    -L dependency="$deps" --extern mintx_kmer="$r/libmintx_kmer.rlib" \
    bench/bench_closed_syncmers.rs -o "$tmp/$v-scan"
); done
cd "$tmp"
for n in 1 2 3 4 5 6; do
  if [ "$((n % 2))" -eq 1 ]; then set -- base candidate; else set -- candidate base; fi
  for v do
    "./$v-scan" > "$v.$n"
    cut -d ' ' -f 1-5 "$v.$n" > "$v.$n.keys"
    cmp base.1.keys "$v.$n.keys"
  done
  paste "base.$n" "candidate.$n" | awk -v n="$n" 'NR>1 {print n,$1,$2,$3,$6,$12}'
done
```
