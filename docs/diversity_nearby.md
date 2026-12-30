# Nearby variation in the short-read profile

An exact 12+1+12 site key can split the two copies of a transcript when
another substitution falls in either flank. MinTx now reports a separate
diagnostic in `evidence.nearby_variation` of the [schema 1 profile](profile.md).
On held-out simulated diploids, adding this signal reduced mean absolute
error most for paired substitutions. It **increased** error for sparse
uniform variation and for some paralogs with zero true heterozygosity.
Use the original metrics alongside the diagnostic.

## What the eight fields measure

The existing phased-window survey uses a **55-base footprint** in one
read, with two exact 12-base flanks around a complete 31-base interior.
It retains the same masking, strand, overlap, repeat, depth, support and
key sampling rules. Agreeing opposite mates vote once. A word needs at
least three votes and 5% of observed depth. At least eight votes must
remain and discarded votes cannot exceed the larger of one and 10% of
depth rounded down.

* Only windows with exactly two retained words and at least two first-copy
  fragments per word contribute differences. A retained third word rules
  out the window even if that word lacks replication. First copies use the
  existing whole-fragment sequence test. They need not be distinct molecules.
* Compare the two words at zero-based interior indices **12 through 18**.
  A differing base counts once if any other difference in the interior
  lies 1–12 bases away on either side. The neighbor can be outside these
  seven positions. For example, differences at 0, 12 and 18 give `m = 2`.
  `window_count` counts windows with `m > 0`. `variable_positions` sums `m`.
* `pair_difference_sum` sums `m × 2ab / (n(n−1))` for retained fragment
  counts `a,b` and `n = a+b`. Replication gates the window, then all retained
  votes count. The factor compares two distinct fragment votes.
* `central_positions` is seven times **all** `evidence.phase.windows.callable`,
  including invariant, unreplicated and multiword windows. Divide
  `variable_positions` and `pair_difference_sum` by that denominator to get
  `variable_fraction` and `pi_contribution`, respectively. Both are null
  only for a zero denominator. Zero with support means no qualifying signal.
* `biallelic_plus_nearby` adds `variable_fraction` to the original
  `metrics.biallelic_site_fraction.value`. `pi_plus_nearby` adds
  `pi_contribution` to `metrics.expressed_pi.value`. Each sum is null if
  either term is missing or the sum exceeds one. Neither is clipped.

These are rough sums from **different callable sets and different key
samples**. A transcript position can recur in overlapping windows, be counted
by both surveys or be absent from both. The seven positions have correlated
support. Check both denominators and `window_count` for sparse evidence.
Short reads, low depth, variable expression, read ends, masked bases and
clusters that cross into a 55-mer's outer flanks can remove support.
This procedure gives no unbiased sampling or coverage guarantee.

Interpret the signal biologically only with independent knowledge of the
material. Multi-mapping, shared exons, paralogs, repeats, RNA editing and
errors can mimic differences. RNA allelic fractions reflect expression
and sampling. Allele-specific expression (ASE) can reduce pair differences
and push the minor word below the support threshold. No individual H can
be assigned from these sums. The unchanged `expressed_heterozygosity_proxy`
still requires a declared single donor without declared haploidy and
callable sites. `inferred_ploidy` and `inferred_pooling` remain null.

Only an explicit `--profile-out` emits this object. Its counters use the
existing ordered traversal, with no further read pass or change to graph,
assembly, phasing, sequence outputs or saved sample state. Use a fresh
external `--profile-out` path on `sample --resume` across builds. An
existing sidecar must match the recomputed decompressed bytes exactly.

## Reproduce from the project root

Use cached dependencies, a release build and Python 3.11 with the standard
library. Each output directory must be new. Keep the temporary directory
until inspection is complete.

```sh
set -eu
umask 077
work=$(mktemp -d "${TMPDIR:-/tmp}/mintx-nearby.XXXXXXXX")
export TMPDIR="$work" CARGO_TARGET_DIR="$work/target" CARGO_NET_OFFLINE=true
cargo build --locked --offline --release -j 4
mintx="$CARGO_TARGET_DIR/release/mintx"
cargo test --locked --offline --workspace --all-targets -j 4
python3.11 -BS -m unittest discover -s bench -p 'test_*.py'
python3.11 -BS -m bench.diversity_nearby --mintx "$mintx" \
  --seeds 98101,98102 --output "$work/engineering1"
python3.11 -BS -m bench.diversity_nearby --mintx "$mintx" \
  --seeds 98103,98104 --output "$work/engineering2"
python3.11 -BS -m bench.diversity_nearby --mintx "$mintx" \
  --seeds 98501,98502,98503,98504,98505,98506,98507,98508,98509,98510,98511,98512 \
  --output "$work/evaluation"
```

The [study](../bench/diversity_nearby.py) uses the existing
[panel](../bench/diversity_panel.py), [PE generator](../bench/diversity_reads.py),
[truth](../bench/diversity_truth.py) and [runtime](../bench/diversity_runtime.py).
Each seed produces 24 libraries of 40 loci and 9,600 PE100 pairs each.
The 16 core designs cross four layouts with four variation targets. The
remaining eight measure adverse conditions and controls separately.
The design and support rules were fixed before evaluation. There was no
parameter search.

* `separated` uses the original diploid positions, which include some
  close pairs. For the other layouts start from zero variation, keep
  copy 0 and change `n = round(target × length)` bases on copy 1 per
  locus, within `range(35, length-35)`.
* `uniform` has no forced pairs. `pairs` forces `n//2` and `clustered`
  forces `(r+n)//4 - r//4`, where `r` is the number of planned changes
  in all earlier loci. This carries fractions across two-site loci.
  The per-locus `paired-layout-v1` stream chooses each distance from
  1, 3, 6, 12 and then a left endpoint from ascending eligible positions.
  Both positions must be free. Sample the remaining sites from ascending
  unused positions without spacing constraints. Each `base{pos}` stream
  supplies the first of two draws without replacement from the other
  bases, as in the original panel.
* Equal expression is the default within a locus. Include uniform 4%,
  the existing homozygous, paralog, isoform and repeat zero-H controls,
  and uniform 1% with the panel's high-error, error-free and 8:92
  imbalance settings. Matched streams preserve templates, allocations
  and fragment geometry across substitution layouts.

Only generically numbered FASTQ pairs reach the blind measurement. The
runtime invokes `assemble -1 ../r1.fq -2 ../r2.fq -t 1 -o main.fa
--no-default-outputs --profile-out raw.json --phased-out alt.fa`. It
validates input hashes, read and catalog counts, schema, phase counters
and ordered FASTAs. A separate replay declares one individual, ploidy two
and unstranded RNA. Only supplied metadata and the applicability of the
individual proxy may change. The proxy is null blind and equals the
original biallelic fraction when declared.

`samples.tsv` records the design, realized truth, original values, new
evidence, signed errors, warnings and SHA-256 digests of the binary,
mates, primary, alternative and both profiles. `summary.tsv` groups by
layout, setting and target. It reports mean truth, missing counts, mean
signed error (estimate minus truth) and mean absolute error (MAE) for each
estimate over available libraries. Missing numerical cells are blank.
No design labels, scores or known sites feed back into MinTx.

## Held-out accuracy

Truth uses the complete source transcripts, including ends and low-depth
loci. H is the fraction of bases where the donor's copies differ. RNA π
is the mean of `1 − Σ p²` across the same bases using the source RNA base
fractions at each position. Thus π is H/2 under equal expression and
`2 × 0.08 × 0.92 × H` under imbalance. Nominal variation and realized H
differ because of rounding per locus. The blind biallelic fraction can
be scored against H here because the donor and diploid design are known
independently.

The following results use **only seeds 98501–98512**, a release-mode
development build based on MinTx 0.9.2,
Rust 1.100.1 on macOS arm64 and CPython 3.11.17. There were **0 missing
values for each of the four estimates in all 288 libraries**, including
all controls. The individual proxy was withheld in all 288 blind runs
and agreed with the original fraction in all 288 declared replays.
The evaluation `summary.tsv` had SHA-256
`3047ca81279a8e66045f6e8e14c40eb2453923b49064f8338a1decc981f0d078`.
The [source inventory](diversity_benchmark.md#optional-fixed-policy-controls)
identifies the build inputs separately from local executable hashes.

The four core layouts had 48 libraries apiece. Errors below are **per
1,000 bases** with equal weight per library. H uses the biallelic
fraction and π uses `expressed_pi`. The arrows show original and
supplemented MAE. Counts compare absolute errors within a library.
Both measures gave the same better, tied and worse sets.

| Layout | H MAE | π MAE | Better | Tied | Worse |
|---|---:|---:|---:|---:|---:|
| Separated | 1.953 → 1.690 | 0.972 → 0.842 | 36 | 12 | 0 |
| Uniform | 3.366 → 1.987 | 1.681 → 0.990 | 35 | 7 | 6 |
| Clustered | 6.056 → 2.334 | 3.027 → 1.162 | 48 | 0 | 0 |
| Pairs | 8.962 → 2.646 | 4.481 → 1.316 | 48 | 0 | 0 |
| All 16 core designs | 5.084 → 2.164 | 2.540 → 1.078 | 167 | 19 | 6 |

In **each of the 12 seeds**, averaging over the four densities, both
MAEs fell in every layout. The absolute reduction was smallest for
separated, then increased through uniform, clustered and pairs in that
order for both measures. Designs sharing a seed reuse underlying sources.
Treat the seed as the independent unit. For comparison, the separate four
engineering seeds gave 5.141 → 2.084 for H and 2.573 → 1.042 for π on
their 64 core libraries.

### All densities and controls

Each row covers 12 evaluation libraries. The first column gives the
nominal target as a percent. The next gives mean true H and π. The
remaining cells give **signed bias / MAE**. Truth and errors are per
1,000 bases. A positive bias indicates overestimation.

| Design | H / π truth | H original | H plus | π original | π plus |
|---|---:|---:|---:|---:|---:|
| Separated 0.2% | 1.914 / 0.957 | −0.026 / 0.067 | −0.026 / 0.067 | −0.004 / 0.034 | −0.004 / 0.034 |
| Separated 0.5% | 5.028 / 2.514 | −0.648 / 0.648 | −0.176 / 0.228 | −0.319 / 0.319 | −0.084 / 0.111 |
| Separated 1% | 10.033 / 5.017 | −1.649 / 1.649 | −1.260 / 1.260 | −0.821 / 0.821 | −0.628 / 0.628 |
| Separated 2% | 19.991 / 9.995 | −5.448 / 5.448 | −5.207 / 5.207 | −2.714 / 2.714 | −2.595 / 2.595 |
| Uniform 0.2% | 1.914 / 0.957 | +0.073 / 0.137 | +0.125 / 0.164 | +0.041 / 0.068 | +0.067 / 0.081 |
| Uniform 0.5% | 5.028 / 2.514 | −0.496 / 0.513 | −0.076 / 0.351 | −0.244 / 0.256 | −0.034 / 0.176 |
| Uniform 1% | 10.033 / 5.017 | −2.747 / 2.747 | −1.242 / 1.242 | −1.372 / 1.372 | −0.618 / 0.618 |
| Uniform 2% | 19.991 / 9.995 | −10.067 / 10.067 | −6.190 / 6.190 | −5.029 / 5.029 | −3.085 / 3.085 |
| Clustered 0.2% | 1.914 / 0.957 | −0.911 / 0.911 | +0.117 / 0.157 | −0.454 / 0.454 | +0.062 / 0.081 |
| Clustered 0.5% | 5.028 / 2.514 | −2.806 / 2.806 | −0.363 / 0.385 | −1.404 / 1.404 | −0.181 / 0.193 |
| Clustered 1% | 10.033 / 5.017 | −6.338 / 6.338 | −1.856 / 1.856 | −3.167 / 3.167 | −0.918 / 0.918 |
| Clustered 2% | 19.991 / 9.995 | −14.170 / 14.170 | −6.938 / 6.938 | −7.083 / 7.083 | −3.457 / 3.457 |
| Pairs 0.2% | 1.914 / 0.957 | −1.914 / 1.914 | +0.129 / 0.154 | −0.957 / 0.957 | +0.066 / 0.076 |
| Pairs 0.5% | 5.028 / 2.514 | −4.641 / 4.641 | −0.348 / 0.403 | −2.320 / 2.320 | −0.168 / 0.201 |
| Pairs 1% | 10.033 / 5.017 | −9.582 / 9.582 | −2.062 / 2.062 | −4.791 / 4.791 | −1.023 / 1.023 |
| Pairs 2% | 19.991 / 9.995 | −19.712 / 19.712 | −7.965 / 7.965 | −9.856 / 9.856 | −3.966 / 3.966 |
| Uniform 4% | 39.983 / 19.991 | −30.112 / 30.112 | −23.344 / 23.344 | −15.050 / 15.050 | −11.646 / 11.646 |
| Homo 0% | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| Paralog 0% | 0 / 0 | +3.038 / 3.038 | +3.145 / 3.145 | +1.205 / 1.205 | +1.243 / 1.243 |
| Isoform 0% | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| Repeat 0% | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| Uniform 1% noisy | 10.033 / 5.017 | −2.487 / 2.487 | −1.065 / 1.076 | −1.300 / 1.300 | −0.567 / 0.567 |
| Uniform 1% clean | 10.033 / 5.017 | −2.753 / 2.753 | −1.272 / 1.272 | −1.377 / 1.377 | −0.635 / 0.635 |
| Uniform 1% imbalance | 10.033 / 1.477 | −4.779 / 4.779 | −4.029 / 4.029 | −0.506 / 0.506 | −0.334 / 0.334 |

### Where the sums fail

At 0.2% uniform variation the original mean bias was already positive.
Adding a nonnegative term increased both MAEs. Three libraries worsened
at that target and three more at uniform 0.5%. All separated 0.2%
libraries tied. At 0.2% in the clustered and pairs designs, the sums
overshot on average even though absolute error fell. At uniform 4% the
supplemented H estimate still missed over half the true variation.

Homo, isoform and repeat controls stayed at zero in these simulations.
Paralogs produced a false positive signal in the original metrics, and
the sums made it larger in 10 of 12 libraries. The other two tied.
Neither the noisy nor clean setting eliminated ascertainment effects.
With imbalanced RNA, H remained far below truth even when the RNA π
error was small. The results support a **selective diagnostic** for
nearby differences in these known mixtures. They establish no general
correction for real libraries, donor identity or assembly improvement.

## Compatibility checks

The Rust tests compare every pair of interior positions in both orientations
with a nucleotide-string oracle. A separate one-off recount from generated
read strings applied the quality, fragment and key filters and reproduced
the three counts, pair-difference sum and both rates exactly in every library.

Across all 384 engineering and evaluation libraries, both blind and
declared, the original release from the conditional dosage snapshot and
the updated release gave byte-identical primary and phased FASTAs and
the same phase counters. Removing exactly the new JSON member and its
separator recovered the earlier profile bytes in all 768 comparisons,
including whitespace and field order. A completed sample replay rejected
an earlier gzip report at the same path and accepted a fresh path without
changing the saved sample.
