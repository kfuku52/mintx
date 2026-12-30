# Conditional RNA contribution study

This is a synthetic test of [schema 1](profile.md#conditional-parental-contributions).
The question is whether a **known** two-line cross shows RNA counts more
compatible with equal or double contribution from one parent. Whole-copy
dosage would give these shapes under equal expression per copy. Sequencing
alone cannot establish the design, copy number, expression mechanism or
number of donors. No output selects assembly settings.

The [validation](#validation) showed the largest increase in coverage
with a minority of off-mode loci. [Repeated 100,000-pair draws](#repeat-draws-from-the-same-rna-sources)
showed no gain in the number of sources answered correctly twice.

## Reproduce

Use a trusted Rust toolchain, cached Cargo dependencies, Python 3.11 and
an external temporary directory. Run from the repository root. Inspect the
tables before leaving the shell.

```sh
set -eu
umask 077
py=$(command -v python3.11)
work=$(mktemp -d "${TMPDIR:-/tmp}/mintx-dosage.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
mkdir "$work/tmp"
export TMPDIR="$work/tmp" CARGO_TARGET_DIR="$work/target" CARGO_NET_OFFLINE=true
cargo build --locked --offline --release -j 4
mintx="$CARGO_TARGET_DIR/release/mintx"
"$py" -BS -m unittest discover -s bench -p 'test_*.py'
"$py" -BS -m bench.diversity_dosage --mintx "$mintx" \
    --seeds 82371,82372,82373 --output "$work/development"
seeds=82391,82392,82393,82394,82395,82396,82397,82398,82399,82400,82401,82402,82403,82404,82405,82406,82407,82408,82409,82410,82411,82412,82413,82414
"$py" -BS -m bench.diversity_dosage --mintx "$mintx" \
    --seeds "$seeds" --output "$work/validation"
```

The [utility](../bench/diversity_dosage.py) generates and checks every
library. It invokes the release executable in a fresh temporary directory
with `assemble -1 r1.fq.gz -2 r2.fq.gz -t 1 -o main.fa --no-default-outputs
--profile-out raw.json`. Only generic mate labels and raw PE100 FASTQs
reach the program. No reference, design variables, seed or metadata are
passed. It independently recounts reads, quality evidence and the exact
primary catalog prefix, then applies the schema checks. The two pairs of
indistinguishable controls must match in both FASTQ hashes, primary hash
and blind profile hash. A missing optional object is allowed for legacy
builds. Inconsistent availability or a malformed value fails the run.

* `libraries.tsv` contains the sources' site and linkage counts, blind
  results, actual replicated denominators, likelihoods, baselines, hashes
  and warnings. No sequence is retained. `manifest.json` marks completion.
* `summary.tsv` groups by condition and expected contribution. Read the
  JSON cells for calls, errors and abstentions together. In controls
  `off_design` counts every named ratio, including indistinguishable
  observations. It gives no biological accuracy credit. `gained` and
  `lost` compare correct results on the very same libraries.
* The original `dosage_pattern` and the maximum of the six existing
  discrete scores contribute a binary choice only for 1/2 or 1/3. Other
  labels remain in the library table. `forced` compares only these two
  scores. `nearest` assigns the nearest of the four single fractions to
  the existing free mode. Both are unguarded comparisons. `free` measures
  absolute error of the original numerical mode against the source
  majority frequency, with the number of available fits. `band_hits`
  counts supported ranges containing that frequency among `band_n` ranges
  and `modal_n` possible targets. The 1/4 and 1/6 cells also test exact
  compatibility directly.

## What the trials measure

The generator reuses the [random templates, alleles and allocation](../bench/diversity_panel.py)
and [fragment geometry and errors](../bench/diversity_reads.py) of the
[original benchmark](diversity_benchmark.md). For each source SNP,
[`population_site`](../bench/diversity_truth.py) sums the RNA weights of
all copies carrying each base. Fold the two-base probabilities and count
frequencies rounded to 12 decimal places. Include all source SNPs before
masking, depth filtering, flank splitting and thinning. Count excess
linked paths from the actual source strings with `local_counts`.

Each seed has 59 conditions. Common template, molecule and error streams
make them matched contrasts. The **seed** is the independent replication
unit. Libraries within a seed and contexts within a transcript are
correlated. Development used three seeds and separate scratch comparisons
of background weights, skew, mixed modes and depth disagreement. The rule
and panel were fixed before the 24 validation seeds. The original
benchmark seeds 31 and 79 serve only as regression checks.

| Trial | Design per seed |
|---|---|
| Fixed | AB versus AAB at the same 40 loci and 9,600 pairs for each of ordinary, higher error, low variation, wide expression and dominant expression with duplicates |
| Sparse | One matched pair of libraries with 0.003 variation and rounded 0.8 times each original fragment allocation |
| Prefix | One matched pair at 520 loci, 0.0025 variation and 100,000 fragments |
| Background | Matched trials with a uniform minor contribution from 0.055 to 0.49 at every eighth or fourth locus. The prefix version varies every fifth locus |
| Same reads | Equally pooled AA and BB versus AB. AB expressing A twice as much as B versus AAB |
| Additional paths and pools | Randomized triploid simplex, auto- and allotetraploid, triallelic, hexaploid and mixed-sixths libraries. Shared alleles in 2, 4, 8 and 16 diploid donors, uneven weights and donor-dependent expression |
| Other controls | Invariant, similar genes and isoforms with and without polymorphism, skew, dispersed ASE, equal numbers of loci at 1/2 and 1/3, two-path quarters and sixths, and large-prefix pools and ASE |

For the first four rows require at most two distinct sequences at every
locus, no multiallelic site and a strict majority of source SNPs at the
expected frequency. Outside background trials all SNPs must agree.
These are checks of the generator and fail on mismatch. Background trials
score recovery of a **dominant RNA component** only. A successful result
there cannot establish globally equal per-copy expression.

## Development choices

An unguarded two-way comparison must choose even for a narrow 1/6 mode.
Profiling a shared background weight makes the comparison more tolerant
of outlying loci. Treating a 50% or larger background as a rival limits
that tolerance. In development, some mixtures of half and third sites
also favored a single ratio. The new comparison includes their equal-site
blend explicitly. Depth bands can veto each other even when one contributes
most of the likelihood. We used the existing three-nat total separation
scale for the conditional comparison and retained the original rules
unchanged for `dosage_pattern` and `heterogeneous_excess`.

Of 60 target libraries on the three development seeds, the old summary
gave 36 correct parental shapes and abstained on 24 in the binary
comparison. The new field gave 47 correct ratios and 13 abstentions.
There were 13 gains and two losses. Neither made an incorrect choice on
the target libraries. All three sparse 45:55 controls looked compatible
with equal contribution. These development counts helped select the
method and are excluded from validation.

Two exploratory calculations used the retained windows in private
scratch. On the original 38 full cases per development seed we collapsed
overlapping 31-base windows to pairs of variable positions and tested for
three replicated base combinations. Presence agreed with the existing
linked excess in all cases (39 positive, 75 negative), including three
positive allelic paralogs. We kept the existing replicated counts as a
veto. The observations do not support counting contributors.

We also averaged biallelic columns and pairwise base differences across
all 31 positions of every callable interior. Nearby substitutions sometimes
became visible together, but ordinary random loci lost sensitivity. For
the three `diploid` trials, source, existing and interior means per 1,000
positions were 10.00, 9.04 and 7.06 biallelic sites and 5.00, 4.52 and
3.55 pairwise differences. Neither scratch calculation is in the product.
A biallelic fraction counts sites, RNA π averages pairwise differences,
and the individual proxy still requires supplied metadata. None estimates
variation in unexpressed sequence.

## Validation

The release run completed all 1,416 libraries (28,366,431 pairs) without
warnings. All 48 pairs of physically different, observationally identical
controls matched. The 480 design trials have known expected ratios. The
remaining 936 challenge applicability. The table counts only binary
choices. A six-way maximum or nearest fraction outside the pair counts
as no binary answer, even when the original method named another shape.

| Method | Correct / 480 | Wrong / 480 | No answer / 480 | Named on controls / 936 |
|---|---:|---:|---:|---:|
| Conditional | 330 | 0 | 150 | 97 |
| Original dosage | 260 | 0 | 220 | 121 |
| Six-way deep, binomial | 371 | 1 | 108 | 179 |
| Six-way deep, beta-binomial | 383 | 0 | 97 | 215 |
| Six-way all, binomial | 455 | 0 | 25 | 207 |
| Six-way all, beta-binomial | 464 | 0 | 16 | 249 |
| Forced all, either dispersion | 477 | 0 | 3 | 865 |
| Nearest all, binomial | 469 | 6 | 5 | 504 |
| Nearest all, beta-binomial | 473 | 1 | 6 | 444 |

The simpler forced comparison was excellent **given** the design, but
also chose on every control with an all-depth fit. The six-way all-depth
maxima chose another shape 22 and 13 times respectively on the design
trials, with three missing fits. Even the new profiled contrast alone
favored the wrong parent ratio once in 469 supported comparisons at both
dispersions. It failed the mixed comparison. Requiring a three-nat lead
in both profiled contrasts alone still named ratios on 803 controls.

The conditional rule increased coverage from 54.2% to 68.8% with 95
gains and 25 losses. Per seed, subtract original correct answers from
conditional correct answers across the 20 design trials. Twenty seeds
improved, four tied and none declined. Zero wrong ratios in these trials
leaves substantial uncertainty. Even treating seeds as independent and
exchangeable, a one-sided 95% upper bound on the probability of **any**
wrong choice in a new 20-trial block is 1 − 0.05^(1/24), or 11.7%.

| Group | N per ratio | 1:1 original → conditional | 2:1 original → conditional |
|---|---:|---:|---:|
| Fixed | 120 | 84 → 89 | 66 → 78 |
| Sparse | 24 | 12 → 22 | 10 → 10 |
| Prefix | 24 | 22 → 21 | 16 → 16 |
| Background | 48 | 14 → 37 | 23 → 41 |
| Prefix with background | 24 | 6 → 8 | 7 → 8 |
| All | 240 | 138 → 177 | 122 → 153 |

The largest gain was on dispersed backgrounds. On constant-frequency
populations the total went from 210 to 236 of 336. Below 24 deep
contexts, 28 of 86 gained an answer. At ≥24 deep the total rose from
260 to 302 of 394. The 96 prefixes had median 27.5 deep and 54 total.
Here the change was small, from 51 to 53 correct, with ten gains and
eight losses. The conditional field still abstained on 43. Across all
targets, 89 abstentions involved the mixed or background comparison,
19 skew, 13 existing conflicts, 11 insufficient counts, eight extra
alleles or paths (five noisy, three duplicate-rich), five competing
ratios and five depth checks.

The original free all-depth mode had mean absolute error 0.01833
(binomial) and 0.01057 (beta-binomial) on 477 of 480. Deep-only errors
were 0.01783 and 0.01029 on 394. On the 96 prefixes the all-depth errors
were 0.02691 and 0.01868. The new range contained the source mode in
380 of 386 available ranges (mean width 0.0525), including 58 of 59
prefix ranges (width 0.0807) and all 330 named ratios. This supports
a conditional comparison alongside the existing numerical estimate.

### Failures and confounding

The linked column counts libraries with any replicated extra haplotype.
Excess counts true `heterogeneous_excess` values. Tail requires at least
three minor frequencies below 0.20 comprising ≥10% of contexts at depth ≥50.
All denominators include insufficient observations. The summary table
also counts missing excess calls and libraries with nonempty tail sets.

| Control | N | Original ratio | Conditional | Linked | Excess | Tail |
|---|---:|---:|---:|---:|---:|---:|
| Same reads | 48 | 47 | 46 | 0 | 0 | 0 |
| Invariant | 24 | 0 | 0 | 0 | 0 | 0 |
| Additional paths | 144 | 24 | 0 | 144 | 0 | 98 |
| Pools sharing alleles | 144 | 0 | 0 | 144 | 99 | 130 |
| Strong skew (0.08 or 0.12) | 72 | 0 | 0 | 0 | 0 | 65 |
| Variable ASE | 48 | 0 | 0 | 0 | 15 | 23 |
| Related sequences | 96 | 24 | 24 | 24 | 41 | 32 |
| Two-path 1/4 or 1/6 | 96 | 0 | 0 | 0 | 0 | 61 |
| Near skew | 144 | 26 | 27 | 0 | 0 | 6 |
| Half and third blend | 48 | 0 | 0 | 0 | 0 | 0 |
| Prefix pools and ASE | 72 | 0 | 0 | 0 | 0 | 5 |

All 24 homozygote pools yielded 1:1, and 22 of 24 imbalanced AB samples
yielded 2:1. All 24 allelic isoform libraries yielded 1:1. At source
fractions 0.28, 0.40 and 0.45 the method named ratios on 1, 1 and 25
of 48 each. Mild skew is particularly hard to exclude. Linked excess
also occurred on all 24 allelic paralogs, and missed all 38 large-prefix
libraries with extra source paths. These observations limit what can be
deduced about contributors even when low-frequency counts are available.

For two-path quarters and sixths, compatibility included the true fraction
in 43 and 42 of 48, respectively, versus 33 and 29 original dosage calls.
**Compatibility can include the wrong fraction.** Across all libraries,
17 of 105 quarter entries were outside the single-quarter source shape
(16 sparse 0.28, one AAB with background). Three of 69 sixth entries
were outside that shape (two sparse 0.12, one sparse quarter). The comparison
abstained on all 20 cases. Use the full range and rival contrasts.
These tests leave accuracy on real crosses unresolved.

## Repeat draws from the same RNA sources

Among 96 two-parent sources, both summary methods answered correctly on
both draws for 38 sources each (33 constant and five with background).
The conditional comparison answered on just one draw for 36 and neither
for 22. Original dosage answered once for 21 and neither for 37. Neither
chose a wrong ratio or named a ratio on either draw of the 72 control
sources. Extra single-draw coverage cannot establish repeatability.

The unguarded all-depth six-way maxima matched the expected fraction twice
on 80 (binomial) and 86 (beta-binomial) of 96. They changed labels on
12 and eight sources respectively. Here a switch involved an alternative
shape outside the pair. They named a parental ratio on at least one draw
for four and five of 72 controls. These data cannot resolve contradictory
evidence from a real sample.

Keep all seven 100,000-pair populations per validation seed fixed,
including transcript allocations. Draw another set of molecules with
the next seed's geometry, sequencing and permutation streams, wrapping at
the end. Compare the two draws for **every** source. Draws share design
and streams across comparisons. This tests repeatability separately and
adds no independent sources to the accuracy table. Run in the same shell.

```sh
"$py" -BS - "$mintx" "$work/redraw" "$seeds" <<'PYTHON'
import sys
from bench import diversity_dosage as d
binary, folder, seeds = sys.argv[1:]
binary = d.runtime.executable(d.Path(binary))
ids = d.seeds(seeds)
before = d.digest(binary)
with d.Tables(d.fresh(folder)) as out:
    for seed, draw in zip(ids, ids[1:]+ids[:1]):
        for group, case, loci in d.design(seed):
            if not group.startswith("prefix"):
                continue
            ref = d.reference(group, case, loci)
            reads = d.reads.generate(case, draw, loci)
            report, identity, warnings = d.observe(binary, case, reads)
            assert not warnings and len(reads) == 100000
            out.add("second.tsv", dict(seed=seed, case=case.name, draw=draw, hashes=identity)
                    | ref | d.observation(report))
        print(seed, draw, out.counts, flush=True)
    assert out.counts == {"second.tsv": 7*len(ids)} and before == d.digest(binary)
PYTHON
"$py" -BS - "$work" <<'PYTHON'
import csv, json, sys
from pathlib import Path
from collections import Counter

def get(file):
    with (Path(sys.argv[1])/file).open() as table:
        return {(r["seed"],r["case"]):r for r in csv.DictReader(table,delimiter="\t")}

a, b = get("validation/libraries.tsv"), get("redraw/second.tsv")
assert len(b) == 168 and b.keys() == {k for k in a if a[k]["fragments"] == "100000"}
checks = "expected shape broad biallelic multiallelic linked extra modal_sites modal_maf"
for k in b:
    assert all(a[k][i] == b[k][i] for i in checks.split())
    assert json.loads(a[k]["hashes"])[0] != json.loads(b[k]["hashes"])[0]
    assert a[k]["seed"] != b[k]["draw"]

for m in ("conditional","dosage","winner_all_binomial","winner_all_beta"):
    counts = Counter()
    for k in b:
        x,y = a[k][m],b[k][m]
        t = a[k]["expected"]
        if m != "conditional":
            t = {"1:1":"1/2","2:1":"1/3"}.get(t)
        if not t:
            counts["control_any"] += int(any(z in ("1:1","2:1","1/2","1/3") for z in (x,y)))
            continue
        counts["both_right"] += int(x == y == t)
        counts["both_named"] += int(bool(x and y))
        counts["different"] += int(bool(x and y) and x != y)
        counts["wrong_any"] += int(any(z and z != t for z in (x,y)))
        counts["one"] += int(bool(x) != bool(y))
        counts["neither"] += int(not (x or y))
    print(m, counts)
PYTHON
```
