# A short extension beyond a weak internal alternative

**Keep this rule experimental.** In Arabidopsis it removed four of 15,036
records in the development library (0.027%) and none in either other library.
In fly it removed two of 16,204 (0.012%). No eligible target lost or gained
its last or first bi90 or bi95 hit in either catalog. The largest full bi90
F1 gain was 0.00141 percentage points in fly, entirely from the denominator.
A single representative changed sequence in the development library.
These small, inconsistent reductions and limited coverage of close relatives
do not justify exposing other libraries to additional filtering.

## Results by library

The [score table](evidence/v3_redundancy_study.tsv) has one row per
build and catalog. The [manifest](evidence/v3_redundancy_study.json) gives
the build and input hashes, deterministic outputs, raw timings, match
turnover, within-gene changes and sequence comparisons. Arrows below show
baseline → candidate. A single value means both builds agreed.

| Run | Catalog | Records | bi90 / bi95 | F1 90 (%) | F1 95 (%) | Partials | Chimera candidates |
|---|---|---:|---:|---:|---:|---:|---:|
| SRR5285482 | Full | 15,036 → 15,032 | 895 / 280 | 5.02936 → 5.02993 | 1.57343 → 1.57361 | 11,507 → 11,504 | 8 |
| SRR5285482 | Rep | 11,654 | 810 / 242 | 5.02965 | 1.50269 | 9,285 | 7 |
| SRR11214545 | Full | 24,809 | 1,276 / 396 | 5.38079 | 1.66990 | 19,726 | 24 |
| SRR11214545 | Rep | 21,336 | 1,143 / 362 | 5.20077 | 1.64714 | 17,753 | 15 |
| SRR15294172 | Full | 21,134 | 1,141 / 372 | 5.30858 | 1.73076 | 17,567 | 34 |
| SRR15294172 | Rep | 19,148 | 1,062 / 339 | 5.18036 | 1.65362 | 16,238 | 23 |
| SRR27930027 | Full | 16,204 → 16,202 | 2,672 / 1,650 | 19.42355 → 19.42496 | 11.99433 → 11.99520 | 10,250 → 10,248 | 16 |
| SRR27930027 | Rep | 12,017 | 2,196 / 1,356 | 18.82877 | 11.62651 | 8,132 | 9 |

The same sequences were flagged in each baseline and candidate comparison.
To check this after replay, call `chimera_metrics` with each genome PAF,
its record count and a diagnostics path. Look up the diagnostic `query` IDs
in the corresponding FASTA and compare sequence multisets across builds.
The only changes to the first score table were the 12 previously missing
plant counts and their 12 genome PAF hashes.

The following counts were unchanged in each comparison. Each cell gives
full / representative. There were no decreases or increases in per-gene
match counts. Only 13–26 targets per library met the cross-gene similarity
test, and few had matches. This leaves substantial uncertainty about
paralogs. Unexpressed targets and targets below 1 TPM are outside the test.

| Run | Short records | Short hits | Low TPM hits | Isoform hits | Related hits | Genes with ≥2 matches |
|---|---:|---:|---:|---:|---:|---:|
| SRR5285482 | 2,548 / 2,373 | 11 / 8 | 12 / 9 | 309 / 266 | 3 / 1 | 22 / 0 |
| SRR11214545 | 2,554 / 2,432 | 11 / 11 | 46 / 43 | 585 / 471 | 5 / 2 | 79 / 0 |
| SRR15294172 | 4,397 / 4,267 | 6 / 5 | 20 / 20 | 458 / 392 | 4 / 2 | 39 / 0 |
| SRR27930027 | 465 / 410 | 77 / 70 | 122 / 101 | 1,366 / 918 | 9 / 5 | 307 / 2 |

### Which sequences changed?

Each removed full sequence appeared among the new `weak_variant` rejections.
The count rose from 14 to 18 on SRR5285482 and from 351 to 353 on SRR27930027.
No new full sequence appeared. The two other libraries had byte-identical
deterministic outputs across builds. Fly representatives kept the same
sequence multiset but their IDs changed. SRR5285482 exchanged the partial
`tx11945` for another partial, `tx4905`, 45 nt longer.

| Run | Removed baseline query | nt | Candidate counterpart | Extension nt | Substitution position | Baseline hit |
|---|---|---:|---|---:|---:|---|
| SRR5285482 | tx11924 | 795 | tx3332 or tx14546 | 27 or 18 | 31 | Partial |
| SRR5285482 | tx11945 | 1,256 | tx4905 | 45 | 1,026 | Partial |
| SRR5285482 | tx11979 | 1,648 | tx1204 | 20 | 1,495 | AT5G09810.1 bi90 |
| SRR5285482 | tx12029 | 913 | tx1155 | 20 | 713 | Partial |
| SRR27930027 | tx13927 | 1,325 | tx2759 | 40 | 1,111 | Partial |
| SRR27930027 | tx13971 | 3,314 | tx14204 | 37 | 3,125 | Partial |

To check the table after replay, subtract the candidate full FASTA sequence
multiset from the baseline's. Compare both orientations of each missing
sequence to prefixes and suffixes of longer candidate sequences within the
length limit below. Report all one-substitution counterparts, with 1-based
position on the removed query. These are sequence checks. The filter does
not log the chosen graph witness. Use `transcript_output.collect_hits` on
`$work/<run>/<build>/full.rna.paf` with the same eligible IDs to look up
`partial`, `graph` and `stringent`. AT5G09810.1 still had three bi90 queries,
including tx1204. Restricting the baseline matching to sequences retained
in the candidate also preserved both match counts in each changed catalog.
This directly checks the removals without changing the baseline query IDs.

## Question and decision rule

Can a retained walk explain one slightly shorter eukaryotic walk without
sacrificing a transcript end or an independently supported branch? The
[existing rule](v3_redundancy.md#diagnosis-and-choices) requires equal
lengths for nonidentical eukaryotic walks. Allowing general unequal lengths
previously cost matches. A graph inspection of SRR5285482 suggested a narrower
case. Some long walks contained one short, shallow arm surrounded by identical
oriented handles. The deeper arm sometimes split into several segments before
rejoining, and its walk continued just beyond the shorter walk.

Treat any lost match, lost distinct eligible target, deterioration in short,
low-expression or related-target recovery, or additional chimera flag as a
reason to withhold a default. A change small enough to be explained by mapping
ties, or supported by only one model, also needs independent follow-up. A higher
F1 from fewer records alone cannot establish that the removed records were errors.

## Experiment

The only Rust addition is [study.rs](../crates/mintx-v3/src/redundancy/study.rs).
It is outside the package module tree. The [driver](../bench/v3_redundancy_study.py)
checks the supplied source digest, copies Cargo files, sources and tests into
private scratch, and hooks that module into the unequal-length return in
`Extender::redundancy` there. The normal binary and CLI are unchanged.
Only paired eukaryotic short reads without long reads or
`--keep-short-fragments` can reach the new test. The existing ordering,
bounded retained-witness index, rescue protection, exact containment,
equal-length rules, audit, ORF passes and grouping remain in effect.

1. Use the existing anchor and strand to compare the entire ungapped window.
   Require exactly one substitution, length ≥500 nt and a single extension at
   one end of at most min(5% of the shorter length rounded down, 2k).
2. From the common end, require identical oriented paths apart from **one**
   internal segment. Reject repeats by segment ID and bridge placements.
   Require the same two flanks and all remaining query handles in order.
   The rival arm has 1–8 segments of exactly the same combined graph span.
3. The private segment spans k+1 through k+16 bases (segment length minus k),
   has mean graph depth ≤2 and 1–2 fragment votes. Every rival segment needs
   depth ≥8. Require at least four fragment links across every adjacency
   through the rival arm, including entry and exit, and two links across
   the first additional junction. These are local counts. Different
   junctions can have different supporting fragments.
4. Count the rejected walk as `weak_variant`. No reference, alignment,
   gene label, Salmon estimate or downstream score enters this decision.
   A true rare allele or alternative end can meet these same conditions.

## Evaluation

The [input manifest](evidence/recovery_inputs.tsv) fixes both mates, cDNA,
genome, Salmon and the eligible set in each library. Eligible IDs are sorted, encoded
with Python `json.dumps` defaults and no newline, and checked against
`eligible_sha256`. These are the local TPM ≥1 sets, with no further target
filter. The historical `full` hashes refer to earlier assemblies. All FASTAs
here are new. The driver checks the compressed TAIR10 genome for all three
Arabidopsis runs and the uncompressed BDGP6.54 genome for fly before and
after measurement and scoring. The assembler receives only the reads.
The three plant libraries and one fly library are separate comparisons.
All have figured in previous assembler work. SRR5285482 informed this rule.

Minimap2 2.31-r1302, two threads, aligns each catalog separately using
`REFERENCE_ALIGNMENT_OPTIONS` and `GENOME_ALIGNMENT_OPTIONS`.
The [frozen scoring conventions](phase1_completeness.md) apply. Identity ≥95%,
alignment length ≥100 and both coverages ≥90% (or ≥95%) define bi90 (or bi95).
[Maximum one-to-one matching](../bench/one_to_one_recovery.py) includes
secondary alignments. F1 (%) is 200 × matches / (records + eligible).
A partial covers ≥90% of the query at the same identity and length without a
bilateral 90 hit to any eligible target. The driver checks
[transcript_output](../bench/transcript_output.py) against the two matchings
and uses `phase1_worker.euk_metrics` on all 16 RNA/genome alignment pairs.
The [frozen chimera screen](../bench/evaluate_real_rnaseq_assemblies.py)
counts a query once if two qualifying alignments overlap by at most 25% of
the smaller query span and differ in contig or strand or lie over 100 kb
apart. Each needs ≥95% identity, mapping quality ≥5 and a query span of
at least a quarter of query length rounded down, bounded to 100–200 nt.
A flag identifies a possible chimera and needs biological confirmation.

Short records are <300 nt. Separate bi90 matchings restrict targets to each of
the following overlapping groups.

- Short RNA is <500 nt. Low TPM is 1 ≤ TPM <5.
- Isoform targets have another eligible transcript with the same gene tag.
  For the additional [within-gene audit](selection_recovery.md), exclude
  queries hitting more than one eligible gene and match within each gene.
  `multi` counts genes with ≥2 matches and `extra` counts matches beyond
  the first per gene.
- Related targets have a bilateral 90 cDNA hit to an eligible transcript of
  another gene in this library. Map each reference against itself once with
  the RNA settings and include both members of qualifying pairs. This proxy
  can miss relatives due to alignment and secondary-hit limits.

Gained and lost target IDs have any qualifying hit before or after, irrespective
of one-to-one assignment. They need not track match counts. Compare sequence
multisets without query IDs to expose replacements and short-record changes.
Filtering can renumber queries and affect tied alignments or later grouping.

## Timing and output checks

All assemblies ran sequentially on a shared macOS 27.3.1 arm64 host with
Rust 1.100.1, locked offline release builds, two build jobs and two assembler
threads. Each used `assemble --threads 2 --organism eukaryote`, both mates,
a private scratch directory, full and representative FASTAs, map, component
confidence, filtered FASTA and report. Auto chose memory for fragments in
every run. No cache reset. Exclude one warmup per build per library.
The next two pairs ran in opposite order. For SRR5285482 and SRR15294172
the candidate ran first in the first timed pair. For the others it ran
second. Wall time covers spawning through exit, including I/O. Scoring and
post-run checks are outside the interval.

### Replay with both genomes

The linked JSON and TSV record the two-genome run with driver SHA-256
`136abfc2beb655b866ebf9d28764e1b5dd69344e63c7a44ed30bcf60a969be7a`.
The JSON records all three observations per build in order, including the
excluded warmup at index zero. Change compares the two timed means. Peak
is the larger of the two timed process maxima.

| Run | Mean wall s | Change | Two paired changes | Mean CPU s | Mean inference s | Peak RSS MiB |
|---|---:|---:|---:|---:|---:|---:|
| SRR5285482 | 13.78 → 16.10 | +16.86% | +45.46%, −9.08% | 12.25 → 12.71 | 0.969 → 1.552 | 493.6 → 495.3 |
| SRR11214545 | 13.20 → 9.92 | −24.88% | −15.57%, −31.95% | 13.66 → 12.80 | 0.713 → 0.586 | 570.5 → 567.7 |
| SRR15294172 | 13.15 → 9.97 | −24.14% | −9.10%, −33.62% | 12.23 → 11.83 | 0.926 → 0.481 | 556.0 → 555.4 |
| SRR27930027 | 19.34 → 20.42 | +5.60% | −25.32%, +48.95% | 15.81 → 15.49 | 0.664 → 0.757 | 461.4 → 461.9 |

On the two Arabidopsis libraries with identical outputs, graph construction
accounted for 2.95 of the 3.29 s and 2.43 of the 3.17 s apparent savings.
That stage precedes the rule. On SRR5285482 and fly, the two paired changes
had opposite signs, and the mean change reversed sign between experiments.
The fly baseline took 19.34 s here versus 16.13 s earlier, while all three
plant baselines ran faster here. Fly uses a different read set and k (31
versus 23 or 25). The libraries ran sequentially under varying concurrent
load. The differences cannot isolate a species effect or establish a speed
gain or regression from the rule.

### Earlier run with only the fly genome

The tables below describe the first experiment. Its timing observations
are separate from the TAIR10 replay. Each wall-time pair lists baseline
then candidate in seconds, regardless of execution order.

| Run | Warmup (excluded) | Pair 1 | Pair 2 |
|---|---:|---:|---:|
| SRR5285482 | 34.90221 / 32.02424 | 35.64302 / 21.52004 | 30.21584 / 32.52254 |
| SRR11214545 | 32.34739 / 31.39469 | 35.85015 / 34.86360 | 49.75171 / 48.27834 |
| SRR15294172 | 38.64969 / 54.30790 | 37.69557 / 41.49658 | 41.39297 / 29.98952 |
| SRR27930027 | 32.22442 / 35.04082 | 19.61423 / 15.86398 | 12.63608 / 14.57718 |

| Run | Mean wall s | Change | Two paired changes | Mean CPU s | Mean inference s | Peak RSS MiB |
|---|---:|---:|---:|---:|---:|---:|
| SRR5285482 | 32.93 → 27.02 | −17.94% | −39.62%, +7.63% | 12.62 → 12.87 | 2.301 → 2.722 | 496.2 → 493.3 |
| SRR11214545 | 42.80 → 41.57 | −2.87% | −2.75%, −2.96% | 14.96 → 15.04 | 2.119 → 2.209 | 569.1 → 569.5 |
| SRR15294172 | 39.54 → 35.74 | −9.61% | +10.08%, −27.55% | 14.29 → 14.30 | 2.243 → 1.277 | 559.4 → 557.2 |
| SRR27930027 | 16.13 → 15.22 | −5.61% | −19.12%, +15.36% | 15.21 → 15.20 | 0.664 → 0.586 | 464.7 → 463.6 |

Three libraries reversed the sign of the wall difference between pairs. On
SRR5285482, mean graph construction alone moved from 27.69 to 21.78 s
before the changed step, accounting for the entire apparent saving. The
CPU means are much closer. Two observations per build under concurrent
load cannot resolve the cost of this rule.

| First experiment | SHA-256 |
|---|---|
| Driver | `c9d5789b899488d7a0379a864ebd3f283bbb3aea05319a123c0e1402cb628d38` |
| Baseline binary | `4d8e7b6c62bf635f70728ed9af5c37fc2a264682fd86c2c3406496a1a0ecffeb` |
| Candidate binary | `833dae2c7e072e5cc79f145d474c52572f5866d02d7d60788cca9ba9364d2ec2` |
| TSV | `5b78af68ed184d9c9d5b5f233eb88338bb2fd5efd48a085a4213c7d3184c0774` |
| JSON | `6bdb7c11bb3715e858d480652324ed566c60e9593071ba9a550fb051e86896a9` |

### Equivalence checks

Both release binary digests changed on rebuilding. The source, hook, module
and lockfile hashes matched the first experiment. Every deterministic output
hash for each build and library also matched its original value.

All repeats reproduced both FASTAs, the map, confidence and filtered files
byte for byte and the same non-time report fields. Every representative set
and map passed `phase1_representatives.subset`. Both builds also agreed on
all these checks for SRR5285482 with `--keep-short-fragments` (untimed
control). The other modes retain their original code paths and workspace
test coverage. No additional biological panel was run on them.

## Independent replay

In the original replay, formatting passed for both trees. The locked
workspace runs passed 593 tests on the baseline and 595 on the candidate.
The Python checks passed 110 distinct tests, including the live minimap2
strand fixture. There were no test skips or build warnings. The replay completed 24
benchmark assemblies including eight warmups, two bypass controls and 34
minimap2 calls (16 RNA, 16 genome and two cDNA self-alignments).

In a separate copy with a version bump, a changed lockfile, an extra Rust
declaration and edited evaluators, the eight original `test_v3_redundancy*.py`
tests passed. The explicit replay rejected the changed sources and evaluators
independently.

### Recorded and public inputs

The measurements used Mintx 0.7.0 at the pre-rewrite revision
`8caa3acb645383693e9000ba5ee1f82608b8a643`.
The [evidence JSON](evidence/v3_redundancy_study.json) keeps that
historical ID, driver digest and six evaluator digests in
`snapshot`, `driver_sha256` and `evaluator_sha256`. The results and test
counts above belong to that run.

The separate `public_replay` entry pins the reachable archive, updated
driver and public evaluator files. The archive has identical Rust inputs.
Sanitizing paths, aliases and commit pins changed the bytes of
`phase1_plan.py`, `phase1_representatives.py` and
`evaluate_real_rnaseq_assemblies.py`. Measurement and scoring check the
historical pins and require the exact public set on disk. A new run writes
its own public snapshot, driver and evaluator hashes to scratch.

`stage` checks the baseline and candidate with `phase1_plan.source_hash`
(Cargo files, `src` and `crates`, excluding the unlinked module for the
baseline). It also compares every staged file, including tests, to the
expected copy with the hook applied. Ordinary tests use a small fixture for
staging and need neither Git history nor a frozen Rust workspace.

### Preparing the snapshot

Start at the root of the public checkout containing this study. If a shallow
clone lacks the revision, run `git fetch --unshallow origin` before working
offline. Use Bash with Python 3.14.7 as `python3` or set `PYTHON` to its
absolute path. Keep the same shell throughout.
The archive supplies the evaluators, input manifest and original
`redundancy.rs`. Overlay only the driver, tests, evidence and unlinked
module. Later Rust changes and the other experiments must stay out.

```bash
set -euo pipefail
umask 077
py=${PYTHON:-$(command -v python3)}
replay=$(mktemp -d)
work="$replay/work"
mkdir "$replay/source" "$work"
git archive --format=tar -o "$replay/base.tar" 02bded409c88d8f3ef0ac430b7b2621d8487b31f
tar -xf "$replay/base.tar" -C "$replay/source"
COPYFILE_DISABLE=1 tar -cf "$replay/study.tar" \
  bench/v3_redundancy_study.py bench/test_v3_redundancy_study.py \
  crates/mintx-v3/src/redundancy/study.rs \
  docs/evidence/v3_redundancy_study.{tsv,json}
tar -xf "$replay/study.tar" -C "$replay/source"
cd "$replay/source"
driver=bench/v3_redundancy_study.py
"$py" -BS -m unittest discover -v -s bench -p test_v3_redundancy_study.py
"$py" -BS "$driver" stage "$work"
```

### Inputs

Set `MINTX_INPUTS` to the absolute path of the local root containing
`graph-ablation-20261225`, `shirokane-v3-busco-20261220`, `dec19-isoforms`
and `next-20261222`.
Set `PLANT_GENOME` to the absolute path of the compressed TAIR10 toplevel
FASTA from Ensembl Plants release 63. This run used a supplied read-only
file. For independent acquisition on a network-enabled host, the following
fetch into a new directory limits transfer to 18 MiB/s. Keep the gzip bytes
intact for comparison with `recovery_inputs.tsv`.

```bash
set -eu
umask 077
refdir=$(mktemp -d)
export PLANT_GENOME="$refdir/TAIR10.fa.gz"
curl --fail --location --limit-rate 18M --output "$PLANT_GENOME" \
  https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/fasta/arabidopsis_thaliana/dna/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz
printf '%s  %s\n' 80a13166003333ba4982b57abdb3d2b62037bc831f4da29ea378c1b776fff8e2 \
  "$PLANT_GENOME" | shasum -a 256 -c -
```

### Offline checks and measurement

Use Rust 1.100.1 and a populated offline Cargo cache.
Both `measure` and `score` require the same two input arguments.
Measurement repeats the locked release builds in separate target
directories and records the executed binary digests.

```bash
set -eu
umask 077
export CARGO_NET_OFFLINE=true
export CARGO_BUILD_JOBS=2 RUST_TEST_THREADS=2 RAYON_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1
inputs=${MINTX_INPUTS:?}
plant_genome=${PLANT_GENOME:?}
export MINTX_TEST_MINIMAP2="$inputs/next-20261222/minimap2-2.31/minimap2"
export TMPDIR="$work" CARGO_TARGET_DIR="$work/base-target"
cargo fmt --all -- --check
cargo build --locked --release
cargo test --locked --workspace --all-targets >"$work/base-test.log" 2>&1
(
  cd "$work/candidate"
  export CARGO_TARGET_DIR="$work/candidate-target"
  cargo fmt --all -- --check
  cargo build --locked --release
  cargo test --locked --workspace --all-targets >"$work/candidate-test.log" 2>&1
)
"$py" -BS "$driver" measure "$work" --inputs "$inputs" --plant-genome "$plant_genome" \
  >"$work/measurements.log" 2>&1
"$py" -BS "$driver" score "$work" --inputs "$inputs" --plant-genome "$plant_genome" \
  >"$work/score.log" 2>&1
(cd bench && "$py" -BS -m unittest -v test_phase1.Quality)
for pattern in 'test_v3_redundancy*.py' 'test_v3*.py' 'test_*recovery.py' test_transcript_output.py \
    test_evaluate_real_rnaseq_assemblies.py test_phase1_representatives.py test_phase1_completeness.py
do
  "$py" -BS -m unittest discover -v -s bench -p "$pattern"
done
cmp "$work/v3_redundancy_study.tsv" docs/evidence/v3_redundancy_study.tsv
```

Inspect the new JSON alongside the recorded one. Expect timings, peak RSS
and possibly build digests to differ. Keep the logs until checking command
status and diagnostics. After review, remove only the private directories
created for that replay. The driver never writes to the input directories.
